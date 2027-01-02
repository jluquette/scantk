/* scantk crev make: write a CREV file for one cell from its BAM or CRAM.
 *
 * Scheme K (lossless for SCAN2): keeps every read that HaplotypeCaller,
 * samtools depth, the binned read counts or the CIGAR counts can use, with
 * bases, qualities, CIGAR, flags, mate fields and names unchanged; drops
 * unmapped, secondary, QC-fail, duplicate and MAPQ-0 reads, and every tag
 * except RG.
 *
 * Schemes W0 and W keep the same reads and fields, and store base qualities
 * in two levels, to make the file several times smaller:
 *
 *   weak     the base's quality is below 18: Q2 if below 10, else Q11 (so
 *            HaplotypeCaller's --min-base-quality-score 10 and its Q18 floor
 *            treat it as before);
 *   strong   Q18 or above: stored as --strong-q (default 37, NovaSeq's top bin).
 *
 * Bases that differ from the reference keep their exact quality in both, and
 * so do inserted bases in W. HaplotypeCaller on W0/W CREVs is no longer
 * identical to its run on the BAM; depth, binned counts and CIGAR counts are,
 * since none of them looks at base qualities. Members:
 *
 *   manifest.json     what the file holds and how it was made
 *   reads.cram        the kept reads, CRAM 3.1 against the given reference
 *   reads.cram.crai   its index
 */
#define _XOPEN_SOURCE 700   /* POSIX 2008 plus XSI: realpath() (glibc hides it under _POSIX_C_SOURCE alone) */
#include <ctype.h>
#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/thread_pool.h>
#include <htslib/sam.h>

#include "../crev/zipwrite.h"
#include "crev_build.h"
#include "depth_track.h"
#include "tools.h"

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk crev make [-@ THREADS] [--scheme K|W0|W] -T REF.fa -o OUT.crev IN.bam\n"
        "\n"
        "Writes the CREV file for one cell. Reads that SCAN2 never uses (unmapped,\n"
        "secondary, QC fail, duplicate, MAPQ 0) are left out, unless --ghosts.\n"
        "  -T, --reference FILE   reference FASTA (with .fai); also used to read IN if it is a CRAM\n"
        "  -o, --output FILE      the CREV file to write; written whole, then renamed into place\n"
        "  -@, --threads INT      extra threads for CRAM compression [0]\n"
        "  -s, --scheme NAME      K: qualities unchanged (lossless for SCAN2) [K]\n"
        "                         W0: weak/strong qualities; bases that differ from the\n"
        "                             reference keep their exact quality\n"
        "                         W: W0, and inserted bases keep their exact quality too\n"
        "      --strong-q INT     the quality stored for strong bases (Q18 or above) in W0/W [37]\n"
        "      --ghosts           keep the unused reads that have a position as ghost records (no\n"
        "                         bases, qualities or tags but RG), so that reading several CREVs at\n"
        "                         once merges reads in exactly the BAMs' order and GATK gives the\n"
        "                         same output as from the BAMs where it downsamples. For work that\n"
        "                         must reproduce a baseline exactly; larger files\n"
        "      --no-ghosts        leave them out (the default)\n");
}

static void json_str(kstring_t *s, const char *v)
{
    kputc('"', s);
    for (const unsigned char *p = (const unsigned char *)v; *p; p++) {
        if (*p == '"' || *p == '\\') { kputc('\\', s); kputc(*p, s); }
        else if (*p < 0x20) ksprintf(s, "\\u%04x", *p);
        else kputc(*p, s);
    }
    kputc('"', s);
}

static char *abspath(const char *p)
{
    char *r = realpath(p, NULL);
    return r ? r : strdup(p);
}


/*
 * A ghost: the record without bases, qualities or tags other than RG. htsjdk
 * merges several inputs by coordinate, breaking ties by strand, name, flags,
 * MAPQ and mate fields, but a file's own order at a tied start need not follow
 * that comparator; the merged order then depends on every record of each file,
 * and the downsampler keeps reads by that order. Ghosts keep everything the
 * merge and the read query look at (position, CIGAR for the query's overlap,
 * and the comparator's fields), so reading several CREVs gives the BAMs'
 * order; every SCAN2 reader filters them out by their flags or MAPQ.
 */
static int make_ghost(bam1_t *g, const bam1_t *b)
{
    const bam1_core_t *c = &b->core;
    uint8_t *rg = bam_aux_get(b, "RG");
    const char *rgv = rg ? bam_aux2Z(rg) : NULL;
    size_t l_aux = rgv ? strlen(rgv) + 4 : 0;
    if (bam_set1(g, c->l_qname - c->l_extranul - 1, bam_get_qname(b), c->flag, c->tid, c->pos, c->qual,
                 c->n_cigar, bam_get_cigar(b), c->mtid, c->mpos, c->isize, 0, NULL, NULL, l_aux) < 0)
        return -1;
    if (rgv && bam_aux_append(g, "RG", 'Z', (int)strlen(rgv) + 1, (const uint8_t *)rgv) < 0)
        return -1;
    return 0;
}

/* I (scantk hcpileup): W's qualities, only the reads the hook o->select keeps (the sample's I reads) */
enum scheme { SCHEME_K, SCHEME_W0, SCHEME_W, SCHEME_I };
static const char *scheme_name[] = {"K", "W0", "W", "I"};

/* The reference sequence of the contig being written; reads arrive sorted,
 * so each contig is loaded once. */
typedef struct {
    faidx_t *fai;
    int tid;
    char *seq;
    hts_pos_t len;
} refcache;

static int ref_load(refcache *rc, const sam_hdr_t *hdr, int tid)
{
    if (rc->tid == tid) return 0;
    free(rc->seq);
    rc->seq = NULL;
    rc->tid = -1;
    const char *name = sam_hdr_tid2name(hdr, tid);
    hts_pos_t len = 0;
    rc->seq = faidx_fetch_seq64(rc->fai, name, 0, HTS_POS_MAX, &len);
    if (!rc->seq) return -1;
    for (hts_pos_t i = 0; i < len; i++) rc->seq[i] = (char)toupper((unsigned char)rc->seq[i]);
    rc->len = len;
    rc->tid = tid;
    return 0;
}

static inline uint8_t level(uint8_t q, uint8_t strong)
{
    return q < 10 ? 2 : q < 18 ? 11 : strong;
}

/* W0/W: rewrite one read's qualities in place. Returns the number of bases
 * that kept their exact quality, or -1 if the reference is missing. */
static long long rewrite_quals(bam1_t *b, const sam_hdr_t *hdr, refcache *rc,
                               enum scheme sch, uint8_t strong)
{
    uint8_t *q = bam_get_qual(b);
    if (b->core.l_qseq == 0 || q[0] == 0xff) return 0;   /* no qualities stored */
    if (ref_load(rc, hdr, b->core.tid) < 0) return -1;
    return crev_rewrite_quals(b, rc->seq, rc->len, sch == SCHEME_W || sch == SCHEME_I, strong);
}

long long crev_rewrite_quals(bam1_t *b, const char *refseq, long long reflen, int ins, uint8_t strong)
{
    uint8_t *q = bam_get_qual(b);
    int n = b->core.l_qseq;
    if (n == 0 || q[0] == 0xff) return 0;   /* no qualities stored */
    static __thread uint8_t *keep = NULL;
    static __thread int keep_cap = 0;
    if (n > keep_cap) {
        keep_cap = n;
        if (!(keep = realloc(keep, (size_t)keep_cap))) { keep_cap = 0; return -1; }
    }
    memset(keep, 0, (size_t)n);
    const uint8_t *seq = bam_get_seq(b);
    const uint32_t *cig = bam_get_cigar(b);
    hts_pos_t rp = b->core.pos;
    int qp = 0;
    for (uint32_t i = 0; i < b->core.n_cigar; i++) {
        int op = bam_cigar_op(cig[i]), len = bam_cigar_oplen(cig[i]);
        int t = bam_cigar_type(op);   /* bit 1: consumes query, bit 2: consumes reference */
        if ((t & 3) == 3) {           /* M, =, X: compare with the reference */
            for (int k = 0; k < len; k++) {
                char rb = rp + k < reflen ? refseq[rp + k] : 'N';
                if (seq_nt16_str[bam_seqi(seq, qp + k)] != rb) keep[qp + k] = 1;
            }
        } else if (op == BAM_CINS && ins) {
            memset(keep + qp, 1, (size_t)len);
        }
        if (t & 1) qp += len;
        if (t & 2) rp += len;
    }
    long long exact = 0;
    for (int k = 0; k < n; k++) {
        if (keep[k]) exact++;
        else q[k] = level(q[k], strong);
    }
    return exact;
}

int crev_make_main(int argc, char **argv)
{
    static const struct option lopts[] = {
        {"reference", required_argument, NULL, 'T'},
        {"output", required_argument, NULL, 'o'},
        {"threads", required_argument, NULL, '@'},
        {"scheme", required_argument, NULL, 's'},
        {"strong-q", required_argument, NULL, 1},
        {"no-ghosts", no_argument, NULL, 2},
        {"ghosts", no_argument, NULL, 3},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}
    };
    const char *ref = NULL, *out = NULL;
    int threads = 0, c, strong = 37, ghosts = 0;
    enum scheme sch = SCHEME_K;
    while ((c = getopt_long(argc, argv, "T:o:@:s:h", lopts, NULL)) >= 0) {
        switch (c) {
        case 'T': ref = optarg; break;
        case 'o': out = optarg; break;
        case '@': threads = atoi(optarg); break;
        case 's':
            if (strcmp(optarg, "K") == 0) sch = SCHEME_K;
            else if (strcmp(optarg, "W0") == 0) sch = SCHEME_W0;
            else if (strcmp(optarg, "W") == 0) sch = SCHEME_W;
            else { tool_err("crev make", "unknown scheme %s (K, W0 or W)", optarg); return 2; }
            break;
        case 1:
            strong = atoi(optarg);
            if (strong < 18 || strong > 93) { tool_err("crev make", "--strong-q must be 18 to 93"); return 2; }
            break;
        case 2: ghosts = 0; break;
        case 3: ghosts = 1; break;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (!ref || !out || optind != argc - 1) { usage(stderr); return 2; }
    crev_build_t o = {"crev make", "scantk crev make", argv[optind], ref, out, threads, (int)sch, strong, ghosts,
                      NULL, NULL, NULL, NULL, NULL, 0, NULL, 0, 0, NULL};
    return crev_build(&o);
}

/* Write a CREV file: the reads of o->in that SCAN2 uses, as crev make does, with hooks
 * for tools that do more in the same pass (scantk pack). */
/* per_contig: the reads of span i go to OUT.tmp.reads.CONTIG.cram (member reads/CONTIG.cram); each file is
 * opened when the first read of its span comes (or empty, when a later span's read or the end comes) */
typedef struct {
    const char *T, *out, *ref;
    const sam_hdr_t *hdr;
    htsThreadPool *pool;
    int threads, nspans, cur;
    const crev_span_t *spans;
    samFile *f;
    char **paths;   /* per span: the CRAM path (NULL: not written yet) */
} pcw_t;

static int pcw_close(pcw_t *w)
{
    if (!w->f) return 0;
    int ok = sam_close(w->f) >= 0;
    w->f = NULL;
    if (!ok) { tool_err(w->T, "cannot finish %s", w->paths[w->cur]); return -1; }
    kstring_t i = {0};
    ksprintf(&i, "%s.crai", w->paths[w->cur]);
    ok = sam_index_build3(w->paths[w->cur], i.s, 0, w->threads) >= 0;
    if (!ok) tool_err(w->T, "cannot index %s", w->paths[w->cur]);
    free(i.s);
    return ok ? 0 : -1;
}

/* opens the next span's file */
static int pcw_next(pcw_t *w)
{
    if (pcw_close(w) < 0) return -1;
    w->cur++;
    kstring_t p = {0};
    ksprintf(&p, "%s.tmp.reads.%s.cram", w->out, sam_hdr_tid2name(w->hdr, w->spans[w->cur].tid));
    w->paths[w->cur] = p.s;
    if (!(w->f = sam_open(p.s, "wc"))) { tool_err(w->T, "cannot create %s: %s", p.s, strerror(errno)); return -1; }
    if (hts_set_fai_filename(w->f, w->ref) < 0 || hts_set_opt(w->f, CRAM_OPT_VERSION, "3.1") < 0) {
        tool_err(w->T, "cannot set up CRAM 3.1 output against %s", w->ref); return -1;
    }
    if (w->pool && w->pool->pool) hts_set_opt(w->f, HTS_OPT_THREAD_POOL, w->pool);
    if (sam_hdr_write(w->f, w->hdr) < 0) { tool_err(w->T, "cannot write the header of %s", p.s); return -1; }
    return 0;
}

/* the file for a read on contig tid (the spans are in the reads' order) */
static samFile *pcw_for(pcw_t *w, int tid)
{
    while (w->cur < 0 || w->spans[w->cur].tid != tid) {
        if (w->cur + 1 >= w->nspans) { tool_err(w->T, "a read on %s is outside the spans", sam_hdr_tid2name(w->hdr, tid)); return NULL; }
        if (pcw_next(w) < 0) return NULL;
    }
    return w->f;
}

/* after the last read: the remaining spans' (empty) files, then close */
static int pcw_finish(pcw_t *w)
{
    while (w->cur + 1 < w->nspans) if (pcw_next(w) < 0) return -1;
    return pcw_close(w);
}

/* the members reads/CONTIG.cram.crai and reads/CONTIG.cram, in span order */
static int pcw_add(pcw_t *w, crev_zip *z)
{
    int ret = 0;
    kstring_t m = {0}, c = {0};
    for (int i = 0; i < w->nspans && ret == 0; i++) {
        const char *ctg = sam_hdr_tid2name(w->hdr, w->spans[i].tid);
        m.l = 0; c.l = 0;
        ksprintf(&m, "reads/%s.cram.crai", ctg); ksprintf(&c, "%s.crai", w->paths[i]);
        if (crev_zip_add_file(z, m.s, c.s) < 0) ret = -1;
        m.l = 0; ksprintf(&m, "reads/%s.cram", ctg);
        if (ret == 0 && crev_zip_add_file(z, m.s, w->paths[i]) < 0) ret = -1;
    }
    free(m.s); free(c.s);
    return ret;
}

static void pcw_free(pcw_t *w)
{
    if (w->f) sam_close(w->f);
    for (int i = 0; w->paths && i < w->nspans; i++) {
        if (!w->paths[i]) continue;
        kstring_t c = {0}; ksprintf(&c, "%s.crai", w->paths[i]);
        unlink(w->paths[i]); unlink(c.s); free(c.s); free(w->paths[i]);
    }
    free(w->paths);
}

int crev_build(const crev_build_t *o)
{
    const char *in = o->in, *ref = o->ref, *out = o->out, *T = o->tool;
    int threads = o->threads, strong = o->strong, ghosts = o->ghosts;
    enum scheme sch = (enum scheme)o->scheme;
    const crev_external_t *ext = o->ext;

    kstring_t tmp_cram = {0}, tmp_crai = {0}, tmp_out = {0}, manifest = {0}, manifest_extra = {0};
    ksprintf(&tmp_cram, "%s.tmp.reads.cram", out);
    ksprintf(&tmp_crai, "%s.crai", tmp_cram.s);
    ksprintf(&tmp_out, "%s.tmp", out);
    int ret = 1, pc = o->per_contig;
    pcw_t pw = {0};
    samFile *fin = NULL, *fout = NULL;
    sam_hdr_t *hdr = NULL;
    hts_idx_t *idx = NULL;
    hts_itr_t *itr = NULL;
    bam1_t *b = bam_init1();
    bam1_t *g = bam_init1();
    long long n[N_COUNTS] = {0};
    htsThreadPool pool = {NULL, 0};
    refcache rc = {NULL, -1, NULL, 0};
    dtrack_t dt;
    dtrack_init(&dt, T, out);
    if (o->spans) dtrack_set_spans(&dt, o->spans, o->nspans);
    if (ext && (!pc || !o->spans)) { tool_err(T, "reads handled elsewhere: needs one CRAM per contig and the spans"); return 1; }
    if (sch != SCHEME_K && !ext && !(rc.fai = fai_load(ref))) {
        tool_err(T, "cannot load the index of reference %s", ref); return 1;
    }

    if (!(fin = sam_open(in, "r"))) { tool_err(T, "cannot open %s: %s", in, strerror(errno)); goto done; }
    if (hts_set_fai_filename(fin, ref) < 0) { tool_err(T, "cannot use reference %s", ref); goto done; }
    if (!(hdr = sam_hdr_read(fin))) { tool_err(T, "cannot read the header of %s", in); goto done; }
    if (pc && !o->spans) { tool_err(T, "one CRAM per contig needs the spans"); goto done; }
    if (ext) { memcpy(n, ext->n, sizeof n); goto reads_done; }
    if (!pc) {
        if (!(fout = sam_open(tmp_cram.s, "wc"))) { tool_err(T, "cannot create %s: %s", tmp_cram.s, strerror(errno)); goto done; }
        if (hts_set_fai_filename(fout, ref) < 0 || hts_set_opt(fout, CRAM_OPT_VERSION, "3.1") < 0) {
            tool_err(T, "cannot set up CRAM 3.1 output against %s", ref); goto done;
        }
    }
    if (threads > 0) {
        if (!(pool.pool = hts_tpool_init(threads))) { tool_err(T, "cannot start threads"); goto done; }
        hts_set_opt(fin, HTS_OPT_THREAD_POOL, &pool);
        if (fout) hts_set_opt(fout, HTS_OPT_THREAD_POOL, &pool);
    }
    if (fout && sam_hdr_write(fout, hdr) < 0) { tool_err(T, "cannot write the header"); goto done; }
    if (pc) {
        pw.T = T; pw.out = out; pw.ref = ref; pw.hdr = hdr; pw.pool = &pool; pw.threads = threads;
        pw.nspans = o->nspans; pw.spans = o->spans; pw.cur = -1;
        if (!(pw.paths = calloc((size_t)(o->nspans > 0 ? o->nspans : 1), sizeof *pw.paths))) { tool_err(T, "out of memory"); goto done; }
    }
    if (o->spans) {
        if (!(idx = sam_index_load(fin, in))) { tool_err(T, "cannot load the index of %s (.crai, .bai or .csi): it is read by region", in); goto done; }
        char **regs = calloc((size_t)(o->nspans > 0 ? o->nspans : 1), sizeof *regs);
        int ok = regs != NULL;
        for (int i = 0; ok && i < o->nspans; i++) {
            kstring_t k = {0};
            ksprintf(&k, "{%s}:%lld-%lld", sam_hdr_tid2name(hdr, o->spans[i].tid), o->spans[i].beg + 1, o->spans[i].end);
            regs[i] = k.s; ok = k.s != NULL;
        }
        if (ok && o->nspans) itr = sam_itr_regarray(idx, hdr, regs, (unsigned)o->nspans);
        for (int i = 0; regs && i < o->nspans; i++) free(regs[i]);
        free(regs);
        if (o->nspans && !itr) { tool_err(T, "cannot query %s by region", in); goto done; }
    }

    int r = -1;
    while (o->spans ? (itr ? (r = sam_itr_next(fin, itr, b)) >= 0 : 0) : (r = sam_read1(fin, hdr, b)) >= 0) {
        n[N_INPUT]++;
        if (o->on_read && o->on_read(o->ctx, hdr, b) < 0) goto done;
        if (dtrack_read(&dt, hdr, b) < 0) goto done;
        uint16_t f = b->core.flag;
        int drop = (f & BAM_FUNMAP) ? N_UNMAPPED : (f & BAM_FSECONDARY) ? N_SECONDARY
                 : (f & BAM_FQCFAIL) ? N_QCFAIL : (f & BAM_FDUP) ? N_DUP
                 : b->core.qual == 0 ? N_MAPQ0 : -1;
        if (drop >= 0) {
            n[drop]++;
            if (!ghosts || b->core.tid < 0) continue;   /* no position: never returned by a region query */
            if (make_ghost(g, b) < 0) { tool_err(T, "out of memory"); goto done; }
            samFile *gf = pc ? pcw_for(&pw, b->core.tid) : fout;
            if (!gf) goto done;
            if (sam_write1(gf, hdr, g) < 0) { tool_err(T, "cannot write the reads"); goto done; }
            n[N_GHOST]++;
            continue;
        }
        /* Keep RG only. */
        uint8_t *rg = bam_aux_get(b, "RG");
        char *rgv = rg ? strdup(bam_aux2Z(rg)) : NULL;
        b->l_data = (int)(bam_get_aux(b) - b->data);
        if (rgv) {
            int ok = bam_aux_append(b, "RG", 'Z', (int)strlen(rgv) + 1, (uint8_t *)rgv) == 0;
            free(rgv);
            if (!ok) { tool_err(T, "out of memory"); goto done; }
        }
        if (o->select) {   /* scheme I: the hook keeps the I reads (and adds their XI/XE tags) */
            int k = o->select(o->ctx, hdr, b);
            if (k < 0) goto done;
            if (k == 0) { n[N_NOTSEL]++; continue; }
        }
        if (sch != SCHEME_K) {
            long long e = rewrite_quals(b, hdr, &rc, sch, (uint8_t)strong);
            if (e < 0) {
                tool_err(T, "cannot read contig %s from reference %s",
                         sam_hdr_tid2name(hdr, b->core.tid), ref);
                goto done;
            }
            n[N_EXACT] += e;
            n[N_BASES] += b->core.l_qseq;
        }
        samFile *wf = pc ? pcw_for(&pw, b->core.tid) : fout;
        if (!wf) goto done;
        if (sam_write1(wf, hdr, b) < 0) { tool_err(T, "cannot write the reads"); goto done; }
        n[N_KEPT]++;
    }
    if (r < -1) { tool_err(T, "error reading %s (record %lld)", in, n[N_INPUT] + 1); goto done; }
 reads_done:
    if (o->on_done && o->on_done(o->ctx, hdr, &manifest_extra) < 0) goto done;
    if (!ext && dtrack_finish(&dt) < 0) goto done;
    dtrack_manifest(ext ? ext->depth : &dt, &manifest_extra);
    if (ext) ;
    else if (pc) {
        if (pcw_finish(&pw) < 0) goto done;
    } else {
        if (sam_close(fout) < 0) { fout = NULL; tool_err(T, "cannot finish %s", tmp_cram.s); goto done; }
        fout = NULL;
        if (sam_index_build3(tmp_cram.s, tmp_crai.s, 0, threads) < 0) {
            tool_err(T, "cannot index %s", tmp_cram.s); goto done;
        }
    }

    /* manifest.json */
    char *ain = abspath(in), *aref = abspath(ref);
    struct stat st;
    long long in_size = stat(in, &st) == 0 ? (long long)st.st_size : -1;
    char when[32];
    time_t now = time(NULL);
    struct tm tm;
    gmtime_r(&now, &tm);
    strftime(when, sizeof(when), "%Y-%m-%dT%H:%M:%SZ", &tm);
    ksprintf(&manifest, "{\n  \"format\": \"crev\",\n  \"format_version\": %d,\n  \"scheme\": ", pc ? 3 : 2);
    json_str(&manifest, scheme_name[sch]);
    kputs(",\n", &manifest);
    if (sch != SCHEME_K)
        ksprintf(&manifest,
            "  \"qualities\": {\"below_10\": 2, \"below_18\": 11, \"strong\": %d, "
            "\"exact\": [\"mismatches\"%s], \"bases\": %lld, \"bases_exact\": %lld},\n",
            strong, sch == SCHEME_W || sch == SCHEME_I ? ", \"insertions\"" : "", n[N_BASES], n[N_EXACT]);
    kputs("  \"made_by\": ", &manifest); json_str(&manifest, o->made_by);
    kputs(",\n  \"scantk_version\": ", &manifest);
    json_str(&manifest, SCANTK_VERSION);
    kputs(",\n  \"created\": ", &manifest); json_str(&manifest, when);
    kputs(",\n  \"source\": {\"path\": ", &manifest); json_str(&manifest, ain);
    ksprintf(&manifest, ", \"size\": %lld},\n", in_size);
    kputs("  \"reference\": {\"path\": ", &manifest); json_str(&manifest, aref);
    kputs("},\n", &manifest);
    ksprintf(&manifest,
        "  \"reads\": {\"input\": %lld, \"kept\": %lld, \"dropped\": {\"unmapped\": %lld, "
        "\"secondary\": %lld, \"qc_fail\": %lld, \"duplicate\": %lld, \"mapq_0\": %lld}, "
        "\"ghosts\": %lld, \"ghosts_kept\": %s%s",
        n[N_INPUT], n[N_KEPT], n[N_UNMAPPED], n[N_SECONDARY], n[N_QCFAIL], n[N_DUP], n[N_MAPQ0], n[N_GHOST], ghosts ? "true" : "false",
        o->select ? "" : "},\n");
    if (o->select) ksprintf(&manifest, ", \"not_i_reads\": %lld},\n", n[N_NOTSEL]);
    kputs(o->select ? "  \"tags_kept\": [\"RG\", \"XI\", \"XE\"],\n" : "  \"tags_kept\": [\"RG\"],\n", &manifest);
    if (pc) {   /* format 3: one CRAM per contig */
        kputs("  \"members\": {\"reads\": \"reads/CONTIG.cram\", \"reads_index\": \"reads/CONTIG.cram.crai\", \"reads_contigs\": [", &manifest);
        for (int i = 0; i < o->nspans; i++) { if (i) kputs(", ", &manifest); json_str(&manifest, sam_hdr_tid2name(hdr, o->spans[i].tid)); }
        kputs("]},\n", &manifest);
    } else
        kputs("  \"members\": {\"reads\": \"reads.cram\", \"reads_index\": \"reads.cram.crai\"},\n", &manifest);
    if (manifest_extra.l) kputsn(manifest_extra.s, manifest_extra.l, &manifest);
    kputs("  \"cram_version\": \"3.1\"\n}\n", &manifest);
    free(ain); free(aref);

    crev_zip *z = o->append ? crev_zip_append(tmp_out.s) : crev_zip_create(tmp_out.s);
    if (!z) { tool_err(T, "cannot create %s: %s", tmp_out.s, strerror(errno)); goto done; }
    if (crev_zip_add_bytes(z, "manifest.json", manifest.s, manifest.l) < 0 ||
        (o->add_members && o->add_members(o->ctx, z) < 0) ||
        (!ext && dtrack_add_members(&dt, z) < 0) ||
        (ext ? 0 :
        (pc ? pcw_add(&pw, z) < 0 :
         (crev_zip_add_file(z, "reads.cram.crai", tmp_crai.s) < 0 || crev_zip_add_file(z, "reads.cram", tmp_cram.s) < 0)))) {
        tool_err(T, "cannot write %s: %s", tmp_out.s, strerror(errno));
        crev_zip_abort(z);
        goto done;
    }
    if (crev_zip_close(z) < 0) { tool_err(T, "cannot finish %s: %s", tmp_out.s, strerror(errno)); goto done; }
    if (rename(tmp_out.s, out) < 0) { tool_err(T, "cannot rename %s to %s: %s", tmp_out.s, out, strerror(errno)); goto done; }
    {   /* what was dropped, largest reasons as in the manifest; zero counts left out */
        static const int why[] = {N_DUP, N_MAPQ0, N_UNMAPPED, N_SECONDARY, N_QCFAIL};
        static const char *wname[] = {"duplicates", "MAPQ 0", "unmapped", "secondary", "QC-fail"};
        kstring_t d = {0, 0, NULL};
        for (int k = 0; k < 5; k++)
            if (n[why[k]] > 0) ksprintf(&d, "%s%lld %s", d.l ? ", " : "", n[why[k]], wname[k]);
        double pc = n[N_INPUT] > 0 ? 100.0 / n[N_INPUT] : 0.0;
        if (o->select)
            fprintf(stderr, "%s: %s: scheme %s, kept %lld I reads of %lld reads (%.1f%%); dropped %s\n",
                    T, out, scheme_name[sch], n[N_KEPT], n[N_INPUT], pc * n[N_KEPT], d.l ? d.s : "none");
        else
        fprintf(stderr, "%s: %s: scheme %s, kept %lld of %lld reads (%.1f%%), %lld more as ghosts; dropped %s\n",
                T, out, scheme_name[sch], n[N_KEPT], n[N_INPUT], pc * n[N_KEPT], n[N_GHOST], d.l ? d.s : "none");
        free(d.s);
    }
    ret = 0;

 done:
    if (fout) sam_close(fout);
    if (itr) hts_itr_destroy(itr);
    if (idx) hts_idx_destroy(idx);
    if (fin) sam_close(fin);
    if (hdr) sam_hdr_destroy(hdr);
    bam_destroy1(b);
    bam_destroy1(g);
    dtrack_free(&dt);
    if (pool.pool) hts_tpool_destroy(pool.pool);
    if (rc.fai) fai_destroy(rc.fai);
    free(rc.seq);
    unlink(tmp_cram.s);
    unlink(tmp_crai.s);
    if (pc) pcw_free(&pw);
    if (ret != 0 && !o->append) unlink(tmp_out.s);
    free(tmp_cram.s); free(tmp_crai.s); free(tmp_out.s); free(manifest.s); free(manifest_extra.s);
    return ret;
}
