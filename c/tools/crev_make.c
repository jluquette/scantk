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
 * since none of them looks at base qualities.
 *
 * With --bqsr-table, the input was recalibrated (GATK ApplyBQSR with
 * --emit-original-quals): every scheme then starts from the original
 * qualities in each read's OQ tag instead of the recalibrated QUAL, and the
 * CREV keeps the recalibration table, plus the ApplyBQSR command from the
 * BAM header, so readers can re-apply it. With K this rebuilds the BAM's
 * qualities exactly; originals compress far better than recalibrated ones.
 * Members:
 *
 *   manifest.json     what the file holds and how it was made
 *   reads.cram        the kept reads, CRAM 3.1 against the given reference
 *   reads.cram.crai   its index
 *   bqsr.recal.table  the recalibration table, with --bqsr-table
 */
#define _POSIX_C_SOURCE 200809L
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
#include "tools.h"

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk crev make [-@ THREADS] [--scheme K|W0|W] -T REF.fa -o OUT.crev IN.bam\n"
        "\n"
        "Writes the CREV file for one cell.\n"
        "  -T, --reference FILE   reference FASTA (with .fai); also used to read IN if it is a CRAM\n"
        "  -o, --output FILE      the CREV file to write; written whole, then renamed into place\n"
        "  -@, --threads INT      extra threads for CRAM compression [0]\n"
        "  -s, --scheme NAME      K: qualities unchanged (lossless for SCAN2) [K]\n"
        "                         W0: weak/strong qualities; bases that differ from the\n"
        "                             reference keep their exact quality\n"
        "                         W: W0, and inserted bases keep their exact quality too\n"
        "      --strong-q INT     the quality stored for strong bases (Q18 or above) in W0/W [37]\n"
        "      --bqsr-table FILE  IN was recalibrated with this BaseRecalibrator table: store the\n"
        "                         original qualities (OQ tags) and the table, for readers to re-apply\n"
        "      --apply-bqsr-command STR  the ApplyBQSR command line, when IN's header has no\n"
        "                         @PG line for it\n");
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

enum { N_INPUT, N_KEPT, N_UNMAPPED, N_SECONDARY, N_QCFAIL, N_DUP, N_MAPQ0,
       N_BASES, N_EXACT, N_COUNTS };

enum scheme { SCHEME_K, SCHEME_W0, SCHEME_W };
static const char *scheme_name[] = {"K", "W0", "W"};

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

/* The read groups of a BaseRecalibrator table (its RecalTable0), one per line
 * in *out. Returns the number found, or -1 if the file cannot be read. */
static int table_read_groups(const char *path, kstring_t *out)
{
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    char *line = NULL;
    size_t cap = 0;
    int state = 0, n = 0;   /* 0: before the table, 1: its header line next, 2: rows */
    while (getline(&line, &cap, f) > 0) {
        if (state == 0) {
            if (strncmp(line, "#:GATKTable:RecalTable0", 23) == 0) state = 1;
        } else if (state == 1) {
            state = 2;
        } else {
            const char *id = line + strspn(line, " \t");   /* rows are right-aligned */
            size_t k = strcspn(id, " \t\r\n");
            if (k == 0) break;
            kputsn(id, k, out);
            kputc('\n', out);
            n++;
        }
    }
    free(line);
    fclose(f);
    return n;
}

static int in_list(const char *list, const char *id)
{
    size_t k = strlen(id);
    for (const char *p = list; *p; ) {
        const char *e = strchr(p, '\n');
        if ((size_t)(e - p) == k && strncmp(p, id, k) == 0) return 1;
        p = e + 1;
    }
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
    int n = b->core.l_qseq;
    if (n == 0 || q[0] == 0xff) return 0;   /* no qualities stored */
    if (ref_load(rc, hdr, b->core.tid) < 0) return -1;
    static uint8_t *keep = NULL;
    static int keep_cap = 0;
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
                char rb = rp + k < rc->len ? rc->seq[rp + k] : 'N';
                if (seq_nt16_str[bam_seqi(seq, qp + k)] != rb) keep[qp + k] = 1;
            }
        } else if (op == BAM_CINS && sch == SCHEME_W) {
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
        {"bqsr-table", required_argument, NULL, 2},
        {"apply-bqsr-command", required_argument, NULL, 3},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}
    };
    const char *ref = NULL, *out = NULL, *bqsr_table = NULL, *apply_cmd_opt = NULL;
    int threads = 0, c, strong = 37;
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
        case 2: bqsr_table = optarg; break;
        case 3: apply_cmd_opt = optarg; break;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (!ref || !out || optind != argc - 1) { usage(stderr); return 2; }
    const char *in = argv[optind];

    if (apply_cmd_opt && !bqsr_table) { tool_err("crev make", "--apply-bqsr-command needs --bqsr-table"); return 2; }
    kstring_t tmp_cram = {0}, tmp_crai = {0}, tmp_out = {0}, manifest = {0};
    kstring_t table_rgs = {0}, apply_cmd = {0}, apply_vn = {0};
    int warned_oq = 0;
    ksprintf(&tmp_cram, "%s.tmp.reads.cram", out);
    ksprintf(&tmp_crai, "%s.crai", tmp_cram.s);
    ksprintf(&tmp_out, "%s.tmp", out);
    int ret = 1;
    samFile *fin = NULL, *fout = NULL;
    sam_hdr_t *hdr = NULL;
    bam1_t *b = bam_init1();
    long long n[N_COUNTS] = {0};
    htsThreadPool pool = {NULL, 0};
    refcache rc = {NULL, -1, NULL, 0};
    if (sch != SCHEME_K && !(rc.fai = fai_load(ref))) {
        tool_err("crev make", "cannot load the index of reference %s", ref); return 1;
    }

    if (!(fin = sam_open(in, "r"))) { tool_err("crev make", "cannot open %s: %s", in, strerror(errno)); goto done; }
    if (hts_set_fai_filename(fin, ref) < 0) { tool_err("crev make", "cannot use reference %s", ref); goto done; }
    if (!(hdr = sam_hdr_read(fin))) { tool_err("crev make", "cannot read the header of %s", in); goto done; }
    if (!(fout = sam_open(tmp_cram.s, "wc"))) { tool_err("crev make", "cannot create %s: %s", tmp_cram.s, strerror(errno)); goto done; }
    if (hts_set_fai_filename(fout, ref) < 0 || hts_set_opt(fout, CRAM_OPT_VERSION, "3.1") < 0) {
        tool_err("crev make", "cannot set up CRAM 3.1 output against %s", ref); goto done;
    }
    if (threads > 0) {
        if (!(pool.pool = hts_tpool_init(threads))) { tool_err("crev make", "cannot start threads"); goto done; }
        hts_set_opt(fin, HTS_OPT_THREAD_POOL, &pool);
        hts_set_opt(fout, HTS_OPT_THREAD_POOL, &pool);
    }
    if (bqsr_table) {
        /* Every read group must be in the table: recalibration is per read group. */
        if (table_read_groups(bqsr_table, &table_rgs) <= 0) {
            tool_err("crev make", "cannot read the read groups of BQSR table %s", bqsr_table); goto done;
        }
        int nrg = sam_hdr_count_lines(hdr, "RG");
        for (int i = 0; i < nrg; i++) {
            const char *id = sam_hdr_line_name(hdr, "RG", i);
            if (id && !in_list(table_rgs.s, id)) {
                tool_err("crev make", "read group %s of %s is not in BQSR table %s", id, in, bqsr_table); goto done;
            }
        }
        /* How the table was applied: the ApplyBQSR @PG line, or the option. */
        if (apply_cmd_opt) {
            kputs(apply_cmd_opt, &apply_cmd);
        } else {
            int npg = sam_hdr_count_lines(hdr, "PG");
            for (int i = 0; i < npg; i++) {
                kstring_t cl = {0};
                if (sam_hdr_find_tag_pos(hdr, "PG", i, "CL", &cl) == 0 && strncmp(cl.s, "ApplyBQSR", 9) == 0) {
                    apply_cmd.l = 0; kputs(cl.s, &apply_cmd);
                    apply_vn.l = 0;
                    kstring_t vn = {0};
                    if (sam_hdr_find_tag_pos(hdr, "PG", i, "VN", &vn) == 0) kputs(vn.s, &apply_vn);
                    free(vn.s);
                }
                free(cl.s);
            }
            if (apply_cmd.l == 0) {
                tool_err("crev make", "%s has no @PG line for ApplyBQSR; give its command with --apply-bqsr-command", in);
                goto done;
            }
        }
    }
    if (sam_hdr_write(fout, hdr) < 0) { tool_err("crev make", "cannot write the header"); goto done; }

    int r;
    while ((r = sam_read1(fin, hdr, b)) >= 0) {
        n[N_INPUT]++;
        uint16_t f = b->core.flag;
        if (f & BAM_FUNMAP) { n[N_UNMAPPED]++; continue; }
        if (f & BAM_FSECONDARY) { n[N_SECONDARY]++; continue; }
        if (f & BAM_FQCFAIL) { n[N_QCFAIL]++; continue; }
        if (f & BAM_FDUP) { n[N_DUP]++; continue; }
        if (b->core.qual == 0) { n[N_MAPQ0]++; continue; }
        if (!bqsr_table && !warned_oq && bam_aux_get(b, "OQ")) {
            fprintf(stderr, "scantk crev make: warning: %s has OQ tags (it was recalibrated); without "
                    "--bqsr-table the CREV stores the recalibrated qualities\n", in);
            warned_oq = 1;
        }
        if (bqsr_table && b->core.l_qseq > 0 && bam_get_qual(b)[0] != 0xff) {
            /* Start from the original qualities. */
            uint8_t *oq = bam_aux_get(b, "OQ");
            const char *oqs = oq ? bam_aux2Z(oq) : NULL;
            if (!oqs || (int)strlen(oqs) != b->core.l_qseq) {
                tool_err("crev make", "read %s has %s; --bqsr-table needs the original qualities "
                         "of every read (ApplyBQSR --emit-original-quals)", bam_get_qname(b),
                         oqs ? "an OQ tag of the wrong length" : "no OQ tag");
                goto done;
            }
            uint8_t *q = bam_get_qual(b);
            for (int k = 0; k < b->core.l_qseq; k++) q[k] = (uint8_t)(oqs[k] - 33);
        }
        /* Keep RG only. */
        uint8_t *rg = bam_aux_get(b, "RG");
        char *rgv = rg ? strdup(bam_aux2Z(rg)) : NULL;
        b->l_data = (int)(bam_get_aux(b) - b->data);
        if (rgv) {
            int ok = bam_aux_append(b, "RG", 'Z', (int)strlen(rgv) + 1, (uint8_t *)rgv) == 0;
            free(rgv);
            if (!ok) { tool_err("crev make", "out of memory"); goto done; }
        }
        if (sch != SCHEME_K) {
            long long e = rewrite_quals(b, hdr, &rc, sch, (uint8_t)strong);
            if (e < 0) {
                tool_err("crev make", "cannot read contig %s from reference %s",
                         sam_hdr_tid2name(hdr, b->core.tid), ref);
                goto done;
            }
            n[N_EXACT] += e;
            n[N_BASES] += b->core.l_qseq;
        }
        if (sam_write1(fout, hdr, b) < 0) { tool_err("crev make", "cannot write %s", tmp_cram.s); goto done; }
        n[N_KEPT]++;
    }
    if (r < -1) { tool_err("crev make", "error reading %s (record %lld)", in, n[N_INPUT] + 1); goto done; }
    if (sam_close(fout) < 0) { fout = NULL; tool_err("crev make", "cannot finish %s", tmp_cram.s); goto done; }
    fout = NULL;
    if (sam_index_build3(tmp_cram.s, tmp_crai.s, 0, threads) < 0) {
        tool_err("crev make", "cannot index %s", tmp_cram.s); goto done;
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
    kputs("{\n  \"format\": \"crev\",\n  \"format_version\": 1,\n  \"scheme\": ", &manifest);
    json_str(&manifest, scheme_name[sch]);
    kputs(",\n", &manifest);
    if (sch != SCHEME_K)
        ksprintf(&manifest,
            "  \"qualities\": {\"below_10\": 2, \"below_18\": 11, \"strong\": %d, "
            "\"exact\": [\"mismatches\"%s], \"bases\": %lld, \"bases_exact\": %lld},\n",
            strong, sch == SCHEME_W ? ", \"insertions\"" : "", n[N_BASES], n[N_EXACT]);
    kputs("  \"made_by\": \"scantk crev make\",\n  \"scantk_version\": ", &manifest);
    json_str(&manifest, SCANTK_VERSION);
    kputs(",\n  \"created\": ", &manifest); json_str(&manifest, when);
    kputs(",\n  \"source\": {\"path\": ", &manifest); json_str(&manifest, ain);
    ksprintf(&manifest, ", \"size\": %lld},\n", in_size);
    kputs("  \"reference\": {\"path\": ", &manifest); json_str(&manifest, aref);
    kputs("},\n", &manifest);
    ksprintf(&manifest,
        "  \"reads\": {\"input\": %lld, \"kept\": %lld, \"dropped\": {\"unmapped\": %lld, "
        "\"secondary\": %lld, \"qc_fail\": %lld, \"duplicate\": %lld, \"mapq_0\": %lld}},\n",
        n[N_INPUT], n[N_KEPT], n[N_UNMAPPED], n[N_SECONDARY], n[N_QCFAIL], n[N_DUP], n[N_MAPQ0]);
    kputs("  \"tags_kept\": [\"RG\"],\n", &manifest);
    kputs("  \"quality_source\": ", &manifest);
    json_str(&manifest, bqsr_table ? "OQ (original, before BQSR)" : "QUAL");
    kputs(",\n", &manifest);
    if (bqsr_table) {
        char *atab = abspath(bqsr_table);
        kputs("  \"bqsr\": {\"table\": \"bqsr.recal.table\", \"source\": ", &manifest);
        json_str(&manifest, atab);
        kputs(", \"apply_bqsr_command\": ", &manifest);
        json_str(&manifest, apply_cmd.s);
        kputs(", \"gatk_version\": ", &manifest);
        json_str(&manifest, apply_vn.l ? apply_vn.s : "unknown");
        kputs("},\n", &manifest);
        free(atab);
    }
    kputs("  \"members\": {\"reads\": \"reads.cram\", \"reads_index\": \"reads.cram.crai\"", &manifest);
    if (bqsr_table) kputs(", \"bqsr_table\": \"bqsr.recal.table\"", &manifest);
    kputs("},\n", &manifest);
    kputs("  \"cram_version\": \"3.1\"\n}\n", &manifest);
    free(ain); free(aref);

    crev_zip *z = crev_zip_create(tmp_out.s);
    if (!z) { tool_err("crev make", "cannot create %s: %s", tmp_out.s, strerror(errno)); goto done; }
    if (crev_zip_add_bytes(z, "manifest.json", manifest.s, manifest.l) < 0 ||
        crev_zip_add_file(z, "reads.cram.crai", tmp_crai.s) < 0 ||
        crev_zip_add_file(z, "reads.cram", tmp_cram.s) < 0 ||
        (bqsr_table && crev_zip_add_file(z, "bqsr.recal.table", bqsr_table) < 0)) {
        tool_err("crev make", "cannot write %s: %s", tmp_out.s, strerror(errno));
        crev_zip_abort(z);
        goto done;
    }
    if (crev_zip_close(z) < 0) { tool_err("crev make", "cannot finish %s: %s", tmp_out.s, strerror(errno)); goto done; }
    if (rename(tmp_out.s, out) < 0) { tool_err("crev make", "cannot rename %s to %s: %s", tmp_out.s, out, strerror(errno)); goto done; }
    fprintf(stderr, "crev make: %s: scheme %s, kept %lld of %lld reads\n", out, scheme_name[sch], n[N_KEPT], n[N_INPUT]);
    ret = 0;

 done:
    if (fout) sam_close(fout);
    if (fin) sam_close(fin);
    if (hdr) sam_hdr_destroy(hdr);
    bam_destroy1(b);
    if (pool.pool) hts_tpool_destroy(pool.pool);
    if (rc.fai) fai_destroy(rc.fai);
    free(rc.seq);
    unlink(tmp_cram.s);
    unlink(tmp_crai.s);
    if (ret != 0) unlink(tmp_out.s);
    free(tmp_cram.s); free(tmp_crai.s); free(tmp_out.s); free(manifest.s);
    free(table_rgs.s); free(apply_cmd.s); free(apply_vn.s);
    return ret;
}
