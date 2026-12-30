/* scantk pack: a cell's CREV file, from its BAM and its GVCFs, in one pass over the reads.
 *
 * Step 1 of the three-step model (per cell: scantk hc, then scantk pack; then combine across
 * cells; then refine per cell). pack writes:
 *
 *   reads.cram(.crai), manifest.json   the cell's reads, exactly as scantk crev make keeps them
 *   hc/NAME(.tbi)                      each GVCF given, as it is (NAME: its file name)
 *   evidence.tsv.gz(.tbi)              the pileup evidence table (below)
 *   stats/noise.tsv.gz                 background: <NON_REF> reads at reference-block positions
 *   stats/germline.tsv.gz              background: the cell at the bulk's variant sites (--bulk)
 *   bulk/CHROM.genotyped.vcf.gz(.tbi)  --is-bulk (the donor's bulk): GenotypeGVCFs on its GVCF, per
 *   bulk/CHROM.forced.vcf.gz(.tbi)       chromosome; its non-reference sites (forced into each cell's
 *   bulk/CHROM.interval.txt              scantk hc --bulk); the part of CHROM the GVCF covers.
 *                                      Genotyping runs (libexec/scantk-bulk-genotype, -@ chromosomes
 *                                      at once) while the reads are read. (Was scantk bulk.)
 *
 * The background tables (pack_bg.h) are counted while the GVCFs are read, genome-wide, so that
 * collate's region jobs need no minimum region size to learn what noise and germline variants
 * look like in each cell. With --bulk, noise leaves out positions near the bulk's variant sites.
 *
 * The evidence table holds the alleles the cell's reads show that its GVCF does not name.
 * Per-cell hc does not always make an allele from a cell's alt reads; they then only count
 * toward <NON_REF> in a reference block. At every reference-block position with
 * AD[<NON_REF>] >= --pileup-min-alt, the cell's reads (MAPQ >= 60; no duplicate, secondary,
 * supplementary or QC-failed reads; for bases, base quality >= 10) are piled up: every
 * non-reference base there becomes an SNV row, and every insertion or deletion anchored there
 * or one base before (a deletion's reads count toward <NON_REF> from its first deleted base)
 * an indel row, when at least --pileup-min-alt reads carry it. Alleles the GVCF already calls
 * at the anchor are left out. Columns: chr, pos, refnt, altnt, muttype (snv or indel), scref
 * (SNV: reads with the reference base; indel: reads through the anchor without an indel there)
 * and scalt (reads with the allele). Rows are in the BAM's contig order, tabix-indexed.
 *
 * The GVCFs (scantk hc, --emit-ref-confidence BP_RESOLUTION) may be split any way, one file
 * per chromosome or several parts. Each chromosome's records must be one unbroken stretch (one
 * record at every position from its first to its last; a gap, an overlap or disorder stops pack).
 * A stretch that is not the whole chromosome is accepted with a warning and recorded in the
 * manifest (pack.coverage); collate refuses regions outside it. --partial (tests) also allows gaps.
 *
 * Threads: each chromosome's GVCF is read by a worker thread (finding the positions to pile up)
 * ahead of the pass over the reads, which uses htslib's threads to decode and compress.
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <getopt.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>

#include "../crev/zipmember.h"
#include "crev_build.h"
#include "gvcf_pile.h"
#include "pack_bg.h"
#include "tools.h"

#define TOOL "pack"

typedef struct { const char *path; long long first; } part_t;

typedef struct {
    char *chrom;
    int tid;
    long long length;       /* from the GVCF header's ##contig */
    part_t *parts; int nparts, mparts;
    /* from the worker */
    long long cov_first, cov_last;   /* the positions the GVCF records cover (first to last) */
    trigs_t T;
    char **pv;              /* per position: the GVCF's call at pos-1 ("REF\tALTS"), or NULL */
    pend_t *pd;             /* --count-pairs-once: per position, first mates pending (main thread) */
    int done, err;
    /* main thread */
    int piled;
} job_t;

typedef struct {
    job_t *J; int nj;
    int *tid2job, ntid;
    int pmin, partial, ahead, remove_gvcfs, pairs_once;
    /* workers */
    pthread_mutex_t mu; pthread_cond_t cv;
    int next, cur, stop;
    /* the pass over the reads */
    faidx_t *fai;
    int last_tid, jcur, jfin;
    long long last_pos;
    size_t lo;
    BGZF *ev; char *ev_path;
    long long n_pos, n_rows, n_snv, n_indel, n_in_gvcf;
    const char **gvcf_paths; int ngvcf;
    /* background tables */
    const char *ref_path;
    char **bulks; int nbulk;
    bgacc_t bg;
    char *noise_path, *germ_path;
    /* --is-bulk: the genotyping (libexec/scantk-bulk-genotype), running while the reads are read */
    int is_bulk; const char *jopts;
    pid_t geno_pid; char *geno_prefix;
} pack_t;

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk pack [-@ THREADS] -T REF.fa -g SAMPLE.g.vcf.gz [-g ...] -o SAMPLE.crev SAMPLE.cram\n"
        "\n"
        "Writes a sample's CREV file (a cell's, or with --is-bulk the bulk's) in one pass over its\n"
        "coordinate-sorted CRAM or BAM: its reads (as scantk crev make keeps them, W qualities by\n"
        "default), its GVCFs, and the pileup evidence table: alleles the reads show at\n"
        "reference-block positions of its GVCF that the GVCF does not name. The CREV is the\n"
        "sample's long-term copy (e.g. for later runs' panels); its own run reads the CRAM (W reads\n"
        "are lossy, so scantk collate refuses them for the run's own samples).\n"
        "  -T, --reference FILE     reference FASTA (with .fai)\n"
        "  -g, --gvcf FILE          the cell's GVCF from scantk hc (BP_RESOLUTION, tabix-indexed);\n"
        "                           repeat for several files; each chromosome must be covered whole\n"
        "  -o, --output FILE        the CREV file to write; written whole, then renamed into place\n"
        "  -@, --threads INT        threads: GVCF readers, and htslib's for the reads [0: one reader]\n"
        "  -s, --scheme NAME        base qualities in the CREV: K (unchanged), W0 or W (see crev make) [W]\n"
        "  -b, --bulk FILE          the individual's bulk CREV (scantk pack --is-bulk); repeatable. For the\n"
        "                           background tables: noise leaves out positions near the bulks'\n"
        "                           variant sites, and the germline table counts the cell at them\n"
        "      --pileup-min-alt INT positions with at least this many <NON_REF> reads are piled up,\n"
        "                           and alleles with at least this many reads are kept [2]\n"
        "      --partial            also accept gaps inside a chromosome's GVCF records (for tests)\n"
        "      --count-pairs-once   evidence counts: overlapping mates of a read pair count once at a\n"
        "                           position (same allele: once; different: the higher base quality;\n"
        "                           a tie: neither) [off: every read counts, as classic SCAN2]\n"
        "      --remove-gvcfs       after the CREV is in place, check that its copy of each GVCF and\n"
        "                           index matches the file byte for byte, then delete the originals\n"
        "                           (nothing is deleted if pack fails or any copy differs)\n"
        "      --is-bulk            this sample is the donor's bulk: also genotype its GVCFs\n"
        "                           (GenotypeGVCFs, -@ chromosomes at once, while the reads are read)\n"
        "                           and store bulk/CHROM.genotyped.vcf.gz, bulk/CHROM.forced.vcf.gz\n"
        "                           (its non-reference sites: scantk hc --bulk forces them into each\n"
        "                           cell) and bulk/CHROM.interval.txt. Not with -b\n"
        "      --java-options S     with --is-bulk: java options for GenotypeGVCFs\n");
}

static const char *base_name(const char *p)
{
    const char *s = strrchr(p, '/');
    return s ? s + 1 : p;
}

/* 0 if member `name` of the CREV open on `cfd` holds exactly the bytes of file `path` */
static int member_matches(int cfd, const char *crev, const char *name, const char *path)
{
    crev_member m;
    if (crev_find_member(cfd, name, &m) < 0) { tool_err(TOOL, "%s: cannot find %s: %s", crev, name, strerror(errno)); return -1; }
    int fd = open(path, O_RDONLY);
    if (fd < 0) { tool_err(TOOL, "cannot open %s: %s", path, strerror(errno)); return -1; }
    off_t sz = lseek(fd, 0, SEEK_END);
    if (sz < 0 || (uint64_t)sz != m.size) {
        tool_err(TOOL, "%s: %s has %llu bytes, %s has %lld", crev, name, (unsigned long long)m.size, path, (long long)sz);
        close(fd); return -1;
    }
    enum { BUF = 1 << 20 };
    char *a = malloc(BUF), *b = malloc(BUF);
    int ret = a && b ? 0 : -1;
    for (uint64_t done = 0; ret == 0 && done < m.size; ) {
        size_t n = m.size - done < BUF ? (size_t)(m.size - done) : BUF;
        if (pread(fd, a, n, (off_t)done) != (ssize_t)n || pread(cfd, b, n, (off_t)(m.offset + done)) != (ssize_t)n) {
            tool_err(TOOL, "cannot read %s or %s", path, crev); ret = -1;
        } else if (memcmp(a, b, n) != 0) {
            tool_err(TOOL, "%s: %s differs from %s", crev, name, path); ret = -1;
        }
        done += n;
    }
    free(a); free(b); close(fd);
    return ret;
}

/* --remove-gvcfs: every GVCF and index is checked against the CREV first; only then are any deleted */
static int remove_gvcfs(const pack_t *P, const char *crev)
{
    int cfd = open(crev, O_RDONLY), ret = 0;
    if (cfd < 0) { tool_err(TOOL, "cannot open %s: %s", crev, strerror(errno)); return -1; }
    kstring_t name = {0}, tbi = {0};
    for (int pass = 0; pass < 2 && ret == 0; pass++)
        for (int i = 0; i < P->ngvcf && ret == 0; i++) {
            name.l = 0; tbi.l = 0;
            ksprintf(&name, "hc/%s", base_name(P->gvcf_paths[i]));
            ksprintf(&tbi, "%s.tbi", P->gvcf_paths[i]);
            if (pass == 0) {
                if (member_matches(cfd, crev, name.s, P->gvcf_paths[i]) < 0) ret = -1;
                kputs(".tbi", &name);
                if (ret == 0 && member_matches(cfd, crev, name.s, tbi.s) < 0) ret = -1;
            } else if (unlink(P->gvcf_paths[i]) < 0 || unlink(tbi.s) < 0) {
                tool_err(TOOL, "cannot delete %s or its index: %s", P->gvcf_paths[i], strerror(errno)); ret = -1;
            }
        }
    if (ret == 0)
        fprintf(stderr, "scantk pack: %s: its copies of the %d GVCFs match; deleted the originals\n", crev, P->ngvcf);
    else
        fprintf(stderr, "scantk pack: %s is complete, but the GVCFs were not deleted\n", crev);
    free(name.s); free(tbi.s); close(cfd);
    return ret;
}

static long long contig_length(const char *path, const char *chrom)
{
    htsFile *fp = hts_open(path, "r");
    if (!fp) return -1;
    bcf_hdr_t *h = bcf_hdr_read(fp);
    long long len = -1;
    int rid = h ? bcf_hdr_name2id(h, chrom) : -1;
    if (rid >= 0 && h->id[BCF_DT_CTG][rid].val) len = (long long)h->id[BCF_DT_CTG][rid].val->info[0];
    if (h) bcf_hdr_destroy(h);
    hts_close(fp);
    return len;
}

static int part_cmp(const void *a, const void *b)
{
    const part_t *x = a, *y = b;
    return x->first < y->first ? -1 : x->first > y->first;
}

/* A worker's job: read a chromosome's GVCF parts in order, find the positions to pile up. */
static int scan_job(pack_t *P, job_t *j)
{
    long long expect = -1, prevpos = -1;
    kstring_t prev = {0};
    int ret = 0;
    bgscan_t bs; bgacc_t acc;
    memset(&bs, 0, sizeof bs);
    bs.chrom = j->chrom;
    if (bg_acc_init(&acc) < 0 || !(bs.fai = fai_load(P->ref_path))) { tool_err(TOOL, "cannot start the background tables"); bg_acc_free(&acc); return -1; }
    if (P->nbulk && bg_load_bulk(TOOL, P->bulks, P->nbulk, j->chrom, &bs.S) < 0) { bg_scan_free(&bs); bg_acc_free(&acc); return -1; }
    acc.n_bulk_sites = (long long)bs.S.n;
    for (int k = 0; k < j->nparts && ret == 0; k++) {
        gvcf_t g;
        if (gvcf_open(&g, TOOL, j->parts[k].path, j->chrom, 0) < 0) { gvcf_close(&g); ret = -1; break; }
        int r;
        while ((r = gvcf_next(&g)) == 0) {
            rec_t *x = &g.r;
            if (expect < 0) j->cov_first = x->pos;
            else if (x->pos != expect && !(P->partial && x->pos > expect)) {
                if (x->pos > expect)
                    tool_err(TOOL, "the GVCFs for %s have a gap: no record at %s:%lld (records cover %s:%lld-%lld, then "
                             "resume at %lld). Give every part of the stretch (scantk hc --emit-ref-confidence BP_RESOLUTION).",
                             j->chrom, j->chrom, expect, j->chrom, j->cov_first, expect - 1, x->pos);
                else
                    tool_err(TOOL, "the GVCFs for %s overlap or are out of order at %s:%lld (after %s:%lld). Give each "
                             "position once.", j->chrom, j->chrom, x->pos, j->chrom, expect - 1);
                ret = -1; break;
            }
            expect = x->pos + 1; j->cov_last = x->pos;
            parse_sample(x);
            if (bg_record(&bs, &acc, x) < 0) { ret = -1; break; }
            if (!(x->n_alt == 1 && x->nonref == 0)) {   /* a call: remember its alleles for pos+1 */
                prev.l = 0; ksprintf(&prev, "%s\t%s", x->f[3], x->f[4]); prevpos = x->pos;
                continue;
            }
            if (x->ad_n >= 2 && x->ad[1] >= P->pmin) {
                trigs_t *T = &j->T;
                if (T->n == T->m) {
                    T->m = T->m ? 2 * T->m : 65536;
                    T->v = realloc(T->v, T->m * sizeof *T->v);
                    j->pv = realloc(j->pv, T->m * sizeof *j->pv);
                    if (!T->v || !j->pv) { tool_err(TOOL, "out of memory"); ret = -1; break; }
                }
                trig_t *t = &T->v[T->n];
                memset(t, 0, sizeof *t);
                t->pos = x->pos; t->refb = x->f[3][0];
                j->pv[T->n] = (prevpos == x->pos - 1) ? strdup(prev.s) : NULL;
                T->n++;
            }
            prevpos = -1;
        }
        if (r < 0) ret = -1;
        gvcf_close(&g);
    }
    if (ret == 0 && (j->cov_first != 1 || j->cov_last != j->length))
        fprintf(stderr, "scantk pack: WARNING: the GVCFs cover only %s:%lld-%lld of %s (%lld positions). collate regions "
                "must lie inside it; refine's AB model and phasing use whole chromosomes, so use whole chromosomes for "
                "real runs.\n", j->chrom, j->cov_first, j->cov_last, j->chrom, j->length);
    free(prev.s);
    if (ret == 0) { pthread_mutex_lock(&P->mu); bg_acc_add(&P->bg, &acc); pthread_mutex_unlock(&P->mu); }
    bg_acc_free(&acc); bg_scan_free(&bs);
    return ret;
}

static void *worker(void *arg)
{
    pack_t *P = arg;
    for (;;) {
        pthread_mutex_lock(&P->mu);
        while (!P->stop && P->next < P->nj && P->next > P->cur + P->ahead) pthread_cond_wait(&P->cv, &P->mu);
        if (P->stop || P->next >= P->nj) { pthread_mutex_unlock(&P->mu); break; }
        int k = P->next++;
        pthread_mutex_unlock(&P->mu);
        int e = scan_job(P, &P->J[k]) < 0;
        pthread_mutex_lock(&P->mu);
        P->J[k].err = e; P->J[k].done = 1;
        pthread_cond_broadcast(&P->cv);
        pthread_mutex_unlock(&P->mu);
    }
    return NULL;
}

static int wait_job(pack_t *P, int k)
{
    pthread_mutex_lock(&P->mu);
    if (k > P->cur) { P->cur = k; pthread_cond_broadcast(&P->cv); }
    while (!P->J[k].done) pthread_cond_wait(&P->cv, &P->mu);
    pthread_mutex_unlock(&P->mu);
    return P->J[k].err ? -1 : 0;
}

typedef struct { long long pos; size_t seq; char *ref, *alt, *line; } erow_t;

static int erow_cmp(const void *a, const void *b)
{
    const erow_t *x = a, *y = b;
    if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
    return x->seq < y->seq ? -1 : x->seq > y->seq;
}

/* Length of ref and alt once their common suffix is trimmed (keeping one base of each): the
 * GVCF pads every allele of a record to one REF (CTTT>CTT), the pileup writes them minimally (CT>C). */
static void trim_len(const char *r, size_t lr, const char *a, size_t la, size_t *tr, size_t *ta)
{
    while (lr > 1 && la > 1 && r[lr - 1] == a[la - 1]) { lr--; la--; }
    *tr = lr; *ta = la;
}

/* Does the GVCF's call at the anchor ("REF\tALT,ALT,...") name this allele? */
static int in_call(const char *pv, const char *ref, const char *alt)
{
    const char *tab = strchr(pv, '\t');
    if (!tab) return 0;
    size_t lr0 = (size_t)(tab - pv), r1, a1;
    trim_len(ref, strlen(ref), alt, strlen(alt), &r1, &a1);
    for (const char *a = tab + 1; a; ) {
        const char *c = strchr(a, ',');
        size_t l = c ? (size_t)(c - a) : strlen(a), r2, a2;
        trim_len(pv, lr0, a, l, &r2, &a2);
        if (r2 == r1 && a2 == a1 && strncmp(pv, ref, r1) == 0 && strncmp(a, alt, a1) == 0) return 1;
        a = c ? c + 1 : NULL;
    }
    return 0;
}

/* A chromosome's rows, after its reads: written to the evidence table, then freed. */
static int finish_job(pack_t *P, int k)
{
    if (wait_job(P, k) < 0) return -1;
    job_t *j = &P->J[k];
    trigs_t *T = &j->T;
    static const char Bs[4] = {'A', 'C', 'G', 'T'};
    erow_t *R = NULL; size_t nr = 0, mr = 0;
    kstring_t o = {0};
    int ret = 0;
    P->n_pos += (long long)T->n;
    for (size_t ti = 0; ti < T->n; ti++) {
        trig_t *t = &T->v[ti];
        int ri = t->refb == 'A' ? 0 : t->refb == 'C' ? 1 : t->refb == 'G' ? 2 : t->refb == 'T' ? 3 : -1;
        /* k -4..-1: the SNVs to A, C, G, T; k >= 0: the indels */
        for (int q = -4; q < t->nind; q++) {
            int bi = q + 4;
            if (q < 0 && (ri < 0 || bi == ri)) continue;
            char rbuf[2] = {t->refb, 0}, abuf[2] = {q < 0 ? Bs[bi] : 'N', 0};
            const char *ref = q < 0 ? rbuf : t->ind[q].ref, *alt = q < 0 ? abuf : t->ind[q].alt;
            long long ap = q < 0 ? t->pos : t->ind[q].anchor;
            int sref = q < 0 ? t->cnt[ri] : t->iref[ap == t->pos ? 1 : 0];
            int salt = q < 0 ? t->cnt[bi] : t->ind[q].n;
            if (salt < P->pmin) continue;
            if (q >= 0 && ap == t->pos - 1 && j->pv[ti] && in_call(j->pv[ti], ref, alt)) { P->n_in_gvcf++; continue; }
            o.l = 0;
            ksprintf(&o, "%s\t%lld\t%s\t%s\t%s\t%d\t%d\n", j->chrom, ap, ref, alt, q < 0 ? "snv" : "indel", sref, salt);
            if (nr == mr) { mr = mr ? 2 * mr : 65536; R = realloc(R, mr * sizeof *R); if (!R) { tool_err(TOOL, "out of memory"); ret = -1; goto out; } }
            R[nr].pos = ap; R[nr].seq = nr; R[nr].ref = strdup(ref); R[nr].alt = strdup(alt); R[nr].line = strdup(o.s);
            nr++;
        }
    }
    qsort(R, nr, sizeof *R, erow_cmp);
    for (size_t i = 0; i < nr; i++) {
        int dup = 0;   /* the same indel, counted from two neighbouring positions */
        for (size_t x = i; x-- > 0 && R[x].pos == R[i].pos; )
            if (strcmp(R[x].ref, R[i].ref) == 0 && strcmp(R[x].alt, R[i].alt) == 0) { dup = 1; break; }
        if (dup) continue;
        if (bgzf_write(P->ev, R[i].line, strlen(R[i].line)) < 0) { tool_err(TOOL, "cannot write %s", P->ev_path); ret = -1; goto out; }
        P->n_rows++;
        if (strlen(R[i].ref) == 1 && strlen(R[i].alt) == 1) P->n_snv++; else P->n_indel++;
    }
 out:
    for (size_t i = 0; i < nr; i++) { free(R[i].ref); free(R[i].alt); free(R[i].line); }
    free(R); free(o.s);
    for (size_t ti = 0; ti < T->n; ti++) {
        for (int q = 0; q < T->v[ti].nind; q++) { free(T->v[ti].ind[q].ref); free(T->v[ti].ind[q].alt); }
        free(T->v[ti].ind); free(j->pv[ti]);
        if (j->pd) pend_free(&j->pd[ti]);
    }
    free(T->v); free(j->pv); free(j->pd); T->v = NULL; j->pv = NULL; j->pd = NULL; T->n = T->m = 0;
    j->piled = 1;
    return ret;
}

/* Finish every chromosome before job index k (in the BAM's contig order). */
static int finish_before(pack_t *P, int k)
{
    while (P->jfin < k) if (finish_job(P, P->jfin++) < 0) return -1;
    return 0;
}

static int on_read(void *ctx, const sam_hdr_t *hdr, const bam1_t *b)
{
    pack_t *P = ctx;
    (void)hdr;
    int tid = b->core.tid;
    if (tid < 0) return 0;
    if (tid < P->last_tid || (tid == P->last_tid && b->core.pos < P->last_pos)) {
        tool_err(TOOL, "the reads are not sorted by coordinate (at %s:%lld)", sam_hdr_tid2name(hdr, tid), (long long)b->core.pos + 1);
        return -1;
    }
    P->last_tid = tid; P->last_pos = b->core.pos;
    int k = tid < P->ntid ? P->tid2job[tid] : -1;
    if (k < 0) return 0;
    if (k != P->jcur) {
        if (finish_before(P, k) < 0 || wait_job(P, k) < 0) return -1;
        P->jcur = k; P->lo = 0;
    }
    uint16_t f = b->core.flag;
    if (b->core.qual < 60 || (f & (BAM_FUNMAP | BAM_FDUP | BAM_FQCFAIL | BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) return 0;
    trigs_t *T = &P->J[k].T;
    long long rs = b->core.pos, re = bam_endpos(b);   /* [rs, re), 0-based */
    /* positions whose anchors (pos-2, pos-1, 0-based) overlap the read: pos in [rs+1, re+1] */
    job_t *j = &P->J[k];
    if (P->pairs_once && !j->pd && T->n && !(j->pd = calloc(T->n, sizeof *j->pd))) { tool_err(TOOL, "out of memory"); return -1; }
    while (P->lo < T->n && T->v[P->lo].pos < rs + 1) { if (j->pd) pend_free(&j->pd[P->lo]); P->lo++; }
    for (size_t i = P->lo; i < T->n && T->v[i].pos <= re + 1; i++) {
        if (j->pd) { if (pile_pair(P->fai, TOOL, j->chrom, b, &T->v[i], &j->pd[i]) < 0) return -1; }
        else if (pile_read(P->fai, TOOL, j->chrom, b, &T->v[i]) < 0) return -1;
    }
    return 0;
}

/* --is-bulk: start libexec/scantk-bulk-genotype on the GVCFs (CHROM=PART[,PART...]), in its own process group */
static int geno_start(pack_t *P, const char *ref, const char *out, int jobs)
{
    char exe[4096];
    ssize_t n = readlink("/proc/self/exe", exe, sizeof exe - 1);
    if (n <= 0) { tool_err(TOOL, "cannot find scantk-tools' own path (for --is-bulk)"); return -1; }
    exe[n] = 0;
    char *sl = strrchr(exe, '/'); if (sl) *sl = 0;          /* ROOT/build */
    kstring_t helper = {0}, pre = {0}, js = {0};
    ksprintf(&helper, "%s/../libexec/scantk-bulk-genotype", exe);
    ksprintf(&pre, "%s.tmp.bulk", out);
    ksprintf(&js, "%d", jobs > 0 ? jobs : 1);
    char **av = calloc((size_t)(P->nj + 12), sizeof *av);
    kstring_t *specs = calloc((size_t)P->nj, sizeof *specs);
    int a = 0;
    av[a++] = helper.s; av[a++] = "-R"; av[a++] = (char *)ref; av[a++] = "-o"; av[a++] = pre.s; av[a++] = "-j"; av[a++] = js.s;
    if (P->jopts) { av[a++] = "--java-options"; av[a++] = (char *)P->jopts; }
    for (int k = 0; k < P->nj; k++) {
        ksprintf(&specs[k], "%s=", P->J[k].chrom);
        for (int q = 0; q < P->J[k].nparts; q++) ksprintf(&specs[k], "%s%s", q ? "," : "", P->J[k].parts[q].path);
        av[a++] = specs[k].s;
    }
    av[a] = NULL;
    fflush(NULL);
    pid_t pid = fork();
    if (pid == 0) {
        setpgid(0, 0);
        execv(av[0], av);
        fprintf(stderr, "scantk pack: cannot run %s: %s\n", av[0], strerror(errno));
        _exit(127);
    }
    for (int k = 0; k < P->nj; k++) free(specs[k].s);
    free(specs); free(av); free(helper.s); free(js.s);
    if (pid < 0) { tool_err(TOOL, "cannot start the bulk's genotyping: %s", strerror(errno)); free(pre.s); return -1; }
    setpgid(pid, pid);
    P->geno_pid = pid; P->geno_prefix = pre.s;
    return 0;
}

/* wait for the genotyping; 0 if it succeeded */
static int geno_wait(pack_t *P)
{
    int st = 0;
    if (P->geno_pid <= 0) return 0;
    while (waitpid(P->geno_pid, &st, 0) < 0 && errno == EINTR) ;
    P->geno_pid = 0;
    if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) { tool_err(TOOL, "genotyping the bulk failed (messages above)"); return -1; }
    return 0;
}

/* --is-bulk: the part of chromosome k its GVCF covers, as scantk hc -L names it */
static void geno_interval(const job_t *j, kstring_t *s)
{
    if (j->cov_first == 1 && j->cov_last == j->length) kputs(j->chrom, s);
    else ksprintf(s, "%s:%lld-%lld", j->chrom, j->cov_first, j->cov_last);
}

static int on_done(void *ctx, const sam_hdr_t *hdr, kstring_t *m)
{
    pack_t *P = ctx;
    (void)hdr;
    if (P->is_bulk && geno_wait(P) < 0) return -1;
    if (finish_before(P, P->nj) < 0) return -1;
    if (bgzf_close(P->ev) < 0) { P->ev = NULL; tool_err(TOOL, "cannot finish %s", P->ev_path); return -1; }
    P->ev = NULL;
    tbx_conf_t conf = tbx_conf_vcf;
    conf.preset = TBX_GENERIC; conf.sc = 1; conf.bc = 2; conf.ec = 2; conf.meta_char = '#'; conf.line_skip = 0;
    if (tbx_index_build(P->ev_path, 0, &conf) < 0) { tool_err(TOOL, "cannot index %s", P->ev_path); return -1; }
    int whole = 1;
    for (int k = 0; k < P->nj; k++) if (P->J[k].cov_first != 1 || P->J[k].cov_last != P->J[k].length) whole = 0;
    ksprintf(m, "  \"pack\": {\"pileup_min_alt\": %d, \"whole_chromosomes\": %s, %s\"coverage\": {", P->pmin, whole ? "true" : "false",
             P->pairs_once ? "\"count_pairs_once\": true, " : "");
    for (int k = 0; k < P->nj; k++)
        ksprintf(m, "%s\"%s\": \"%lld-%lld\"", k ? ", " : "", P->J[k].chrom, P->J[k].cov_first, P->J[k].cov_last);
    ksprintf(m, "}, \"gvcfs\": {");
    for (int k = 0; k < P->nj; k++) {
        ksprintf(m, "%s\"%s\": [", k ? ", " : "", P->J[k].chrom);
        for (int q = 0; q < P->J[k].nparts; q++) ksprintf(m, "%s\"hc/%s\"", q ? ", " : "", base_name(P->J[k].parts[q].path));
        kputc(']', m);
    }
    ksprintf(m, "}, \"evidence\": {\"member\": \"evidence.tsv.gz\", \"positions\": %lld, \"rows\": %lld, \"snv\": %lld, "
             "\"indel\": %lld, \"left_out_in_gvcf\": %lld}", P->n_pos, P->n_rows, P->n_snv, P->n_indel, P->n_in_gvcf);
    if (bg_write(TOOL, &P->bg, P->noise_path, P->nbulk ? P->germ_path : NULL) < 0) return -1;
    ksprintf(m, ", \"background\": {\"noise\": \"stats/noise.tsv.gz\", \"germline\": %s, \"bulks\": [",
             P->nbulk ? "\"stats/germline.tsv.gz\"" : "null");
    for (int i = 0; i < P->nbulk; i++) ksprintf(m, "%s\"%s\"", i ? ", " : "", base_name(P->bulks[i]));
    ksprintf(m, "], \"exclusion_bp\": %d, \"reference_block_positions\": %lld, \"excluded_near_bulk_sites\": %lld, "
             "\"no_context\": %lld, \"bulk_sites\": %lld, \"germline_sites\": %lld, \"germline_unresolved\": %lld, " BG_BINS_JSON "}},\n",
             P->nbulk ? BG_EXCLUDE_BP : 0, P->bg.n_block, P->bg.n_excluded, P->bg.n_noctx, P->bg.n_bulk_sites, P->bg.n_germ, P->bg.n_germ_unresolved);
    if (P->is_bulk) {
        kputs("  \"bulk\": {\"genotyper\": \"GATK GenotypeGVCFs\", \"intervals\": {", m);
        for (int k = 0; k < P->nj; k++) {
            kstring_t iv = {0}; geno_interval(&P->J[k], &iv);
            ksprintf(m, "%s\"%s\": \"%s\"", k ? ", " : "", P->J[k].chrom, iv.s);
            free(iv.s);
        }
        kputs("}},\n", m);
    }
    return 0;
}

static int add_members(void *ctx, crev_zip *z)
{
    pack_t *P = ctx;
    kstring_t a = {0}, b = {0};
    int ret = 0;
    ksprintf(&a, "%s.tbi", P->ev_path);
    if (crev_zip_add_file(z, "evidence.tsv.gz", P->ev_path) < 0 || crev_zip_add_file(z, "evidence.tsv.gz.tbi", a.s) < 0) ret = -1;
    if (ret == 0 && crev_zip_add_file(z, "stats/noise.tsv.gz", P->noise_path) < 0) ret = -1;
    if (ret == 0 && P->nbulk && crev_zip_add_file(z, "stats/germline.tsv.gz", P->germ_path) < 0) ret = -1;
    for (int i = 0; i < P->ngvcf && ret == 0; i++) {
        a.l = 0; b.l = 0;
        ksprintf(&a, "hc/%s", base_name(P->gvcf_paths[i]));
        ksprintf(&b, "%s.tbi", P->gvcf_paths[i]);
        if (crev_zip_add_file(z, a.s, P->gvcf_paths[i]) < 0) ret = -1;
        kputs(".tbi", &a);
        if (ret == 0 && crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
    }
    for (int k = 0; P->is_bulk && k < P->nj && ret == 0; k++) {
        static const char *kinds[] = {"genotyped.vcf.gz", "genotyped.vcf.gz.tbi", "forced.vcf.gz", "forced.vcf.gz.tbi"};
        for (int q = 0; q < 4 && ret == 0; q++) {
            a.l = 0; b.l = 0;
            ksprintf(&a, "bulk/%s.%s", P->J[k].chrom, kinds[q]);
            ksprintf(&b, "%s.%s.%s", P->geno_prefix, P->J[k].chrom, kinds[q]);
            if (crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
        }
        a.l = 0; b.l = 0;
        ksprintf(&a, "bulk/%s.interval.txt", P->J[k].chrom);
        geno_interval(&P->J[k], &b); kputc('\n', &b);
        if (ret == 0 && crev_zip_add_bytes(z, a.s, b.s, b.l) < 0) ret = -1;
    }
    free(a.s); free(b.s);
    return ret;
}

int pack_main(int argc, char **argv)
{
    enum { OPT_PMIN = 1, OPT_PARTIAL, OPT_REMOVE, OPT_PAIRS, OPT_ISBULK, OPT_JOPTS };   /* -b: --bulk */
    static const struct option lopts[] = {
        {"reference", required_argument, NULL, 'T'}, {"gvcf", required_argument, NULL, 'g'},
        {"output", required_argument, NULL, 'o'}, {"threads", required_argument, NULL, '@'},
        {"scheme", required_argument, NULL, 's'}, {"pileup-min-alt", required_argument, NULL, OPT_PMIN},
        {"partial", no_argument, NULL, OPT_PARTIAL}, {"count-pairs-once", no_argument, NULL, OPT_PAIRS},
        {"remove-gvcfs", no_argument, NULL, OPT_REMOVE}, {"bulk", required_argument, NULL, 'b'},
        {"is-bulk", no_argument, NULL, OPT_ISBULK}, {"java-options", required_argument, NULL, OPT_JOPTS},
        {"help", no_argument, NULL, 'h'}, {NULL, 0, NULL, 0}
    };
    const char *ref = NULL, *out = NULL;
    int threads = 0, scheme = 2, c;   /* W */
    pack_t P;
    memset(&P, 0, sizeof P);
    P.pmin = 2;
    P.gvcf_paths = calloc((size_t)argc, sizeof *P.gvcf_paths);
    P.bulks = calloc((size_t)argc, sizeof *P.bulks);
    while ((c = getopt_long(argc, argv, "T:g:o:@:s:b:h", lopts, NULL)) >= 0) {
        switch (c) {
        case 'T': ref = optarg; break;
        case 'g': P.gvcf_paths[P.ngvcf++] = optarg; break;
        case 'b': P.bulks[P.nbulk++] = optarg; break;
        case 'o': out = optarg; break;
        case '@': threads = atoi(optarg); break;
        case 's':
            if (strcmp(optarg, "K") == 0) scheme = 0;
            else if (strcmp(optarg, "W0") == 0) scheme = 1;
            else if (strcmp(optarg, "W") == 0) scheme = 2;
            else { tool_err(TOOL, "unknown scheme %s (K, W0 or W)", optarg); return 2; }
            break;
        case OPT_PMIN: P.pmin = atoi(optarg); if (P.pmin < 1) { tool_err(TOOL, "--pileup-min-alt must be at least 1"); return 2; } break;
        case OPT_PARTIAL: P.partial = 1; break;
        case OPT_PAIRS: P.pairs_once = 1; break;
        case OPT_REMOVE: P.remove_gvcfs = 1; break;
        case OPT_ISBULK: P.is_bulk = 1; break;
        case OPT_JOPTS: P.jopts = optarg; break;
        case 'h': usage(stdout); free(P.gvcf_paths); free(P.bulks); return 0;
        default: usage(stderr); free(P.gvcf_paths); free(P.bulks); return 2;
        }
    }
    if (!ref || !out || !P.ngvcf || optind != argc - 1) { usage(stderr); free(P.gvcf_paths); free(P.bulks); return 2; }
    if (P.is_bulk && P.nbulk) { tool_err(TOOL, "--is-bulk and -b: a bulk is not packed against another bulk"); free(P.gvcf_paths); free(P.bulks); return 2; }
    if (P.jopts && !P.is_bulk) { tool_err(TOOL, "--java-options is for --is-bulk (the bulk's GenotypeGVCFs)"); free(P.gvcf_paths); free(P.bulks); return 2; }
    const char *in = argv[optind];
    int ret = 1, nworkers = threads > 0 ? threads : 1, started = 0;
    pthread_t *th = NULL;
    samFile *fin = NULL;
    sam_hdr_t *hdr = NULL;
    kstring_t evp = {0};

    /* names must not collide in hc/ */
    for (int i = 0; i < P.ngvcf; i++)
        for (int k = 0; k < i; k++)
            if (strcmp(base_name(P.gvcf_paths[i]), base_name(P.gvcf_paths[k])) == 0) {
                tool_err(TOOL, "two GVCFs are named %s; give the parts different file names", base_name(P.gvcf_paths[i]));
                goto done;
            }
    /* the BAM's contigs */
    if (!(fin = sam_open(in, "r")) || hts_set_fai_filename(fin, ref) < 0 || !(hdr = sam_hdr_read(fin))) {
        tool_err(TOOL, "cannot read the header of %s", in); goto done;
    }
    P.ntid = sam_hdr_nref(hdr);
    P.tid2job = malloc((size_t)(P.ntid > 0 ? P.ntid : 1) * sizeof *P.tid2job);
    for (int t = 0; t < P.ntid; t++) P.tid2job[t] = -1;
    /* the chromosomes each GVCF covers, and where each part starts */
    for (int i = 0; i < P.ngvcf; i++) {
        const char *g = P.gvcf_paths[i];
        htsFile *fp = hts_open(g, "r");
        tbx_t *tbx = fp ? tbx_index_load(g) : NULL;
        if (!tbx) { tool_err(TOOL, "cannot open %s with its tabix index", g); if (fp) hts_close(fp); goto done; }
        int ns = 0;
        const char **names = tbx_seqnames(tbx, &ns);
        for (int s = 0; s < ns; s++) {
            int tid = sam_hdr_name2tid(hdr, names[s]);
            if (tid < 0) { tool_err(TOOL, "%s has contig %s, which %s does not", g, names[s], in); free(names); tbx_destroy(tbx); hts_close(fp); goto done; }
            hts_itr_t *itr = tbx_itr_querys(tbx, names[s]);
            kstring_t line = {0};
            long long first = -1;
            if (itr && tbx_itr_next(fp, tbx, itr, &line) >= 0) {
                char *t1 = strchr(line.s, '\t');
                first = t1 ? strtoll(t1 + 1, NULL, 10) : -1;
            }
            if (itr) hts_itr_destroy(itr);
            free(line.s);
            if (first < 0) continue;   /* in the index, but no records */
            int k = P.tid2job[tid];
            if (k < 0) {
                P.J = realloc(P.J, (size_t)(P.nj + 1) * sizeof *P.J);
                k = P.nj++;
                memset(&P.J[k], 0, sizeof P.J[k]);
                P.J[k].chrom = strdup(names[s]); P.J[k].tid = tid;
                P.J[k].length = contig_length(g, names[s]);
                if (P.J[k].length <= 0 && !P.partial) {
                    tool_err(TOOL, "%s: no ##contig length for %s in the header", g, names[s]);
                    free(names); tbx_destroy(tbx); hts_close(fp); goto done;
                }
                P.tid2job[tid] = k;
            }
            job_t *j = &P.J[k];
            if (j->nparts == j->mparts) { j->mparts = j->mparts ? 2 * j->mparts : 4; j->parts = realloc(j->parts, (size_t)j->mparts * sizeof *j->parts); }
            j->parts[j->nparts].path = g; j->parts[j->nparts].first = first; j->nparts++;
        }
        free(names); tbx_destroy(tbx); hts_close(fp);
    }
    sam_close(fin); fin = NULL;
    if (!P.nj) { tool_err(TOOL, "the GVCFs have no records"); goto done; }
    /* jobs in the BAM's contig order; parts in position order */
    {
        int nj = 0;
        job_t *J2 = malloc((size_t)P.nj * sizeof *J2);
        for (int t = 0; t < P.ntid; t++) if (P.tid2job[t] >= 0) { J2[nj] = P.J[P.tid2job[t]]; P.tid2job[t] = nj++; }
        free(P.J); P.J = J2;
        for (int k = 0; k < P.nj; k++) qsort(P.J[k].parts, (size_t)P.J[k].nparts, sizeof *P.J[k].parts, part_cmp);
    }
    if (!(P.fai = fai_load(ref))) { tool_err(TOOL, "cannot load the index of %s", ref); goto done; }
    P.ref_path = ref;
    if (P.is_bulk && geno_start(&P, ref, out, nworkers) < 0) goto done;
    if (bg_acc_init(&P.bg) < 0) { tool_err(TOOL, "out of memory"); goto done; }
    {
        kstring_t t = {0};
        ksprintf(&t, "%s.tmp.noise.tsv.gz", out); P.noise_path = t.s;
        t.s = NULL; t.l = t.m = 0;
        ksprintf(&t, "%s.tmp.germline.tsv.gz", out); P.germ_path = t.s;
    }
    ksprintf(&evp, "%s.tmp.evidence.tsv.gz", out);
    P.ev_path = evp.s;
    if (!(P.ev = bgzf_open(P.ev_path, "w"))) { tool_err(TOOL, "cannot create %s", P.ev_path); goto done; }
    {
        const char *h = "#chr\tpos\trefnt\taltnt\tmuttype\tscref\tscalt\n";
        if (bgzf_write(P.ev, h, strlen(h)) < 0) { tool_err(TOOL, "cannot write %s", P.ev_path); goto done; }
    }
    /* the GVCF readers run ahead of the reads by up to nworkers chromosomes */
    P.last_tid = -1; P.jcur = -1; P.ahead = nworkers;
    pthread_mutex_init(&P.mu, NULL); pthread_cond_init(&P.cv, NULL);
    th = malloc((size_t)nworkers * sizeof *th);
    for (int w = 0; w < nworkers; w++) {
        if (pthread_create(&th[w], NULL, worker, &P) != 0) { tool_err(TOOL, "cannot start threads"); break; }
        started++;
    }
    if (started == nworkers) {
        crev_build_t o = {"pack", "scantk pack", in, ref, out, threads, scheme, 37, 0, on_read, on_done, add_members, &P};
        ret = crev_build(&o);
    }
    pthread_mutex_lock(&P.mu); P.stop = 1; pthread_cond_broadcast(&P.cv); pthread_mutex_unlock(&P.mu);
    for (int w = 0; w < started; w++) pthread_join(th[w], NULL);
    if (ret == 0)
        fprintf(stderr, "scantk pack: %s: %d chromosomes; pileups at %lld reference-block positions with >= %d <NON_REF> reads: "
                "%lld evidence rows (%lld SNV, %lld indel; %lld indels the GVCF names left out)\n",
                out, P.nj, P.n_pos, P.pmin, P.n_rows, P.n_snv, P.n_indel, P.n_in_gvcf);
    if (ret == 0 && P.remove_gvcfs && remove_gvcfs(&P, out) < 0) ret = 1;

 done:
    if (fin) sam_close(fin);
    if (hdr) sam_hdr_destroy(hdr);
    if (P.ev) bgzf_close(P.ev);
    if (P.ev_path) {
        unlink(P.ev_path);
        kstring_t t = {0}; ksprintf(&t, "%s.tbi", P.ev_path); unlink(t.s); free(t.s);
    }
    if (P.geno_pid > 0) {   /* pack failed while the genotyping ran: stop it */
        kill(-P.geno_pid, SIGTERM);
        int st; while (waitpid(P.geno_pid, &st, 0) < 0 && errno == EINTR) ;
    }
    if (P.geno_prefix) {
        static const char *kinds[] = {"genotyped.vcf.gz", "genotyped.vcf.gz.tbi", "forced.vcf.gz", "forced.vcf.gz.tbi", "g.vcf.gz", "g.vcf.gz.tbi"};
        for (int k = 0; k < P.nj; k++)
            for (int q = 0; q < 6; q++) { kstring_t t = {0}; ksprintf(&t, "%s.%s.%s", P.geno_prefix, P.J[k].chrom, kinds[q]); unlink(t.s); free(t.s); }
        free(P.geno_prefix);
    }
    for (int k = 0; k < P.nj; k++) {
        job_t *j = &P.J[k];
        for (size_t ti = 0; ti < j->T.n; ti++) {
            for (int q = 0; q < j->T.v[ti].nind; q++) { free(j->T.v[ti].ind[q].ref); free(j->T.v[ti].ind[q].alt); }
            free(j->T.v[ti].ind); free(j->pv[ti]);
            if (j->pd) pend_free(&j->pd[ti]);
        }
        free(j->T.v); free(j->pv); free(j->pd); free(j->parts); free(j->chrom);
    }
    if (P.noise_path) unlink(P.noise_path);
    if (P.germ_path) unlink(P.germ_path);
    free(P.noise_path); free(P.germ_path); free(P.bulks);
    bg_acc_free(&P.bg);
    if (th) { pthread_mutex_destroy(&P.mu); pthread_cond_destroy(&P.cv); }
    free(th); free(P.J); free(P.tid2job); free(P.gvcf_paths); free(evp.s);
    if (P.fai) fai_destroy(P.fai);
    return ret;
}
