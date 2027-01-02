/* scantk-tools pack (a test tool; users run scantk hcpileup, which runs this same pileup pass in its
 * single pass over the reads): a cell's CREV file, from its BAM and its GVCFs, in one pass over the reads.
 *
 * Step 1 of the three-step model (per cell: scantk hc, then scantk pack; then combine across
 * cells; then refine per cell). pack writes:
 *
 *   reads.cram(.crai), manifest.json   the cell's reads, exactly as scantk crev make keeps them
 *   hc/CHROM.g.vcf.gz(.tbi)            the GVCF of each chromosome: the parts given (-g) joined, records as given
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
 * Reads: only those overlapping the GVCFs' coverage of each chromosome, padded by READ_PAD on each
 * side (clamped to the chromosome), are read (through the input's index) and kept; reads on other
 * contigs or far from the coverage are never used (collate's regions lie inside the coverage and
 * read at most a few hundred bases beyond them, refine reads no reads). The depth tracks count only
 * inside the same spans. The manifest records them (pack.read_span); collate checks that a region's
 * reach lies inside them. Whole-chromosome GVCFs keep every read of those chromosomes.
 *
 * Threads: each chromosome's GVCF is read by a worker thread (finding the positions to pile up)
 * ahead of the pass over the reads, which uses htslib's threads to decode and compress.
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/stat.h>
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
#include <htslib/hfile.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>

#include "../crev/zipmember.h"
#include "crev_build.h"
#include "pack_scan.h"
#include "crev_meta.h"
#include "gvcf_pile.h"
#include "pack_bg.h"
#include "tools.h"

/* the command errors name: scantk-tools pack (a test tool), or scantk hcpileup, which runs this pass */
static const char *pack_tool = "pack";
#define TOOL pack_tool
#define READ_PAD PACK_READ_PAD

typedef struct { const char *path; long long first; } part_t;

typedef struct {
    char *chrom;
    int tid;
    long long length;       /* from the GVCF header's ##contig */
    part_t *parts; int nparts, mparts;
    /* from the worker */
    long long cov_first, cov_last;   /* the positions the GVCF records cover (first to last) */
    long long idx_first, idx_last;   /* the same, from the GVCFs' indexes before the reads (checked against cov_*) */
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
    crev_span_t *spans;     /* per job: the reads read and kept, [idx_first - 1 - READ_PAD, idx_last + READ_PAD) */
    int pmin, partial, ahead, remove_gvcfs, pairs_once;
    /* workers */
    pthread_mutex_t mu; pthread_cond_t cv;
    int next, cur, stop;
    /* the pass over the reads */
    faidx_t *fai;
    int last_tid, jcur, jfin;
    long long last_pos;
    size_t lo;
    BGZF *ev; char *ev_path;   /* ev_path: OUT.tmp.evidence; contig k's table is ev_path.CONTIG.tsv.gz (ev_file) */
    long long n_pos, n_rows, n_snv, n_indel, n_in_gvcf;
    const char **gvcf_paths; int ngvcf;
    /* background tables */
    const char *ref_path;
    char **bulks; int nbulk;
    /* meta/sample.json: the sample (its GVCFs' column), the donor (--donor, or the -b bulks'); the -b bulks' sample names */
    char *sample, *donor; char **bulk_samples;
    bgacc_t bg;
    char *noise_path, *germ_path;
    /* the joined GVCF per chromosome, and --is-bulk's genotyping (libexec/scantk-bulk-genotype), both in the
     * joiner thread while the reads are read */
    int is_bulk; const char *jopts;
    char *join_prefix, *geno_prefix;
    pid_t *geno_pids; int geno_max;
    pthread_t join_th; pthread_mutex_t jmu; int join_started, jstop, join_err;
    /* scheme I (scantk hcpileup): the hc's I reads (--i-reads), walked along with the pass over the reads */
    const char *ireads_path; samFile *ifp; sam_hdr_t *ihdr; bam1_t *irec; int ihave;
    /* scantk hcpileup's single pass: the hc read the reads (pack_scan.c); nothing is read here */
    int single; crev_external_t ext;
    int gtid; long long gpos;                     /* the position whose I reads are in G */
    struct iread { char *key; int xi; char *xe; int used; } *G; int ng, mg;
    long long n_i, n_i_unmatched;
} pack_t;

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk-tools pack [-@ THREADS] -T REF.fa -g SAMPLE.g.vcf.gz [-g ...] -o SAMPLE.crev SAMPLE.cram\n"
        "\n"
        "Writes a sample's CREV file (a cell's, or with --is-bulk the bulk's) in one pass over its\n"
        "coordinate-sorted CRAM or BAM: its reads (as scantk crev make keeps them, W qualities by\n"
        "default), its GVCFs, and the pileup evidence table: alleles the reads show at\n"
        "reference-block positions of its GVCF that the GVCF does not name. The CREV is the\n"
        "sample's long-term copy (e.g. for later runs' panels); its own run reads the CRAM (W reads\n"
        "are lossy, so scantk collate refuses them for the run's own samples).\n"
        "Only the reads within 10 kb of the GVCFs' coverage are kept (read through the input's index):\n"
        "GVCFs for part of a genome give a CREV for that part.\n"
        "  -T, --reference FILE     reference FASTA (with .fai)\n"
        "  -g, --gvcf FILE          the sample's GVCF from scantk hc (BP_RESOLUTION, tabix-indexed);\n"
        "                           repeat for several files (e.g. hc's pieces). The CREV holds one\n"
        "                           GVCF per chromosome, hc/CHROM.g.vcf.gz: the parts joined in\n"
        "                           position order (records unchanged; one sample; no gap or overlap)\n"
        "  -o, --output FILE        the CREV file to write; written whole, then renamed into place\n"
        "  -@, --threads INT        threads: GVCF readers, and htslib's for the reads [0: one reader]\n"
        "  -s, --scheme NAME        base qualities in the CREV: K (unchanged), W0 or W (see crev make) [W];\n"
        "                           I: W's qualities, only the reads in --i-reads, with their XI/XE tags\n"
        "      --i-reads FILE       scheme I: the sample's I reads (scantk hc --i-reads-output, coordinate order)\n"
        "  -b, --bulk FILE          the individual's bulk CREV (scantk hcpileup --is-bulk); repeatable. For the\n"
        "                           background tables: noise leaves out positions near the bulks'\n"
        "                           variant sites, and the germline table counts the cell at them\n"
        "      --pileup-min-alt INT positions with at least this many <NON_REF> reads are piled up,\n"
        "                           and alleles with at least this many reads are kept [2]\n"
        "      --partial            also accept gaps inside a chromosome's GVCF records (for tests)\n"
        "      --count-pairs-once   evidence counts: overlapping mates of a read pair count once at a\n"
        "                           position (same allele: once; different: the higher base quality;\n"
        "                           a tie: neither) [off: every read counts, as classic SCAN2]\n"
        "      --remove-gvcfs       after the CREV is in place, check that its GVCFs hold exactly the\n"
        "                           records of the -g files, then delete those files and their indexes\n"
        "                           (nothing is deleted if pack fails or any check fails)\n"
        "      --is-bulk            this sample is the donor's bulk: also genotype its GVCFs\n"
        "                           (GenotypeGVCFs, -@ chromosomes at once, while the reads are read)\n"
        "                           and store bulk/CHROM.genotyped.vcf.gz, bulk/CHROM.forced.vcf.gz\n"
        "                           (its non-reference sites: scantk hc --bulk forces them into each\n"
        "                           cell) and bulk/CHROM.interval.txt. Not with -b\n"
        "      --java-options S     with --is-bulk: java options for GenotypeGVCFs\n"
        "      --donor ID           the individual the sample comes from, stored in meta/sample.json with\n"
        "                           the sample name (scantk collate assigns roles by it; change it later\n"
        "                           with scantk crev set). Required with --is-bulk; with -b it is the\n"
        "                           bulk's donor, and a different --donor is refused. ID: 1-200 printable\n"
        "                           characters, no whitespace, '\"' or '\\'; e.g. a study prefix plus the\n"
        "                           donor's name (lodato2015:1465) keeps IDs from different studies apart\n");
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

static void join_path(const pack_t *P, int k, kstring_t *s);

/* 0 if `path`'s records of `chrom` (through its index) are next in `jr` (the joined GVCF's records) */
static int records_match(const char *path, const char *chrom, htsFile *jf, tbx_t *jt, hts_itr_t *ji, kstring_t *a, kstring_t *b)
{
    htsFile *fp = hts_open(path, "r");
    tbx_t *tbx = fp ? tbx_index_load(path) : NULL;
    hts_itr_t *itr = tbx ? tbx_itr_querys(tbx, chrom) : NULL;
    int ret = itr ? 0 : -1, r;
    while (ret == 0 && (r = tbx_itr_next(fp, tbx, itr, a)) >= 0)
        if (tbx_itr_next(jf, jt, ji, b) < 0 || a->l != b->l || memcmp(a->s, b->s, a->l) != 0) ret = -1;
    if (itr) hts_itr_destroy(itr);
    if (tbx) tbx_destroy(tbx);
    if (fp) hts_close(fp);
    return ret;
}

/* --remove-gvcfs: each chromosome's member is checked byte for byte against the joined GVCF, and the joined
 * GVCF record for record against the parts; only when every check passes are the parts deleted */
static int remove_gvcfs(const pack_t *P, const char *crev)
{
    int cfd = open(crev, O_RDONLY), ret = 0;
    if (cfd < 0) { tool_err(TOOL, "cannot open %s: %s", crev, strerror(errno)); return -1; }
    kstring_t name = {0}, jp = {0}, a = {0}, b = {0};
    for (int k = 0; k < P->nj && ret == 0; k++) {
        const job_t *j = &P->J[k];
        name.l = 0; jp.l = 0;
        ksprintf(&name, "hc/%s.g.vcf.gz", j->chrom);
        join_path(P, k, &jp);
        if (member_matches(cfd, crev, name.s, jp.s) < 0) { ret = -1; break; }
        kputs(".tbi", &name); kputs(".tbi", &jp);
        if (member_matches(cfd, crev, name.s, jp.s) < 0) { ret = -1; break; }
        jp.l -= 4; jp.s[jp.l] = 0;
        struct stat sj, sp;
        if (j->nparts == 1 && stat(jp.s, &sj) == 0 && stat(j->parts[0].path, &sp) == 0 && sj.st_dev == sp.st_dev && sj.st_ino == sp.st_ino)
            continue;   /* the joined GVCF is the part itself (linked): its records are the part's */
        htsFile *jf = hts_open(jp.s, "r");
        tbx_t *jt = jf ? tbx_index_load(jp.s) : NULL;
        hts_itr_t *ji = jt ? tbx_itr_querys(jt, j->chrom) : NULL;
        if (!ji) { tool_err(TOOL, "cannot read %s", jp.s); ret = -1; }
        for (int q = 0; q < j->nparts && ret == 0; q++)
            if (records_match(j->parts[q].path, j->chrom, jf, jt, ji, &a, &b) < 0) {
                tool_err(TOOL, "%s: the records of %s in %s differ from the joined GVCF", crev, j->chrom, j->parts[q].path); ret = -1;
            }
        if (ret == 0 && tbx_itr_next(jf, jt, ji, &b) >= 0) { tool_err(TOOL, "%s: the joined GVCF of %s has more records than its parts", crev, j->chrom); ret = -1; }
        if (ji) hts_itr_destroy(ji);
        if (jt) tbx_destroy(jt);
        if (jf) hts_close(jf);
    }
    for (int i = 0; i < P->ngvcf && ret == 0; i++) {
        name.l = 0; ksprintf(&name, "%s.tbi", P->gvcf_paths[i]);
        if (unlink(P->gvcf_paths[i]) < 0 || unlink(name.s) < 0) { tool_err(TOOL, "cannot delete %s or its index: %s", P->gvcf_paths[i], strerror(errno)); ret = -1; }
    }
    if (ret == 0)
        fprintf(stderr, "scantk %s: %s: its GVCFs hold every record of the %d GVCF files; deleted the originals\n", TOOL, crev, P->ngvcf);
    else
        fprintf(stderr, "scantk %s: %s is complete, but the GVCFs were not deleted\n", TOOL, crev);
    free(name.s); free(jp.s); free(a.s); free(b.s); close(cfd);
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

/* The position of the last record of `chrom` in the tabix-indexed GVCF `path`, found by querying
 * windows back from the contig's end (empty windows cost only an index lookup); -1 if none. */
static long long last_record_pos(const char *path, const char *chrom, long long len)
{
    htsFile *fp = hts_open(path, "r");
    tbx_t *tbx = fp ? tbx_index_load(path) : NULL;
    long long last = -1;
    kstring_t line = {0}, reg = {0};
    const long long step = 65536;
    for (long long e = len; tbx && e > 0 && last < 0; e -= step) {
        long long b = e - step + 1 > 1 ? e - step + 1 : 1;
        reg.l = 0; ksprintf(&reg, "{%s}:%lld-%lld", chrom, b, e);
        hts_itr_t *itr = tbx_itr_querys(tbx, reg.s);
        while (itr && tbx_itr_next(fp, tbx, itr, &line) >= 0) {
            char *t1 = strchr(line.s, '\t');
            long long p = t1 ? strtoll(t1 + 1, NULL, 10) : -1;
            if (p > last) last = p;
        }
        if (itr) hts_itr_destroy(itr);
    }
    free(line.s); free(reg.s);
    if (tbx) tbx_destroy(tbx);
    if (fp) hts_close(fp);
    return last;
}

static int part_cmp(const void *a, const void *b)
{
    const part_t *x = a, *y = b;
    return x->first < y->first ? -1 : x->first > y->first;
}

/* A worker's job: read a chromosome's GVCF parts in order, find the positions to pile up. */
static int check_cover(pack_t *P, job_t *j);

/* scantk hcpileup: the hc scanned its own GVCF lines (pack_scan.c); only the result is taken here */
static int take_job(pack_t *P, job_t *j)
{
    int r = pk_take_contig(pack_prescanned, j->chrom, &j->cov_first, &j->cov_last, &j->T, &j->pv);
    if (r < 0) return -1;
    if (r > 0) { tool_err(TOOL, "the hc wrote no records for %s", j->chrom); return -1; }
    j->T.m = j->T.n;
    return check_cover(P, j);
}

static int scan_job(pack_t *P, job_t *j)
{
    if (pack_prescanned) return take_job(P, j);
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
    if (ret == 0) ret = check_cover(P, j);
    free(prev.s);
    if (ret == 0) { pthread_mutex_lock(&P->mu); bg_acc_add(&P->bg, &acc); pthread_mutex_unlock(&P->mu); }
    bg_acc_free(&acc); bg_scan_free(&bs);
    return ret;
}

static int check_cover(pack_t *P, job_t *j)
{
    (void)P;
    if (j->cov_first != j->idx_first || j->cov_last != j->idx_last) {
        tool_err(TOOL, "%s: the GVCF records cover %lld-%lld, but their indexes said %lld-%lld (reads were read for the latter)",
                 j->chrom, j->cov_first, j->cov_last, j->idx_first, j->idx_last);
        return -1;
    }
    if (j->cov_first != 1 || j->cov_last != j->length)
        fprintf(stderr, "scantk %s: WARNING: the GVCFs cover only %s:%lld-%lld of %s (%lld positions). collate regions "
                "must lie inside it; refine's AB model and phasing use whole contigs, so use whole contigs for "
                "real runs.\n", TOOL, j->chrom, j->cov_first, j->cov_last, j->chrom, j->length);
    return 0;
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

static void ev_file(const pack_t *P, int k, kstring_t *s) { ksprintf(s, "%s.%s.tsv.gz", P->ev_path, P->J[k].chrom); }

/* contig k's evidence table (member evidence/CONTIG.tsv.gz): header, rows, then its tabix index */
static int ev_open(pack_t *P, int k)
{
    kstring_t f = {0};
    ev_file(P, k, &f);
    P->ev = bgzf_open(f.s, "w");
    const char *h = "#chr\tpos\trefnt\taltnt\tmuttype\tscref\tscalt\n";
    int ok = P->ev && bgzf_write(P->ev, h, strlen(h)) >= 0;
    if (!ok) tool_err(TOOL, "cannot create %s", f.s);
    free(f.s);
    return ok ? 0 : -1;
}

static int ev_close(pack_t *P, int k)
{
    kstring_t f = {0};
    ev_file(P, k, &f);
    int ok = bgzf_close(P->ev) >= 0;
    P->ev = NULL;
    if (ok) {
        tbx_conf_t conf = tbx_conf_vcf;
        conf.preset = TBX_GENERIC; conf.sc = 1; conf.bc = 2; conf.ec = 2; conf.meta_char = '#'; conf.line_skip = 0;
        ok = tbx_index_build(f.s, 0, &conf) >= 0;
    }
    if (!ok) tool_err(TOOL, "cannot finish %s", f.s);
    free(f.s);
    return ok ? 0 : -1;
}

/* A contig's rows, after its reads: written to its evidence table, then freed. */
static int finish_job(pack_t *P, int k)
{
    if (wait_job(P, k) < 0) return -1;
    job_t *j = &P->J[k];
    trigs_t *T = &j->T;
    static const char Bs[4] = {'A', 'C', 'G', 'T'};
    erow_t *R = NULL; size_t nr = 0, mr = 0;
    kstring_t o = {0};
    int ret = 0;
    if (ev_open(P, k) < 0) return -1;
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
            if (q >= 0 && ap == t->pos - 1 && j->pv[ti] && pk_in_call(j->pv[ti], ref, alt)) { P->n_in_gvcf++; continue; }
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
        if (bgzf_write(P->ev, R[i].line, strlen(R[i].line)) < 0) { tool_err(TOOL, "cannot write the evidence of %s", j->chrom); ret = -1; goto out; }
        P->n_rows++;
        if (strlen(R[i].ref) == 1 && strlen(R[i].alt) == 1) P->n_snv++; else P->n_indel++;
    }
 out:
    if (ret == 0) ret = ev_close(P, k);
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

/* ---- one GVCF member per chromosome ----
 * The GVCF parts of a chromosome (e.g. scantk hc's 10 Mb pieces) are joined into hc/CHROM.g.vcf.gz: the first
 * part's header, then every part's records of CHROM in position order (scan_job checks that they are one
 * unbroken stretch). A part holding only CHROM is copied as compressed BGZF blocks (only the block where its
 * header ends is recompressed); a part with other chromosomes too is read through its index. The joined file
 * (OUT.tmp.hc.CHROM.g.vcf.gz) is then tabix-indexed. With --is-bulk, each chromosome's genotyping
 * (libexec/scantk-bulk-genotype, own process group) starts as soon as its joined GVCF is ready, -@ at once. */

static void join_path(const pack_t *P, int k, kstring_t *s) { ksprintf(s, "%s.%s.g.vcf.gz", P->join_prefix, P->J[k].chrom); }

/* the #CHROM line of a GVCF (its sample column), for the same-sample check */
static int chrom_line(const char *path, kstring_t *s)
{
    const char *ix = strstr(path, "##idx##");   /* a URL with its index: the file part */
    char *file = ix ? strndup(path, (size_t)(ix - path)) : NULL;
    BGZF *f = bgzf_open(file ? file : path, "r");
    free(file);
    if (!f) return -1;
    int r;
    s->l = 0;
    while ((r = bgzf_getline(f, '\n', s)) >= 0 && s->l && s->s[0] == '#' && strncmp(s->s, "#CHROM", 6) != 0) ;
    bgzf_close(f);
    return r >= 0 && strncmp(s->s, "#CHROM", 6) == 0 ? 0 : -1;
}

/* append part `path`'s records of `chrom` (and its header, if `header`) to `out` */
static int join_part(BGZF *out, const char *path, const char *chrom, int header)
{
    int ret = -1, ns = 0;
    tbx_t *tbx = tbx_index_load(path);
    const char **names = tbx ? tbx_seqnames(tbx, &ns) : NULL;
    if (!tbx || !names) { tool_err(TOOL, "cannot read the index of %s", path); goto done0; }
    kstring_t line = {0};
    if (ns == 1 && strcmp(names[0], chrom) == 0) {
        /* only this chromosome: the header lines (written or skipped), the rest of the block they end in
         * (recompressed), then the following compressed blocks as they are, without the EOF block */
        BGZF *in = bgzf_open(path, "r");
        if (!in) { tool_err(TOOL, "cannot open %s", path); goto done1; }
        if (in->is_compressed == 0) { tool_err(TOOL, "%s is not BGZF-compressed", path); bgzf_close(in); goto done1; }
        int r;
        while ((r = bgzf_getline(in, '\n', &line)) >= 0 && line.l && line.s[0] == '#') {
            if (header && (bgzf_write(out, line.s, line.l) < 0 || bgzf_write(out, "\n", 1) < 0)) { bgzf_close(in); goto werr; }
        }
        if (r >= 0) {   /* the first record, then what is left of its block */
            if (bgzf_write(out, line.s, line.l) < 0 || bgzf_write(out, "\n", 1) < 0) { bgzf_close(in); goto werr; }
            if (in->block_offset < in->block_length &&
                bgzf_write(out, (char *)in->uncompressed_block + in->block_offset, (size_t)(in->block_length - in->block_offset)) < 0) { bgzf_close(in); goto werr; }
            if (bgzf_flush(out) < 0) { bgzf_close(in); goto werr; }
            /* the next block starts where the reader stopped reading the file */
            off_t next = htell(in->fp), size = -1;
            int fd = open(path, O_RDONLY);
            if (fd >= 0) { size = lseek(fd, 0, SEEK_END); }
            static const uint8_t eof[28] = {0x1f,0x8b,8,4,0,0,0,0,0,0xff,6,0,0x42,0x43,2,0,0x1b,0,3,0,0,0,0,0,0,0,0,0};
            uint8_t tail[28];
            if (fd < 0 || size < next) { tool_err(TOOL, "cannot read %s", path); if (fd >= 0) close(fd); bgzf_close(in); goto done1; }
            if (size - next >= 28 && pread(fd, tail, 28, size - 28) == 28 && memcmp(tail, eof, 28) == 0) size -= 28;
            enum { BUF = 1 << 20 };
            char *buf = malloc(BUF);
            for (off_t at = next; buf && at < size; ) {
                size_t n = size - at < BUF ? (size_t)(size - at) : BUF;
                if (pread(fd, buf, n, at) != (ssize_t)n) { tool_err(TOOL, "cannot read %s", path); free(buf); close(fd); bgzf_close(in); goto done1; }
                if (bgzf_raw_write(out, buf, n) != (ssize_t)n) { free(buf); close(fd); bgzf_close(in); goto werr; }
                at += n;
            }
            if (!buf) { tool_err(TOOL, "out of memory"); close(fd); bgzf_close(in); goto done1; }
            free(buf); close(fd);
        } else if (r < -1) { tool_err(TOOL, "cannot read %s", path); bgzf_close(in); goto done1; }
        bgzf_close(in);
    } else {
        /* several chromosomes in the file: header from the start, records through the index */
        htsFile *fp = hts_open(path, "r");
        if (!fp) { tool_err(TOOL, "cannot open %s", path); goto done1; }
        if (header) {
            const char *h = NULL;
            kstring_t hs = {0};
            BGZF *b = bgzf_open(path, "r");
            while (b && bgzf_getline(b, '\n', &hs) >= 0 && hs.l && hs.s[0] == '#')
                if (bgzf_write(out, hs.s, hs.l) < 0 || bgzf_write(out, "\n", 1) < 0) { h = "w"; break; }
            if (b) bgzf_close(b);
            free(hs.s);
            if (!b || h) { hts_close(fp); if (!b) tool_err(TOOL, "cannot open %s", path); else goto werr; goto done1; }
        }
        hts_itr_t *itr = tbx_itr_querys(tbx, chrom);
        int r = 0;
        while (itr && (r = tbx_itr_next(fp, tbx, itr, &line)) >= 0)
            if (bgzf_write(out, line.s, line.l) < 0 || bgzf_write(out, "\n", 1) < 0) { hts_itr_destroy(itr); hts_close(fp); goto werr; }
        if (itr) hts_itr_destroy(itr);
        hts_close(fp);
        if (r < -1) { tool_err(TOOL, "cannot read %s", path); goto done1; }
    }
    ret = 0;
    goto done1;
 werr:
    tool_err(TOOL, "cannot write the joined GVCF of %s", chrom);
 done1:
    free(line.s);
 done0:
    free(names);
    if (tbx) tbx_destroy(tbx);
    return ret;
}

/* join chromosome k's parts into its joined file and index it */
/* 1 if the tabix-indexed GVCF `path` holds records of `chrom` only */
static int only_chrom(const char *path, const char *chrom)
{
    int ns = 0, r = 0;
    tbx_t *tbx = tbx_index_load(path);
    const char **names = tbx ? tbx_seqnames(tbx, &ns) : NULL;
    if (names && ns == 1 && strcmp(names[0], chrom) == 0) r = 1;
    free(names);
    if (tbx) tbx_destroy(tbx);
    return r;
}

static int join_chrom(pack_t *P, int k)
{
    job_t *j = &P->J[k];
    kstring_t path = {0}, first = {0}, other = {0};
    int ret = -1;
    join_path(P, k, &path);
    if (chrom_line(j->parts[0].path, &first) < 0) { tool_err(TOOL, "%s has no #CHROM line", j->parts[0].path); goto done; }
    for (int q = 1; q < j->nparts; q++)
        if (chrom_line(j->parts[q].path, &other) < 0 || strcmp(first.s, other.s) != 0) {
            tool_err(TOOL, "%s and %s have different samples (or no #CHROM line)", j->parts[0].path, j->parts[q].path); goto done;
        }
    if (j->nparts == 1 && only_chrom(j->parts[0].path, j->chrom)) {
        /* one part holding only this chromosome (scantk hcpileup's per-contig GVCFs): it is the joined GVCF, and
         * its index (the hc's equals a rebuilt one) is the joined index; linked, not copied */
        kstring_t a = {0}, b = {0};
        ksprintf(&a, "%s.tbi", j->parts[0].path); ksprintf(&b, "%s.tbi", path.s);
        int ok = access(a.s, R_OK) == 0 && link(j->parts[0].path, path.s) == 0;
        if (ok && link(a.s, b.s) != 0) { unlink(path.s); ok = 0; }
        free(a.s); free(b.s);
        if (ok) { ret = 0; goto done; }
    }
    BGZF *out = bgzf_open(path.s, "w");
    if (!out) { tool_err(TOOL, "cannot create %s", path.s); goto done; }
    for (int q = 0; q < j->nparts; q++)
        if (join_part(out, j->parts[q].path, j->chrom, q == 0) < 0) { bgzf_close(out); goto done; }
    if (bgzf_close(out) < 0) { tool_err(TOOL, "cannot finish %s", path.s); goto done; }
    if (tbx_index_build3(path.s, NULL, 0, 1, &tbx_conf_vcf) < 0) { tool_err(TOOL, "cannot index %s", path.s); goto done; }
    ret = 0;
 done:
    free(path.s); free(first.s); free(other.s);
    return ret;
}

/* the bulk's genotyper, as libexec/scantk-bulk-genotype chooses it (or hcpileup ran it in-process) */
static const char *genotyper_name(void)
{
    static const char *gatk = "GATK GenotypeGVCFs", *rs = "scantk genotype-gvcfs (GATK 4.7.0.0 GenotypeGVCFs, ported)";
    if (pack_bulk_genotyped) return rs;
    const char *e = getenv("SCANTK_BULK_GENOTYPER");
    if (e && strcmp(e, "gatk") == 0) return gatk;
    char exe[4096];
    ssize_t n = readlink("/proc/self/exe", exe, sizeof exe - 32);
    if (n <= 0) return gatk;
    exe[n] = 0;
    char *sl = strrchr(exe, '/');
    if (!sl) return gatk;
    strcpy(sl + 1, "scantk-hc-rs");
    return access(exe, X_OK) == 0 ? rs : gatk;
}

/* --is-bulk: start the genotyping of chromosome k (its joined GVCF), in its own process group */
static pid_t geno_spawn(pack_t *P, int k)
{
    char exe[4096];
    ssize_t n = readlink("/proc/self/exe", exe, sizeof exe - 1);
    if (n <= 0) { tool_err(TOOL, "cannot find scantk-tools' own path (for --is-bulk)"); return -1; }
    exe[n] = 0;
    char *sl = strrchr(exe, '/'); if (sl) *sl = 0;          /* ROOT/build */
    kstring_t helper = {0}, spec = {0}, g = {0};
    ksprintf(&helper, "%s/../libexec/scantk-bulk-genotype", exe);
    join_path(P, k, &g);
    ksprintf(&spec, "%s=%s", P->J[k].chrom, g.s);
    char *av[10]; int a = 0;
    av[a++] = helper.s; av[a++] = "-R"; av[a++] = (char *)P->ref_path; av[a++] = "-o"; av[a++] = P->geno_prefix;
    if (P->jopts) { av[a++] = "--java-options"; av[a++] = (char *)P->jopts; }
    av[a++] = spec.s; av[a] = NULL;
    fflush(NULL);
    pid_t pid = fork();
    if (pid == 0) {
        setpgid(0, 0);
        execv(av[0], av);
        fprintf(stderr, "scantk %s: cannot run %s: %s\n", TOOL, av[0], strerror(errno));
        _exit(127);
    }
    if (pid > 0) setpgid(pid, pid);
    else tool_err(TOOL, "cannot start the bulk's genotyping: %s", strerror(errno));
    free(helper.s); free(spec.s); free(g.s);
    return pid;
}

static int geno_reap(pid_t pid)
{
    int st = 0;
    while (waitpid(pid, &st, 0) < 0) if (errno != EINTR) return -1;
    return WIFEXITED(st) && WEXITSTATUS(st) == 0 ? 0 : -1;
}

/* the joiner thread: join each chromosome in turn; with --is-bulk start its genotyping (at most P->geno_max at once) */
static void *joiner(void *arg)
{
    pack_t *P = arg;
    int err = 0, oldest = 0;
    for (int k = 0; k < P->nj && !err; k++) {
        if (join_chrom(P, k) < 0) { err = 1; break; }
        if (!P->is_bulk) continue;
        while (k - oldest >= P->geno_max) {   /* at capacity: wait for the oldest */
            pid_t p = P->geno_pids[oldest]; P->geno_pids[oldest++] = 0;
            if (geno_reap(p) < 0) { tool_err(TOOL, "genotyping %s failed (messages above)", P->J[oldest - 1].chrom); err = 1; break; }
        }
        if (err) break;
        pthread_mutex_lock(&P->jmu);
        if (!P->jstop) P->geno_pids[k] = geno_spawn(P, k);
        pid_t p = P->geno_pids[k];
        pthread_mutex_unlock(&P->jmu);
        if (p <= 0) { err = 1; break; }
    }
    for (int k = oldest; k < P->nj; k++) {
        pid_t p = P->geno_pids[k];
        if (p <= 0) continue;
        if (err) kill(-p, SIGTERM);
        if (geno_reap(p) < 0 && !err) { tool_err(TOOL, "genotyping %s failed (messages above)", P->J[k].chrom); err = 1; }
        P->geno_pids[k] = 0;
    }
    P->join_err = err;
    return NULL;
}

/* stop the genotyping (pack failed) and wait for the joiner */
static void joiner_stop(pack_t *P)
{
    if (!P->join_started) return;
    pthread_mutex_lock(&P->jmu);
    P->jstop = 1;
    for (int k = 0; k < P->nj; k++) if (P->geno_pids && P->geno_pids[k] > 0) kill(-P->geno_pids[k], SIGTERM);
    pthread_mutex_unlock(&P->jmu);
    pthread_join(P->join_th, NULL);
    P->join_started = 0;
}

/* --is-bulk: the part of chromosome k its GVCF covers, as scantk hc -L names it */
static void geno_interval(const job_t *j, kstring_t *s)
{
    if (j->cov_first == 1 && j->cov_last == j->length) kputs(j->chrom, s);
    else ksprintf(s, "%s:%lld-%lld", j->chrom, j->cov_first, j->cov_last);
}

static int ireads_finish(pack_t *P);
static int on_done(void *ctx, const sam_hdr_t *hdr, kstring_t *m)
{
    pack_t *P = ctx;
    (void)hdr;
    if (P->ireads_path) {
        if (ireads_finish(P) < 0) return -1;
        ksprintf(m, "  \"i_reads\": {\"hc\": %lld},\n", P->n_i);
    }
    if (P->single) {   /* the hc wrote the evidence; the jobs give the coverage */
        ksprintf(m, "  \"i_reads\": {\"hc\": %lld},\n", P->n_i);
        for (int k = 0; k < P->nj; k++) if (wait_job(P, k) < 0) return -1;
        P->jfin = P->nj;
    }
    if (finish_before(P, P->nj) < 0) return -1;
    if (P->join_started) { pthread_join(P->join_th, NULL); P->join_started = 0; }
    if (P->join_err) return -1;
    int whole = 1;
    for (int k = 0; k < P->nj; k++) if (P->J[k].cov_first != 1 || P->J[k].cov_last != P->J[k].length) whole = 0;
    ksprintf(m, "  \"pileup\": {\"pileup_min_alt\": %d, \"whole_contigs\": %s, %s\"coverage\": {", P->pmin, whole ? "true" : "false",
             P->pairs_once ? "\"count_pairs_once\": true, " : "");
    for (int k = 0; k < P->nj; k++)
        ksprintf(m, "%s\"%s\": \"%lld-%lld\"", k ? ", " : "", P->J[k].chrom, P->J[k].cov_first, P->J[k].cov_last);
    ksprintf(m, "}, \"read_padding\": %d, \"read_span\": {", READ_PAD);
    for (int k = 0; k < P->nj; k++)
        ksprintf(m, "%s\"%s\": \"%lld-%lld\"", k ? ", " : "", P->J[k].chrom, P->spans[k].beg + 1, P->spans[k].end);
    ksprintf(m, "}, \"gvcfs\": {");
    for (int k = 0; k < P->nj; k++) {
        ksprintf(m, "%s\"%s\": [", k ? ", " : "", P->J[k].chrom);
        ksprintf(m, "\"hc/%s.g.vcf.gz\"]", P->J[k].chrom);
    }
    if (pack_gvcfs_from_hc) ksprintf(m, "}, \"gvcfs_from\": \"scantk hcpileup\"");
    else {
        ksprintf(m, "}, \"gvcf_sources\": {");
        for (int k = 0; k < P->nj; k++) {
            ksprintf(m, "%s\"%s\": [", k ? ", " : "", P->J[k].chrom);
            for (int q = 0; q < P->J[k].nparts; q++) ksprintf(m, "%s\"%s\"", q ? ", " : "", base_name(P->J[k].parts[q].path));
            kputc(']', m);
        }
    }
    ksprintf(m, "%s\"evidence\": {\"members\": \"evidence/CONTIG.tsv.gz\", \"positions\": %lld, \"rows\": %lld, \"snv\": %lld, "
             "\"indel\": %lld, \"left_out_in_gvcf\": %lld}", pack_gvcfs_from_hc ? ", " : "}, ", P->n_pos, P->n_rows, P->n_snv, P->n_indel, P->n_in_gvcf);
    if (pack_prescanned && pk_acc(pack_prescanned, &P->bg) < 0) return -1;
    if (bg_write(TOOL, &P->bg, P->noise_path, P->nbulk ? P->germ_path : NULL) < 0) return -1;
    ksprintf(m, ", \"background\": {\"noise\": \"stats/noise.tsv.gz\", \"germline\": %s, \"bulks\": [",
             P->nbulk ? "\"stats/germline.tsv.gz\"" : "null");
    for (int i = 0; i < P->nbulk; i++) ksprintf(m, "%s\"%s\"", i ? ", " : "", base_name(P->bulks[i]));
    ksprintf(m, "], \"bulk_samples\": [");
    for (int i = 0; i < P->nbulk; i++) ksprintf(m, "%s\"%s\"", i ? ", " : "", P->bulk_samples[i]);
    ksprintf(m, "], \"exclusion_bp\": %d, \"reference_block_positions\": %lld, \"excluded_near_bulk_sites\": %lld, "
             "\"no_context\": %lld, \"bulk_sites\": %lld, \"germline_sites\": %lld, \"germline_unresolved\": %lld, " BG_BINS_JSON "}},\n",
             P->nbulk ? BG_EXCLUDE_BP : 0, P->bg.n_block, P->bg.n_excluded, P->bg.n_noctx, P->bg.n_bulk_sites, P->bg.n_germ, P->bg.n_germ_unresolved);
    if (P->is_bulk) {
        ksprintf(m, "  \"bulk\": {\"genotyper\": \"%s\", \"intervals\": {", genotyper_name());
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
    for (int k = 0; k < P->nj && ret == 0 && !P->single; k++) {   /* evidence/CONTIG.tsv.gz and its index */
        a.l = 0; b.l = 0;
        ksprintf(&a, "evidence/%s.tsv.gz", P->J[k].chrom); ev_file(P, k, &b);
        if (crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
        kputs(".tbi", &a); kputs(".tbi", &b);
        if (ret == 0 && crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
    }
    if (ret == 0 && crev_zip_add_file(z, "stats/noise.tsv.gz", P->noise_path) < 0) ret = -1;
    if (ret == 0 && P->nbulk && crev_zip_add_file(z, "stats/germline.tsv.gz", P->germ_path) < 0) ret = -1;
    if (ret == 0) {
        b.l = 0;
        crev_meta_json(&b, P->sample, P->donor);
        if (crev_zip_add_bytes(z, CREV_META_MEMBER, b.s, b.l) < 0) ret = -1;
    }
    for (int k = 0; k < P->nj && ret == 0 && !pack_gvcfs_in_crev; k++) {
        a.l = 0; b.l = 0;
        ksprintf(&a, "hc/%s.g.vcf.gz", P->J[k].chrom);
        join_path(P, k, &b);
        if (crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
        kputs(".tbi", &a); kputs(".tbi", &b);
        if (ret == 0 && crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
    }
    for (int k = 0; P->is_bulk && k < P->nj && ret == 0; k++) {
        static const char *kinds[] = {"genotyped.vcf.gz", "genotyped.vcf.gz.tbi", "forced.vcf.gz", "forced.vcf.gz.tbi"};
        for (int q = 0; q < 4 && ret == 0 && !pack_bulk_genotyped; q++) {   /* hcpileup: already members */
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

/* ---- scheme I: keep the reads the hc's I-read BAM names (same position, name and read of the pair),
 * with its XI and XE tags. Both files are in coordinate order; the I reads at one position are collected
 * and matched by key (ScantkIReads.key: name "/" 1 or 2, plus 4 for a supplementary record). */
static void iread_key(kstring_t *k, const bam1_t *b)
{
    uint16_t f = b->core.flag;
    int which = ((f & BAM_FPAIRED) && (f & BAM_FREAD2) ? 2 : 1) + ((f & BAM_FSUPPLEMENTARY) ? 4 : 0);
    k->l = 0;
    ksprintf(k, "%s/%d", bam_get_qname(b), which);
}

static void igroup_clear(pack_t *P)
{
    for (int i = 0; i < P->ng; i++) { if (!P->G[i].used) P->n_i_unmatched++; free(P->G[i].key); free(P->G[i].xe); }
    P->ng = 0;
}

static int iread_next(pack_t *P)
{
    int r = sam_read1(P->ifp, P->ihdr, P->irec);
    if (r < -1) { tool_err(TOOL, "error reading %s", P->ireads_path); return -1; }
    P->ihave = r >= 0;
    if (P->ihave) P->n_i++;
    return 0;
}

/* -1, 0, 1: the I read now read against (tid, pos) */
static int iread_cmp(const pack_t *P, int tid, long long pos)
{
    int t = P->irec->core.tid;
    if (t != tid) return t < tid ? -1 : 1;
    return P->irec->core.pos < pos ? -1 : P->irec->core.pos > pos;
}

static int select_iread(void *ctx, const sam_hdr_t *hdr, bam1_t *b)
{
    pack_t *P = ctx;
    (void)hdr;
    int tid = b->core.tid;
    long long pos = b->core.pos;
    if (tid != P->gtid || pos != P->gpos) {
        igroup_clear(P);
        while (P->ihave && iread_cmp(P, tid, pos) < 0) { P->n_i_unmatched++; if (iread_next(P) < 0) return -1; }
        while (P->ihave && iread_cmp(P, tid, pos) == 0) {
            if (P->ng == P->mg) { P->mg = P->mg ? 2 * P->mg : 16; P->G = realloc(P->G, (size_t)P->mg * sizeof *P->G); if (!P->G) return -1; }
            kstring_t k = {0};
            iread_key(&k, P->irec);
            uint8_t *xi = bam_aux_get(P->irec, "XI"), *xe = bam_aux_get(P->irec, "XE");
            P->G[P->ng].key = k.s;
            P->G[P->ng].xi = xi ? (int)bam_aux2i(xi) : 0;
            P->G[P->ng].xe = xe ? strdup(bam_aux2Z(xe)) : NULL;
            P->G[P->ng].used = 0;
            P->ng++;
            if (iread_next(P) < 0) return -1;
        }
        P->gtid = tid; P->gpos = pos;
    }
    if (!P->ng) return 0;
    static kstring_t k = {0};
    iread_key(&k, b);
    for (int i = 0; i < P->ng; i++) {
        if (P->G[i].used || strcmp(P->G[i].key, k.s) != 0) continue;
        P->G[i].used = 1;
        /* as the hc writes them: XE (if any events), then XI */
        if (P->G[i].xe && bam_aux_append(b, "XE", 'Z', (int)strlen(P->G[i].xe) + 1, (uint8_t *)P->G[i].xe) < 0) return -1;
        uint8_t xi = (uint8_t)P->G[i].xi;
        if (bam_aux_append(b, "XI", 'C', 1, &xi) < 0) return -1;
        return 1;
    }
    return 0;
}

/* after the pass: every I read must have been found among the reads read */
static int ireads_finish(pack_t *P)
{
    igroup_clear(P);
    while (P->ihave) { P->n_i_unmatched++; if (iread_next(P) < 0) return -1; }
    if (P->n_i_unmatched) {
        tool_err(TOOL, "%lld of the %lld I reads in %s are not among the reads read from the input", P->n_i_unmatched, P->n_i, P->ireads_path);
        return -1;
    }
    return 0;
}

int pack_main(int argc, char **argv)
{
    enum { OPT_PMIN = 1, OPT_PARTIAL, OPT_REMOVE, OPT_PAIRS, OPT_ISBULK, OPT_JOPTS, OPT_DONOR, OPT_IREADS };   /* -b: --bulk */
    static const struct option lopts[] = {
        {"reference", required_argument, NULL, 'T'}, {"gvcf", required_argument, NULL, 'g'},
        {"output", required_argument, NULL, 'o'}, {"threads", required_argument, NULL, '@'},
        {"scheme", required_argument, NULL, 's'}, {"pileup-min-alt", required_argument, NULL, OPT_PMIN},
        {"partial", no_argument, NULL, OPT_PARTIAL}, {"count-pairs-once", no_argument, NULL, OPT_PAIRS},
        {"remove-gvcfs", no_argument, NULL, OPT_REMOVE}, {"bulk", required_argument, NULL, 'b'},
        {"is-bulk", no_argument, NULL, OPT_ISBULK}, {"java-options", required_argument, NULL, OPT_JOPTS},
        {"donor", required_argument, NULL, OPT_DONOR}, {"i-reads", required_argument, NULL, OPT_IREADS},
        {"help", no_argument, NULL, 'h'}, {NULL, 0, NULL, 0}
    };
    const char *ref = NULL, *out = NULL, *donor_opt = NULL;
    int threads = 0, scheme = 2, c;   /* W */
    pack_t P;
    memset(&P, 0, sizeof P);
    P.pmin = 2;
    P.gvcf_paths = calloc((size_t)argc, sizeof *P.gvcf_paths);
    P.bulks = calloc((size_t)argc, sizeof *P.bulks);
    pack_tool = pack_gvcfs_from_hc ? "hcpileup" : "pack";
    optind = 1;   /* pack_main may run more than once in a process (scantk hcpileup) */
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
            else if (strcmp(optarg, "I") == 0) scheme = 3;
            else { tool_err(TOOL, "unknown scheme %s (K, W0, W or I)", optarg); return 2; }
            break;
        case OPT_PMIN: P.pmin = atoi(optarg); if (P.pmin < 1) { tool_err(TOOL, "--pileup-min-alt must be at least 1"); return 2; } break;
        case OPT_PARTIAL: P.partial = 1; break;
        case OPT_PAIRS: P.pairs_once = 1; break;
        case OPT_REMOVE: P.remove_gvcfs = 1; break;
        case OPT_ISBULK: P.is_bulk = 1; break;
        case OPT_JOPTS: P.jopts = optarg; break;
        case OPT_DONOR: donor_opt = optarg; break;
        case OPT_IREADS: P.ireads_path = optarg; break;
        case 'h': usage(stdout); free(P.gvcf_paths); free(P.bulks); return 0;
        default: usage(stderr); free(P.gvcf_paths); free(P.bulks); return 2;
        }
    }
    if (!ref || !out || !P.ngvcf || optind != argc - 1) { usage(stderr); free(P.gvcf_paths); free(P.bulks); return 2; }
    P.single = pk_single(pack_prescanned);
    if (P.single && (scheme != 3 || P.ireads_path)) { tool_err(TOOL, "the single pass writes scheme I, without --i-reads"); free(P.gvcf_paths); free(P.bulks); return 2; }
    if (!P.single && (scheme == 3) != (P.ireads_path != NULL)) { tool_err(TOOL, "--scheme I and --i-reads go together"); free(P.gvcf_paths); free(P.bulks); return 2; }
    if (P.is_bulk && P.nbulk) { tool_err(TOOL, "--is-bulk and -b: a bulk is not packed against another bulk"); free(P.gvcf_paths); free(P.bulks); return 2; }
    if (P.jopts && !P.is_bulk) { tool_err(TOOL, "--java-options is for --is-bulk (the bulk's GenotypeGVCFs)"); free(P.gvcf_paths); free(P.bulks); return 2; }
    if (donor_opt && !crev_meta_valid(donor_opt)) {
        tool_err(TOOL, "--donor '%s': use 1-200 printable characters, no whitespace, '\"' or '\\'", donor_opt);
        free(P.gvcf_paths); free(P.bulks); return 2;
    }
    if (P.is_bulk && !donor_opt) { tool_err(TOOL, "--is-bulk needs --donor ID: the individual this bulk comes from"); free(P.gvcf_paths); free(P.bulks); return 2; }
    const char *in = argv[optind];
    int ret = 1, nworkers = threads > 0 ? threads : 1, started = 0;
    pthread_t *th = NULL;
    samFile *fin = NULL;
    sam_hdr_t *hdr = NULL;
    kstring_t evp = {0};

    /* the same file twice would join its records twice */
    for (int i = 0; i < P.ngvcf; i++)
        for (int k = 0; k < i; k++)
            if (strcmp(P.gvcf_paths[i], P.gvcf_paths[k]) == 0) { tool_err(TOOL, "%s is given twice", P.gvcf_paths[i]); goto done; }
    /* the sample (its GVCFs' sample column; join_chrom checks the parts agree) and its donor */
    {
        kstring_t cl = {0};
        if (chrom_line(P.gvcf_paths[0], &cl) < 0) { tool_err(TOOL, "%s has no #CHROM line", P.gvcf_paths[0]); free(cl.s); goto done; }
        char *t = cl.s; int col = 0;
        for (char *q = cl.s; ; q++) if (*q == '\t' || *q == '\0') { if (++col == 10) { P.sample = strndup(t, (size_t)(q - t)); break; } if (!*q) break; t = q + 1; }
        free(cl.s);
        if (!P.sample) { tool_err(TOOL, "%s has no sample column", P.gvcf_paths[0]); goto done; }
        if (!crev_meta_valid(P.sample)) { tool_err(TOOL, "%s: sample name '%s' has whitespace, '\"' or '\\', or is too long", P.gvcf_paths[0], P.sample); goto done; }
    }
    P.bulk_samples = calloc((size_t)(P.nbulk > 0 ? P.nbulk : 1), sizeof *P.bulk_samples);
    for (int i = 0; i < P.nbulk; i++) {
        char *bd = NULL;
        int r = crev_meta_read(TOOL, P.bulks[i], &P.bulk_samples[i], &bd);
        if (r == 1) tool_err(TOOL, "-b %s has no %s: make it again with scantk hcpileup --is-bulk --donor ID", P.bulks[i], CREV_META_MEMBER);
        else if (r == 0 && !bd) tool_err(TOOL, "-b %s (%s) records no donor: set one with scantk crev set %s donor=ID",
                                         P.bulks[i], P.bulk_samples[i], P.bulks[i]);
        else if (r == 0 && P.donor && strcmp(bd, P.donor) != 0)
            tool_err(TOOL, "the -b bulks come from different donors (%s and %s): a cell is packed against its own donor's bulk", P.donor, bd);
        else if (r == 0 && donor_opt && strcmp(bd, donor_opt) != 0)
            tool_err(TOOL, "--donor %s, but the bulk %s (%s) is from donor %s: a cell is packed against its own donor's bulk "
                     "(leave out --donor to take the bulk's)", donor_opt, P.bulk_samples[i], P.bulks[i], bd);
        if (r != 0 || !bd || (P.donor && strcmp(bd, P.donor) != 0) || (donor_opt && strcmp(bd, donor_opt) != 0)) { free(bd); goto done; }
        if (!P.donor) P.donor = bd; else free(bd);
    }
    if (!P.donor && donor_opt) P.donor = strdup(donor_opt);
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
    /* the reads to read: each chromosome's coverage (first record of its first part, last of its last), padded */
    if (!(P.spans = calloc((size_t)P.nj, sizeof *P.spans))) { tool_err(TOOL, "out of memory"); goto done; }
    for (int k = 0; k < P.nj; k++) {
        job_t *j = &P.J[k];
        long long blen = (long long)sam_hdr_tid2len(hdr, j->tid);
        j->idx_first = j->parts[0].first;
        j->idx_last = -1;
        for (int q = j->nparts - 1; q >= 0 && j->idx_last < 0; q--)
            j->idx_last = last_record_pos(j->parts[q].path, j->chrom, j->length > 0 ? j->length : blen);
        if (j->idx_last < j->idx_first) { tool_err(TOOL, "cannot find the last GVCF record of %s through the index", j->chrom); goto done; }
        P.spans[k].tid = j->tid;
        P.spans[k].beg = j->idx_first - 1 - READ_PAD > 0 ? j->idx_first - 1 - READ_PAD : 0;
        P.spans[k].end = j->idx_last + READ_PAD < blen ? j->idx_last + READ_PAD : blen;
    }
    if (!(P.fai = fai_load(ref))) { tool_err(TOOL, "cannot load the index of %s", ref); goto done; }
    P.ref_path = ref;
    if (pack_gvcfs_in_crev) {   /* the GVCF members are written: one part per chromosome; a bulk is genotyped */
        if ((P.is_bulk && !pack_bulk_genotyped) || P.remove_gvcfs) { tool_err(TOOL, "GVCFs already in the CREV: not with --is-bulk (unless genotyped) or --remove-gvcfs"); goto done; }
        for (int k = 0; k < P.nj; k++)
            if (P.J[k].nparts != 1) { tool_err(TOOL, "GVCFs already in the CREV: %s has %d parts", P.J[k].chrom, P.J[k].nparts); goto done; }
    } else {   /* the joiner: one GVCF member per chromosome; with --is-bulk, the genotyping */
        kstring_t t = {0};
        ksprintf(&t, "%s.tmp.hc", out); P.join_prefix = t.s;
        t.s = NULL; t.l = t.m = 0;
        ksprintf(&t, "%s.tmp.bulk", out); P.geno_prefix = t.s;
        P.geno_pids = calloc((size_t)P.nj, sizeof *P.geno_pids);
        P.geno_max = nworkers;
        pthread_mutex_init(&P.jmu, NULL);
        if (!P.geno_pids || pthread_create(&P.join_th, NULL, joiner, &P) != 0) { tool_err(TOOL, "cannot start the GVCF joiner"); goto done; }
        P.join_started = 1;
    }
    if (bg_acc_init(&P.bg) < 0) { tool_err(TOOL, "out of memory"); goto done; }
    if (pack_prescanned && (pk_pmin(pack_prescanned) != P.pmin || pk_nbulk(pack_prescanned) != P.nbulk)) {
        tool_err(TOOL, "the hc's scan used other settings (--pileup-min-alt %d, %d bulks) than pack (%d, %d)",
                 pk_pmin(pack_prescanned), pk_nbulk(pack_prescanned), P.pmin, P.nbulk);
        goto done;
    }
    {
        kstring_t t = {0};
        ksprintf(&t, "%s.tmp.noise.tsv.gz", out); P.noise_path = t.s;
        t.s = NULL; t.l = t.m = 0;
        ksprintf(&t, "%s.tmp.germline.tsv.gz", out); P.germ_path = t.s;
    }
    ksprintf(&evp, "%s.tmp.evidence", out);
    P.ev_path = evp.s;
    if (P.ireads_path) {
        P.gtid = -2; P.gpos = -2;
        if (!(P.ifp = sam_open(P.ireads_path, "r")) || !(P.ihdr = sam_hdr_read(P.ifp)) || !(P.irec = bam_init1())) {
            tool_err(TOOL, "cannot read %s", P.ireads_path); goto done;
        }
        samFile *f2 = sam_open(in, "r");
        sam_hdr_t *h2 = f2 && hts_set_fai_filename(f2, ref) == 0 ? sam_hdr_read(f2) : NULL;
        int same = h2 && sam_hdr_nref(h2) == sam_hdr_nref(P.ihdr);
        for (int t = 0; same && t < sam_hdr_nref(h2); t++) same = strcmp(sam_hdr_tid2name(h2, t), sam_hdr_tid2name(P.ihdr, t)) == 0;
        if (h2) sam_hdr_destroy(h2);
        if (f2) sam_close(f2);
        if (!same) { tool_err(TOOL, "%s and %s have different contigs", P.ireads_path, in); goto done; }
        if (iread_next(&P) < 0) goto done;
    }
    /* the GVCF readers run ahead of the reads by up to nworkers chromosomes */
    P.last_tid = -1; P.jcur = -1; P.ahead = nworkers;
    pthread_mutex_init(&P.mu, NULL); pthread_cond_init(&P.cv, NULL);
    th = malloc((size_t)nworkers * sizeof *th);
    for (int w = 0; w < nworkers; w++) {
        if (pthread_create(&th[w], NULL, worker, &P) != 0) { tool_err(TOOL, "cannot start threads"); break; }
        started++;
    }
    if (started == nworkers && P.single) {
        long long ev[5];
        if (pk_single_result(pack_prescanned, &P.ext, ev, &P.n_i) < 0) started = -1;
        else { P.n_pos = ev[0]; P.n_rows = ev[1]; P.n_snv = ev[2]; P.n_indel = ev[3]; P.n_in_gvcf = ev[4]; }
    }
    if (started == nworkers) {
        crev_build_t o = {TOOL, pack_gvcfs_from_hc ? "scantk hcpileup" : "scantk-tools pack", in, ref, out, threads, scheme, 37, 0, on_read, on_done, add_members, &P,
                          P.spans, P.nj, P.ireads_path || P.single ? select_iread : NULL, pack_gvcfs_in_crev, 1,
                          P.single ? &P.ext : NULL};
        ret = crev_build(&o);
    }
    if (started < 0) started = nworkers;
    pthread_mutex_lock(&P.mu); P.stop = 1; pthread_cond_broadcast(&P.cv); pthread_mutex_unlock(&P.mu);
    for (int w = 0; w < started; w++) pthread_join(th[w], NULL);
    if (ret == 0)
        fprintf(stderr, "scantk %s: %s: %d contigs; pileups at %lld reference-block positions with >= %d <NON_REF> reads: "
                "%lld evidence rows (%lld SNV, %lld indel; %lld indels the GVCF names left out)\n",
                TOOL, out, P.nj, P.n_pos, P.pmin, P.n_rows, P.n_snv, P.n_indel, P.n_in_gvcf);
    if (ret == 0 && P.remove_gvcfs && remove_gvcfs(&P, out) < 0) ret = 1;

 done:
    if (fin) sam_close(fin);
    if (hdr) sam_hdr_destroy(hdr);
    if (P.ev) bgzf_close(P.ev);
    for (int k = 0; P.ev_path && k < P.nj; k++) {
        kstring_t t = {0}; ev_file(&P, k, &t); unlink(t.s); kputs(".tbi", &t); unlink(t.s); free(t.s);
    }
    joiner_stop(&P);   /* pack failed while the joiner ran: stop its genotyping */
    for (int k = 0; k < P.nj && (P.join_prefix || P.geno_prefix); k++) {
        static const char *kinds[] = {"genotyped.vcf.gz", "genotyped.vcf.gz.tbi", "forced.vcf.gz", "forced.vcf.gz.tbi"};
        kstring_t t = {0};
        if (P.join_prefix) { join_path(&P, k, &t); unlink(t.s); kputs(".tbi", &t); unlink(t.s); }
        for (int q = 0; P.geno_prefix && q < 4; q++) { t.l = 0; ksprintf(&t, "%s.%s.%s", P.geno_prefix, P.J[k].chrom, kinds[q]); unlink(t.s); }
        free(t.s);
    }
    free(P.join_prefix); free(P.geno_prefix); free(P.geno_pids);
    for (int i = 0; P.bulk_samples && i < P.nbulk; i++) free(P.bulk_samples[i]);
    free(P.bulk_samples); free(P.sample); free(P.donor);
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
    free(th); free(P.J); free(P.tid2job); free(P.spans); free(P.gvcf_paths); free(evp.s);
    if (P.fai) fai_destroy(P.fai);
    for (int i = 0; i < P.ng; i++) { free(P.G[i].key); free(P.G[i].xe); }
    free(P.G);
    if (P.irec) bam_destroy1(P.irec);
    if (P.ihdr) sam_hdr_destroy(P.ihdr);
    if (P.ifp) sam_close(P.ifp);
    return ret;
}
