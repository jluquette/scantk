/* scantk hc-score: pass 2 of rough calling, on one chromosome's site table (scantk hc-sites).
 *
 * Computes what r-scan2 computes per cell before its FDR step, with libscantk and R's own
 * dbinom/pbinom (libRmath), so the numbers are r-scan2's:
 *   - the AB model fit to the chromosome's training hSNPs: r-scan2's "modern" mode, gradient
 *     descent with the whole-chromosome Kalman likelihood and the Matern-5/2 kernel, from the
 *     same random starting points (R's Mersenne-Twister, set.seed(seed + run - 1), runif);
 *   - AB estimates (gp.mu, gp.sd) at every row by the Kalman posterior (infer_gp_kalman());
 *   - abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta (compute_pvs_and_betas());
 *   - excess CIGAR scores against the chromosome's training sites of the same muttype
 *     (D3: all training sites, cigar_emp_score(legacy=FALSE)), and their quantile cutoffs;
 *   - SCAN2's static filter tests (compute_static_filters(mode='new')), with R's NA logic;
 *   - candidate: a high-sensitivity flag for combine (D4), see below.
 *
 * Differences from r-scan2, all because this is one cell and one chromosome:
 *   - the CIGAR null and its quantiles are the chromosome's training sites, not the genome's;
 *   - csf.test (panel) is TRUE (no panel); mda.indel.artifact.test is NA for MDA indels (no
 *     mutation signature channels yet), TRUE otherwise;
 *   - mutation-model sites whose compiled result is not finite (r-scan2 recomputes those in R)
 *     are NA here; their number is reported.
 *
 * candidate (TRUE/FALSE): could be a somatic mutation once combine has looked at all cells:
 * not a phased or training site, not in dbSNP (unless --keep-dbsnp), >= 1 alt read in this cell
 * (2 may come from 2 cells), and the bulk shows no evidence: alt <= max-bulk-alt (MAPQ 60 and
 * MAPQ 1), depth >= min-bulk-dp, genotype 0/0, and for indels no bulk indel reads within the
 * hc-sites window. The cell-depth, CIGAR and AB tests are written but not required.
 */
#define _POSIX_C_SOURCE 200809L
#define MATHLIB_STANDALONE
#include <Rmath.h>
#include <errno.h>
#include <getopt.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include "scantk/scantk.h"
#include "../rough/gh128.h"
#include "tools.h"

#define TOOL "hc-score"

/* ---- R's default RNG: Mersenne-Twister with R's set.seed() scrambling (RNG.c) ---- */
#define MT_N 624
#define MT_M 397
static uint32_t mt_dummy[MT_N + 1];
static uint32_t *mt = mt_dummy + 1;
static int mti = MT_N + 1;

static void r_set_seed(uint32_t seed)
{
    for (int j = 0; j < 50; j++) seed = (69069 * seed + 1);
    for (int j = 0; j < MT_N + 1; j++) {
        seed = (69069 * seed + 1);
        mt_dummy[j] = seed;
    }
    mt_dummy[0] = MT_N;   /* FixupSeeds: dummy[0] = mti = N */
    mti = MT_N;
}

static double mt_genrand(void)
{
    static const uint32_t mag01[2] = {0x0, 0x9908b0df};
    uint32_t y;
    mti = (int)mt_dummy[0];
    if (mti >= MT_N) {
        int kk;
        for (kk = 0; kk < MT_N - MT_M; kk++) {
            y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7fffffff);
            mt[kk] = mt[kk + MT_M] ^ (y >> 1) ^ mag01[y & 0x1];
        }
        for (; kk < MT_N - 1; kk++) {
            y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7fffffff);
            mt[kk] = mt[kk + (MT_M - MT_N)] ^ (y >> 1) ^ mag01[y & 0x1];
        }
        y = (mt[MT_N - 1] & 0x80000000) | (mt[0] & 0x7fffffff);
        mt[MT_N - 1] = mt[MT_M - 1] ^ (y >> 1) ^ mag01[y & 0x1];
        mti = 0;
    }
    y = mt[mti++];
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9d2c5680;
    y ^= (y << 15) & 0xefc60000;
    y ^= (y >> 18);
    mt_dummy[0] = (uint32_t)mti;
    return (double)y * 2.3283064365386963e-10;
}

static double r_unif_rand(void)
{
    const double i2_32m1 = 2.328306437080797e-10;
    double v = mt_genrand();
    if (v <= 0.0) return 0.5 * i2_32m1;
    if (1.0 - v <= 0.0) return 1.0 - 0.5 * i2_32m1;
    return v;
}

static double r_runif(double a, double b)
{
    double u;
    do u = r_unif_rand(); while (u <= 0 || u >= 1);
    return a + (b - a) * u;
}

/* ---- small helpers ---- */
static double r_dbinom(double x, double n, double p, int give_log) { return dbinom(x, n, p, give_log); }

static int is_na(double v) { return isnan(v); }

/* R's quantile(x, p, na.rm=TRUE), type 7 */
static int cmp_dbl(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return x < y ? -1 : x > y;
}
static double r_quantile7(const double *v, long n, double p)
{
    double *x = malloc((n > 0 ? n : 1) * sizeof *x);
    long m = 0;
    for (long i = 0; i < n; i++) if (!is_na(v[i])) x[m++] = v[i];
    if (m == 0) { free(x); return sk_na_real(); }
    qsort(x, m, sizeof *x, cmp_dbl);
    /* R's arithmetic exactly (1-based): index <- 1 + (n - 1) * probs; lo <- floor(index);
     * hi <- ceiling(index); qs <- x[lo]; where index > lo & x[hi] != qs:
     * h <- index - lo; qs <- (1 - h) * qs + h * x[hi] */
    double index = 1 + (double)(m - 1) * p;
    double lo = floor(index), hi = ceil(index);
    double q = x[(long)lo - 1];
    if (index > lo && x[(long)hi - 1] != q) {
        double h = index - lo;
        q = (1 - h) * q + h * x[(long)hi - 1];
    }
    free(x);
    return q;
}

/* three-valued logic: 1 TRUE, 0 FALSE, -1 NA */
static int l_and(int a, int b) { if (a == 0 || b == 0) return 0; if (a < 0 || b < 0) return -1; return 1; }
static int l_ge(double a, double b) { return (is_na(a) || is_na(b)) ? -1 : a >= b; }
static int l_le(double a, double b) { return (is_na(a) || is_na(b)) ? -1 : a <= b; }
static int l_gt(double a, double b) { return (is_na(a) || is_na(b)) ? -1 : a > b; }
static const char *lstr(int v) { return v < 0 ? "NA" : v ? "TRUE" : "FALSE"; }

static int hex_out = 0;   /* --hex: exact C hex floats, for identity checks */
/* R's NA is a NaN whose low word is 1954; other NaNs (0/0) print as NaN, as R keeps them */
static int is_r_na(double v)
{
    if (!isnan(v)) return 0;
    uint64_t b; memcpy(&b, &v, sizeof b);
    return (uint32_t)b == 1954;
}
static void put_num(kstring_t *o, double v)
{
    if (isnan(v)) kputs(is_r_na(v) ? "NA" : "NaN", o);
    else ksprintf(o, hex_out ? "%a" : "%.17g", v);
}
static void fput_num(FILE *f, double v)
{
    if (isnan(v)) fputs(is_r_na(v) ? "NA" : "NaN", f);
    else fprintf(f, hex_out ? "%a" : "%.17g", v);
}

/* ---- input ---- */
typedef struct {
    char *chr, *dbsnp, *ref, *alt, *mt, *scgt, *bgt, *pgt;
    long long pos;
    double scref, scalt, bref, balt, blow;
    int salle, balle, near, training, snv;
    double cig[5], bcig[5];   /* M ID HS other dp; NA when absent */
} row_t;

typedef struct { long long pos; double v[5]; } cigrow_t;
typedef struct { cigrow_t *v; size_t n, m; } cigtab_t;

static int read_cigars(const char *path, const char *chrom, cigtab_t *t)
{
    htsFile *fp = hts_open(path, "r");
    if (!fp) { tool_err(TOOL, "cannot open %s", path); return -1; }
    kstring_t s = {0};
    int ret = 0;
    while (hts_getline(fp, 2, &s) >= 0) {
        if (s.l == 0 || s.s[0] == '#') continue;
        char *f[7], *p = s.s;
        int k = 0;
        for (; k < 7 && p; k++) { f[k] = p; p = strchr(p, '\t'); if (p) *p++ = '\0'; }
        if (k < 7) { tool_err(TOOL, "%s: expected 7 columns (count-cigars output)", path); ret = -1; break; }
        if (strcmp(f[0], chrom) != 0) continue;
        if (t->n == t->m) { t->m = t->m ? 2 * t->m : 4096; t->v = realloc(t->v, t->m * sizeof *t->v); }
        cigrow_t *c = &t->v[t->n++];
        c->pos = atoll(f[1]);
        for (int j = 0; j < 5; j++) c->v[j] = atof(f[2 + j]);
    }
    free(s.s);
    hts_close(fp);
    return ret;
}

static int cmp_cig(const void *a, const void *b)
{
    long long x = ((const cigrow_t *)a)->pos, y = ((const cigrow_t *)b)->pos;
    return x < y ? -1 : x > y;
}

static const cigrow_t *find_cig(const cigtab_t *t, long long pos)
{
    size_t lo = 0, hi = t->n;
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (t->v[mid].pos < pos) lo = mid + 1; else hi = mid; }
    return lo < t->n && t->v[lo].pos == pos ? &t->v[lo] : NULL;
}

static double num_or_na(const char *s) { return strcmp(s, "NA") == 0 ? sk_na_real() : atof(s); }

/* stable order of x (R's order(method='radix') on doubles without NA) */
static const double *ord_key;
static int cmp_ord(const void *a, const void *b)
{
    long i = *(const long *)a, j = *(const long *)b;
    if (ord_key[i] < ord_key[j]) return -1;
    if (ord_key[i] > ord_key[j]) return 1;
    return i < j ? -1 : i > j;
}

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk hc-score -s SITES.tsv.gz -r CHROM --cell-cigars FILE --bulk-cigars FILE [...]\n"
        "                       -o OUT.tsv.gz --fit-out FIT.tsv [options]\n"
        "\n"
        "Pass 2 of rough calling on one chromosome's site table (scantk hc-sites): AB model fit,\n"
        "AB estimates, mutation-model p-values, excess CIGAR scores, SCAN2's static filter tests and\n"
        "a high-sensitivity candidate flag. CIGAR files: count-cigars output; --bulk-cigars may be\n"
        "given more than once (e.g. the bulk's hSNP counts and the cell's own sites).\n"
        "  -@ INT                 threads (results do not depend on it; default 1)\n"
        "  --amp PTA|MDA          amplification (MDA indels: mda.indel.artifact.test NA)\n"
        "  --seed INT             AB fit random starts, as r-scan2 (default 1)\n"
        "  --search thorough|fast AB fit search size, as r-scan2 (default thorough)\n"
        "  --snv-min-sc-alt, --snv-min-sc-dp, --snv-min-bulk-dp, --snv-max-bulk-alt,\n"
        "  --indel-min-sc-alt, --indel-min-sc-dp, --indel-min-bulk-dp, --indel-max-bulk-alt\n"
        "                         SCAN2's defaults 2, 6, 11, 0 and 2, 10, 11, 0\n"
        "  --cigar-q FLOAT        CIGAR score quantile cutoff (default 0.05)\n"
        "  --keep-dbsnp           do not exclude dbSNP sites from candidate (default: exclude)\n"
        "  --hex                  write numbers as exact C hex floats (identity checks)\n");
}

int hc_score_main(int argc, char **argv)
{
    enum { O_CELLCIG = 1000, O_BULKCIG, O_FIT, O_AMP, O_SEED, O_SEARCH, O_SNV_ALT, O_SNV_DP, O_SNV_BDP,
           O_SNV_BALT, O_IND_ALT, O_IND_DP, O_IND_BDP, O_IND_BALT, O_CIGQ, O_KEEPDB, O_HEX };
    static const struct option lopts[] = {
        {"sites", required_argument, NULL, 's'}, {"region", required_argument, NULL, 'r'},
        {"output", required_argument, NULL, 'o'}, {"cell-cigars", required_argument, NULL, O_CELLCIG},
        {"bulk-cigars", required_argument, NULL, O_BULKCIG}, {"fit-out", required_argument, NULL, O_FIT},
        {"amp", required_argument, NULL, O_AMP}, {"seed", required_argument, NULL, O_SEED},
        {"search", required_argument, NULL, O_SEARCH},
        {"snv-min-sc-alt", required_argument, NULL, O_SNV_ALT}, {"snv-min-sc-dp", required_argument, NULL, O_SNV_DP},
        {"snv-min-bulk-dp", required_argument, NULL, O_SNV_BDP}, {"snv-max-bulk-alt", required_argument, NULL, O_SNV_BALT},
        {"indel-min-sc-alt", required_argument, NULL, O_IND_ALT}, {"indel-min-sc-dp", required_argument, NULL, O_IND_DP},
        {"indel-min-bulk-dp", required_argument, NULL, O_IND_BDP}, {"indel-max-bulk-alt", required_argument, NULL, O_IND_BALT},
        {"cigar-q", required_argument, NULL, O_CIGQ}, {"keep-dbsnp", no_argument, NULL, O_KEEPDB}, {"hex", no_argument, NULL, O_HEX},
        {"help", no_argument, NULL, 'h'}, {NULL, 0, NULL, 0}};
    const char *sites = NULL, *chrom = NULL, *output = NULL, *cellcig = NULL, *fitout = NULL, *amp = "PTA";
    const char *bulkcig[16]; int nbulkcig = 0;
    int nthreads = 1, seed = 1, nrandom = 256, nbest = 5, nruns = 2, keepdb = 0, c;
    double min_alt[2] = {2, 2}, min_dp[2] = {6, 10}, min_bdp[2] = {11, 11}, max_balt[2] = {0, 0}, cigq = 0.05;
    while ((c = getopt_long(argc, argv, "s:r:o:@:h", lopts, NULL)) != -1) {
        switch (c) {
        case 's': sites = optarg; break;
        case 'r': chrom = optarg; break;
        case 'o': output = optarg; break;
        case '@': nthreads = atoi(optarg); break;
        case O_CELLCIG: cellcig = optarg; break;
        case O_BULKCIG: if (nbulkcig < 16) bulkcig[nbulkcig++] = optarg; break;
        case O_FIT: fitout = optarg; break;
        case O_AMP: amp = optarg; break;
        case O_SEED: seed = atoi(optarg); break;
        case O_SEARCH:
            if (strcmp(optarg, "fast") == 0) { nrandom = 64; nbest = 3; nruns = 3; }
            else if (strcmp(optarg, "thorough") != 0) { tool_err(TOOL, "--search: thorough or fast"); return 2; }
            break;
        case O_SNV_ALT: min_alt[0] = atof(optarg); break;
        case O_SNV_DP: min_dp[0] = atof(optarg); break;
        case O_SNV_BDP: min_bdp[0] = atof(optarg); break;
        case O_SNV_BALT: max_balt[0] = atof(optarg); break;
        case O_IND_ALT: min_alt[1] = atof(optarg); break;
        case O_IND_DP: min_dp[1] = atof(optarg); break;
        case O_IND_BDP: min_bdp[1] = atof(optarg); break;
        case O_IND_BALT: max_balt[1] = atof(optarg); break;
        case O_CIGQ: cigq = atof(optarg); break;
        case O_KEEPDB: keepdb = 1; break;
        case O_HEX: hex_out = 1; break;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (!sites || !chrom || !output || !cellcig || !nbulkcig || !fitout || optind != argc) { usage(stderr); return 2; }
    if (strcmp(amp, "PTA") != 0 && strcmp(amp, "MDA") != 0) { tool_err(TOOL, "--amp: PTA or MDA"); return 2; }
    if (nthreads < 1) nthreads = 1;
    const double NA = sk_na_real();

    int ret = 1;
    row_t *R = NULL; size_t n = 0, m = 0;
    cigtab_t cc = {0}, bc = {0};
    double *buf = NULL;
    kstring_t s = {0}, o = {0};
    htsFile *fp = NULL;
    BGZF *out = NULL;
    sk_err err = {0};

    /* sites */
    if (!(fp = hts_open(sites, "r"))) { tool_err(TOOL, "cannot open %s", sites); goto done; }
    while (hts_getline(fp, 2, &s) >= 0) {
        if (s.l == 0 || s.s[0] == '#') continue;
        char *f[18], *p = s.s; int k = 0;
        for (; k < 18 && p; k++) { f[k] = p; p = strchr(p, '\t'); if (p) *p++ = '\0'; }
        if (k < 18) { tool_err(TOOL, "%s: expected 18 columns (hc-sites output)", sites); goto done; }
        if (strcmp(f[0], chrom) != 0) continue;
        if (n == m) { m = m ? 2 * m : 65536; R = realloc(R, m * sizeof *R); }
        row_t *r = &R[n++];
        r->chr = strdup(f[0]); r->pos = atoll(f[1]); r->dbsnp = strdup(f[2]); r->ref = strdup(f[3]);
        r->alt = strdup(f[4]); r->mt = strdup(f[5]); r->scgt = strdup(f[6]);
        r->scref = atof(f[7]); r->scalt = atof(f[8]); r->salle = atoi(f[9]); r->bgt = strdup(f[10]);
        r->bref = atof(f[11]); r->balt = atof(f[12]); r->blow = num_or_na(f[13]); r->balle = atoi(f[14]);
        r->near = atoi(f[15]); r->pgt = strdup(f[16]); r->training = strcmp(f[17], "TRUE") == 0;
        r->snv = strcmp(r->mt, "snv") == 0;
    }
    hts_close(fp); fp = NULL;
    if (n == 0) { tool_err(TOOL, "%s has no rows for %s", sites, chrom); goto done; }

    /* CIGAR counts */
    if (read_cigars(cellcig, chrom, &cc) < 0) goto done;
    for (int k = 0; k < nbulkcig; k++) if (read_cigars(bulkcig[k], chrom, &bc) < 0) goto done;
    qsort(cc.v, cc.n, sizeof *cc.v, cmp_cig);
    qsort(bc.v, bc.n, sizeof *bc.v, cmp_cig);
    for (size_t i = 0; i < n; i++) {
        const cigrow_t *a = find_cig(&cc, R[i].pos), *b = find_cig(&bc, R[i].pos);
        for (int j = 0; j < 5; j++) { R[i].cig[j] = a ? a->v[j] : NA; R[i].bcig[j] = b ? b->v[j] : NA; }
    }

    /* per-row basics */
    double *dp = calloc(n, sizeof *dp), *af = calloc(n, sizeof *af);
    double *bdp = calloc(n, sizeof *bdp), *baf = calloc(n, sizeof *baf), *bbin = calloc(n, sizeof *bbin);
    for (size_t i = 0; i < n; i++) {
        dp[i] = R[i].scref + R[i].scalt;
        af[i] = R[i].scalt / dp[i];
        bdp[i] = R[i].bref + R[i].balt;
        baf[i] = R[i].balt / bdp[i];
        bbin[i] = pbinom(R[i].balt, bdp[i], 0.5, 1, 0);
    }

    /* training hSNPs for the AB fit: training SNVs, in table order */
    long nh = 0;
    for (size_t i = 0; i < n; i++) if (R[i].training && R[i].snv) nh++;
    double fit[4] = {NA, NA, NA, NA}, fit_logp = NA, nev_total = 0;
    double *hx = malloc((nh + 1) * sizeof *hx), *hy = malloc((nh + 1) * sizeof *hy), *hd = malloc((nh + 1) * sizeof *hd);
    {
        long k = 0;
        for (size_t i = 0; i < n; i++) if (R[i].training && R[i].snv) {
            int zero_one = strcmp(R[i].pgt, "0|1") == 0;
            double h1 = zero_one ? R[i].scref : R[i].scalt, h2 = zero_one ? R[i].scalt : R[i].scref;
            hx[k] = (double)R[i].pos; hy[k] = h1; hd[k] = h1 + h2; k++;
        }
    }
    int *seg = calloc(nh + 1, sizeof *seg);
    seg[0] = 1;
    if (nh > 0) {
        double *screen = malloc(nrandom * 4 * sizeof *screen), *sl = malloc(nrandom * sizeof *sl);
        double *st = malloc(nbest * 6 * sizeof *st), best = -INFINITY;
        int have = 0;
        for (int run = 1; run <= nruns; run++) {
            r_set_seed((uint32_t)(seed + run - 1));
            /* cbind(runif(n,-7,2), runif(n,2,4), runif(n,-7,2), runif(n,2,6)), column-major */
            const double lo[4] = {-7, 2, -7, 2}, hi[4] = {2, 4, 2, 6};
            for (int col = 0; col < 4; col++)
                for (int i = 0; i < nrandom; i++) screen[i + col * nrandom] = r_runif(lo[col], hi[col]);
            for (int i = 0; i < nrandom; i++) if (screen[i + nrandom] > screen[i + 3 * nrandom]) {
                double t0 = screen[i], t1 = screen[i + nrandom];
                screen[i] = screen[i + 2 * nrandom]; screen[i + nrandom] = screen[i + 3 * nrandom];
                screen[i + 2 * nrandom] = t0; screen[i + 3 * nrandom] = t1;
            }
            double nev = 0;
            if (sk_ab_fit_gradient(hx, hy, hd, seg, (int)nh, SK_AB_KALMAN, SK_AB_MATERN52, screen, nrandom, nbest,
                                   nthreads, 200, sl, st, &nev, &err)) {
                tool_err(TOOL, "AB fit: %s", err.msg); free(screen); free(sl); free(st); goto done;
            }
            nev_total += nev;
            /* which.max over the runs' starts in order: the first maximum, NAs skipped */
            for (int j = 0; j < nbest; j++) {
                double lp = st[j + 5 * nbest];
                if (!is_na(lp) && (!have || lp > best)) {
                    best = lp; have = 1;
                    for (int q = 0; q < 4; q++) fit[q] = st[j + (1 + q) * nbest];
                }
            }
        }
        free(screen); free(sl); free(st);
        if (!have) { tool_err(TOOL, "AB fit: every start failed"); goto done; }
        if (sk_ab_logq(hx, hy, hd, seg, (int)nh, SK_AB_KALMAN, SK_AB_MATERN52, fit, 1, 1, &fit_logp, &err)) {
            tool_err(TOOL, "AB fit logq: %s", err.msg); goto done;
        }
    }

    /* AB estimates at every row: infer_gp_kalman() */
    double *gmu = malloc(n * sizeof *gmu), *gsd = malloc(n * sizeof *gsd);
    for (size_t i = 0; i < n; i++) gmu[i] = gsd[i] = NA;
    if (nh > 0) {
        /* x = c(hsnp positions, sorted unique site positions not among them) */
        double *q = malloc(n * sizeof *q);
        size_t nq = 0;
        for (size_t i = 0; i < n; i++) {
            double p = (double)R[i].pos;
            /* hx is sorted (table order); binary search */
            long lo = 0, hi = nh;
            while (lo < hi) { long mid = (lo + hi) / 2; if (hx[mid] < p) lo = mid + 1; else hi = mid; }
            if (!(lo < nh && hx[lo] == p)) q[nq++] = p;
        }
        qsort(q, nq, sizeof *q, cmp_dbl);
        size_t nu = 0;
        for (size_t i = 0; i < nq; i++) if (nu == 0 || q[i] != q[nu - 1]) q[nu++] = q[i];
        long nx = nh + (long)nu;
        double *x = malloc(nx * sizeof *x), *y = malloc(nx * sizeof *y), *d = malloc(nx * sizeof *d);
        int *loo = malloc(nx * sizeof *loo), *sg = calloc(nx, sizeof *sg);
        long *ord = malloc(nx * sizeof *ord);
        for (long i = 0; i < nh; i++) { x[i] = hx[i]; y[i] = hy[i]; d[i] = hd[i]; loo[i] = 1; }
        for (size_t i = 0; i < nu; i++) { x[nh + i] = q[i]; y[nh + i] = 0; d[nh + i] = 0; loo[nh + i] = 0; }
        for (long i = 0; i < nx; i++) ord[i] = i;
        ord_key = x;
        qsort(ord, nx, sizeof *ord, cmp_ord);
        double *xs = malloc(nx * sizeof *xs), *ys = malloc(nx * sizeof *ys), *ds = malloc(nx * sizeof *ds);
        int *ls = malloc(nx * sizeof *ls);
        for (long i = 0; i < nx; i++) { xs[i] = x[ord[i]]; ys[i] = y[ord[i]]; ds[i] = d[ord[i]]; ls[i] = loo[ord[i]]; }
        sg[0] = 1;
        double *pr = malloc(nx * 2 * sizeof *pr);
        if (sk_ab_kalman_predict(xs, ys, ds, sg, (int)nx, SK_AB_MATERN52, fit, ls, pr, &err)) {
            tool_err(TOOL, "AB estimates: %s", err.msg); goto done;
        }
        for (size_t i = 0; i < n; i++) {   /* match(q, x): the first */
            double p = (double)R[i].pos;
            long lo = 0, hi = nx;
            while (lo < hi) { long mid = (lo + hi) / 2; if (xs[mid] < p) lo = mid + 1; else hi = mid; }
            gmu[i] = pr[lo]; gsd[i] = pr[lo + nx];
        }
        free(q); free(x); free(y); free(d); free(loo); free(sg); free(ord); free(xs); free(ys); free(ds); free(ls); free(pr);
    }

    /* mutation models: compute_pvs_and_betas(scalt, dp, match_ab(af, gp.mu), gp.sd) */
    double *mmu = malloc(n * sizeof *mmu), *pv = malloc(n * 5 * sizeof *pv);
    int *todo = malloc(n * sizeof *todo), *redo = calloc(n, sizeof *redo);
    for (size_t i = 0; i < n; i++) {
        /* ifelse(af < 1/2, -abs(gp.mu), abs(gp.mu)): NA when af or gp.mu is NA */
        mmu[i] = (is_na(af[i]) || is_na(gmu[i])) ? NA : (af[i] < 0.5 ? -fabs(gmu[i]) : fabs(gmu[i]));
        todo[i] = !is_na(dp[i]) && isfinite(mmu[i]) && isfinite(gsd[i]) && dp[i] >= 0 &&
                  R[i].scalt <= dp[i] && dp[i] < 2147483647.0;
        for (int j = 0; j < 5; j++) pv[i + j * n] = NA;
    }
    {
        double *alt = malloc(n * sizeof *alt);
        for (size_t i = 0; i < n; i++) alt[i] = R[i].scalt;
        if (sk_mut_model_pvs(alt, dp, mmu, gsd, todo, (int)n, gh128_x, gh128_w, GH128_N, nthreads, r_dbinom,
                             pv, redo, &err)) {
            tool_err(TOOL, "mutation models: %s", err.msg); free(alt); goto done;
        }
        free(alt);
    }
    long n_redo = 0;
    for (size_t i = 0; i < n; i++) if (todo[i] && redo[i]) {
        n_redo++;
        for (int j = 0; j < 5; j++) pv[i + j * n] = NA;
    }

    /* CIGAR scores, per muttype, null = training sites of that muttype */
    double *idx = malloc(n * sizeof *idx), *idy = malloc(n * sizeof *idy), *hsx = malloc(n * sizeof *hsx),
           *hsy = malloc(n * sizeof *hsy), *ids = malloc(n * sizeof *ids), *hss = malloc(n * sizeof *hss);
    double q_id[2] = {NA, NA}, q_hs[2] = {NA, NA};
    long nnull[2] = {0, 0};
    for (size_t i = 0; i < n; i++) {
        idy[i] = R[i].cig[1] / R[i].cig[4]; idx[i] = R[i].bcig[1] / R[i].bcig[4];
        hsy[i] = R[i].cig[2] / R[i].cig[4]; hsx[i] = R[i].bcig[2] / R[i].bcig[4];
        ids[i] = hss[i] = NA;
    }
    for (int t = 0; t < 2; t++) {
        long nt = 0, ns = 0;
        for (size_t i = 0; i < n; i++) if (R[i].snv == (t == 0)) { ns++; if (R[i].training) nt++; }
        double *xt = malloc((nt + 1) * sizeof *xt), *yt = malloc((nt + 1) * sizeof *yt);
        double *xs = malloc((ns + 1) * sizeof *xs), *ys = malloc((ns + 1) * sizeof *ys);
        double *d1 = malloc((ns + 1) * sizeof *d1), *d2 = malloc((ns + 1) * sizeof *d2), *sc = malloc((ns + 1) * sizeof *sc);
        size_t *map = malloc((ns + 1) * sizeof *map);
        double *nid = malloc((nt + 1) * sizeof *nid), *nhs = malloc((nt + 1) * sizeof *nhs);
        for (int which = 0; which < 2; which++) {
            const double *X = which == 0 ? idx : hsx, *Y = which == 0 ? idy : hsy;
            long a = 0, b = 0;
            for (size_t i = 0; i < n; i++) if (R[i].snv == (t == 0)) {
                if (R[i].training) { xt[a] = X[i]; yt[a] = Y[i]; a++; }
                xs[b] = X[i]; ys[b] = Y[i]; d1[b] = R[i].cig[4]; d2[b] = R[i].bcig[4]; map[b] = i; b++;
            }
            if (sk_cigar_emp_scores(xt, yt, nt, xs, ys, d1, d2, ns, 0, sc, &err)) {
                tool_err(TOOL, "CIGAR scores: %s", err.msg); goto done;
            }
            for (long k = 0; k < ns; k++) (which == 0 ? ids : hss)[map[k]] = sc[k];
        }
        long a = 0;
        for (size_t i = 0; i < n; i++) if (R[i].snv == (t == 0) && R[i].training) { nid[a] = ids[i]; nhs[a] = hss[i]; a++; }
        q_id[t] = r_quantile7(nid, nt, cigq);
        q_hs[t] = r_quantile7(nhs, nt, cigq);
        nnull[t] = nt;
        free(xt); free(yt); free(xs); free(ys); free(d1); free(d2); free(sc); free(map); free(nid); free(nhs);
    }

    /* output */
    if (!(out = bgzf_open(output, "w"))) { tool_err(TOOL, "cannot create %s", output); goto done; }
    const char *hdr = "#chr\tpos\tdbsnp\trefnt\taltnt\tmuttype\tsc.gt\tscref\tscalt\tsc.allele\tbulk.gt\tbref\tbalt\t"
        "balt.lowmq\tbulk.allele\tbulk.indel.near\tphased.gt\ttraining.site\tdp\taf\tbulk.dp\tbulk.af\tbulk.binom.prob\t"
        "ab\tgp.mu\tgp.sd\tabc.pv\tlysis.pv\tlysis.beta\tmda.pv\tmda.beta\t"
        "M.cigars\tID.cigars\tHS.cigars\tother.cigars\tdp.cigars\t"
        "M.cigars.bulk\tID.cigars.bulk\tHS.cigars.bulk\tother.cigars.bulk\tdp.cigars.bulk\tid.score\ths.score\t"
        "cigar.id.test\tcigar.hs.test\tlowmq.test\tdp.test\tabc.test\tmin.sc.alt.test\tmax.bulk.alt.test\t"
        "max.bulk.af.test\tmax.bulk.binom.prob.test\tdbsnp.test\tcsf.test\tmda.indel.artifact.test\tcandidate\n";
    if (bgzf_write(out, hdr, strlen(hdr)) < 0) goto werr;
    long n_cand = 0;
    for (size_t i = 0; i < n; i++) {
        row_t *r = &R[i];
        int t = r->snv ? 0 : 1;
        o.l = 0;
        ksprintf(&o, "%s\t%lld\t%s\t%s\t%s\t%s\t%s\t%.0f\t%.0f\t%d\t%s\t%.0f\t%.0f\t", r->chr, r->pos, r->dbsnp, r->ref,
                 r->alt, r->mt, r->scgt, r->scref, r->scalt, r->salle, r->bgt, r->bref, r->balt);
        if (is_na(r->blow)) kputs("NA", &o); else ksprintf(&o, "%.0f", r->blow);
        ksprintf(&o, "\t%d\t%d\t%s\t%s", r->balle, r->near, r->pgt, r->training ? "TRUE" : "FALSE");
        double vals[] = {dp[i], af[i], bdp[i], baf[i], bbin[i], is_na(gmu[i]) ? NA : 1 / (1 + exp(-gmu[i])), gmu[i], gsd[i],
                         pv[i], pv[i + n], pv[i + 2 * n], pv[i + 3 * n], pv[i + 4 * n],
                         r->cig[0], r->cig[1], r->cig[2], r->cig[3], r->cig[4],
                         r->bcig[0], r->bcig[1], r->bcig[2], r->bcig[3], r->bcig[4], ids[i], hss[i]};
        for (size_t k = 0; k < sizeof vals / sizeof *vals; k++) { kputc('\t', &o); put_num(&o, vals[k]); }
        int lowmq = is_na(r->blow) ? 1 : r->blow <= max_balt[t];
        int tests[13] = {
            l_ge(ids[i], q_id[t]), l_ge(hss[i], q_hs[t]), lowmq,
            l_and(l_ge(dp[i], min_dp[t]), l_ge(bdp[i], min_bdp[t])),
            l_gt(pv[i], 0.05), l_ge(r->scalt, min_alt[t]), l_le(r->balt, max_balt[t]),
            l_le(baf[i], 1.0),             /* max.bulk.af 1 (disabled), but NA where bulk.af is NA, as R */
            l_le(bbin[i], 1.0),
            (!keepdb ? strcmp(r->dbsnp, ".") == 0 : 1),
            1,                              /* csf.test: no panel */
            (strcmp(amp, "MDA") == 0 && !r->snv) ? -1 : 1,
            0};
        int phased = !(strcmp(r->pgt, "NA") == 0 || r->pgt[0] == '\0');
        int cand = !r->training && !phased && tests[9] == 1 && r->scalt >= 1 && r->balt <= max_balt[t] &&
                   bdp[i] >= min_bdp[t] && lowmq && strcmp(r->bgt, "0/0") == 0 && (r->snv || r->near <= max_balt[t]);
        tests[12] = cand;
        n_cand += cand;
        for (int k = 0; k < 13; k++) { kputc('\t', &o); kputs(lstr(tests[k]), &o); }
        kputc('\n', &o);
        if (bgzf_write(out, o.s, o.l) < 0) goto werr;
    }
    if (bgzf_close(out) < 0) { out = NULL; goto werr; }
    out = NULL;
    {
        tbx_conf_t conf = tbx_conf_vcf;
        conf.preset = TBX_GENERIC; conf.sc = 1; conf.bc = 2; conf.ec = 2; conf.meta_char = '#'; conf.line_skip = 0;
        if (tbx_index_build(output, 0, &conf) < 0) { tool_err(TOOL, "cannot index %s", output); goto done; }
    }
    {
        FILE *ff = fopen(fitout, "w");
        if (!ff) { tool_err(TOOL, "cannot create %s", fitout); goto done; }
        fprintf(ff, "chr\ta\tb\tc\td\tlogp\tkernel\tlikelihood\tmethod\tn.training.snps\tevaluations\t"
                    "snv.id.score.q\tsnv.hs.score.q\tindel.id.score.q\tindel.hs.score.q\tsnv.null.sites\tindel.null.sites\n");
        fprintf(ff, "%s", chrom);
        double fv[5] = {fit[0], fit[1], fit[2], fit[3], fit_logp};
        for (int k = 0; k < 5; k++) { fputc('\t', ff); fput_num(ff, fv[k]); }
        fprintf(ff, "\tmatern52\tkalman\tgradient_descent\t%ld\t%.0f", nh, nev_total);
        double qv[4] = {q_id[0], q_hs[0], q_id[1], q_hs[1]};
        for (int k = 0; k < 4; k++) { fputc('\t', ff); fput_num(ff, qv[k]); }
        fprintf(ff, "\t%ld\t%ld\n", nnull[0], nnull[1]);
        if (fclose(ff) != 0) { tool_err(TOOL, "cannot write %s", fitout); goto done; }
    }
    fprintf(stderr, "scantk hc-score: %s: %zu rows, %ld training SNVs, AB fit logp %.4f; %ld candidates; "
            "%ld mutation-model sites not finite (NA)\n", chrom, n, nh, fit_logp, n_cand, n_redo);
    ret = 0;
    goto done;

 werr:
    tool_err(TOOL, "cannot write %s", output);
 done:
    if (out) bgzf_close(out);
    if (fp) hts_close(fp);
    for (size_t i = 0; i < n; i++) {
        free(R[i].chr); free(R[i].dbsnp); free(R[i].ref); free(R[i].alt); free(R[i].mt);
        free(R[i].scgt); free(R[i].bgt); free(R[i].pgt);
    }
    free(R); free(cc.v); free(bc.v); free(buf); free(s.s); free(o.s);
    return ret;
}
