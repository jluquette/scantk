/* hc-score's computation (hc_score_core.h): pass 2 of rough calling on one chromosome's site table.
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
 * not a phased or training site, not in dbSNP (unless keepdb), >= 1 alt read in this cell
 * (2 may come from 2 cells), and the bulk shows no evidence: alt <= max-bulk-alt (MAPQ 60 and
 * MAPQ 1), depth >= min-bulk-dp, genotype 0/0, and for indels no bulk indel reads within the
 * hc-sites window. The cell-depth, CIGAR and AB tests are written but not required.
 *
 * No global state: the R random number generator and sort keys live in each call, so scantk
 * refine runs several chromosomes at once in one process.
 */
#define _POSIX_C_SOURCE 200809L
#define MATHLIB_STANDALONE
#include <Rmath.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include "scantk/scantk.h"
#include "gh128.h"
#include "hc_score_core.h"

void hc_score_opts_init(hc_score_opts *o, const char *chrom, const char *amp)
{
    memset(o, 0, sizeof *o);
    o->chrom = chrom; o->amp = amp;
    o->nthreads = 1; o->seed = 1; o->nrandom = 256; o->nbest = 5; o->nruns = 2;
    o->min_alt[0] = 2; o->min_alt[1] = 2; o->min_dp[0] = 6; o->min_dp[1] = 10;
    o->min_bdp[0] = 11; o->min_bdp[1] = 11; o->max_balt[0] = 0; o->max_balt[1] = 0;
    o->cigq = 0.05;
}

/* ---- R's default RNG: Mersenne-Twister with R's set.seed() scrambling (RNG.c), one per call ---- */
#define MT_N 624
#define MT_M 397
typedef struct { uint32_t dummy[MT_N + 1]; } rng_t;   /* dummy[0] holds mti, as R's dummy[] */

static void r_set_seed(rng_t *g, uint32_t seed)
{
    for (int j = 0; j < 50; j++) seed = (69069 * seed + 1);
    for (int j = 0; j < MT_N + 1; j++) {
        seed = (69069 * seed + 1);
        g->dummy[j] = seed;
    }
    g->dummy[0] = MT_N;   /* FixupSeeds: dummy[0] = mti = N */
}

static double mt_genrand(rng_t *g)
{
    static const uint32_t mag01[2] = {0x0, 0x9908b0df};
    uint32_t *mt = g->dummy + 1, y;
    int mti = (int)g->dummy[0];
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
    g->dummy[0] = (uint32_t)mti;
    return (double)y * 2.3283064365386963e-10;
}

static double r_unif_rand(rng_t *g)
{
    const double i2_32m1 = 2.328306437080797e-10;
    double v = mt_genrand(g);
    if (v <= 0.0) return 0.5 * i2_32m1;
    if (1.0 - v <= 0.0) return 1.0 - 0.5 * i2_32m1;
    return v;
}

static double r_runif(rng_t *g, double a, double b)
{
    double u;
    do u = r_unif_rand(g); while (u <= 0 || u >= 1);
    return a + (b - a) * u;
}

/* ---- small helpers ---- */
static double r_dbinom(double x, double n, double p, int give_log) { return dbinom(x, n, p, give_log); }

static int is_na(double v) { return isnan(v); }

static double cpu_now(void) { struct timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t); return t.tv_sec + t.tv_nsec * 1e-9; }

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

/* R's NA is a NaN whose low word is 1954; other NaNs (0/0) print as NaN, as R keeps them */
static int is_r_na(double v)
{
    if (!isnan(v)) return 0;
    uint64_t b; memcpy(&b, &v, sizeof b);
    return (uint32_t)b == 1954;
}
/* hex: exact C hex floats, for identity checks */
static void put_num(kstring_t *o, double v, int hex)
{
    if (isnan(v)) kputs(is_r_na(v) ? "NA" : "NaN", o);
    else ksprintf(o, hex ? "%a" : "%.17g", v);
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

/* the next line of buf[0..len) from *at, without its newline, copied into s; 0 at the end */
static int next_line(const char *buf, size_t len, size_t *at, kstring_t *s)
{
    if (*at >= len) return 0;
    const char *p = buf + *at, *e = memchr(p, '\n', len - *at);
    size_t l = e ? (size_t)(e - p) : len - *at;
    s->l = 0;
    kputsn(p, l, s);
    if (s->l && s->s[s->l - 1] == '\r') s->s[--s->l] = '\0';
    *at += l + (e != NULL);
    return 1;
}

static int split(char *p, char **f, int max)
{
    int k = 0;
    for (; k < max && p; k++) { f[k] = p; p = strchr(p, '\t'); if (p) *p++ = '\0'; }
    return k;
}

static int read_cigars(const char *buf, size_t len, const char *chrom, cigtab_t *t, char *err, size_t errlen)
{
    kstring_t s = {0};
    size_t at = 0;
    int ret = 0;
    while (next_line(buf, len, &at, &s)) {
        if (s.l == 0 || s.s[0] == '#') continue;
        char *f[7];
        if (split(s.s, f, 7) < 7) { snprintf(err, errlen, "CIGAR table: expected 7 columns (count-cigars output)"); ret = -1; break; }
        if (strcmp(f[0], chrom) != 0) continue;
        if (t->n == t->m) { t->m = t->m ? 2 * t->m : 4096; t->v = realloc(t->v, t->m * sizeof *t->v); }
        cigrow_t *c = &t->v[t->n++];
        c->pos = atoll(f[1]);
        for (int j = 0; j < 5; j++) c->v[j] = atof(f[2 + j]);
    }
    free(s.s);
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

/* stable order of x (R's order(method='radix') on doubles without NA): sort (key, index) pairs */
typedef struct { double k; long i; } keyidx_t;
static int cmp_keyidx(const void *a, const void *b)
{
    const keyidx_t *x = a, *y = b;
    if (x->k < y->k) return -1;
    if (x->k > y->k) return 1;
    return x->i < y->i ? -1 : x->i > y->i;
}

static void progress(const hc_score_opts *o, int stage, double frac)
{
    if (o->progress) o->progress(o->progress_ctx, stage, frac);
}

/* mutation models in slices of rows, for progress; sites are independent, so the results are
 * those of one call */
static int mut_models(const hc_score_opts *o, const double *alt, const double *dp, const double *mu,
                      const double *sd, const int *todo, size_t n, double *pv, int *redo, sk_err *e)
{
    size_t chunk = n / 200 > 2048 ? n / 200 : 2048;
    double *tmp = malloc(chunk * 5 * sizeof *tmp);
    if (!tmp) { snprintf(e->msg, sizeof e->msg, "out of memory"); return -1; }
    for (size_t s = 0; s < n; s += chunk) {
        size_t m = n - s < chunk ? n - s : chunk;
        int nt = o->live_threads ? __atomic_load_n(o->live_threads, __ATOMIC_RELAXED) : o->nthreads;
        if (sk_mut_model_pvs(alt + s, dp + s, mu + s, sd + s, todo + s, (int)m, gh128_x, gh128_w, GH128_N,
                             nt < 1 ? 1 : nt, r_dbinom, tmp, redo + s, e)) { free(tmp); return -1; }
        for (int j = 0; j < 5; j++) for (size_t i = 0; i < m; i++) if (todo[s + i]) pv[s + i + j * n] = tmp[i + j * m];
        progress(o, HCS_MUT_MODELS, (double)(s + m) / n);
    }
    free(tmp);
    return 0;
}

#define FAIL(...) do { snprintf(err, errlen, __VA_ARGS__); goto done; } while (0)

int hc_score_run(const hc_score_opts *o, const char *sites, size_t sites_len,
                 const char *cell_cigars, size_t cell_cigars_len,
                 const char *const *bulk_cigars, const size_t *bulk_cigars_len, int nbulk,
                 const char *out_path, char **fit_tsv, char **summary, double *stage_cpu,
                 char *err, size_t errlen)
{
    const double NA = sk_na_real();
    const char *chrom = o->chrom;
    const int nthreads = o->nthreads < 1 ? 1 : o->nthreads, nrandom = o->nrandom, nbest = o->nbest, nruns = o->nruns;
    const double *min_alt = o->min_alt, *min_dp = o->min_dp, *min_bdp = o->min_bdp, *max_balt = o->max_balt;
    int ret = -1;
    row_t *R = NULL; size_t n = 0, m = 0;
    cigtab_t cc = {0}, bc = {0};
    kstring_t s = {0}, o_ = {0}, fit_s = {0}, sum_s = {0};
    BGZF *out = NULL;
    sk_err e = {0};
    rng_t *rng = NULL;
    double *dp = NULL, *af = NULL, *bdp = NULL, *baf = NULL, *bbin = NULL, *hx = NULL, *hy = NULL, *hd = NULL;
    double *gmu = NULL, *gsd = NULL, *mmu = NULL, *pv = NULL, *alt = NULL;
    double *idx = NULL, *idy = NULL, *hsx = NULL, *hsy = NULL, *ids = NULL, *hss = NULL;
    int *seg = NULL, *todo = NULL, *redo = NULL;
    *fit_tsv = *summary = NULL;
    err[0] = '\0';

    double tc[6]; tc[0] = cpu_now();   /* stage CPU times of the process: load, AB fit, AB estimates, mutation models, CIGAR + output */
    progress(o, HCS_LOAD, 0);
    /* sites */
    {
        size_t at = 0;
        while (next_line(sites, sites_len, &at, &s)) {
            if (s.l == 0 || s.s[0] == '#') continue;
            char *f[18];
            if (split(s.s, f, 18) < 18) FAIL("site table: expected 18 columns (hc-sites output)");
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
    }
    if (n == 0) FAIL("site table has no rows for %s", chrom);

    /* CIGAR counts */
    if (read_cigars(cell_cigars, cell_cigars_len, chrom, &cc, err, errlen) < 0) goto done;
    for (int k = 0; k < nbulk; k++) if (read_cigars(bulk_cigars[k], bulk_cigars_len[k], chrom, &bc, err, errlen) < 0) goto done;
    qsort(cc.v, cc.n, sizeof *cc.v, cmp_cig);
    qsort(bc.v, bc.n, sizeof *bc.v, cmp_cig);
    for (size_t i = 0; i < n; i++) {
        const cigrow_t *a = find_cig(&cc, R[i].pos), *b = find_cig(&bc, R[i].pos);
        for (int j = 0; j < 5; j++) { R[i].cig[j] = a ? a->v[j] : NA; R[i].bcig[j] = b ? b->v[j] : NA; }
    }

    /* per-row basics */
    dp = calloc(n, sizeof *dp); af = calloc(n, sizeof *af);
    bdp = calloc(n, sizeof *bdp); baf = calloc(n, sizeof *baf); bbin = calloc(n, sizeof *bbin);
    for (size_t i = 0; i < n; i++) {
        dp[i] = R[i].scref + R[i].scalt;
        af[i] = R[i].scalt / dp[i];
        bdp[i] = R[i].bref + R[i].balt;
        baf[i] = R[i].balt / bdp[i];
        bbin[i] = pbinom(R[i].balt, bdp[i], 0.5, 1, 0);
    }

    tc[1] = cpu_now();
    progress(o, HCS_AB_FIT, 0);
    /* training hSNPs for the AB fit: training SNVs, in table order */
    long nh = 0;
    for (size_t i = 0; i < n; i++) if (R[i].training && R[i].snv) nh++;
    double fit[4] = {NA, NA, NA, NA}, fit_logp = NA, nev_total = 0;
    hx = malloc((nh + 1) * sizeof *hx); hy = malloc((nh + 1) * sizeof *hy); hd = malloc((nh + 1) * sizeof *hd);
    {
        long k = 0;
        for (size_t i = 0; i < n; i++) if (R[i].training && R[i].snv) {
            int zero_one = strcmp(R[i].pgt, "0|1") == 0;
            double h1 = zero_one ? R[i].scref : R[i].scalt, h2 = zero_one ? R[i].scalt : R[i].scref;
            hx[k] = (double)R[i].pos; hy[k] = h1; hd[k] = h1 + h2; k++;
        }
    }
    seg = calloc(nh + 1, sizeof *seg);
    seg[0] = 1;
    if (nh > 0) {
        rng = malloc(sizeof *rng);
        double *screen = malloc(nrandom * 4 * sizeof *screen), *sl = malloc(nrandom * sizeof *sl);
        double *st = malloc(nbest * 6 * sizeof *st), best = -INFINITY;
        int have = 0;
        for (int run = 1; run <= nruns; run++) {
            r_set_seed(rng, (uint32_t)(o->seed + run - 1));
            /* cbind(runif(n,-7,2), runif(n,2,4), runif(n,-7,2), runif(n,2,6)), column-major */
            const double lo[4] = {-7, 2, -7, 2}, hi[4] = {2, 4, 2, 6};
            for (int col = 0; col < 4; col++)
                for (int i = 0; i < nrandom; i++) screen[i + col * nrandom] = r_runif(rng, lo[col], hi[col]);
            for (int i = 0; i < nrandom; i++) if (screen[i + nrandom] > screen[i + 3 * nrandom]) {
                double t0 = screen[i], t1 = screen[i + nrandom];
                screen[i] = screen[i + 2 * nrandom]; screen[i + nrandom] = screen[i + 3 * nrandom];
                screen[i + 2 * nrandom] = t0; screen[i + 3 * nrandom] = t1;
            }
            double nev = 0;
            if (sk_ab_fit_gradient(hx, hy, hd, seg, (int)nh, SK_AB_KALMAN, SK_AB_MATERN52, screen, nrandom, nbest,
                                   nthreads, 200, sl, st, &nev, &e)) {
                free(screen); free(sl); free(st); FAIL("AB fit: %s", e.msg);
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
            progress(o, HCS_AB_FIT, (double)run / nruns);
        }
        free(screen); free(sl); free(st);
        if (!have) FAIL("AB fit: every start failed");
        if (sk_ab_logq(hx, hy, hd, seg, (int)nh, SK_AB_KALMAN, SK_AB_MATERN52, fit, 1, 1, &fit_logp, &e))
            FAIL("AB fit logq: %s", e.msg);
    }

    tc[2] = cpu_now();
    progress(o, HCS_AB_ESTIMATES, 0);
    /* AB estimates at every row: infer_gp_kalman() */
    gmu = malloc(n * sizeof *gmu); gsd = malloc(n * sizeof *gsd);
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
        keyidx_t *ord = malloc(nx * sizeof *ord);
        for (long i = 0; i < nh; i++) { x[i] = hx[i]; y[i] = hy[i]; d[i] = hd[i]; loo[i] = 1; }
        for (size_t i = 0; i < nu; i++) { x[nh + i] = q[i]; y[nh + i] = 0; d[nh + i] = 0; loo[nh + i] = 0; }
        for (long i = 0; i < nx; i++) { ord[i].k = x[i]; ord[i].i = i; }
        qsort(ord, nx, sizeof *ord, cmp_keyidx);
        double *xs = malloc(nx * sizeof *xs), *ys = malloc(nx * sizeof *ys), *ds = malloc(nx * sizeof *ds);
        int *ls = malloc(nx * sizeof *ls);
        for (long i = 0; i < nx; i++) { long j = ord[i].i; xs[i] = x[j]; ys[i] = y[j]; ds[i] = d[j]; ls[i] = loo[j]; }
        sg[0] = 1;
        double *pr = malloc(nx * 2 * sizeof *pr);
        int bad = sk_ab_kalman_predict(xs, ys, ds, sg, (int)nx, SK_AB_MATERN52, fit, ls, pr, &e);
        if (!bad) for (size_t i = 0; i < n; i++) {   /* match(q, x): the first */
            double p = (double)R[i].pos;
            long lo = 0, hi = nx;
            while (lo < hi) { long mid = (lo + hi) / 2; if (xs[mid] < p) lo = mid + 1; else hi = mid; }
            gmu[i] = pr[lo]; gsd[i] = pr[lo + nx];
        }
        free(q); free(x); free(y); free(d); free(loo); free(sg); free(ord); free(xs); free(ys); free(ds); free(ls); free(pr);
        if (bad) FAIL("AB estimates: %s", e.msg);
    }

    tc[3] = cpu_now();
    progress(o, HCS_MUT_MODELS, 0);
    /* mutation models: compute_pvs_and_betas(scalt, dp, match_ab(af, gp.mu), gp.sd) */
    mmu = malloc(n * sizeof *mmu); pv = malloc(n * 5 * sizeof *pv);
    todo = malloc(n * sizeof *todo); redo = calloc(n, sizeof *redo);
    for (size_t i = 0; i < n; i++) {
        /* ifelse(af < 1/2, -abs(gp.mu), abs(gp.mu)): NA when af or gp.mu is NA */
        mmu[i] = (is_na(af[i]) || is_na(gmu[i])) ? NA : (af[i] < 0.5 ? -fabs(gmu[i]) : fabs(gmu[i]));
        todo[i] = !is_na(dp[i]) && isfinite(mmu[i]) && isfinite(gsd[i]) && dp[i] >= 0 &&
                  R[i].scalt <= dp[i] && dp[i] < 2147483647.0;
        for (int j = 0; j < 5; j++) pv[i + j * n] = NA;
    }
    alt = malloc(n * sizeof *alt);
    for (size_t i = 0; i < n; i++) alt[i] = R[i].scalt;
    if (mut_models(o, alt, dp, mmu, gsd, todo, n, pv, redo, &e)) FAIL("mutation models: %s", e.msg);
    long n_redo = 0;
    for (size_t i = 0; i < n; i++) if (todo[i] && redo[i]) {
        n_redo++;
        for (int j = 0; j < 5; j++) pv[i + j * n] = NA;
    }

    tc[4] = cpu_now();
    progress(o, HCS_OUTPUT, 0);
    /* CIGAR scores, per muttype, null = training sites of that muttype */
    idx = malloc(n * sizeof *idx); idy = malloc(n * sizeof *idy); hsx = malloc(n * sizeof *hsx);
    hsy = malloc(n * sizeof *hsy); ids = malloc(n * sizeof *ids); hss = malloc(n * sizeof *hss);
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
        int bad = 0;
        for (int which = 0; which < 2 && !bad; which++) {
            const double *X = which == 0 ? idx : hsx, *Y = which == 0 ? idy : hsy;
            long a = 0, b = 0;
            for (size_t i = 0; i < n; i++) if (R[i].snv == (t == 0)) {
                if (R[i].training) { xt[a] = X[i]; yt[a] = Y[i]; a++; }
                xs[b] = X[i]; ys[b] = Y[i]; d1[b] = R[i].cig[4]; d2[b] = R[i].bcig[4]; map[b] = i; b++;
            }
            if (sk_cigar_emp_scores(xt, yt, nt, xs, ys, d1, d2, ns, 0, sc, &e)) { bad = 1; break; }
            for (long k = 0; k < ns; k++) (which == 0 ? ids : hss)[map[k]] = sc[k];
        }
        if (!bad) {
            long a = 0;
            for (size_t i = 0; i < n; i++) if (R[i].snv == (t == 0) && R[i].training) { nid[a] = ids[i]; nhs[a] = hss[i]; a++; }
            q_id[t] = r_quantile7(nid, nt, o->cigq);
            q_hs[t] = r_quantile7(nhs, nt, o->cigq);
            nnull[t] = nt;
        }
        free(xt); free(yt); free(xs); free(ys); free(d1); free(d2); free(sc); free(map); free(nid); free(nhs);
        if (bad) FAIL("CIGAR scores: %s", e.msg);
    }

    /* output */
    if (!(out = bgzf_open(out_path, "w"))) FAIL("cannot create %s", out_path);
    const char *hdr = "#chr\tpos\tdbsnp\trefnt\taltnt\tmuttype\tsc.gt\tscref\tscalt\tsc.allele\tbulk.gt\tbref\tbalt\t"
        "balt.lowmq\tbulk.allele\tbulk.indel.near\tphased.gt\ttraining.site\tdp\taf\tbulk.dp\tbulk.af\tbulk.binom.prob\t"
        "ab\tgp.mu\tgp.sd\tabc.pv\tlysis.pv\tlysis.beta\tmda.pv\tmda.beta\t"
        "M.cigars\tID.cigars\tHS.cigars\tother.cigars\tdp.cigars\t"
        "M.cigars.bulk\tID.cigars.bulk\tHS.cigars.bulk\tother.cigars.bulk\tdp.cigars.bulk\tid.score\ths.score\t"
        "cigar.id.test\tcigar.hs.test\tlowmq.test\tdp.test\tabc.test\tmin.sc.alt.test\tmax.bulk.alt.test\t"
        "max.bulk.af.test\tmax.bulk.binom.prob.test\tdbsnp.test\tcsf.test\tmda.indel.artifact.test\tcandidate\n";
    if (bgzf_write(out, hdr, strlen(hdr)) < 0) FAIL("cannot write %s", out_path);
    long n_cand = 0;
    const int mda = strcmp(o->amp, "MDA") == 0;
    for (size_t i = 0; i < n; i++) {
        row_t *r = &R[i];
        int t = r->snv ? 0 : 1;
        o_.l = 0;
        ksprintf(&o_, "%s\t%lld\t%s\t%s\t%s\t%s\t%s\t%.0f\t%.0f\t%d\t%s\t%.0f\t%.0f\t", r->chr, r->pos, r->dbsnp, r->ref,
                 r->alt, r->mt, r->scgt, r->scref, r->scalt, r->salle, r->bgt, r->bref, r->balt);
        if (is_na(r->blow)) kputs("NA", &o_); else ksprintf(&o_, "%.0f", r->blow);
        ksprintf(&o_, "\t%d\t%d\t%s\t%s", r->balle, r->near, r->pgt, r->training ? "TRUE" : "FALSE");
        double vals[] = {dp[i], af[i], bdp[i], baf[i], bbin[i], is_na(gmu[i]) ? NA : 1 / (1 + exp(-gmu[i])), gmu[i], gsd[i],
                         pv[i], pv[i + n], pv[i + 2 * n], pv[i + 3 * n], pv[i + 4 * n],
                         r->cig[0], r->cig[1], r->cig[2], r->cig[3], r->cig[4],
                         r->bcig[0], r->bcig[1], r->bcig[2], r->bcig[3], r->bcig[4], ids[i], hss[i]};
        for (size_t k = 0; k < sizeof vals / sizeof *vals; k++) { kputc('\t', &o_); put_num(&o_, vals[k], o->hex); }
        int lowmq = is_na(r->blow) ? 1 : r->blow <= max_balt[t];
        int tests[13] = {
            l_ge(ids[i], q_id[t]), l_ge(hss[i], q_hs[t]), lowmq,
            l_and(l_ge(dp[i], min_dp[t]), l_ge(bdp[i], min_bdp[t])),
            l_gt(pv[i], 0.05), l_ge(r->scalt, min_alt[t]), l_le(r->balt, max_balt[t]),
            l_le(baf[i], 1.0),             /* max.bulk.af 1 (disabled), but NA where bulk.af is NA, as R */
            l_le(bbin[i], 1.0),
            (!o->keepdb ? strcmp(r->dbsnp, ".") == 0 : 1),
            1,                              /* csf.test: no panel */
            (mda && !r->snv) ? -1 : 1,
            0};
        int phased = !(strcmp(r->pgt, "NA") == 0 || r->pgt[0] == '\0');
        int cand = !r->training && !phased && tests[9] == 1 && r->scalt >= 1 && r->balt <= max_balt[t] &&
                   bdp[i] >= min_bdp[t] && lowmq && strcmp(r->bgt, "0/0") == 0 && (r->snv || r->near <= max_balt[t]);
        tests[12] = cand;
        n_cand += cand;
        for (int k = 0; k < 13; k++) { kputc('\t', &o_); kputs(lstr(tests[k]), &o_); }
        kputc('\n', &o_);
        if (bgzf_write(out, o_.s, o_.l) < 0) FAIL("cannot write %s", out_path);
    }
    {
        BGZF *b = out; out = NULL;
        if (bgzf_close(b) < 0) FAIL("cannot write %s", out_path);
    }
    {
        tbx_conf_t conf = tbx_conf_vcf;
        conf.preset = TBX_GENERIC; conf.sc = 1; conf.bc = 2; conf.ec = 2; conf.meta_char = '#'; conf.line_skip = 0;
        if (tbx_index_build(out_path, 0, &conf) < 0) FAIL("cannot index %s", out_path);
    }
    kputs("chr\ta\tb\tc\td\tlogp\tkernel\tlikelihood\tmethod\tn.training.snps\tevaluations\t"
          "snv.id.score.q\tsnv.hs.score.q\tindel.id.score.q\tindel.hs.score.q\tsnv.null.sites\tindel.null.sites\n", &fit_s);
    kputs(chrom, &fit_s);
    {
        double fv[5] = {fit[0], fit[1], fit[2], fit[3], fit_logp};
        for (int k = 0; k < 5; k++) { kputc('\t', &fit_s); put_num(&fit_s, fv[k], o->hex); }
        ksprintf(&fit_s, "\tmatern52\tkalman\tgradient_descent\t%ld\t%.0f", nh, nev_total);
        double qv[4] = {q_id[0], q_hs[0], q_id[1], q_hs[1]};
        for (int k = 0; k < 4; k++) { kputc('\t', &fit_s); put_num(&fit_s, qv[k], o->hex); }
        ksprintf(&fit_s, "\t%ld\t%ld\n", nnull[0], nnull[1]);
    }
    tc[5] = cpu_now();
    ksprintf(&sum_s, "%s: %zu rows, %ld training SNVs, AB fit logp %.4f (%.0f evaluations); %ld candidates; "
             "%ld mutation-model sites not finite (NA)", chrom, n, nh, fit_logp, nev_total, n_cand, n_redo);
    if (stage_cpu) for (int k = 0; k < 5; k++) stage_cpu[k] = tc[k + 1] - tc[k];
    *fit_tsv = fit_s.s; fit_s.s = NULL;
    *summary = sum_s.s; sum_s.s = NULL;
    progress(o, HCS_DONE, 1);
    ret = 0;

 done:
    if (out) bgzf_close(out);
    for (size_t i = 0; i < n; i++) {
        free(R[i].chr); free(R[i].dbsnp); free(R[i].ref); free(R[i].alt); free(R[i].mt);
        free(R[i].scgt); free(R[i].bgt); free(R[i].pgt);
    }
    free(R); free(cc.v); free(bc.v); free(s.s); free(o_.s); free(fit_s.s); free(sum_s.s); free(rng);
    free(dp); free(af); free(bdp); free(baf); free(bbin); free(hx); free(hy); free(hd); free(seg);
    free(gmu); free(gsd); free(mmu); free(pv); free(alt); free(todo); free(redo);
    free(idx); free(idy); free(hsx); free(hsy); free(ids); free(hss);
    return ret;
}
