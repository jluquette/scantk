/* scantk pack's background tables (see pack_bg.h). */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include "pack_bg.h"
#include "tools.h"

#define NCTX 32
#define NMQ 2
#define ND 349            /* depth bins */
#define NN 21             /* <NON_REF> read bins */
#define NA 251            /* alt read bins */
#define CHUNK 1000000     /* reference cache */

static size_t noise_cells(void) { return (size_t)NCTX * NMQ * ND * NN; }
static size_t germ_cells(void) { return (size_t)2 * 2 * ND * NA; }

static int dbin(int d)
{
    if (d < 250) return d;
    if (d < 300) return 250;
    int k = 251 + (d - 300) / 100;
    return k > ND - 1 ? ND - 1 : k;
}

static void dlabel(int b, char *buf, size_t n)
{
    if (b < 250) snprintf(buf, n, "%d", b);
    else if (b == 250) snprintf(buf, n, "250-299");
    else if (b < ND - 1) snprintf(buf, n, "%d-%d", 300 + (b - 251) * 100, 399 + (b - 251) * 100);
    else snprintf(buf, n, "10000+");
}

static int base_ix(char c)
{
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; }
}

/* Trinucleotide (a, m, b) to 0..31, collapsed to a C or T middle; -1 if not ACGT. */
static int ctx_ix(char a, char m, char b)
{
    int x = base_ix(a), y = base_ix(m), z = base_ix(b);
    if (x < 0 || y < 0 || z < 0) return -1;
    if (y == 0 || y == 2) { int t = 3 - z; z = 3 - x; x = t; y = 3 - y; }   /* reverse complement */
    return x * 8 + (y == 3) * 4 + z;
}

static void ctx_label(int i, char *buf)
{
    static const char B[4] = {'A', 'C', 'G', 'T'};
    buf[0] = B[i / 8]; buf[1] = (i / 4) % 2 ? 'T' : 'C'; buf[2] = B[i % 4]; buf[3] = 0;
}

static int site_cmp(const void *a, const void *b)
{
    const bsite_t *x = a, *y = b;
    if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
    int c = strcmp(x->ref, y->ref);
    return c ? c : strcmp(x->alt, y->alt);
}

static int ll_cmp(const void *a, const void *b)
{
    const long long *x = a, *y = b;
    return x[0] < y[0] ? -1 : x[0] > y[0];
}

int bg_load_bulk(const char *tool, char **bulks, int nb, const char *chrom, bsites_t *S)
{
    memset(S, 0, sizeof *S);
    size_t m = 0;
    kstring_t url = {0}, line = {0};
    int ret = 0;
    for (int i = 0; i < nb && ret == 0; i++) {
        url.l = 0;
        ksprintf(&url, "crev:%s!/bulk/%s.genotyped.vcf.gz##idx##crev:%s!/bulk/%s.genotyped.vcf.gz.tbi", bulks[i], chrom, bulks[i], chrom);
        htsFile *fp = hts_open(url.s, "r");
        tbx_t *tbx = fp ? tbx_index_load(url.s) : NULL;
        if (!tbx) {
            tool_err(tool, "%s has no bulk/%s.genotyped.vcf.gz (scantk hcpileup --is-bulk writes it for each contig)", bulks[i], chrom);
            if (fp) hts_close(fp);
            ret = -1; break;
        }
        hts_itr_t *itr = tbx_itr_querys(tbx, chrom);
        while (ret == 0 && itr && tbx_itr_next(fp, tbx, itr, &line) >= 0) {
            char *f[10]; int nf = 0;
            for (char *p = line.s; p && nf < 10; ) { f[nf++] = p; p = strchr(p, '\t'); if (p) *p++ = 0; }
            if (nf < 10) continue;
            char *gt = f[9], *c = strchr(gt, ':');
            if (c) *c = 0;
            int a1 = -1, a2 = -1;
            char *e;
            if (*gt != '.') { a1 = (int)strtol(gt, &e, 10); if (*e == '/' || *e == '|') a2 = e[1] == '.' ? -1 : (int)strtol(e + 1, NULL, 10); }
            if (a1 <= 0 && a2 <= 0) continue;
            char *alts[MAX_ALT]; int na = 0;
            for (char *p = f[4]; p && na < MAX_ALT; ) { alts[na++] = p; p = strchr(p, ','); if (p) *p++ = 0; }
            for (int q = 0; q < 2; q++) {
                int a = q ? a2 : a1;
                if (a <= 0 || a > na || (q && a == a1)) continue;
                const char *alt = alts[a - 1];
                if (*alt == '*' || *alt == '<') continue;
                if (S->n == m) { m = m ? 2 * m : 65536; S->v = realloc(S->v, m * sizeof *S->v); if (!S->v) { tool_err(tool, "out of memory"); ret = -1; break; } }
                bsite_t *s = &S->v[S->n++];
                s->pos = strtoll(f[1], NULL, 10);
                s->end = s->pos + (long long)strlen(f[3]) - 1;
                s->ref = strdup(f[3]); s->alt = strdup(alt);
                s->het = !(a1 == a2);
            }
        }
        if (itr) hts_itr_destroy(itr);
        tbx_destroy(tbx); hts_close(fp);
    }
    free(url.s); free(line.s);
    if (ret < 0) { bg_free_sites(S); return -1; }
    qsort(S->v, S->n, sizeof *S->v, site_cmp);
    size_t k = 0;   /* the same site from two bulks: keep one */
    for (size_t i = 0; i < S->n; i++) {
        if (k && site_cmp(&S->v[k - 1], &S->v[i]) == 0) { free(S->v[i].ref); free(S->v[i].alt); continue; }
        S->v[k++] = S->v[i];
    }
    S->n = k;
    /* exclusion windows, merged */
    long long *w = malloc((S->n ? S->n : 1) * 2 * sizeof *w);
    for (size_t i = 0; i < S->n; i++) { w[2 * i] = S->v[i].pos - BG_EXCLUDE_BP; w[2 * i + 1] = S->v[i].end + BG_EXCLUDE_BP; }
    qsort(w, S->n, 2 * sizeof *w, ll_cmp);
    size_t nw = 0;
    for (size_t i = 0; i < S->n; i++) {
        if (nw && w[2 * i] <= w[2 * (nw - 1) + 1] + 1) { if (w[2 * i + 1] > w[2 * (nw - 1) + 1]) w[2 * (nw - 1) + 1] = w[2 * i + 1]; }
        else { w[2 * nw] = w[2 * i]; w[2 * nw + 1] = w[2 * i + 1]; nw++; }
    }
    S->win = w; S->nwin = nw;
    return 0;
}

void bg_free_sites(bsites_t *S)
{
    for (size_t i = 0; i < S->n; i++) { free(S->v[i].ref); free(S->v[i].alt); }
    free(S->v); free(S->win);
    memset(S, 0, sizeof *S);
}

int bg_acc_init(bgacc_t *a)
{
    memset(a, 0, sizeof *a);
    a->noise = calloc(noise_cells(), sizeof *a->noise);
    a->germ = calloc(germ_cells(), sizeof *a->germ);
    return a->noise && a->germ ? 0 : -1;
}

void bg_acc_add(bgacc_t *d, const bgacc_t *s)
{
    for (size_t i = 0; i < noise_cells(); i++) d->noise[i] += s->noise[i];
    for (size_t i = 0; i < germ_cells(); i++) d->germ[i] += s->germ[i];
    d->n_block += s->n_block; d->n_excluded += s->n_excluded; d->n_noctx += s->n_noctx;
    d->n_germ += s->n_germ; d->n_germ_unresolved += s->n_germ_unresolved; d->n_bulk_sites += s->n_bulk_sites;
}

void bg_acc_free(bgacc_t *a) { free(a->noise); free(a->germ); memset(a, 0, sizeof *a); }

void bg_scan_free(bgscan_t *s) { free(s->seq); bg_free_sites(&s->S); if (s->fai) fai_destroy(s->fai); memset(s, 0, sizeof *s); }

/* Reference base at 1-based pos, or 'N'. */
static char ref_at(bgscan_t *s, long long pos)
{
    long long i = pos - 1;
    if (i < 0) return 'N';
    if (!s->seq || i < s->sb || i >= s->se) {
        free(s->seq);
        s->sb = i > 1 ? i - 1 : 0;
        s->seq = ref_seq(s->fai, s->chrom, s->sb, s->sb + CHUNK - 1);
        s->se = s->seq ? s->sb + (long long)strlen(s->seq) : s->sb;
        if (i >= s->se) return 'N';
    }
    return s->seq[i - s->sb];
}

static void trimmed(const char *r, const char *a, size_t *lr, size_t *la)
{
    size_t x = strlen(r), y = strlen(a);
    while (x > 1 && y > 1 && r[x - 1] == a[y - 1]) { x--; y--; }
    *lr = x; *la = y;
}

static int same_allele(const char *r1, const char *a1, const char *r2, const char *a2)
{
    size_t x1, y1, x2, y2;
    trimmed(r1, a1, &x1, &y1); trimmed(r2, a2, &x2, &y2);
    return x1 == x2 && y1 == y2 && strncmp(r1, r2, x1) == 0 && strncmp(a1, a2, y1) == 0;
}

int bg_record(bgscan_t *s, bgacc_t *a, rec_t *x)
{
    long long pos = x->pos;
    int block = x->n_alt == 1 && x->nonref == 0;
    /* germline: the bulk's sites at this position */
    while (s->gi < s->S.n && s->S.v[s->gi].pos < pos) s->gi++;
    for (; s->gi < s->S.n && s->S.v[s->gi].pos == pos; s->gi++) {
        bsite_t *b = &s->S.v[s->gi];
        int alt = -1;
        for (int i = 0; i < x->n_alt; i++)
            if (i != x->nonref && same_allele(x->f[3], x->alt[i], b->ref, b->alt)) { alt = i + 1 < x->ad_n ? x->ad[i + 1] : -1; break; }
        if (alt < 0 && x->nonref >= 0 && x->nonref + 1 < x->ad_n && x->ad[x->nonref + 1] == 0) alt = 0;
        if (alt < 0 || x->dp < 0) { a->n_germ_unresolved++; continue; }
        size_t lr, la; trimmed(b->ref, b->alt, &lr, &la);
        int mt = (lr == 1 && la == 1) ? 0 : 1;
        size_t ix = (((size_t)mt * 2 + (b->het ? 0 : 1)) * ND + (size_t)dbin(x->dp)) * NA + (size_t)(alt < NA - 1 ? alt : NA - 1);
        a->germ[ix]++; a->n_germ++;
    }
    if (!block) return 0;
    /* noise */
    a->n_block++;
    while (s->wi < s->S.nwin && s->S.win[2 * s->wi + 1] < pos) s->wi++;
    if (s->wi < s->S.nwin && s->S.win[2 * s->wi] <= pos) { a->n_excluded++; return 0; }
    int c = ctx_ix(ref_at(s, pos - 1), ref_at(s, pos), ref_at(s, pos + 1));
    if (c < 0) { a->n_noctx++; return 0; }
    int dp[2] = {x->dp, x->dp1};
    int nr[2] = {x->ad_n >= 2 ? x->ad[1] : -1, x->ad1_n >= 2 ? x->ad1[1] : -1};
    for (int q = 0; q < NMQ; q++) {
        if (dp[q] < 0 || nr[q] < 0) continue;
        size_t ix = (((size_t)c * NMQ + (size_t)q) * ND + (size_t)dbin(dp[q])) * NN + (size_t)(nr[q] < NN - 1 ? nr[q] : NN - 1);
        a->noise[ix]++;
    }
    return 0;
}

int bg_write(const char *tool, const bgacc_t *a, const char *noise_path, const char *germ_path)
{
    kstring_t o = {0};
    char cl[4], dl[32];
    BGZF *fp = bgzf_open(noise_path, "w");
    if (!fp) { tool_err(tool, "cannot create %s", noise_path); return -1; }
    kputs("#context\tmapq\tdepth\tnonref\tpositions\n", &o);
    for (int c = 0; c < NCTX; c++)
        for (int q = 0; q < NMQ; q++)
            for (int d = 0; d < ND; d++)
                for (int n = 0; n < NN; n++) {
                    uint64_t v = a->noise[(((size_t)c * NMQ + q) * ND + d) * NN + n];
                    if (!v) continue;
                    ctx_label(c, cl); dlabel(d, dl, sizeof dl);
                    if (n < NN - 1) ksprintf(&o, "%s\t%d\t%s\t%d\t%llu\n", cl, q ? 1 : 60, dl, n, (unsigned long long)v);
                    else ksprintf(&o, "%s\t%d\t%s\t%d+\t%llu\n", cl, q ? 1 : 60, dl, NN - 1, (unsigned long long)v);
                    if (o.l > 1 << 20) { if (bgzf_write(fp, o.s, o.l) < 0) goto werr; o.l = 0; }
                }
    if (bgzf_write(fp, o.s, o.l) < 0) goto werr;
    if (bgzf_close(fp) < 0) { fp = NULL; goto werr; }
    fp = NULL;
    if (germ_path) {
        static const char *MT[2] = {"snv", "indel"}, *GT[2] = {"het", "homalt"};
        if (!(fp = bgzf_open(germ_path, "w"))) { tool_err(tool, "cannot create %s", germ_path); free(o.s); return -1; }
        o.l = 0;
        kputs("#muttype\tbulk_gt\tdepth\talt\tsites\n", &o);
        for (int mt = 0; mt < 2; mt++)
            for (int g = 0; g < 2; g++)
                for (int d = 0; d < ND; d++)
                    for (int n = 0; n < NA; n++) {
                        uint64_t v = a->germ[(((size_t)mt * 2 + g) * ND + d) * NA + n];
                        if (!v) continue;
                        dlabel(d, dl, sizeof dl);
                        if (n < NA - 1) ksprintf(&o, "%s\t%s\t%s\t%d\t%llu\n", MT[mt], GT[g], dl, n, (unsigned long long)v);
                        else ksprintf(&o, "%s\t%s\t%s\t%d+\t%llu\n", MT[mt], GT[g], dl, NA - 1, (unsigned long long)v);
                    }
        if (bgzf_write(fp, o.s, o.l) < 0) goto werr;
        if (bgzf_close(fp) < 0) { fp = NULL; goto werr; }
    }
    free(o.s);
    return 0;
 werr:
    tool_err(tool, "cannot write the background tables");
    if (fp) bgzf_close(fp);
    free(o.s);
    return -1;
}
