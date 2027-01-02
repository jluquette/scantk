/* scantk hcpileup: pack's scan of the hc's GVCF lines as the hc writes them (pack_scan.h). */
#define _POSIX_C_SOURCE 200809L
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/faidx.h>
#include <htslib/kstring.h>

#include "pack_scan.h"
#include "tools.h"

pk_scan_t *pack_prescanned = NULL;
int pack_gvcfs_from_hc = 0;
int pack_gvcfs_in_crev = 0;
int pack_bulk_genotyped = 0;

/* one contig: its positions to pile up, compact; the sites of the bulks (while its units are scanned) */
typedef struct {
    char *name;
    uint8_t *b; size_t nb, mb;          /* per position: varint (delta << 4 | base << 1 | has_pv), [raw base] */
    char **pv; size_t npv, mpv;         /* the call alleles at pos-1 ("REF\tALTS"), in position order */
    size_t ntrig;
    long long first, last, lastpos;     /* coverage; lastpos: the last position to pile up (for the delta) */
    char *carry;                        /* the last committed record's alleles if it was a call, else NULL */
    bsites_t S; int loaded, freed;
    long long n_bulk_sites;
} contig_t;

typedef struct { long long pos; char refb; char *pv; } utrig_t;

struct pk_scan {
    const char *tool; char *ref; char **bulks; int nbulk, pmin;
    pthread_mutex_t mu;
    contig_t *c; int nc, mc;
    int cur;                            /* the contig of the last commit */
    bgacc_t **acc; int nacc, macc;      /* every counting table */
    bgacc_t **freeacc; int nfree;
    pthread_key_t fai_key;
    int check;                          /* SCANTK_PK_CHECK: also parse every line the general way and compare */
};

struct pk_unit {
    pk_scan_t *s;
    bgacc_t *acc;
    int ci;                             /* contig index, -1 before the first line */
    bgscan_t bs;
    rec_t r, r2;
    long long first, last, expect;
    long long prevpos; kstring_t prev;
    utrig_t *t; size_t nt, mt;
    int first_open;                     /* the first record had no predecessor in the unit (its pv is the carry's) */
    char *tail;                         /* the last record's alleles if it was a call */
    int done;
};

static void fai_free(void *p) { if (p) fai_destroy((faidx_t *)p); }

pk_scan_t *pk_scan_new(const char *tool, const char *ref, char **bulks, int nbulk, int pmin, int nacc)
{
    pk_scan_t *s = calloc(1, sizeof *s);
    if (!s) return NULL;
    s->tool = tool; s->ref = strdup(ref); s->nbulk = nbulk; s->pmin = pmin; s->cur = -1;
    s->bulks = nbulk ? calloc((size_t)nbulk, sizeof *s->bulks) : NULL;
    for (int i = 0; i < nbulk; i++) s->bulks[i] = strdup(bulks[i]);
    pthread_mutex_init(&s->mu, NULL);
    if (pthread_key_create(&s->fai_key, fai_free) != 0) { free(s); return NULL; }
    const char *e = getenv("SCANTK_PK_CHECK");
    s->check = e && *e && strcmp(e, "0") != 0;
    if (nacc > 0) {
        s->macc = nacc < 16 ? 16 : nacc;
        s->acc = calloc((size_t)s->macc, sizeof *s->acc);
        s->freeacc = calloc((size_t)s->macc, sizeof *s->freeacc);
        if (!s->acc || !s->freeacc) { pk_scan_free(s); return NULL; }
        for (int i = 0; i < nacc; i++) {
            bgacc_t *a = malloc(sizeof *a);
            if (!a || bg_acc_init(a) < 0) { if (a) { bg_acc_free(a); free(a); } pk_scan_free(s); return NULL; }
            s->acc[s->nacc++] = a; s->freeacc[s->nfree++] = a;
        }
    }
    return s;
}

static void contig_free(contig_t *c)
{
    free(c->name); free(c->b); free(c->carry);
    for (size_t i = 0; i < c->npv; i++) free(c->pv[i]);
    free(c->pv);
    if (c->loaded && !c->freed) bg_free_sites(&c->S);
}

void pk_scan_free(pk_scan_t *s)
{
    if (!s) return;
    for (int i = 0; i < s->nc; i++) contig_free(&s->c[i]);
    free(s->c);
    for (int i = 0; i < s->nacc; i++) { bg_acc_free(s->acc[i]); free(s->acc[i]); }
    free(s->acc); free(s->freeacc);
    for (int i = 0; i < s->nbulk; i++) free(s->bulks[i]);
    free(s->bulks); free(s->ref);
    faidx_t *f = pthread_getspecific(s->fai_key);
    if (f) { fai_destroy(f); pthread_setspecific(s->fai_key, NULL); }
    pthread_key_delete(s->fai_key);
    pthread_mutex_destroy(&s->mu);
    free(s);
}

pk_unit_t *pk_unit_new(pk_scan_t *s)
{
    pk_unit_t *u = calloc(1, sizeof *u);
    if (!u) return NULL;
    u->s = s; u->ci = -1; u->first = u->last = u->expect = -1; u->prevpos = -1;
    pthread_mutex_lock(&s->mu);
    if (s->nfree) u->acc = s->freeacc[--s->nfree];
    else {
        bgacc_t *a = malloc(sizeof *a);
        if (a && bg_acc_init(a) == 0 && (s->nacc < s->macc || (s->acc = realloc(s->acc, (size_t)(s->macc = s->macc ? 2 * s->macc : 16) * sizeof *s->acc))) &&
            (s->freeacc = realloc(s->freeacc, (size_t)s->macc * sizeof *s->freeacc))) {
            s->acc[s->nacc++] = a; u->acc = a;
        } else if (a) { bg_acc_free(a); free(a); }
    }
    pthread_mutex_unlock(&s->mu);
    if (!u->acc) { free(u); return NULL; }
    return u;
}

/* the contig's index (created if new) and its bulk sites (loaded once); under s->mu */
static int contig_ix(pk_scan_t *s, const char *name, size_t len)
{
    for (int i = s->nc; i-- > 0; )
        if (strlen(s->c[i].name) == len && memcmp(s->c[i].name, name, len) == 0) return i;
    if (s->nc == s->mc) {
        contig_t *c = realloc(s->c, (size_t)(s->mc = s->mc ? 2 * s->mc : 64) * sizeof *c);
        if (!c) return -1;
        s->c = c;
    }
    contig_t *c = &s->c[s->nc];
    memset(c, 0, sizeof *c);
    c->first = c->last = c->lastpos = -1;
    if (!(c->name = malloc(len + 1))) return -1;
    memcpy(c->name, name, len); c->name[len] = '\0';
    return s->nc++;
}

static int load_sites(pk_scan_t *s, int ci)
{
    contig_t *c = &s->c[ci];
    if (c->loaded) return c->freed ? -1 : 0;
    if (s->nbulk && bg_load_bulk(s->tool, s->bulks, s->nbulk, c->name, &c->S) < 0) return -1;
    c->loaded = 1; c->n_bulk_sites = (long long)c->S.n;
    return 0;
}

/* the first site at or after pos, the first window ending at or after pos */
static void seek_sites(bgscan_t *bs, long long pos)
{
    size_t lo = 0, hi = bs->S.n;
    while (lo < hi) { size_t m = (lo + hi) / 2; if (bs->S.v[m].pos < pos) lo = m + 1; else hi = m; }
    bs->gi = lo;
    lo = 0; hi = bs->S.nwin;
    while (lo < hi) { size_t m = (lo + hi) / 2; if (bs->S.win[2 * m + 1] < pos) lo = m + 1; else hi = m; }
    bs->wi = lo;
}

static int digits(const char *p, const char *e, int *v)
{
    if (p >= e || *p < '0' || *p > '9') return -1;
    long x = 0;
    for (; p < e; p++) { if (*p < '0' || *p > '9' || x > 100000000) return -1; x = x * 10 + (*p - '0'); }
    *v = (int)x;
    return 0;
}

/* A reference block as scantk hc writes it (ALT <NON_REF>, FORMAT GT:AD[:AD_MMQ1]:DP[:DP_MMQ1]:GQ:PL, plain
 * integers): r filled as split_cols + parse_sample would. 0, or 1 to parse the general way. */
static int fast_block(rec_t *r, const char *line, size_t len)
{
    r->line.l = 0;
    if (kputsn(line, len, &r->line) < 0) return -1;
    char *s = r->line.s, *end = s + len;
    int i = 0;
    for (char *p = s; i < 10; i++) {
        r->f[i] = p;
        char *t = i < 9 ? memchr(p, '\t', (size_t)(end - p)) : end;
        if (!t) return 1;
        *t = '\0';
        p = t + 1;
    }
    if (strcmp(r->f[4], "<NON_REF>") != 0) return 1;
    int mm;
    if (strcmp(r->f[8], "GT:AD:DP:GQ:PL") == 0) mm = 0;
    else if (strcmp(r->f[8], "GT:AD:AD_MMQ1:DP:DP_MMQ1:GQ:PL") == 0) mm = 1;
    else return 1;
    long long pos = 0;
    for (const char *p = r->f[1]; *p; p++) { if (*p < '0' || *p > '9') return 1; pos = pos * 10 + (*p - '0'); }
    if (!*r->f[1]) return 1;
    r->pos = pos;
    memcpy(r->altbuf, "<NON_REF>", 10);
    r->alt[0] = r->altbuf; r->n_alt = 1; r->nonref = 0;
    /* the sample: GT:AD[:AD_MMQ1]:DP[:DP_MMQ1]:... */
    char *v[5]; int nv = mm ? 5 : 3;
    char *p = r->f[9];
    for (int k = 0; k < nv; k++) {
        v[k] = p;
        char *c = strchr(p, ':');
        if (!c) return 1;
        *c = '\0'; p = c + 1;
    }
    r->gt = v[0];
    char *a = v[1], *cm = strchr(a, ',');
    if (!cm || strchr(cm + 1, ',') || digits(a, cm, &r->ad[0]) < 0 || digits(cm + 1, cm + 1 + strlen(cm + 1), &r->ad[1]) < 0) return 1;
    r->ad_n = 2; r->ad1_n = 0; r->dp1 = -1;
    if (mm) {
        a = v[2]; cm = strchr(a, ',');
        if (!cm || strchr(cm + 1, ',') || digits(a, cm, &r->ad1[0]) < 0 || digits(cm + 1, cm + 1 + strlen(cm + 1), &r->ad1[1]) < 0) return 1;
        r->ad1_n = 2;
        if (digits(v[3], v[3] + strlen(v[3]), &r->dp) < 0 || digits(v[4], v[4] + strlen(v[4]), &r->dp1) < 0) return 1;
    } else if (digits(v[2], v[2] + strlen(v[2]), &r->dp) < 0) return 1;
    r->parsed_sample = 1;
    return 0;
}

static int general(rec_t *r, const char *line, size_t len)
{
    r->line.l = 0;
    if (kputsn(line, len, &r->line) < 0) return -1;
    if (split_cols(r) < 0) return -1;
    return parse_sample(r);
}

static int same_rec(const rec_t *a, const rec_t *b)
{
    if (a->pos != b->pos || a->n_alt != b->n_alt || a->nonref != b->nonref || strcmp(a->f[3], b->f[3]) != 0) return 0;
    for (int i = 0; i < a->n_alt; i++) if (strcmp(a->alt[i], b->alt[i]) != 0) return 0;
    if (a->ad_n != b->ad_n || a->ad1_n != b->ad1_n || a->dp != b->dp || a->dp1 != b->dp1 || strcmp(a->gt, b->gt) != 0) return 0;
    for (int i = 0; i < a->ad_n; i++) if (a->ad[i] != b->ad[i]) return 0;
    for (int i = 0; i < a->ad1_n; i++) if (a->ad1[i] != b->ad1[i]) return 0;
    return 1;
}

int pk_unit_line(pk_unit_t *u, const char *line, size_t len)
{
    pk_scan_t *s = u->s;
    if (len && line[len - 1] == '\n') len--;
    if (!len || line[0] == '#') return 0;
    const char *tab = memchr(line, '\t', len);
    if (!tab) { tool_err(s->tool, "a GVCF line without columns"); return -1; }
    size_t cl = (size_t)(tab - line);
    if (u->ci < 0) {
        pthread_mutex_lock(&s->mu);
        int ci = contig_ix(s, line, cl);
        int bad = ci < 0 || load_sites(s, ci) < 0;
        bsites_t S = ci >= 0 ? s->c[ci].S : (bsites_t){0};
        const char *name = ci >= 0 ? s->c[ci].name : NULL;
        pthread_mutex_unlock(&s->mu);
        if (bad) { tool_err(s->tool, "cannot start the background tables for %.*s", (int)cl, line); return -1; }
        u->ci = ci;
        faidx_t *f = pthread_getspecific(s->fai_key);
        if (!f) {
            if (!(f = fai_load(s->ref))) { tool_err(s->tool, "cannot load the index of reference %s", s->ref); return -1; }
            pthread_setspecific(s->fai_key, f);
        }
        memset(&u->bs, 0, sizeof u->bs);
        u->bs.fai = f; u->bs.chrom = name; u->bs.S = S;
    } else if (strlen(u->bs.chrom) != cl || memcmp(u->bs.chrom, line, cl) != 0) {
        tool_err(s->tool, "a unit of the hc's output holds two contigs (%s, %.*s)", u->bs.chrom, (int)cl, line);
        return -1;
    }
    rec_t *x = &u->r;
    int f = fast_block(x, line, len);
    if (f < 0) { tool_err(s->tool, "out of memory"); return -1; }
    if (f > 0 && general(x, line, len) < 0) { tool_err(s->tool, "cannot parse a GVCF line of %s", u->bs.chrom); return -1; }
    if (s->check && f == 0) {
        if (general(&u->r2, line, len) < 0 || !same_rec(x, &u->r2)) {
            tool_err(s->tool, "SCANTK_PK_CHECK: the fast parse differs from the general one at %s:%lld", u->bs.chrom, x->pos);
            return -1;
        }
    }
    if (u->first < 0) { u->first = x->pos; seek_sites(&u->bs, x->pos); u->first_open = 1; }
    else if (x->pos != u->expect) {
        tool_err(s->tool, "the hc's GVCF for %s is not one record per position (at %lld, after %lld)", u->bs.chrom, x->pos, u->expect - 1);
        return -1;
    }
    u->expect = x->pos + 1; u->last = x->pos;
    if (bg_record(&u->bs, u->acc, x) < 0) return -1;
    if (!(x->n_alt == 1 && x->nonref == 0)) {   /* a call: remember its alleles for pos+1 (as pack's scan_job) */
        u->prev.l = 0; ksprintf(&u->prev, "%s\t%s", x->f[3], x->f[4]); u->prevpos = x->pos;
        return 0;
    }
    if (x->ad_n >= 2 && x->ad[1] >= s->pmin) {
        if (u->nt == u->mt) {
            utrig_t *t = realloc(u->t, (u->mt = u->mt ? 2 * u->mt : 4096) * sizeof *t);
            if (!t) { tool_err(s->tool, "out of memory"); return -1; }
            u->t = t;
        }
        utrig_t *t = &u->t[u->nt++];
        t->pos = x->pos; t->refb = x->f[3][0];
        t->pv = (u->prevpos == x->pos - 1) ? strdup(u->prev.s) : NULL;
    }
    u->prevpos = -1;
    return 0;
}

int pk_unit_done(pk_unit_t *u)
{
    if (u->done) return 0;
    u->done = 1;
    if (u->prevpos >= 0 && u->prevpos == u->last) u->tail = strdup(u->prev.s);
    free(u->bs.seq); u->bs.seq = NULL;
    pk_scan_t *s = u->s;
    pthread_mutex_lock(&s->mu);
    s->freeacc[s->nfree++] = u->acc;
    pthread_mutex_unlock(&s->mu);
    u->acc = NULL;
    free(u->prev.s); u->prev.s = NULL; u->prev.l = u->prev.m = 0;
    free(u->r.line.s); free(u->r2.line.s); u->r.line.s = u->r2.line.s = NULL;
    return 0;
}

void pk_unit_free(pk_unit_t *u)
{
    if (!u) return;
    pk_unit_done(u);
    for (size_t i = 0; i < u->nt; i++) free(u->t[i].pv);
    free(u->t); free(u->tail);
    free(u);
}

static int put(contig_t *c, const uint8_t *x, size_t n)
{
    if (c->nb + n > c->mb) {
        size_t m = c->mb ? c->mb : 1 << 16;
        while (m < c->nb + n) m *= 2;
        uint8_t *b = realloc(c->b, m);
        if (!b) return -1;
        c->b = b; c->mb = m;
    }
    memcpy(c->b + c->nb, x, n); c->nb += n;
    return 0;
}

static int base_code(char b) { return b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : b == 'T' ? 3 : b == 'N' ? 4 : 5; }
static const char CODE_BASE[5] = {'A', 'C', 'G', 'T', 'N'};

int pk_commit(pk_scan_t *s, pk_unit_t *u)
{
    int ret = 0;
    if (!u->done) pk_unit_done(u);
    if (u->ci < 0) { pk_unit_free(u); return 0; }   /* no records */
    pthread_mutex_lock(&s->mu);
    contig_t *c = &s->c[u->ci];
    if (s->cur != u->ci) {   /* a new contig: the previous one's units are all committed */
        if (s->cur >= 0 && s->c[s->cur].loaded && !s->c[s->cur].freed) { bg_free_sites(&s->c[s->cur].S); s->c[s->cur].freed = 1; }
        if (c->first >= 0) {
            tool_err(s->tool, "the hc's output for %s is not one stretch (it resumes at %lld)", c->name, u->first);
            ret = -1; goto out;
        }
        s->cur = u->ci;
    }
    if (c->first < 0) c->first = u->first;
    else if (u->first != c->last + 1) {
        tool_err(s->tool, "the hc's GVCF for %s is not one record per position (%lld follows %lld)", c->name, u->first, c->last);
        ret = -1; goto out;
    }
    for (size_t i = 0; i < u->nt; i++) {
        utrig_t *t = &u->t[i];
        if (i == 0 && u->first_open && t->pos == u->first && !t->pv && c->carry) t->pv = strdup(c->carry);
        long long d = t->pos - (c->lastpos < 0 ? 0 : c->lastpos);
        int bc = base_code(t->refb);
        uint64_t v = ((uint64_t)d << 4) | (uint64_t)(bc < 5 ? bc : 5) << 1 | (t->pv ? 1u : 0u);
        uint8_t buf[12]; size_t n = 0;
        while (v >= 0x80) { buf[n++] = (uint8_t)(v | 0x80); v >>= 7; }
        buf[n++] = (uint8_t)v;
        if (bc == 5) buf[n++] = (uint8_t)t->refb;
        if (put(c, buf, n) < 0) { tool_err(s->tool, "out of memory"); ret = -1; goto out; }
        if (t->pv) {
            if (c->npv == c->mpv) {
                char **p = realloc(c->pv, (c->mpv = c->mpv ? 2 * c->mpv : 1024) * sizeof *p);
                if (!p) { tool_err(s->tool, "out of memory"); ret = -1; goto out; }
                c->pv = p;
            }
            c->pv[c->npv++] = t->pv; t->pv = NULL;
        }
        c->lastpos = t->pos; c->ntrig++;
    }
    c->last = u->last;
    free(c->carry); c->carry = u->tail; u->tail = NULL;
 out:
    pthread_mutex_unlock(&s->mu);
    pk_unit_free(u);
    return ret;
}

int pk_take_contig(pk_scan_t *s, const char *chrom, long long *first, long long *last, trigs_t *T, char ***pv)
{
    contig_t *c = NULL;
    pthread_mutex_lock(&s->mu);
    for (int i = 0; i < s->nc; i++) if (strcmp(s->c[i].name, chrom) == 0) { c = &s->c[i]; break; }
    pthread_mutex_unlock(&s->mu);
    if (!c) return 1;
    *first = c->first; *last = c->last;
    memset(T, 0, sizeof *T);
    *pv = NULL;
    if (c->ntrig) {
        T->v = calloc(c->ntrig, sizeof *T->v);
        *pv = calloc(c->ntrig, sizeof **pv);
        if (!T->v || !*pv) { free(T->v); free(*pv); T->v = NULL; *pv = NULL; tool_err(s->tool, "out of memory"); return -1; }
        T->m = c->ntrig;
    }
    size_t at = 0, ip = 0;
    long long pos = 0;
    for (size_t i = 0; i < c->ntrig; i++) {
        uint64_t v = 0; int sh = 0;
        for (;;) { uint8_t x = c->b[at++]; v |= (uint64_t)(x & 0x7f) << sh; if (!(x & 0x80)) break; sh += 7; }
        pos += (long long)(v >> 4);
        int bc = (int)((v >> 1) & 7);
        trig_t *t = &T->v[i];
        t->pos = pos; t->refb = bc < 5 ? CODE_BASE[bc] : (char)c->b[at++];
        if (v & 1) { (*pv)[i] = c->pv[ip]; c->pv[ip++] = NULL; }
    }
    T->n = c->ntrig;
    free(c->b); c->b = NULL; c->nb = c->mb = 0; c->ntrig = 0;
    free(c->pv); c->pv = NULL; c->npv = c->mpv = 0;
    return 0;
}

int pk_acc(pk_scan_t *s, bgacc_t *dst)
{
    pthread_mutex_lock(&s->mu);
    for (int i = 0; i < s->nacc; i++) bg_acc_add(dst, s->acc[i]);
    for (int i = 0; i < s->nc; i++) dst->n_bulk_sites += s->c[i].n_bulk_sites;
    pthread_mutex_unlock(&s->mu);
    return 0;
}

int pk_pmin(const pk_scan_t *s) { return s->pmin; }
int pk_nbulk(const pk_scan_t *s) { return s->nbulk; }

size_t pk_bytes(const pk_scan_t *s)
{
    size_t n = 0;
    for (int i = 0; i < s->nc; i++) {
        n += s->c[i].mb + s->c[i].mpv * sizeof(char *);
        for (size_t k = 0; k < s->c[i].npv; k++) n += strlen(s->c[i].pv[k]) + 1;
    }
    return n;
}
