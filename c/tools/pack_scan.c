/* scantk hcpileup: pack's scan of the hc's GVCF lines as the hc writes them (pack_scan.h). */
#define _POSIX_C_SOURCE 200809L
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <ctype.h>
#include <limits.h>

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>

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
    /* single pass (the writer's) */
    int tid; long long clen, q0, qe; int seen_first, seen_last, closed;
    int depth;                          /* its depth track is open (it has reads) */
    struct erow *rows; size_t nrows, mrows; size_t seq;   /* evidence rows not yet written (their position may get more) */
    BGZF *ev; hts_idx_t *evidx; int evn;   /* evidence/CONTIG.tsv.gz, being written; rows written */
} contig_t;

/* an evidence row: its position, the order it was made in, the alleles and the line; carry: an indel anchored
 * at pos - 1 of the unit's first position, whose call there (if any) is the previous unit's last record */
typedef struct erow { long long pos; size_t seq; char *ref, *alt, *line; int carry; } erow_t;

typedef struct { long long pos; char refb; char *pv; trig_t t; pend_t pd; int open; } utrig_t;

struct pk_scan {
    const char *tool; char *ref; char **bulks; int nbulk, pmin;
    pthread_mutex_t mu;
    contig_t *c; int nc, mc;
    int cur;                            /* the contig of the last commit */
    bgacc_t **acc; int nacc, macc;      /* every counting table */
    bgacc_t **freeacc; int nfree;
    pthread_key_t fai_key;
    int check;                          /* SCANTK_PK_CHECK: also parse every line the general way and compare */
    /* single pass (pk_scan_single) */
    int single, pairs_once;
    char *in;                           /* the reads: the edges of partial contigs, and the I reads' CRAM header */
    samFile *efp; sam_hdr_t *ehdr; hts_idx_t *eidx; bam1_t *eb;
    faidx_t *wfai; char *wseq; long long wlen; int wtid;   /* the writer's reference (I reads' qualities) */
    dtrack_t dt;
    long long n[N_COUNTS];
    long long n_pos, n_rows, n_snv, n_indel, n_in_gvcf, n_i;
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
    /* single pass: the unit's reads (pk_unit_read), owned (counted) when they start in [lo, hi), 0-based */
    int own, first_unit, last_unit, tid;
    long long lo, hi, qstart, qend, clen, floor;
    long long n[N_COUNTS];
    int32_t *dd; size_t ddcap; long long ddlo, ddhi;   /* depth changes from ddlo; ddhi: past the furthest */
    bam1_t **rb; size_t rh, rn, rm;     /* MAPQ-60 reads kept for the pileups, [rh, rn) */
    bam1_t **spare; size_t nspare, mspare;
    long long maxstart;                 /* the furthest start seen */
    size_t th;                          /* positions piled up: t[0, th) */
    erow_t *rows; size_t nrows, mrows;
    long long n_in_gvcf, ntrig, ndepth;
    int err;
};

static int process(pk_unit_t *u, int final);
static void rows_free(erow_t *r, size_t n);
static int in_call(const char *pv, const char *ref, const char *alt);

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
    rows_free(c->rows, c->nrows); free(c->rows);
    if (c->ev) bgzf_close(c->ev);
    if (c->evidx) hts_idx_destroy(c->evidx);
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
    if (s->single) {
        dtrack_free(&s->dt);
        if (s->eb) bam_destroy1(s->eb);
        if (s->eidx) hts_idx_destroy(s->eidx);
        if (s->ehdr) sam_hdr_destroy(s->ehdr);
        if (s->efp) sam_close(s->efp);
        if (s->wfai) fai_destroy(s->wfai);
        free(s->wseq); free(s->in);
    }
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
        memset(t, 0, sizeof *t);
        t->pos = x->pos; t->refb = x->f[3][0];
        t->pv = (u->prevpos == x->pos - 1) ? strdup(u->prev.s) : NULL;
        t->open = u->prevpos < 0 && x->pos == u->first;
        t->t.pos = x->pos; t->t.refb = x->f[3][0];
    }
    u->prevpos = -1;
    if (s->single && process(u, 0) < 0) return -1;
    return 0;
}

int pk_unit_done(pk_unit_t *u)
{
    if (u->done) return 0;
    if (u->s->single && !u->err && process(u, 1) < 0) u->err = 1;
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

static void utrig_free(utrig_t *t)
{
    free(t->pv); t->pv = NULL;
    for (int q = 0; q < t->t.nind; q++) { free(t->t.ind[q].ref); free(t->t.ind[q].alt); }
    free(t->t.ind); t->t.ind = NULL; t->t.nind = t->t.mind = 0;
    pend_free(&t->pd);
}

static void rows_free(erow_t *r, size_t n)
{
    for (size_t i = 0; i < n; i++) { free(r[i].ref); free(r[i].alt); free(r[i].line); }
}

void pk_unit_free(pk_unit_t *u)
{
    if (!u) return;
    u->err = 1;   /* no pileups now */
    pk_unit_done(u);
    for (size_t i = 0; i < u->nt; i++) utrig_free(&u->t[i]);
    free(u->t); free(u->tail);
    free(u->dd);
    for (size_t i = u->rh; i < u->rn; i++) bam_destroy1(u->rb[i]);
    for (size_t i = 0; i < u->nspare; i++) bam_destroy1(u->spare[i]);
    free(u->rb); free(u->spare);
    rows_free(u->rows, u->nrows); free(u->rows);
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

static int commit_single(pk_scan_t *s, pk_unit_t *u);

int pk_commit(pk_scan_t *s, pk_unit_t *u)
{
    if (s->single) return commit_single(s, u);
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

/* ==== the single pass (pk_scan_single; docs/notes/ireads-plan.md): the hc's workers see every read of their
 * unit's query (pk_unit_read, a hook in the reads' reader) and do pack's work on it; the writer (commit_single,
 * pk_contig_close) writes the contig's members into the CREV. ==== */

/* Does the GVCF's call at the anchor ("REF\tALT,ALT,...") name this allele? (pack.c's, moved) */
static void trim_len(const char *r, size_t lr, const char *a, size_t la, size_t *tr, size_t *ta)
{
    while (lr > 1 && la > 1 && r[lr - 1] == a[la - 1]) { lr--; la--; }
    *tr = lr; *ta = la;
}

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

int pk_in_call(const char *pv, const char *ref, const char *alt) { return in_call(pv, ref, alt); }

int pk_scan_single(pk_scan_t *s, const char *in, int pairs_once)
{
    s->single = 1; s->pairs_once = pairs_once; s->wtid = -1;
    dtrack_init(&s->dt, s->tool, "");
    dtrack_direct(&s->dt);
    if (!(s->in = strdup(in)) || !(s->efp = sam_open(in, "r")) || hts_set_fai_filename(s->efp, s->ref) < 0 ||
        !(s->ehdr = sam_hdr_read(s->efp)) || !(s->eidx = sam_index_load(s->efp, in)) || !(s->eb = bam_init1())) {
        tool_err(s->tool, "cannot read %s with its index", in); return -1;
    }
    if (!(s->wfai = fai_load(s->ref))) { tool_err(s->tool, "cannot load the index of reference %s", s->ref); return -1; }
    return 0;
}

void pk_unit_own(pk_unit_t *u, int tid, long long clen, long long lo, long long hi, long long qstart, long long qend, int first, int last)
{
    u->own = 1; u->tid = tid; u->clen = clen; u->lo = lo; u->hi = hi; u->qstart = qstart; u->qend = qend;
    u->first_unit = first; u->last_unit = last; u->maxstart = -1;
}

void pk_unit_floor(pk_unit_t *u, long long q) { if (q > u->floor) u->floor = q; }

static int drop_reason(const bam1_t *b)
{
    uint16_t f = b->core.flag;
    return (f & BAM_FUNMAP) ? N_UNMAPPED : (f & BAM_FSECONDARY) ? N_SECONDARY : (f & BAM_FQCFAIL) ? N_QCFAIL
         : (f & BAM_FDUP) ? N_DUP : b->core.qual == 0 ? N_MAPQ0 : -1;
}

/* the reads pack piles up and counts depth with (MAPQ 60, as samtools depth --min-MQ 60 and its flags) */
static int pileable(const bam1_t *b)
{
    return b->core.qual >= 60 && !(b->core.flag & (BAM_FUNMAP | BAM_FDUP | BAM_FQCFAIL | BAM_FSECONDARY | BAM_FSUPPLEMENTARY));
}

static int unit_depth(pk_unit_t *u, const bam1_t *b)
{
    long long st = b->core.pos, e = bam_endpos(b);
    if (e > u->clen) e = u->clen;
    if (!u->dd) { u->ddlo = st; u->ddhi = st; }
    size_t need = (size_t)(e - u->ddlo) + 1;
    if (need > u->ddcap) {
        size_t nc = u->ddcap ? u->ddcap : 1 << 16;
        while (nc < need) nc *= 2;
        int32_t *d = realloc(u->dd, nc * sizeof *d);
        if (!d) { tool_err(u->s->tool, "out of memory"); return -1; }
        memset(d + u->ddcap, 0, (nc - u->ddcap) * sizeof *d);
        u->dd = d; u->ddcap = nc;
    }
    const uint32_t *c = bam_get_cigar(b);
    long long p = st;
    for (uint32_t i = 0; i < b->core.n_cigar; i++) {
        int op = bam_cigar_op(c[i]);
        long long l = bam_cigar_oplen(c[i]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            long long a = p, z = p + l;
            if (z > u->clen) z = u->clen;
            if (a < z) { u->dd[a - u->ddlo]++; u->dd[z - u->ddlo]--; if (z + 1 > u->ddhi) u->ddhi = z + 1; }
            p += l;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) p += l;
    }
    u->ndepth++;
    return 0;
}

/* the reads' hook: every read of the unit's query, in file order */
int pk_unit_read(void *ctx, const bam1_t *b)
{
    pk_unit_t *u = ctx;
    if (u->err || u->done) return -1;
    long long st = b->core.pos;
    if (st > u->maxstart) u->maxstart = st;
    int pile = pileable(b);
    if (u->own && b->core.tid == u->tid && st >= u->lo && st < u->hi) {   /* counted here only */
        u->n[N_INPUT]++;
        int d = drop_reason(b);
        if (d >= 0) u->n[d]++;
        if (pile && unit_depth(u, b) < 0) { u->err = 1; return -1; }
    }
    if (pile) {
        if (u->rn == u->rm) {
            bam1_t **r = realloc(u->rb, (u->rm = u->rm ? 2 * u->rm : 1024) * sizeof *r);
            if (!r) { tool_err(u->s->tool, "out of memory"); u->err = 1; return -1; }
            u->rb = r;
        }
        bam1_t *x = u->nspare ? u->spare[--u->nspare] : bam_init1();
        if (!x || !bam_copy1(x, b)) { tool_err(u->s->tool, "out of memory"); u->err = 1; return -1; }
        u->rb[u->rn++] = x;
    }
    if (process(u, 0) < 0) { u->err = 1; return -1; }
    return 0;
}

static int push_row(pk_unit_t *u, long long pos, const char *ref, const char *alt, const char *line, int carry)
{
    if (u->nrows == u->mrows) {
        erow_t *r = realloc(u->rows, (u->mrows = u->mrows ? 2 * u->mrows : 256) * sizeof *r);
        if (!r) return -1;
        u->rows = r;
    }
    erow_t *r = &u->rows[u->nrows];
    r->pos = pos; r->seq = 0; r->carry = carry;
    r->ref = strdup(ref); r->alt = strdup(alt); r->line = strdup(line);
    if (!r->ref || !r->alt || !r->line) { free(r->ref); free(r->alt); free(r->line); return -1; }
    u->nrows++;
    return 0;
}

/* a position's rows (pack.c's finish_job, per position) */
static int trig_rows(pk_unit_t *u, utrig_t *ut)
{
    static const char Bs[4] = {'A', 'C', 'G', 'T'};
    trig_t *t = &ut->t;
    int pmin = u->s->pmin;
    kstring_t o = {0};
    u->ntrig++;
    int ri = t->refb == 'A' ? 0 : t->refb == 'C' ? 1 : t->refb == 'G' ? 2 : t->refb == 'T' ? 3 : -1;
    for (int q = -4; q < t->nind; q++) {
        int bi = q + 4;
        if (q < 0 && (ri < 0 || bi == ri)) continue;
        char rbuf[2] = {t->refb, 0}, abuf[2] = {q < 0 ? Bs[bi] : 'N', 0};
        const char *ref = q < 0 ? rbuf : t->ind[q].ref, *alt = q < 0 ? abuf : t->ind[q].alt;
        long long ap = q < 0 ? t->pos : t->ind[q].anchor;
        int sref = q < 0 ? t->cnt[ri] : t->iref[ap == t->pos ? 1 : 0];
        int salt = q < 0 ? t->cnt[bi] : t->ind[q].n;
        if (salt < pmin) continue;
        int carry = 0;
        if (q >= 0 && ap == t->pos - 1) {
            if (ut->pv) { if (in_call(ut->pv, ref, alt)) { u->n_in_gvcf++; continue; } }
            else if (ut->open) carry = 1;
        }
        o.l = 0;
        ksprintf(&o, "%s\t%lld\t%s\t%s\t%s\t%d\t%d\n", u->bs.chrom, ap, ref, alt, q < 0 ? "snv" : "indel", sref, salt);
        if (push_row(u, ap, ref, alt, o.s, carry) < 0) { free(o.s); tool_err(u->s->tool, "out of memory"); return -1; }
    }
    free(o.s);
    return 0;
}

/* pile up every position whose reads are all seen (or all, at the end); drop the reads no position left can use */
static int process(pk_unit_t *u, int final)
{
    pk_scan_t *s = u->s;
    while (u->th < u->nt && (final || u->maxstart >= u->t[u->th].pos)) {
        utrig_t *t = &u->t[u->th];
        long long p = t->pos;
        faidx_t *f = pthread_getspecific(s->fai_key);
        for (size_t i = u->rh; i < u->rn; i++) {   /* the reads whose anchors reach p: start <= p-1, end >= p-1 */
            bam1_t *b = u->rb[i];
            if (b->core.pos > p - 1) break;
            if (bam_endpos(b) + 1 < p) continue;
            int r = s->pairs_once ? pile_pair(f, s->tool, u->bs.chrom, b, &t->t, &t->pd) : pile_read(f, s->tool, u->bs.chrom, b, &t->t);
            if (r < 0) return -1;
        }
        if (trig_rows(u, t) < 0) return -1;
        utrig_free(t);
        u->th++;
    }
    long long bound = final ? LLONG_MAX : u->th < u->nt ? u->t[u->th].pos : u->expect > 0 ? u->expect : u->floor;
    while (u->rh < u->rn && bam_endpos(u->rb[u->rh]) + 1 < bound) {
        bam1_t *x = u->rb[u->rh++];
        if (u->nspare < 256 && (u->nspare < u->mspare || (u->spare = realloc(u->spare, (u->mspare = u->mspare ? 2 * u->mspare : 64) * sizeof *u->spare))))
            u->spare[u->nspare++] = x;
        else bam_destroy1(x);
    }
    if (u->rh == u->rn) u->rh = u->rn = 0;
    else if (u->rh >= 4096 && u->rh * 2 >= u->rn) {
        memmove(u->rb, u->rb + u->rh, (u->rn - u->rh) * sizeof *u->rb);
        u->rn -= u->rh; u->rh = 0;
    }
    if (u->th == u->nt && u->th) u->th = u->nt = 0;   /* all piled: reuse the array */
    return 0;
}

/* ---- the writer ---- */

static int ev_open_c(pk_scan_t *s, contig_t *c)
{
    if (c->ev) return 0;
    kstring_t p = {0};
    ksprintf(&p, "crevout:evidence/%s.tsv.gz", c->name);
    c->ev = bgzf_open(p.s, "w");
    const char *h = "#chr\tpos\trefnt\taltnt\tmuttype\tscref\tscalt\n";
    int ok = c->ev && bgzf_write(c->ev, h, strlen(h)) >= 0 && (c->evidx = hts_idx_init(0, HTS_FMT_TBI, bgzf_tell(c->ev), 14, 5));
    if (!ok) tool_err(s->tool, "cannot create %s", p.s);
    free(p.s);
    return ok ? 0 : -1;
}

static int erow_cmp(const void *a, const void *b)
{
    const erow_t *x = a, *y = b;
    if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
    return x->seq < y->seq ? -1 : x->seq > y->seq;
}

/* write the rows before position upto (no position piled up later adds to them): pack's order and de-duplication */
static int ev_flush(pk_scan_t *s, contig_t *c, long long upto)
{
    if (!c->nrows) return 0;
    qsort(c->rows, c->nrows, sizeof *c->rows, erow_cmp);
    size_t n = 0;
    while (n < c->nrows && c->rows[n].pos < upto) n++;
    if (!n) return 0;
    if (ev_open_c(s, c) < 0) return -1;
    erow_t *R = c->rows;
    int ret = 0;
    for (size_t i = 0; i < n && ret == 0; i++) {
        int dup = 0;   /* the same indel, counted from two neighbouring positions */
        for (size_t x = i; x-- > 0 && R[x].pos == R[i].pos; )
            if (strcmp(R[x].ref, R[i].ref) == 0 && strcmp(R[x].alt, R[i].alt) == 0) { dup = 1; break; }
        if (dup) continue;
        if (bgzf_write(c->ev, R[i].line, strlen(R[i].line)) < 0 ||
            hts_idx_push(c->evidx, 0, R[i].pos - 1, R[i].pos, bgzf_tell(c->ev), 1) < 0) {
            tool_err(s->tool, "cannot write the evidence of %s", c->name); ret = -1; break;
        }
        c->evn++; s->n_rows++;
        if (strlen(R[i].ref) == 1 && strlen(R[i].alt) == 1) s->n_snv++; else s->n_indel++;
    }
    rows_free(R, n);
    memmove(R, R + n, (c->nrows - n) * sizeof *R);
    c->nrows -= n;
    return ret;
}

static int ev_close_c(pk_scan_t *s, contig_t *c)
{
    if (ev_flush(s, c, LLONG_MAX) < 0 || ev_open_c(s, c) < 0) return -1;
    int ok = bgzf_flush(c->ev) == 0 && hts_idx_finish(c->evidx, bgzf_tell(c->ev)) == 0;
    if (ok) {   /* tbx_index_build's meta: the conf pack indexes with, and the contig if there are rows */
        size_t l_nm = c->evn ? strlen(c->name) + 1 : 0;
        uint8_t *meta = malloc(28 + l_nm);
        int32_t x[7] = {TBX_GENERIC, 1, 2, 2, '#', 0, (int32_t)l_nm};
        ok = meta != NULL;
        if (ok) {
            memcpy(meta, x, 28);
            if (l_nm) memcpy(meta + 28, c->name, l_nm);
            if (hts_idx_set_meta(c->evidx, (uint32_t)(28 + l_nm), meta, 0) < 0) { free(meta); ok = 0; }
        }
    }
    if (bgzf_close(c->ev) < 0) ok = 0;
    c->ev = NULL;
    kstring_t p = {0};
    ksprintf(&p, "crevout:evidence/%s.tsv.gz", c->name);
    if (ok && hts_idx_save_as(c->evidx, p.s, NULL, HTS_FMT_TBI) < 0) ok = 0;
    hts_idx_destroy(c->evidx); c->evidx = NULL;
    if (!ok) tool_err(s->tool, "cannot finish %s", p.s);
    free(p.s);
    return ok ? 0 : -1;
}

static long long span_beg(const contig_t *c) { return c->first - 1 - PACK_READ_PAD > 0 ? c->first - 1 - PACK_READ_PAD : 0; }
static long long span_end(const contig_t *c) { return c->last + PACK_READ_PAD < c->clen ? c->last + PACK_READ_PAD : c->clen; }

static int depth_on(pk_scan_t *s, contig_t *c)
{
    if (c->depth) return 0;
    if (dtrack_open(&s->dt, c->tid, c->name, c->clen, span_beg(c), c->clen) < 0) return -1;
    c->depth = 1;
    return 0;
}

/* the reads of a partial contig's padding that no unit's query reached: those overlapping [beg, end) and starting
 * in [smin, smax) (0-based) are counted, and add to the depth */
static int edge_reads(pk_scan_t *s, contig_t *c, long long beg, long long end, long long smin, long long smax)
{
    if (beg >= end) return 0;
    hts_itr_t *itr = sam_itr_queryi(s->eidx, c->tid, beg, end);
    if (!itr) { tool_err(s->tool, "cannot query %s:%lld-%lld", c->name, beg + 1, end); return -1; }
    int r, ret = 0;
    while ((r = sam_itr_next(s->efp, itr, s->eb)) >= 0) {
        bam1_t *b = s->eb;
        if (b->core.pos < smin || b->core.pos >= smax) continue;
        s->n[N_INPUT]++;
        int d = drop_reason(b);
        if (d >= 0) s->n[d]++;
        if (depth_on(s, c) < 0 || dtrack_read(&s->dt, s->ehdr, b) < 0) { ret = -1; break; }
    }
    if (r < -1) { tool_err(s->tool, "error reading %s", s->in); ret = -1; }
    hts_itr_destroy(itr);
    return ret;
}

static int commit_single(pk_scan_t *s, pk_unit_t *u)
{
    int ret = 0;
    if (!u->done) pk_unit_done(u);
    if (u->err) { tool_err(s->tool, "a unit's pileup pass failed"); pk_unit_free(u); return -1; }
    if (!u->own) { tool_err(s->tool, "a unit's reads were not given to the pileup pass"); pk_unit_free(u); return -1; }
    pthread_mutex_lock(&s->mu);
    if (u->ci < 0) {
        /* no records: the previous unit wrote this unit's positions (it found no cut before the end), but the reads
         * starting in this unit's core are counted here */
        contig_t *p = s->cur >= 0 ? &s->c[s->cur] : NULL;
        if (!p || p->first < 0 || p->tid != u->tid || u->first_unit || p->seen_last) {
            tool_err(s->tool, "a unit of the hc wrote no records, and is not after one that did"); ret = -1; goto out;
        }
        u->ci = s->cur;
    }
    contig_t *c = &s->c[u->ci];
    int lines = u->first >= 0;
    if (s->cur != u->ci) {
        if (s->cur >= 0 && s->c[s->cur].loaded && !s->c[s->cur].freed) { bg_free_sites(&s->c[s->cur].S); s->c[s->cur].freed = 1; }
        if (c->first >= 0) { tool_err(s->tool, "the hc's output for %s is not one stretch (it resumes at %lld)", c->name, u->first); ret = -1; goto out; }
        s->cur = u->ci;
    }
    if (!lines) ;
    else if (c->first < 0) {
        if (!u->first_unit) { tool_err(s->tool, "%s: the first unit committed is not the contig's first", c->name); ret = -1; goto out; }
        c->first = u->first; c->tid = u->tid; c->clen = u->clen; c->q0 = u->qstart; c->seq = 0;
        /* reads before the first unit's query, inside the padded span */
        if (edge_reads(s, c, span_beg(c), u->qstart, LLONG_MIN, u->qstart) < 0) { ret = -1; goto out; }
    } else if (u->first != c->last + 1) {
        tool_err(s->tool, "the hc's GVCF for %s is not one record per position (%lld follows %lld)", c->name, u->first, c->last);
        ret = -1; goto out;
    }
    if (c->seen_last) { tool_err(s->tool, "%s: a unit after the last", c->name); ret = -1; goto out; }
    if (u->n[N_INPUT]) {
        if (depth_on(s, c) < 0) { ret = -1; goto out; }
        if (dtrack_add(&s->dt, u->dd ? u->ddlo : u->lo, u->dd, u->dd ? (size_t)(u->ddhi - u->ddlo) : 0, u->ndepth) < 0) { ret = -1; goto out; }
        for (int k = 0; k < N_COUNTS; k++) s->n[k] += u->n[k];
    }
    s->n_pos += u->ntrig; s->n_in_gvcf += u->n_in_gvcf;
    for (size_t i = 0; i < u->nrows; i++) {
        erow_t *r = &u->rows[i];
        if (r->carry && c->carry && in_call(c->carry, r->ref, r->alt)) { s->n_in_gvcf++; free(r->ref); free(r->alt); free(r->line); continue; }
        if (c->nrows == c->mrows) {
            erow_t *x = realloc(c->rows, (c->mrows = c->mrows ? 2 * c->mrows : 1024) * sizeof *x);
            if (!x) { tool_err(s->tool, "out of memory"); ret = -1; u->nrows = 0; goto out; }
            c->rows = x;
        }
        c->rows[c->nrows] = *r;
        c->rows[c->nrows++].seq = c->seq++;
    }
    u->nrows = 0;
    if (lines) {
        c->last = u->last;
        free(c->carry); c->carry = u->tail; u->tail = NULL;
        /* rows before the unit's last position are final: a later position adds rows only from its own anchor - 1 */
        if (ev_flush(s, c, u->last) < 0) { ret = -1; goto out; }
    }
    if (u->last_unit) { c->seen_last = 1; c->qe = u->qend; }
 out:
    pthread_mutex_unlock(&s->mu);
    pk_unit_free(u);
    return ret;
}

/* a BAM record (block_size first, as the hc stores them) as htslib's bam1_t (its name padded with NULs) */
static int bam_from_bytes(bam1_t *b, const uint8_t *p, size_t n)
{
    if (n < 36) return -1;
    int32_t bs, i32; uint16_t u16;
    memcpy(&bs, p, 4);
    if (bs < 32 || (size_t)bs + 4 > n) return -1;
    const uint8_t *r = p + 4;
    bam1_core_t *c = &b->core;
    memcpy(&i32, r, 4); c->tid = i32;
    memcpy(&i32, r + 4, 4); c->pos = i32;
    int lq = r[8];
    c->qual = r[9];
    memcpy(&u16, r + 10, 2); c->bin = u16;
    memcpy(&u16, r + 12, 2); c->n_cigar = u16;
    memcpy(&u16, r + 14, 2); c->flag = u16;
    memcpy(&i32, r + 16, 4); c->l_qseq = i32;
    memcpy(&i32, r + 20, 4); c->mtid = i32;
    memcpy(&i32, r + 24, 4); c->mpos = i32;
    memcpy(&i32, r + 28, 4); c->isize = i32;
    int extra = (4 - lq % 4) % 4;
    size_t rest = (size_t)bs - 32;
    if ((size_t)lq > rest) return -1;
    size_t need = rest + (size_t)extra;
    if (need > b->m_data) {
        uint8_t *d = realloc(b->data, need);
        if (!d) return -1;
        b->data = d; b->m_data = need;
    }
    memcpy(b->data, r + 32, (size_t)lq);
    memset(b->data + lq, 0, (size_t)extra);
    memcpy(b->data + lq + extra, r + 32 + lq, rest - (size_t)lq);
    c->l_qname = (uint16_t)(lq + extra); c->l_extranul = (uint8_t)extra;
    b->l_data = (int)need;
    return 0;
}

/* the contig's I reads: reads/CONTIG.cram and its .crai, scheme I (the tags cut to RG, then XE and XI; W's
 * qualities), as pack's pass wrote them. blob: per read, its record (block_size first), XI (1 byte), the length
 * of XE (4 bytes) and XE. */
static int write_ireads(pk_scan_t *s, contig_t *c, const uint8_t *blob, size_t len)
{
    kstring_t p = {0}, ix = {0};
    ksprintf(&p, "crevout:reads/%s.cram", c->name);
    ksprintf(&ix, "%s.crai", p.s);
    samFile *o = sam_open(p.s, "wc");
    bam1_t *b = bam_init1();
    int ret = -1;
    if (!o || !b || hts_set_fai_filename(o, s->ref) < 0 || hts_set_opt(o, CRAM_OPT_VERSION, "3.1") < 0 ||
        sam_hdr_write(o, s->ehdr) < 0 || sam_idx_init(o, s->ehdr, 0, ix.s) < 0) {
        tool_err(s->tool, "cannot create %s", p.s); goto done;
    }
    if (len && s->wtid != c->tid) {
        free(s->wseq); s->wseq = NULL; s->wtid = -1;
        hts_pos_t l = 0;
        if (!(s->wseq = faidx_fetch_seq64(s->wfai, c->name, 0, HTS_POS_MAX, &l))) { tool_err(s->tool, "cannot read contig %s from %s", c->name, s->ref); goto done; }
        for (hts_pos_t i = 0; i < l; i++) s->wseq[i] = (char)toupper((unsigned char)s->wseq[i]);
        s->wlen = l; s->wtid = c->tid;
    }
    for (size_t at = 0; at < len; ) {
        int32_t bs;
        if (len - at < 4) goto bad;
        memcpy(&bs, blob + at, 4);
        size_t rl = (size_t)bs + 4;
        if (bs < 32 || len - at < rl + 5 || bam_from_bytes(b, blob + at, rl) < 0) goto bad;
        at += rl;
        uint8_t xi = blob[at++];
        uint32_t xl; memcpy(&xl, blob + at, 4); at += 4;
        if (len - at < xl) goto bad;
        const char *xe = (const char *)blob + at;
        at += xl;
        uint8_t *rg = bam_aux_get(b, "RG");
        char *rgv = rg ? strdup(bam_aux2Z(rg)) : NULL;
        b->l_data = (int)(bam_get_aux(b) - b->data);
        int ok = !rg || (rgv && bam_aux_append(b, "RG", 'Z', (int)strlen(rgv) + 1, (uint8_t *)rgv) == 0);
        free(rgv);
        if (ok && xl) {
            char *x = strndup(xe, xl);
            ok = x && bam_aux_append(b, "XE", 'Z', (int)xl + 1, (uint8_t *)x) == 0;
            free(x);
        }
        if (!ok || bam_aux_append(b, "XI", 'C', 1, &xi) < 0) { tool_err(s->tool, "out of memory"); goto done; }
        long long e = crev_rewrite_quals(b, s->wseq, s->wlen, 1, 37);
        if (e < 0) { tool_err(s->tool, "out of memory"); goto done; }
        s->n[N_EXACT] += e; s->n[N_BASES] += b->core.l_qseq; s->n[N_KEPT]++; s->n_i++;
        if (sam_write1(o, s->ehdr, b) < 0) { tool_err(s->tool, "cannot write %s", p.s); goto done; }
    }
    if (sam_idx_save(o) < 0) { tool_err(s->tool, "cannot index %s", p.s); goto done; }
    ret = 0;
    goto done;
 bad:
    tool_err(s->tool, "the hc's I reads of %s are malformed", c->name);
 done:
    if (o && sam_close(o) < 0 && ret == 0) { tool_err(s->tool, "cannot finish %s", p.s); ret = -1; }
    if (b) bam_destroy1(b);
    free(p.s); free(ix.s);
    return ret;
}

int pk_contig_close(pk_scan_t *s, const char *chrom, const uint8_t *ireads, size_t len)
{
    int ret = -1;
    pthread_mutex_lock(&s->mu);
    contig_t *c = NULL;
    for (int i = 0; i < s->nc; i++) if (strcmp(s->c[i].name, chrom) == 0) { c = &s->c[i]; break; }
    if (!c || c->first < 0) { tool_err(s->tool, "%s: no records to close", chrom); goto out; }
    if (!c->seen_last || c->closed) { tool_err(s->tool, "%s: closed before its last unit, or twice", chrom); goto out; }
    c->closed = 1;
    long long se = span_end(c);
    if (c->depth) dtrack_set_end(&s->dt, se);
    if (c->depth && s->dt.hi > se + 1) { tool_err(s->tool, "%s: reads reach past the padded span", chrom); goto out; }
    /* reads after the last unit's query, inside the padded span */
    if (edge_reads(s, c, c->qe, se, c->qe, LLONG_MAX) < 0) goto out;
    if (c->depth && dtrack_close(&s->dt) < 0) goto out;
    if (ev_close_c(s, c) < 0) goto out;
    if (write_ireads(s, c, ireads, len) < 0) goto out;
    ret = 0;
 out:
    pthread_mutex_unlock(&s->mu);
    return ret;
}

int pk_single(const pk_scan_t *s) { return s && s->single; }

int pk_single_result(pk_scan_t *s, crev_external_t *x, long long ev[5], long long *n_i)
{
    for (int i = 0; i < s->nc; i++)
        if (s->c[i].first >= 0 && !s->c[i].closed) { tool_err(s->tool, "%s was not closed", s->c[i].name); return -1; }
    memcpy(x->n, s->n, sizeof x->n);
    x->n[N_NOTSEL] = s->n[N_INPUT] - s->n[N_KEPT] - s->n[N_UNMAPPED] - s->n[N_SECONDARY] - s->n[N_QCFAIL] - s->n[N_DUP] - s->n[N_MAPQ0];
    x->depth = &s->dt;
    ev[0] = s->n_pos; ev[1] = s->n_rows; ev[2] = s->n_snv; ev[3] = s->n_indel; ev[4] = s->n_in_gvcf;
    *n_i = s->n_i;
    return 0;
}
