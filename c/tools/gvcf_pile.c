/* GVCF records and pileups, shared by scantk hc-sites and scantk pack. */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/vcf.h>

#include "gvcf_pile.h"
#include "tools.h"

int split_cols(rec_t *r)
{
    char *s = r->line.s;
    for (int i = 0; i < 10; i++) {
        r->f[i] = s;
        char *t = strchr(s, '\t');
        if (!t) {
            if (i == 9) break;
            return -1;
        }
        if (i < 9) { *t = '\0'; s = t + 1; }
    }
    char *end;
    r->pos = strtoll(r->f[1], &end, 10);
    if (*end) return -1;
    /* ALT */
    size_t n = strlen(r->f[4]);
    if (n >= sizeof r->altbuf) return -1;
    memcpy(r->altbuf, r->f[4], n + 1);
    r->n_alt = 0;
    r->nonref = -1;
    for (char *a = r->altbuf; a && r->n_alt < MAX_ALT; ) {
        char *c = strchr(a, ',');
        if (c) *c = '\0';
        if (strcmp(a, "<NON_REF>") == 0) r->nonref = r->n_alt;
        r->alt[r->n_alt++] = a;
        a = c ? c + 1 : NULL;
    }
    r->parsed_sample = 0;
    return 0;
}

int parse_ints(const char *s, int *out, int max)
{
    int n = 0;
    while (*s && n < max) {
        if (*s == '.') { out[n++] = 0; s++; }
        else out[n++] = (int)strtol(s, (char **)&s, 10);
        if (*s == ',') s++;
        else break;
    }
    return n;
}

/* GT, AD and AD_MMQ1 of the single sample. */
int parse_sample(rec_t *r)
{
    if (r->parsed_sample) return 0;
    r->parsed_sample = 1;
    r->gt = NULL;
    r->ad_n = r->ad1_n = 0;
    r->dp = r->dp1 = -1;
    char *keys = r->f[8], *vals = r->f[9];
    char *nl = strchr(vals, '\n');
    if (nl) *nl = '\0';
    while (keys && vals) {
        char *kc = strchr(keys, ':'), *vc = strchr(vals, ':');
        if (kc) *kc = '\0';
        if (vc) *vc = '\0';
        if (strcmp(keys, "GT") == 0) r->gt = vals;
        else if (strcmp(keys, "AD") == 0) r->ad_n = parse_ints(vals, r->ad, MAX_ALT + 1);
        else if (strcmp(keys, "AD_MMQ1") == 0) r->ad1_n = parse_ints(vals, r->ad1, MAX_ALT + 1);
        else if (strcmp(keys, "DP") == 0) r->dp = (*vals >= '0' && *vals <= '9') ? atoi(vals) : -1;
        else if (strcmp(keys, "DP_MMQ1") == 0) r->dp1 = (*vals >= '0' && *vals <= '9') ? atoi(vals) : -1;
        keys = kc ? kc + 1 : NULL;
        vals = vc ? vc + 1 : NULL;
    }
    if (!r->gt) r->gt = "./.";
    return 0;
}

int gvcf_open(gvcf_t *g, const char *tool, const char *path, const char *region, int check)
{
    memset(g, 0, sizeof *g);
    g->tool = tool;
    g->name = path;
    if (!(g->fp = hts_open(path, "r"))) { tool_err(g->tool, "cannot open %s", path); return -1; }
    if (check) {
        bcf_hdr_t *h = bcf_hdr_read(g->fp);
        int rid = h ? bcf_hdr_name2id(h, region) : -1;
        if (rid < 0 || !h->id[BCF_DT_CTG][rid].val || h->id[BCF_DT_CTG][rid].val->info[0] <= 0) {
            tool_err(g->tool, "%s: no ##contig length for %s in the header", path, region);
            if (h) bcf_hdr_destroy(h);
            return -1;
        }
        g->length = (long long)h->id[BCF_DT_CTG][rid].val->info[0];
        bcf_hdr_destroy(h);
        g->check = 1;
        g->expect = 1;
    }
    if (!(g->tbx = tbx_index_load(path))) { tool_err(g->tool, "cannot load the tabix index of %s", path); return -1; }
    g->itr = region ? tbx_itr_querys(g->tbx, region) : tbx_itr_queryi(g->tbx, HTS_IDX_START, 0, 0);
    if (!g->itr) { tool_err(g->tool, "cannot query %s for %s", path, region ? region : "all"); return -1; }
    return 0;
}

void gvcf_close(gvcf_t *g)
{
    if (g->itr) hts_itr_destroy(g->itr);
    if (g->tbx) tbx_destroy(g->tbx);
    if (g->fp) hts_close(g->fp);
    free(g->r.line.s);
    free(g->raw.s);
    free(g->ind);
}

/* Next record; 1 at the end, -1 on error. */
int gvcf_next(gvcf_t *g)
{
    if (g->eof) return 1;
    int ret = tbx_itr_next(g->fp, g->tbx, g->itr, &g->r.line);
    if (ret < -1) { tool_err(g->tool, "error reading %s", g->name); return -1; }
    if (ret == -1) {
        g->eof = 1;
        if (g->check && !g->gap_at && g->expect != g->length + 1) g->gap_at = g->expect;
        return 1;
    }
    if (g->keep) { g->raw.l = 0; kputsn(g->r.line.s, g->r.line.l, &g->raw); }
    if (split_cols(&g->r) < 0) { tool_err(g->tool, "%s: cannot parse: %.80s", g->name, g->r.line.s); return -1; }
    if (g->keep && !(g->r.n_alt == 1 && g->r.nonref == 0)) {
        /* as bulk_indel_near: the largest alt count of an indel allele in this record */
        rec_t *r = &g->r;
        size_t lr = strlen(r->f[3]);
        int any = 0, best = 0;
        for (int i = 0; i < r->n_alt; i++) if (i != r->nonref && strlen(r->alt[i]) != lr) any = 1;
        if (any) {
            parse_sample(r);
            for (int i = 0; i < r->n_alt; i++)
                if (i != r->nonref && strlen(r->alt[i]) != lr && i + 1 < r->ad_n && r->ad[i + 1] > best) best = r->ad[i + 1];
            if (g->nind == g->mind) { g->mind = g->mind ? 2 * g->mind : 4096; g->ind = realloc(g->ind, g->mind * sizeof *g->ind); }
            g->ind[g->nind].pos = r->pos; g->ind[g->nind].reflen = (int)lr; g->ind[g->nind].maxalt = best;
            g->nind++;
            if ((int)lr > g->maxreflen) g->maxreflen = (int)lr;
        }
    }
    if (g->check) {
        if (!g->gap_at && g->r.pos != g->expect) g->gap_at = g->expect;
        g->expect = g->r.pos + 1;
    }
    return 0;
}

int find_alt(const rec_t *r, const char *alt)
{
    for (int i = 0; i < r->n_alt; i++)
        if (i != r->nonref && strcmp(r->alt[i], alt) == 0) return i;
    return -1;
}

/* Counts of (ref, alt) for the site's alleles in a record at its position.
 * Returns 1 when the record has the allele itself, 0 when <NON_REF> stands for it. */
int site_counts(rec_t *r, const char *ref, const char *alt, int *cref, int *calt, int *calt1)
{
    parse_sample(r);
    int i = strcmp(r->f[3], ref) == 0 ? find_alt(r, alt) : -1;
    int own = i >= 0;
    if (!own) i = r->nonref;
    *cref = r->ad_n > 0 ? r->ad[0] : 0;
    *calt = (i >= 0 && i + 1 < r->ad_n) ? r->ad[i + 1] : 0;
    if (calt1) *calt1 = (i >= 0 && i + 1 < r->ad1_n) ? r->ad1[i + 1] : (r->ad1_n ? 0 : -1);
    return own;
}

char *ref_seq(faidx_t *fai, const char *chrom, long long beg0, long long end0)
{
    hts_pos_t len;
    char *s = faidx_fetch_seq64(fai, chrom, beg0, end0, &len);
    if (s) for (char *t = s; *t; t++) if (*t >= 'a' && *t <= 'z') *t -= 32;
    return s;
}

int add_indel(trig_t *t, long long anchor, const char *ref, const char *alt)
{
    for (int j = 0; j < t->nind; j++)
        if (t->ind[j].anchor == anchor && strcmp(t->ind[j].ref, ref) == 0 && strcmp(t->ind[j].alt, alt) == 0) { t->ind[j].n++; return 0; }
    if (t->nind == t->mind) { t->mind = t->mind ? 2 * t->mind : 2; t->ind = realloc(t->ind, t->mind * sizeof *t->ind); }
    indel_t *x = &t->ind[t->nind++];
    x->ref = strdup(ref); x->alt = strdup(alt); x->n = 1; x->anchor = anchor;
    return 0;
}

/* Add one read to a position's counts (anchors pos-1 and pos). */
int pile_read(faidx_t *fai, const char *tool, const char *chrom, const bam1_t *b, trig_t *t)
{
    long long a[2] = {t->pos - 2, t->pos - 1};   /* 0-based anchors */
    const uint32_t *cig = bam_get_cigar(b);
    const uint8_t *seq = bam_get_seq(b), *qual = bam_get_qual(b);
    long long rp = b->core.pos, qp = 0;
    int nc = (int)b->core.n_cigar;
    for (int k = 0; k < nc && rp <= a[1]; k++) {
        int op = bam_cigar_op(cig[k]);
        long long L = bam_cigar_oplen(cig[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            for (int w = 0; w < 2; w++) {
                if (a[w] < rp || a[w] >= rp + L) continue;
                long long qi = qp + (a[w] - rp);
                int nop = (a[w] == rp + L - 1 && k + 1 < nc) ? (int)bam_cigar_op(cig[k + 1]) : -1;
                if (nop == BAM_CINS || nop == BAM_CDEL) {
                    long long n = bam_cigar_oplen(cig[k + 1]);
                    char *rs = ref_seq(fai, chrom, a[w], nop == BAM_CDEL ? a[w] + n : a[w]);
                    if (!rs) { tool_err(tool, "cannot read the reference at %s:%lld", chrom, a[w] + 1); return -1; }
                    char r0[2] = {rs[0], 0};
                    if (nop == BAM_CINS) {
                        kstring_t al = {0};
                        kputc(rs[0], &al);
                        for (long long j = 0; j < n; j++) kputc(seq_nt16_str[bam_seqi(seq, qi + 1 + j)], &al);
                        add_indel(t, a[w] + 1, r0, al.s);
                        free(al.s);
                    } else {
                        add_indel(t, a[w] + 1, rs, r0);
                    }
                    free(rs);
                } else {
                    t->iref[w]++;
                }
                if (w == 1 && qual[qi] >= 10) {
                    int c = seq_nt16_str[bam_seqi(seq, qi)];
                    int bi = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1;
                    if (bi >= 0) t->cnt[bi]++;
                }
            }
            rp += L; qp += L;
        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) qp += L;
        else if (op == BAM_CDEL || op == BAM_CREF_SKIP) rp += L;
    }
    return 0;
}

/* ---- One count per read pair (off by default: scantk pack --count-pairs-once, collate SCANTK_COLLATE_PAIR_ONCE=1).
 * At each site, a read whose mate is mapped to the same contig keeps what it added (its contribution).
 * When its mate adds to the same site: the same contribution is not counted again; a different one
 * keeps the mate with the higher base quality at the site, and neither on a tie. */

uint64_t qhash(const char *s)
{
    uint64_t h = 1469598103934665603ULL;
    for (; *s; s++) { h ^= (unsigned char)*s; h *= 1099511628211ULL; }
    return h;
}

static void contrib_free(contrib_t *c)
{
    for (int j = 0; j < c->nind; j++) { free(c->ind[j].ref); free(c->ind[j].alt); }
    free(c->ind); c->ind = NULL; c->nind = 0;
}

void pend_free(pend_t *p)
{
    if (!p) return;
    for (size_t i = 0; i < p->n; i++) contrib_free(&p->v[i]);
    free(p->v); p->v = NULL; p->n = p->m = 0;
}

/* Base quality at 0-based reference position rp, or -1 if the read has no base there. */
static int qual_at(const bam1_t *b, long long rp)
{
    const uint32_t *cig = bam_get_cigar(b);
    long long r = b->core.pos, q = 0;
    for (uint32_t k = 0; k < b->core.n_cigar; k++) {
        int op = bam_cigar_op(cig[k]); long long L = bam_cigar_oplen(cig[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            if (rp >= r && rp < r + L) return bam_get_qual(b)[q + (rp - r)];
            r += L; q += L;
        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) q += L;
        else if (op == BAM_CDEL || op == BAM_CREF_SKIP) { if (rp >= r && rp < r + L) return -1; r += L; }
    }
    return -1;
}

static int contrib_same(const contrib_t *a, const contrib_t *b)
{
    for (int i = 0; i < 4; i++) if (a->cnt[i] != b->cnt[i]) return 0;
    if (a->iref[0] != b->iref[0] || a->iref[1] != b->iref[1] || a->nind != b->nind) return 0;
    for (int j = 0; j < a->nind; j++)
        if (a->ind[j].anchor != b->ind[j].anchor || strcmp(a->ind[j].ref, b->ind[j].ref) || strcmp(a->ind[j].alt, b->ind[j].alt)) return 0;
    return 1;
}

/* Add (sign 1) or remove (sign -1) a contribution from a site's counts. */
static void contrib_apply(trig_t *t, const contrib_t *c, int sign)
{
    for (int i = 0; i < 4; i++) t->cnt[i] += sign * c->cnt[i];
    t->iref[0] += sign * c->iref[0]; t->iref[1] += sign * c->iref[1];
    for (int j = 0; j < c->nind; j++) {
        if (sign > 0) { add_indel(t, c->ind[j].anchor, c->ind[j].ref, c->ind[j].alt); continue; }
        for (int k = 0; k < t->nind; k++)
            if (t->ind[k].anchor == c->ind[j].anchor && strcmp(t->ind[k].ref, c->ind[j].ref) == 0 && strcmp(t->ind[k].alt, c->ind[j].alt) == 0) { t->ind[k].n--; break; }
    }
}

/* pile_read with one count per pair (see above). */
int pile_pair(faidx_t *fai, const char *tool, const char *chrom, const bam1_t *b, trig_t *t, pend_t *pd)
{
    uint16_t f = b->core.flag;
    if (!(f & BAM_FPAIRED) || (f & BAM_FMUNMAP) || b->core.mtid != b->core.tid) return pile_read(fai, tool, chrom, b, t);
    trig_t s; memset(&s, 0, sizeof s); s.pos = t->pos; s.refb = t->refb;
    if (pile_read(fai, tool, chrom, b, &s) < 0) { for (int j = 0; j < s.nind; j++) { free(s.ind[j].ref); free(s.ind[j].alt); } free(s.ind); return -1; }
    contrib_t c; memset(&c, 0, sizeof c);
    memcpy(c.cnt, s.cnt, sizeof c.cnt); memcpy(c.iref, s.iref, sizeof c.iref);
    c.nind = s.nind; c.ind = s.nind ? calloc(s.nind, sizeof *c.ind) : NULL;
    for (int j = 0; j < s.nind; j++) { c.ind[j].anchor = s.ind[j].anchor; c.ind[j].ref = s.ind[j].ref; c.ind[j].alt = s.ind[j].alt; }
    free(s.ind);
    c.h = qhash(bam_get_qname(b)); c.q = qual_at(b, t->pos - 1);
    size_t k = 0;
    while (k < pd->n && pd->v[k].h != c.h) k++;
    if (k == pd->n) {   /* first of the pair here: count it, remember it */
        contrib_apply(t, &c, 1);
        if (pd->n == pd->m) { pd->m = pd->m ? 2 * pd->m : 8; pd->v = realloc(pd->v, pd->m * sizeof *pd->v); }
        pd->v[pd->n++] = c;
        return 0;
    }
    contrib_t *e = &pd->v[k];
    if (!contrib_same(&c, e)) {
        if (c.q > e->q) { contrib_apply(t, e, -1); contrib_apply(t, &c, 1); }
        else if (c.q == e->q) contrib_apply(t, e, -1);
    }
    contrib_free(&c); contrib_free(e);
    pd->v[k] = pd->v[--pd->n];
    return 0;
}
