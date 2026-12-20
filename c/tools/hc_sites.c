/* scantk hc-sites: pass 1 of rough calling, the cell's site table.
 *
 * Reads the cell's per-base GVCF (scantk hc, BP_RESOLUTION: one record per position), the
 * bulk's per-base GVCF and the bulk's phased hSNP table (scantk bulk), and writes one row
 * per site that pass 2 scores:
 *   - every allele the cell's GVCF calls (a real ALT, not <NON_REF>) with at least one alt read;
 *   - every hSNP in the phased table, whether or not the cell has alt reads there (D2: the
 *     cell's AD must be reported at every hSNP the bulk is reasonably sure of).
 *
 * Counts at a site come from the GVCF record at its position. When the record has the site's
 * allele, from its AD; when it does not (a reference block, or another allele), the ref count
 * is AD[REF] and the alt count is AD[<NON_REF>], the reads with any other base there.
 * sc.allele and bulk.allele say which (1: the allele's own count). HC computes both from the
 * reads it keeps (MAPQ >= 60, base quality >= 10), in active regions and out of them.
 *
 * Indels are named differently by cell and bulk at times. bulk.indel.near is the largest
 * alt count the bulk has for any indel allele within --indel-window bases.
 *
 * Pileup rows (--reads, -T): per-cell hc does not always make an allele from the cell's alt
 * reads, which then only count toward <NON_REF> in a reference block (SCAN2's joint calling,
 * with the bulk and other cells, sometimes does). At every reference-block position with
 * AD[<NON_REF>] >= --pileup-min-alt that is not an hSNP, the cell's reads (MAPQ >= 60; for
 * bases, base quality >= 10; no duplicates, secondary, supplementary or QC-failed reads) are
 * piled up: every non-reference base there becomes an SNV row, and every insertion
 * or deletion anchored there or one base before (a deletion's reads count toward <NON_REF>
 * from its first deleted base) becomes an indel row, when at least --pileup-min-alt reads
 * carry it. Their counts come from the pileup (sc.allele 2): for an SNV the reads with the
 * reference base and the alt base; for an indel the reads through the anchor without an indel
 * there and the reads with this one. Rows the GVCF already has are not repeated. Bulk counts
 * are as for any site; dbsnp comes from --dbsnp (the GVCFs' reference blocks carry no ID).
 *
 * The output is bgzipped and tabix-indexed (-s 1 -b 2 -e 2 -S 1).
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <getopt.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>

#include "tools.h"

#define TOOL "hc-sites"
#define MAX_ALT 16

/* A GVCF record, parsed as far as needed. */
typedef struct {
    kstring_t line;
    char *f[10];            /* the ten columns, NUL-terminated in line */
    long long pos;
    int n_alt;              /* ALT alleles, <NON_REF> included */
    char *alt[MAX_ALT];
    int nonref;             /* index of <NON_REF> in alt, -1 if none */
    int parsed_sample;
    char *gt;
    int ad[MAX_ALT + 1], ad_n;
    int ad1[MAX_ALT + 1], ad1_n;   /* AD_MMQ1 */
    char altbuf[1024];
} rec_t;

typedef struct {
    htsFile *fp;
    tbx_t *tbx;
    hts_itr_t *itr;
    const char *name;
    rec_t r;
    int eof;
    /* whole-chromosome check: one record at every position 1..length */
    int check;
    long long length, expect, gap_at;
    /* for pileup rows (bulk only): each record's unparsed line, and every indel record */
    int keep;
    kstring_t raw;
    struct bindel { long long pos; int reflen, maxalt; } *ind;
    size_t nind, mind;
    int maxreflen;
} gvcf_t;

static int parse_sample(rec_t *r);

static int split_cols(rec_t *r)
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

static int parse_ints(const char *s, int *out, int max)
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
static int parse_sample(rec_t *r)
{
    if (r->parsed_sample) return 0;
    r->parsed_sample = 1;
    r->gt = NULL;
    r->ad_n = r->ad1_n = 0;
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
        keys = kc ? kc + 1 : NULL;
        vals = vc ? vc + 1 : NULL;
    }
    if (!r->gt) r->gt = "./.";
    return 0;
}

static int gvcf_open(gvcf_t *g, const char *path, const char *region, int check)
{
    memset(g, 0, sizeof *g);
    g->name = path;
    if (!(g->fp = hts_open(path, "r"))) { tool_err(TOOL, "cannot open %s", path); return -1; }
    if (check) {
        bcf_hdr_t *h = bcf_hdr_read(g->fp);
        int rid = h ? bcf_hdr_name2id(h, region) : -1;
        if (rid < 0 || !h->id[BCF_DT_CTG][rid].val || h->id[BCF_DT_CTG][rid].val->info[0] <= 0) {
            tool_err(TOOL, "%s: no ##contig length for %s in the header", path, region);
            if (h) bcf_hdr_destroy(h);
            return -1;
        }
        g->length = (long long)h->id[BCF_DT_CTG][rid].val->info[0];
        bcf_hdr_destroy(h);
        g->check = 1;
        g->expect = 1;
    }
    if (!(g->tbx = tbx_index_load(path))) { tool_err(TOOL, "cannot load the tabix index of %s", path); return -1; }
    g->itr = region ? tbx_itr_querys(g->tbx, region) : tbx_itr_queryi(g->tbx, HTS_IDX_START, 0, 0);
    if (!g->itr) { tool_err(TOOL, "cannot query %s for %s", path, region ? region : "all"); return -1; }
    return 0;
}

static void gvcf_close(gvcf_t *g)
{
    if (g->itr) hts_itr_destroy(g->itr);
    if (g->tbx) tbx_destroy(g->tbx);
    if (g->fp) hts_close(g->fp);
    free(g->r.line.s);
    free(g->raw.s);
    free(g->ind);
}

/* Next record; 1 at the end, -1 on error. */
static int gvcf_next(gvcf_t *g)
{
    if (g->eof) return 1;
    int ret = tbx_itr_next(g->fp, g->tbx, g->itr, &g->r.line);
    if (ret < -1) { tool_err(TOOL, "error reading %s", g->name); return -1; }
    if (ret == -1) {
        g->eof = 1;
        if (g->check && !g->gap_at && g->expect != g->length + 1) g->gap_at = g->expect;
        return 1;
    }
    if (g->keep) { g->raw.l = 0; kputsn(g->r.line.s, g->r.line.l, &g->raw); }
    if (split_cols(&g->r) < 0) { tool_err(TOOL, "%s: cannot parse: %.80s", g->name, g->r.line.s); return -1; }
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

static int find_alt(const rec_t *r, const char *alt)
{
    for (int i = 0; i < r->n_alt; i++)
        if (i != r->nonref && strcmp(r->alt[i], alt) == 0) return i;
    return -1;
}

/* Counts of (ref, alt) for the site's alleles in a record at its position.
 * Returns 1 when the record has the allele itself, 0 when <NON_REF> stands for it. */
static int site_counts(rec_t *r, const char *ref, const char *alt, int *cref, int *calt, int *calt1)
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

/* The phased hSNP table, read whole for the region. */
typedef struct { long long pos; char *ref, *alt, *gt; } hsnp_t;
typedef struct { hsnp_t *v; size_t n, m; } hsnps_t;

static int load_hsnps(const char *path, const char *region, hsnps_t *h)
{
    htsFile *fp = hts_open(path, "r");
    tbx_t *tbx = fp ? tbx_index_load(path) : NULL;
    if (!tbx) { tool_err(TOOL, "cannot open %s and its tabix index", path); if (fp) hts_close(fp); return -1; }
    hts_itr_t *itr = region ? tbx_itr_querys(tbx, region) : tbx_itr_queryi(tbx, HTS_IDX_START, 0, 0);
    kstring_t s = {0};
    int ret = 0, r;
    while (itr && (r = tbx_itr_next(fp, tbx, itr, &s)) >= 0) {
        char *c[5]; char *p = s.s;
        for (int i = 0; i < 5; i++) { c[i] = p; p = strchr(p, '\t'); if (i < 4) { if (!p) { ret = -1; break; } *p++ = '\0'; } }
        if (ret < 0) { tool_err(TOOL, "%s: expected 5 columns", path); break; }
        if (p) *p = '\0';
        if (h->n == h->m) { h->m = h->m ? 2 * h->m : 4096; h->v = realloc(h->v, h->m * sizeof *h->v); }
        hsnp_t *x = &h->v[h->n++];
        x->pos = atoll(c[1]); x->ref = strdup(c[2]); x->alt = strdup(c[3]); x->gt = strdup(c[4]);
        if (h->n > 1 && x->pos < h->v[h->n - 2].pos) { tool_err(TOOL, "%s is not sorted", path); ret = -1; break; }
    }
    if (!itr) { tool_err(TOOL, "cannot query %s", path); ret = -1; }
    free(s.s);
    if (itr) hts_itr_destroy(itr);
    tbx_destroy(tbx);
    hts_close(fp);
    return ret;
}

/* Largest bulk alt count for an indel allele within w of pos (a second reader). */
static int bulk_indel_near(gvcf_t *b2, const char *chrom, long long pos, int w)
{
    char reg[512];
    snprintf(reg, sizeof reg, "%s:%lld-%lld", chrom, pos > w ? pos - w : 1, pos + w);
    hts_itr_t *itr = tbx_itr_querys(b2->tbx, reg);
    if (!itr) return 0;
    int best = 0;
    while (tbx_itr_next(b2->fp, b2->tbx, itr, &b2->r.line) >= 0) {
        if (split_cols(&b2->r) < 0) continue;
        rec_t *r = &b2->r;
        if (r->n_alt == 1 && r->nonref == 0) continue;
        int any = 0;
        size_t lr = strlen(r->f[3]);
        for (int i = 0; i < r->n_alt; i++) if (i != r->nonref && strlen(r->alt[i]) != lr) any = 1;
        if (!any) continue;
        parse_sample(r);
        for (int i = 0; i < r->n_alt; i++)
            if (i != r->nonref && strlen(r->alt[i]) != lr && i + 1 < r->ad_n && r->ad[i + 1] > best)
                best = r->ad[i + 1];
    }
    hts_itr_destroy(itr);
    return best;
}

static const char *muttype(const char *ref, const char *alt)
{
    size_t a = strlen(ref), b = strlen(alt);
    if (a == 1 && b == 1) return "snv";
    if (a != b) return "indel";
    return NULL;   /* MNPs: SCAN2 analyzes SNVs and indels only */
}

static int is_haploid(const char *chrom, char **hap, int nhap)
{
    for (int i = 0; i < nhap; i++) if (strcmp(chrom, hap[i]) == 0) return 1;
    return 0;
}

/* All rows are kept and written sorted at the end: pileup indel rows can sit one base before
 * the position that found them. */
typedef struct { long long pos; int kind; long seq; char *ref, *alt, *line; } row_t;
typedef struct { row_t *v; size_t n, m; } rows_t;

static void rows_push(rows_t *R, long long pos, int kind, const char *ref, const char *alt, const char *line)
{
    if (R->n == R->m) { R->m = R->m ? 2 * R->m : 65536; R->v = realloc(R->v, R->m * sizeof *R->v); }
    row_t *x = &R->v[R->n];
    x->pos = pos; x->kind = kind; x->seq = (long)R->n; x->ref = strdup(ref); x->alt = strdup(alt); x->line = strdup(line);
    R->n++;
}

static int row_cmp(const void *a, const void *b)
{
    const row_t *x = a, *y = b;
    if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
    if (x->kind != y->kind) return x->kind - y->kind;
    return x->seq < y->seq ? -1 : x->seq > y->seq;
}

/* The cell's reads, for pileups. */
typedef struct {
    samFile *sf; sam_hdr_t *hdr; hts_idx_t *idx; faidx_t *fai; bam1_t *b;
    int min_alt;
    long long n_pos, n_snv, n_indel;
} pile_t;

typedef struct { char *ref, *alt; int n; long long anchor; } indel_t;

static char *ref_seq(pile_t *P, const char *chrom, long long beg0, long long end0)   /* [beg0, end0], 0-based */
{
    hts_pos_t len;
    char *s = faidx_fetch_seq64(P->fai, chrom, beg0, end0, &len);
    if (s) for (char *t = s; *t; t++) if (*t >= 'a' && *t <= 'z') *t -= 32;
    return s;
}

/* A position to pile up, with its counts: bases at pos, reads through anchors pos-1 and pos
 * without an indel there, and the indel alleles anchored at either. */
typedef struct {
    long long pos; char refb;
    int cnt[4], iref[2];
    int nind, mind; indel_t *ind;
} trig_t;
typedef struct { trig_t *v; size_t n, m; } trigs_t;

static int add_indel(trig_t *t, long long anchor, const char *ref, const char *alt)
{
    for (int j = 0; j < t->nind; j++)
        if (t->ind[j].anchor == anchor && strcmp(t->ind[j].ref, ref) == 0 && strcmp(t->ind[j].alt, alt) == 0) { t->ind[j].n++; return 0; }
    if (t->nind == t->mind) { t->mind = t->mind ? 2 * t->mind : 2; t->ind = realloc(t->ind, t->mind * sizeof *t->ind); }
    indel_t *x = &t->ind[t->nind++];
    x->ref = strdup(ref); x->alt = strdup(alt); x->n = 1; x->anchor = anchor;
    return 0;
}

/* Add one read to a position's counts (anchors pos-1 and pos). */
static int pile_read(pile_t *P, const char *chrom, const bam1_t *b, trig_t *t)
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
                int nop = (a[w] == rp + L - 1 && k + 1 < nc) ? bam_cigar_op(cig[k + 1]) : -1;
                if (nop == BAM_CINS || nop == BAM_CDEL) {
                    long long n = bam_cigar_oplen(cig[k + 1]);
                    char *rs = ref_seq(P, chrom, a[w], nop == BAM_CDEL ? a[w] + n : a[w]);
                    if (!rs) { tool_err(TOOL, "cannot read the reference at %s:%lld", chrom, a[w] + 1); return -1; }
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

/* One sequential pass through the chromosome's reads, counting at every position in T. */
static int pile_pass(pile_t *P, const char *chrom, trigs_t *T)
{
    if (!T->n) return 0;
    int tid = sam_hdr_name2tid(P->hdr, chrom);
    if (tid < 0) { tool_err(TOOL, "contig %s is not in the reads' header", chrom); return -1; }
    hts_itr_t *itr = sam_itr_queryi(P->idx, tid, T->v[0].pos - 2, T->v[T->n - 1].pos);
    if (!itr) { tool_err(TOOL, "cannot query the reads on %s", chrom); return -1; }
    size_t lo = 0;
    int r, ret = 0;
    while ((r = sam_itr_next(P->sf, itr, P->b)) >= 0) {
        bam1_t *b = P->b;
        uint16_t f = b->core.flag;
        if (b->core.qual < 60 || (f & (BAM_FUNMAP | BAM_FDUP | BAM_FQCFAIL | BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) continue;
        long long rs = b->core.pos, re = bam_endpos(b);   /* [rs, re), 0-based */
        /* positions whose anchors (pos-2, pos-1, 0-based) overlap the read: pos in [rs+1, re+1] */
        while (lo < T->n && T->v[lo].pos < rs + 1) lo++;
        for (size_t i = lo; i < T->n && T->v[i].pos <= re + 1; i++)
            if (pile_read(P, chrom, b, &T->v[i]) < 0) { ret = -1; break; }
        if (ret < 0) break;
    }
    hts_itr_destroy(itr);
    if (r < -1) { tool_err(TOOL, "error reading the reads on %s", chrom); return -1; }
    return ret;
}

/* dbSNP ID for an allele, "." if none. */
static void dbsnp_id(htsFile *fp, tbx_t *tbx, const char *chrom, long long pos, const char *ref, const char *alt, kstring_t *id, kstring_t *tmp)
{
    id->l = 0; kputc('.', id);
    if (!fp) return;
    char reg[512];
    snprintf(reg, sizeof reg, "%s:%lld-%lld", chrom, pos, pos);
    hts_itr_t *itr = tbx_itr_querys(tbx, reg);
    if (!itr) return;
    while (tbx_itr_next(fp, tbx, itr, tmp) >= 0) {
        char *c[5], *s = tmp->s;
        int k;
        for (k = 0; k < 5; k++) { c[k] = s; s = strchr(s, '\t'); if (!s) break; *s++ = '\0'; }
        if (k < 4 || atoll(c[1]) != pos || strcmp(c[3], ref) != 0) continue;
        for (char *t = strtok(c[4], ","); t; t = strtok(NULL, ","))
            if (strcmp(t, alt) == 0) { id->l = 0; kputs(c[2], id); hts_itr_destroy(itr); return; }
    }
    hts_itr_destroy(itr);
}


/* Bulk records saved for pileup rows: (pos, unparsed line), in increasing pos. */
typedef struct { long long pos; char *line; } bline_t;
typedef struct { bline_t *v; size_t n, m; } blines_t;

static void bsave(blines_t *S, gvcf_t *g)
{
    if (S->n && S->v[S->n - 1].pos == g->r.pos) return;
    if (S->n == S->m) { S->m = S->m ? 2 * S->m : 65536; S->v = realloc(S->v, S->m * sizeof *S->v); }
    S->v[S->n].pos = g->r.pos; S->v[S->n].line = strdup(g->raw.s);
    S->n++;
}

static rec_t *bfind(const blines_t *S, long long pos, rec_t *tmp)
{
    size_t lo = 0, hi = S->n;
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (S->v[mid].pos < pos) lo = mid + 1; else hi = mid; }
    if (lo == S->n || S->v[lo].pos != pos) return NULL;
    tmp->line.l = 0; kputs(S->v[lo].line, &tmp->line);
    return split_cols(tmp) == 0 ? tmp : NULL;
}

/* bulk_indel_near from the bulk's indel records: those whose span overlaps [pos-w, pos+w],
 * as a tabix query of that region returns them. */
static int bulk_near_saved(const gvcf_t *g, long long pos, int w)
{
    long long lo_pos = (pos > w ? pos - w : 1), hi_pos = pos + w;
    size_t lo = 0, hi = g->nind;
    long long from = lo_pos - g->maxreflen;
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (g->ind[mid].pos < from) lo = mid + 1; else hi = mid; }
    int best = 0;
    for (size_t i = lo; i < g->nind && g->ind[i].pos <= hi_pos; i++)
        if (g->ind[i].pos + g->ind[i].reflen - 1 >= lo_pos && g->ind[i].maxalt > best) best = g->ind[i].maxalt;
    return best;
}

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk hc-sites -c CELL.g.vcf.gz -b BULK.g.vcf.gz -p PHASED.tsv.gz -o OUT.tsv.gz\n"
        "                       -r CHROM [--haploid CHR,...] [--indel-window INT]\n"
        "\n"
        "Pass 1 of rough calling: the cell's site table (every allele the cell's GVCF calls with\n"
        "alt reads, and every phased hSNP), with the cell's and the bulk's counts from their\n"
        "per-base GVCFs. Inputs may be CREV members (crev:FILE!/MEMBER##idx##crev:FILE!/MEMBER.tbi).\n"
        "  -r CHROM           one chromosome (or part of one, CHROM:START-END, for tests)\n"
        "  --haploid LIST     chromosomes whose training hSNPs are 1|1: a male sample's X,Y (or chrX,chrY);\n"
        "                     default none (female, or autosomes)\n"
        "  --indel-window W   bulk.indel.near looks W bases either side (default 10)\n"
        "  --partial          do not require whole-chromosome GVCFs (tests only)\n"
        "  --reads FILE       the cell's reads (BAM/CRAM or crev:CELL.crev!/reads.cram): add pileup rows for\n"
        "                     alleles hc left in <NON_REF> (needs -T)\n"
        "  -T REF.fa          reference, for pileup rows\n"
        "  --dbsnp VCF.gz     dbSNP (tabix-indexed), for pileup rows' dbsnp column\n"
        "  --pileup-min-alt N pile up where AD[<NON_REF>] >= N; keep alleles with >= N reads (default 2)\n"
        "\n"
        "With -r CHROM, both GVCFs must be whole-chromosome per-base GVCFs: one record at every position\n"
        "from 1 to the chromosome's length (hc writes them over N bases too). hc may run per chromosome\n"
        "or split however the user likes, but split parts must be gathered into whole chromosomes first.\n");
}

int hc_sites_main(int argc, char **argv)
{
    enum { OPT_HAPLOID = 1000, OPT_WINDOW, OPT_PARTIAL, OPT_READS, OPT_DBSNP, OPT_PMIN };
    static const struct option lopts[] = {
        {"cell", required_argument, NULL, 'c'}, {"bulk", required_argument, NULL, 'b'},
        {"phased", required_argument, NULL, 'p'}, {"output", required_argument, NULL, 'o'},
        {"region", required_argument, NULL, 'r'}, {"haploid", required_argument, NULL, OPT_HAPLOID},
        {"indel-window", required_argument, NULL, OPT_WINDOW}, {"partial", no_argument, NULL, OPT_PARTIAL},
        {"reads", required_argument, NULL, OPT_READS}, {"dbsnp", required_argument, NULL, OPT_DBSNP},
        {"pileup-min-alt", required_argument, NULL, OPT_PMIN}, {"reference", required_argument, NULL, 'T'},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}};
    const char *cell = NULL, *bulk = NULL, *phased = NULL, *output = NULL, *region = NULL;
    const char *reads = NULL, *refpath = NULL, *dbsnp_path = NULL;
    char *haploid_arg = strdup("");
    int window = 10, partial = 0, pmin = 2, c;
    while ((c = getopt_long(argc, argv, "c:b:p:o:r:T:h", lopts, NULL)) != -1) {
        switch (c) {
        case 'c': cell = optarg; break;
        case 'b': bulk = optarg; break;
        case 'p': phased = optarg; break;
        case 'o': output = optarg; break;
        case 'r': region = optarg; break;
        case OPT_HAPLOID: free(haploid_arg); haploid_arg = strdup(optarg); break;
        case OPT_WINDOW: window = atoi(optarg); break;
        case OPT_PARTIAL: partial = 1; break;
        case OPT_READS: reads = optarg; break;
        case OPT_DBSNP: dbsnp_path = optarg; break;
        case OPT_PMIN: pmin = atoi(optarg); break;
        case 'T': refpath = optarg; break;
        case 'h': usage(stdout); free(haploid_arg); return 0;
        default: usage(stderr); free(haploid_arg); return 2;
        }
    }
    if (!cell || !bulk || !phased || !output || !region || optind != argc || (reads && !refpath) || pmin < 1) {
        usage(stderr); free(haploid_arg); return 2;
    }
    char *hap[64]; int nhap = 0;
    for (char *t = strtok(haploid_arg, ","); t && nhap < 64; t = strtok(NULL, ",")) hap[nhap++] = t;

    int ret = 1;
    gvcf_t gc, gb, gb2;
    memset(&gc, 0, sizeof gc); memset(&gb, 0, sizeof gb); memset(&gb2, 0, sizeof gb2);
    hsnps_t hs = {0};
    BGZF *out = NULL;
    kstring_t o = {0}, idk = {0}, tmpk = {0};
    long long n_rows = 0, n_hsnp = 0, n_cand = 0, n_cell_missing = 0, n_pile_rows = 0;
    rows_t R = {0};
    blines_t S = {0};
    rec_t btmp; memset(&btmp, 0, sizeof btmp);
    pile_t P; memset(&P, 0, sizeof P); P.min_alt = pmin;
    htsFile *dbfp = NULL; tbx_t *dbtbx = NULL;
    trigs_t T = {0};
    char *chrom = NULL;

    int whole = strchr(region, ':') == NULL;
    if (!whole)
        fprintf(stderr, "scantk hc-sites: WARNING: %s is part of a chromosome; AB fits, phasing and the CIGAR "
                "null use whole chromosomes, so results depend on the split. Use whole chromosomes for real runs.\n",
                region);
    if (gvcf_open(&gc, cell, region, whole && !partial) < 0 || gvcf_open(&gb, bulk, region, whole && !partial) < 0
        || gvcf_open(&gb2, bulk, region, 0) < 0)
        goto done;
    if (load_hsnps(phased, region, &hs) < 0) goto done;
    if (reads) {
        if (!(P.sf = sam_open(reads, "r")) || hts_set_fai_filename(P.sf, refpath) < 0 || !(P.hdr = sam_hdr_read(P.sf))
            || !(P.idx = sam_index_load(P.sf, reads))) { tool_err(TOOL, "cannot open %s with its index", reads); goto done; }
        hts_set_opt(P.sf, CRAM_OPT_REQUIRED_FIELDS, SAM_RNAME | SAM_POS | SAM_FLAG | SAM_MAPQ | SAM_CIGAR | SAM_SEQ | SAM_QUAL);
        if (!(P.fai = fai_load(refpath))) { tool_err(TOOL, "cannot load the index of %s", refpath); goto done; }
        P.b = bam_init1();
    }
    if (dbsnp_path && (!(dbfp = hts_open(dbsnp_path, "r")) || !(dbtbx = tbx_index_load(dbsnp_path)))) {
        tool_err(TOOL, "cannot open %s and its tabix index", dbsnp_path); goto done;
    }
    /* Pileup rows look up dbSNP by position, in nearly sorted order: cache
     * decompressed blocks so neighbouring lookups do not decompress the same block again. */
    if (dbfp && dbfp->format.compression == bgzf) bgzf_set_cache_size(dbfp->fp.bgzf, 16 << 20);
    if (!(out = bgzf_open(output, "w"))) { tool_err(TOOL, "cannot create %s", output); goto done; }
    const char *hdr = "#chr\tpos\tdbsnp\trefnt\taltnt\tmuttype\tsc.gt\tscref\tscalt\tsc.allele\t"
                      "bulk.gt\tbref\tbalt\tbalt.lowmq\tbulk.allele\tbulk.indel.near\tphased.gt\ttraining.site\n";
    if (bgzf_write(out, hdr, strlen(hdr)) < 0) goto werr;

    size_t hi = 0;
    if (reads) gb.keep = 1;
    int rb = gvcf_next(&gb);
    if (rb < 0) goto done;
    for (;;) {
        int rc = gvcf_next(&gc);
        if (rc < 0) goto done;
        if (rc > 0) break;
        rec_t *cr = &gc.r;
        long long pos = cr->pos;
        /* hSNPs before this position have no cell record (outside the cell's GVCF) */
        while (hi < hs.n && hs.v[hi].pos < pos) { n_cell_missing++; hi++; }
        int has_hsnp = hi < hs.n && hs.v[hi].pos == pos;
        int has_call = !(cr->n_alt == 1 && cr->nonref == 0);
        if (!has_hsnp && !has_call) {
            if (!P.sf) continue;
            parse_sample(cr);
            if (cr->ad_n < 2 || cr->ad[1] < pmin) continue;
            /* the bulk's records at pos-1 and pos, for the rows this may make */
            for (long long q = pos - 1; q <= pos; q++) {
                while (rb == 0 && gb.r.pos < q) rb = gvcf_next(&gb);
                if (rb < 0) goto done;
                if (rb == 0 && gb.r.pos == q && strcmp(gb.r.f[0], cr->f[0]) == 0) bsave(&S, &gb);
            }
            if (T.n == T.m) { T.m = T.m ? 2 * T.m : 65536; T.v = realloc(T.v, T.m * sizeof *T.v); }
            trig_t *t = &T.v[T.n++];
            memset(t, 0, sizeof *t);
            t->pos = pos; t->refb = cr->f[3][0];
            if (!chrom) chrom = strdup(cr->f[0]);
            continue;
        }
        /* the bulk's record at this position */
        while (rb == 0 && gb.r.pos < pos) rb = gvcf_next(&gb);
        if (rb < 0) goto done;
        rec_t *br = (rb == 0 && gb.r.pos == pos && strcmp(gb.r.f[0], cr->f[0]) == 0) ? &gb.r : NULL;

        /* rows: the hSNP(s) here, then the cell's own alleles not already written */
        const char *done_alt[MAX_ALT + 8]; int ndone = 0;
        for (int pass = 0; pass < 2; pass++) {
            int nsites = pass == 0 ? 0 : cr->n_alt;
            size_t h0 = hi;
            if (pass == 0) while (hi < hs.n && hs.v[hi].pos == pos) { hi++; nsites++; }
            for (int k = 0; k < nsites; k++) {
                const char *ref, *alt, *pgt = "";
                if (pass == 0) { ref = hs.v[h0 + k].ref; alt = hs.v[h0 + k].alt; pgt = hs.v[h0 + k].gt; }
                else {
                    if (k == cr->nonref || strcmp(cr->alt[k], "*") == 0) continue;
                    ref = cr->f[3]; alt = cr->alt[k];
                    int dup = 0;
                    for (int d = 0; d < ndone; d++) if (strcmp(done_alt[d], alt) == 0) dup = 1;
                    if (dup) continue;
                }
                const char *mt = muttype(ref, alt);
                if (!mt) continue;
                int sref, salt, bref = 0, balt = 0, blow = -1, bown = 0;
                int sown = site_counts(cr, ref, alt, &sref, &salt, NULL);
                if (pass == 1 && salt < 1) continue;
                if (br) bown = site_counts(br, ref, alt, &bref, &balt, &blow);
                if (pass == 0) done_alt[ndone++] = alt;
                int near = strcmp(mt, "indel") == 0 ? bulk_indel_near(&gb2, cr->f[0], pos, window) : 0;
                const char *bgt = br ? (parse_sample(br), br->gt) : "./.";
                const char *dbsnp = strcmp(cr->f[2], ".") != 0 ? cr->f[2] : (br ? br->f[2] : ".");
                int training = 0;
                /* r-scan2's training.site: indels too (the AB fit itself takes only SNVs;
                 * the indel CIGAR null uses the indel training sites) */
                if (pass == 0 && strcmp(bgt, "./.") != 0) {
                    if (is_haploid(cr->f[0], hap, nhap)) training = strcmp(pgt, "1|1") == 0;
                    else training = strcmp(pgt, "0|1") == 0 || strcmp(pgt, "1|0") == 0;
                }
                o.l = 0;
                ksprintf(&o, "%s\t%lld\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t", cr->f[0], pos, dbsnp, ref, alt, mt,
                         cr->gt, sref, salt, sown, bgt, bref, balt);
                if (blow >= 0) ksprintf(&o, "%d", blow); else kputs("NA", &o);
                ksprintf(&o, "\t%d\t%d\t%s\t%s\n", bown, near, pass == 0 ? pgt : "NA", training ? "TRUE" : "FALSE");
                rows_push(&R, pos, 0, ref, alt, o.s);
                if (pass == 0) n_hsnp++; else n_cand++;
            }
        }
    }
    n_cell_missing += (long long)(hs.n - hi);
    while (rb == 0) rb = gvcf_next(&gb);   /* the rest of the bulk, for the whole-chromosome check */
    if (rb < 0) goto done;
    {
        gvcf_t *gs[2] = {&gc, &gb};
        for (int k = 0; k < 2; k++) {
            if (gs[k]->gap_at) {
                tool_err(TOOL, "%s is not a whole-chromosome per-base GVCF for %s (%lld positions): no record at "
                         "%s:%lld. Make GVCFs with --emit-ref-confidence BP_RESOLUTION over whole chromosomes "
                         "(gather the parts first if a chromosome was split); --partial skips this check, for tests.",
                         gs[k]->name, region, gs[k]->length, region, gs[k]->gap_at);
                goto done;
            }
        }
    }
    if (P.sf && T.n) {
        P.n_pos = (long long)T.n;
        if (pile_pass(&P, chrom, &T) < 0) goto done;
        static const char Bs[4] = {'A', 'C', 'G', 'T'};
        for (size_t ti = 0; ti < T.n; ti++) {
            trig_t *t = &T.v[ti];
            int ri = t->refb == 'A' ? 0 : t->refb == 'C' ? 1 : t->refb == 'G' ? 2 : t->refb == 'T' ? 3 : -1;
            /* k -4..-1: the SNVs to A, C, G, T; k >= 0: the indels */
            for (int k = -4; k < t->nind; k++) {
                int bi = k + 4;
                if (k < 0 && (ri < 0 || bi == ri)) continue;
                char rbuf[2] = {t->refb, 0}, abuf[2] = {k < 0 ? Bs[bi] : 'N', 0};
                const char *ref = k < 0 ? rbuf : t->ind[k].ref, *alt = k < 0 ? abuf : t->ind[k].alt;
                long long ap = k < 0 ? t->pos : t->ind[k].anchor;
                int sref = k < 0 ? t->cnt[ri] : t->iref[ap == t->pos ? 1 : 0];
                int salt = k < 0 ? t->cnt[bi] : t->ind[k].n;
                if (salt < pmin) continue;
                const char *mt = k < 0 ? "snv" : "indel";
                rec_t *br2 = bfind(&S, ap, &btmp);
                int bref = 0, balt = 0, blow = -1, bown = 0;
                kstring_t bgtk = {0};
                if (br2) { bown = site_counts(br2, ref, alt, &bref, &balt, &blow); kputs(br2->gt, &bgtk); } else kputs("./.", &bgtk);
                int near = k < 0 ? 0 : bulk_near_saved(&gb, ap, window);
                dbsnp_id(dbfp, dbtbx, chrom, ap, ref, alt, &idk, &tmpk);
                o.l = 0;
                ksprintf(&o, "%s\t%lld\t%s\t%s\t%s\t%s\t0/0\t%d\t%d\t2\t%s\t%d\t%d\t", chrom, ap, idk.s, ref, alt, mt,
                         sref, salt, bgtk.s, bref, balt);
                free(bgtk.s);
                if (blow >= 0) ksprintf(&o, "%d", blow); else kputs("NA", &o);
                ksprintf(&o, "\t%d\t%d\tNA\tFALSE\n", bown, near);
                rows_push(&R, ap, 1, ref, alt, o.s);
                if (k < 0) P.n_snv++; else P.n_indel++;
            }
        }
    }
    qsort(R.v, R.n, sizeof *R.v, row_cmp);
    for (size_t i = 0; i < R.n; i++) {
        int dup = 0;
        for (size_t j = i; j-- > 0 && R.v[j].pos == R.v[i].pos; )
            if (strcmp(R.v[j].ref, R.v[i].ref) == 0 && strcmp(R.v[j].alt, R.v[i].alt) == 0) { dup = 1; break; }
        if (dup) continue;
        if (bgzf_write(out, R.v[i].line, strlen(R.v[i].line)) < 0) goto werr;
        n_rows++;
        if (R.v[i].kind == 1) n_pile_rows++;
    }
    if (bgzf_close(out) < 0) { out = NULL; goto werr; }
    out = NULL;
    {
        tbx_conf_t conf = tbx_conf_vcf;
        conf.preset = TBX_GENERIC; conf.sc = 1; conf.bc = 2; conf.ec = 2; conf.meta_char = '#'; conf.line_skip = 0;
        if (tbx_index_build(output, 0, &conf) < 0) { tool_err(TOOL, "cannot index %s", output); goto done; }
    }
    fprintf(stderr, "scantk hc-sites: %lld rows: %lld hSNPs, %lld cell alleles with alt reads; "
            "%lld hSNPs outside the cell's GVCF\n", n_rows, n_hsnp, n_cand, n_cell_missing);
    if (P.sf)
        fprintf(stderr, "scantk hc-sites: pileups at %lld reference-block positions with >= %d <NON_REF> reads: "
                "%lld new rows (%lld SNV and %lld indel alleles found before removing ones the GVCF has)\n",
                P.n_pos, pmin, n_pile_rows, P.n_snv, P.n_indel);
    ret = 0;
    goto done;

 werr:
    tool_err(TOOL, "cannot write %s", output);
 done:
    if (out) bgzf_close(out);
    gvcf_close(&gc); gvcf_close(&gb); gvcf_close(&gb2);
    for (size_t i = 0; i < hs.n; i++) { free(hs.v[i].ref); free(hs.v[i].alt); free(hs.v[i].gt); }
    free(hs.v);
    free(o.s); free(idk.s); free(tmpk.s);
    for (size_t i = 0; i < R.n; i++) { free(R.v[i].ref); free(R.v[i].alt); free(R.v[i].line); }
    free(R.v);
    for (size_t i = 0; i < T.n; i++) {
        for (int k = 0; k < T.v[i].nind; k++) { free(T.v[i].ind[k].ref); free(T.v[i].ind[k].alt); }
        free(T.v[i].ind);
    }
    free(T.v); free(chrom);
    for (size_t i = 0; i < S.n; i++) free(S.v[i].line);
    free(S.v); free(btmp.line.s);
    if (P.b) bam_destroy1(P.b);
    if (P.idx) hts_idx_destroy(P.idx);
    if (P.hdr) sam_hdr_destroy(P.hdr);
    if (P.sf) sam_close(P.sf);
    if (P.fai) fai_destroy(P.fai);
    if (dbtbx) tbx_destroy(dbtbx);
    if (dbfp) hts_close(dbfp);
    free(haploid_arg);
    return ret;
}
