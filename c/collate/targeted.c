/* collate's targeted pass (C3): one sequential pass over a sample's CREV reads in a region,
 * counting at every catalog site.
 *
 * Allele counts follow scantk pack's pileup (gvcf_pile.c, pile_read): no duplicate, secondary,
 * supplementary, QC-failed or unmapped reads; for bases, base quality >= 10. MAPQ >= 60 gives
 * dp/ref/alt, MAPQ >= 1 gives dp1/ref1/alt1.
 *   SNV: ref and alt are the reads with that base at pos; dp is the reads with any base (A, C, G
 *        or T, base quality >= 10) there.
 *   indel (anchored at pos): alt is the reads with exactly that insertion or deletion after the
 *        anchor; ref is the reads through the anchor with no indel after it; dp is ref plus
 *        every read with some indel after the anchor.
 *   MNV: dp only; ref and alt stay NA.
 * CIGAR counts follow scantk count-cigars (SCAN2's count_cigars.py) exactly: reads with MAPQ >= 60
 * and none of duplicate, QC-fail, secondary or supplementary, overlapping the 0-based interval
 * [pos, pos + 1) where pos is the site's (1-based) position; operations counted, not lengths.
 * SCANTK_COLLATE_PAIR_ONCE=1 (off by default): one count per read pair, for alleles (gvcf_pile.c, pile_pair)
 * and CIGAR counts (the first mate seen at a site counts; its mate does not).
 */
#define _POSIX_C_SOURCE 200809L
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>

#include "../tools/gvcf_pile.h"

#define NA UINT32_MAX

/* CIGAR counts, one per pair: per site, the names (hashes) of first mates already counted. */
typedef struct { uint64_t *h; size_t n, m; } hset_t;
static int hset_take(hset_t *s, uint64_t h)   /* 1: h was there (removed); 0: added */
{
    for (size_t i = 0; i < s->n; i++) if (s->h[i] == h) { s->h[i] = s->h[--s->n]; return 1; }
    if (s->n == s->m) { s->m = s->m ? 2 * s->m : 8; s->h = realloc(s->h, s->m * sizeof *s->h); }
    s->h[s->n++] = h;
    return 0;
}
static void hset_free(hset_t *s) { free(s->h); s->h = NULL; s->n = s->m = 0; }
enum { O_DP, O_DP1, O_REF, O_ALT, O_REF1, O_ALT1, O_CM, O_CID, O_CHS, O_COTHER, O_CDP, NOUT };

static _Thread_local char g_err[1024];
/* gvcf_pile.c reports through tool_err; keep the last message for sk_targeted's caller. */
void tool_err(const char *tool, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    int k = snprintf(g_err, sizeof g_err, "%s: ", tool);
    if (k > 0 && (size_t)k < sizeof g_err) vsnprintf(g_err + k, sizeof g_err - k, fmt, ap);
    va_end(ap);
}

static int bix(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; }

static void free_trigs(trig_t *t, size_t n)
{
    if (!t) return;
    for (size_t i = 0; i < n; i++) {
        for (int j = 0; j < t[i].nind; j++) { free(t[i].ind[j].ref); free(t[i].ind[j].alt); }
        free(t[i].ind);
    }
    free(t);
}

/* Fill the indel/SNV counts of one site from a trig. */
static void resolve(const trig_t *t, const char *ref, const char *alt, uint32_t *dp, uint32_t *r, uint32_t *a)
{
    size_t lr = strlen(ref), la = strlen(alt);
    if (lr == 1 && la == 1) {
        uint32_t s = 0;
        for (int i = 0; i < 4; i++) s += (uint32_t)t->cnt[i];
        *dp = s;
        int br = bix(ref[0]), ba = bix(alt[0]);
        *r = br >= 0 ? (uint32_t)t->cnt[br] : NA;
        *a = ba >= 0 ? (uint32_t)t->cnt[ba] : NA;
    } else if (lr == la) {   /* MNV */
        uint32_t s = 0;
        for (int i = 0; i < 4; i++) s += (uint32_t)t->cnt[i];
        *dp = s; *r = NA; *a = NA;
    } else {
        uint32_t s = (uint32_t)t->iref[1], n = 0;
        for (int j = 0; j < t->nind; j++) {
            if (t->ind[j].anchor != t->pos) continue;
            s += (uint32_t)t->ind[j].n;
            if (strcmp(t->ind[j].ref, ref) == 0 && strcmp(t->ind[j].alt, alt) == 0) n += (uint32_t)t->ind[j].n;
        }
        *dp = s; *r = (uint32_t)t->iref[1]; *a = n;
    }
}


/* n sites sorted by pos (1-based; several alleles may share a position); out has NOUT values per
 * site (NA = UINT32_MAX). reads: an htslib URL with its index (##idx##). Returns 0, or -1 with a
 * message in err. */
int sk_targeted(const char *reads, const char *refpath, const char *chrom, size_t n, const uint32_t *pos,
                const char *const *refa, const char *const *alta, uint32_t *out, char *err, size_t errlen)
{
    int ret = -1;
    samFile *sf = NULL; sam_hdr_t *hdr = NULL; hts_idx_t *idx = NULL; hts_itr_t *itr = NULL;
    faidx_t *fai = NULL; bam1_t *b = bam_init1();
    size_t nu = 0;
    uint32_t *u = NULL;
    trig_t *t60 = NULL, *t1 = NULL;
    long long (*cg)[5] = NULL;
    pend_t *p60 = NULL, *p1 = NULL;
    hset_t *hc = NULL;
    const char *po = getenv("SCANTK_COLLATE_PAIR_ONCE");
    int pair_once = po && strcmp(po, "1") == 0;
    g_err[0] = 0;
    for (size_t i = 0; i < n * NOUT; i++) out[i] = NA;
    if (n == 0) { ret = 0; goto done; }
    for (size_t i = 1; i < n; i++)
        if (pos[i] < pos[i - 1]) { snprintf(g_err, sizeof g_err, "sites are not sorted"); goto done; }
    u = malloc(n * sizeof *u);
    for (size_t i = 0; i < n; i++) if (nu == 0 || u[nu - 1] != pos[i]) u[nu++] = pos[i];
    t60 = calloc(nu, sizeof *t60); t1 = calloc(nu, sizeof *t1); cg = calloc(nu, sizeof *cg);
    if (pair_once) { p60 = calloc(nu, sizeof *p60); p1 = calloc(nu, sizeof *p1); hc = calloc(nu, sizeof *hc); }
    if (!(fai = fai_load(refpath))) { snprintf(g_err, sizeof g_err, "cannot load the reference %s", refpath); goto done; }
    for (size_t i = 0; i < nu; i++) {
        char *s = ref_seq(fai, chrom, (long long)u[i] - 1, (long long)u[i] - 1);
        if (!s) { snprintf(g_err, sizeof g_err, "cannot read the reference at %s:%u", chrom, u[i]); goto done; }
        t60[i].pos = t1[i].pos = u[i]; t60[i].refb = t1[i].refb = s[0];
        free(s);
    }
    if (!(sf = sam_open(reads, "r"))) { snprintf(g_err, sizeof g_err, "cannot open %s", reads); goto done; }
    if (hts_set_fai_filename(sf, refpath) < 0) { snprintf(g_err, sizeof g_err, "cannot use reference %s", refpath); goto done; }
    if (!(hdr = sam_hdr_read(sf))) { snprintf(g_err, sizeof g_err, "cannot read the header of %s", reads); goto done; }
    if (!(idx = sam_index_load(sf, reads))) { snprintf(g_err, sizeof g_err, "cannot load the index of %s", reads); goto done; }
    int tid = sam_hdr_name2tid(hdr, chrom);
    if (tid < 0) { snprintf(g_err, sizeof g_err, "%s has no contig %s", reads, chrom); goto done; }
    /* reads whose anchors (pos-2, pos-1, 0-based) or the CIGAR interval [pos, pos+1) touch a site */
    long long qbeg = (long long)u[0] - 2 < 0 ? 0 : (long long)u[0] - 2, qend = (long long)u[nu - 1] + 1;
    if (!(itr = sam_itr_queryi(idx, tid, qbeg, qend))) { snprintf(g_err, sizeof g_err, "cannot query %s", reads); goto done; }
    size_t lo = 0;
    int r;
    while ((r = sam_itr_next(sf, itr, b)) >= 0) {
        uint16_t f = b->core.flag;
        if (f & (BAM_FDUP | BAM_FQCFAIL | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
        int q = b->core.qual;
        if (q < 1) continue;
        long long rs = b->core.pos, re = bam_endpos(b);   /* [rs, re), 0-based */
        while (lo < nu && (long long)u[lo] < rs) { if (pair_once) { pend_free(&p60[lo]); pend_free(&p1[lo]); hset_free(&hc[lo]); } lo++; }
        const uint32_t *cig = bam_get_cigar(b);
        int mated = pair_once && (f & BAM_FPAIRED) && !(f & BAM_FMUNMAP) && b->core.mtid == b->core.tid;
        uint64_t qh = mated ? qhash(bam_get_qname(b)) : 0;
        for (size_t i = lo; i < nu && (long long)u[i] <= re + 1; i++) {
            long long p = u[i];
            if (q >= 60 && p < re && !(mated && hset_take(&hc[i], qh))) {   /* count-cigars: overlaps [p, p + 1) */
                for (uint32_t k = 0; k < b->core.n_cigar; k++) {
                    int op = bam_cigar_op(cig[k]);
                    if (op == BAM_CMATCH) cg[i][0]++;
                    else if (op == BAM_CINS || op == BAM_CDEL) cg[i][1]++;
                    else if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) cg[i][2]++;
                    else cg[i][3]++;
                }
                cg[i][4]++;
            }
            if (f & BAM_FUNMAP) continue;
            if (p >= rs + 1) {   /* pile_read's anchors overlap the read */
                if (pair_once) {
                    if (q >= 60 && pile_pair(fai, "collate", chrom, b, &t60[i], &p60[i]) < 0) goto done;
                    if (pile_pair(fai, "collate", chrom, b, &t1[i], &p1[i]) < 0) goto done;
                } else {
                    if (q >= 60 && pile_read(fai, "collate", chrom, b, &t60[i]) < 0) goto done;
                    if (pile_read(fai, "collate", chrom, b, &t1[i]) < 0) goto done;
                }
            }
        }
    }
    if (r < -1) { snprintf(g_err, sizeof g_err, "error reading %s", reads); goto done; }
    size_t j = 0;
    for (size_t i = 0; i < n; i++) {
        while (u[j] != pos[i]) j++;
        uint32_t *o = out + i * NOUT;
        resolve(&t60[j], refa[i], alta[i], &o[O_DP], &o[O_REF], &o[O_ALT]);
        resolve(&t1[j], refa[i], alta[i], &o[O_DP1], &o[O_REF1], &o[O_ALT1]);
        for (int k = 0; k < 5; k++) o[O_CM + k] = (uint32_t)cg[j][k];
    }
    ret = 0;
 done:
    if (ret < 0 && err && errlen) snprintf(err, errlen, "%s", g_err[0] ? g_err : "targeted counts failed");
    if (itr) hts_itr_destroy(itr);
    if (idx) hts_idx_destroy(idx);
    if (hdr) sam_hdr_destroy(hdr);
    if (sf) sam_close(sf);
    if (fai) fai_destroy(fai);
    bam_destroy1(b);
    free_trigs(t60, nu); free_trigs(t1, nu);
    if (p60) { for (size_t i = 0; i < nu; i++) pend_free(&p60[i]); free(p60); }
    if (p1) { for (size_t i = 0; i < nu; i++) pend_free(&p1[i]); free(p1); }
    if (hc) { for (size_t i = 0; i < nu; i++) hset_free(&hc[i]); free(hc); }
    free(cg); free(u);
    return ret;
}
