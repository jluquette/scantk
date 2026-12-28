/* GVCF records and pileups, shared by scantk hc-sites and scantk pack. */
#ifndef SCANTK_GVCF_PILE_H
#define SCANTK_GVCF_PILE_H

#include <stdint.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>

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
    int dp, dp1;                   /* DP, DP_MMQ1; -1 if absent */
    char altbuf[1024];
} rec_t;

typedef struct {
    htsFile *fp;
    tbx_t *tbx;
    hts_itr_t *itr;
    const char *name, *tool;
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

typedef struct { char *ref, *alt; int n; long long anchor; } indel_t;

/* A position to pile up, with its counts: bases at pos, reads through anchors pos-1 and pos
 * without an indel there, and the indel alleles anchored at either. */
typedef struct {
    long long pos; char refb;
    int cnt[4], iref[2];
    int nind, mind; indel_t *ind;
} trig_t;
typedef struct { trig_t *v; size_t n, m; } trigs_t;

int split_cols(rec_t *r);
int parse_ints(const char *s, int *out, int max);
int parse_sample(rec_t *r);
/* region: a chromosome (check: its ##contig length, and one record at every position) or NULL for all */
int gvcf_open(gvcf_t *g, const char *tool, const char *path, const char *region, int check);
void gvcf_close(gvcf_t *g);
int gvcf_next(gvcf_t *g);   /* 0, 1 at the end, -1 on error */
int find_alt(const rec_t *r, const char *alt);
int site_counts(rec_t *r, const char *ref, const char *alt, int *cref, int *calt, int *calt1);
char *ref_seq(faidx_t *fai, const char *chrom, long long beg0, long long end0);   /* [beg0, end0], 0-based, upper case */
int add_indel(trig_t *t, long long anchor, const char *ref, const char *alt);
/* Add one read (already filtered) to a position's counts: anchors pos-1 and pos. */
int pile_read(faidx_t *fai, const char *tool, const char *chrom, const bam1_t *b, trig_t *t);

/* One count per read pair (gvcf_pile.c): per site, the pending first mates. */
typedef struct { long long anchor; char *ref, *alt; } cind_t;
typedef struct { uint64_t h; int q; int cnt[4], iref[2]; int nind; cind_t *ind; } contrib_t;
typedef struct { contrib_t *v; size_t n, m; } pend_t;
uint64_t qhash(const char *s);
void pend_free(pend_t *p);
/* pile_read, but a read's mate (same name) adds to a site only once; free pd when the site is done. */
int pile_pair(faidx_t *fai, const char *tool, const char *chrom, const bam1_t *b, trig_t *t, pend_t *pd);

#endif
