/* scantk pack's background tables: genome-wide counts per cell, tallied while its GVCFs are read.
 *
 *   noise     reference-block positions (no call there), outside the bulk's variant sites:
 *             how many positions have each reference context, MAPQ class, depth and number of
 *             <NON_REF> reads. How often this cell shows non-reference reads without a variant.
 *   germline  the bulk's genotyped variant sites (needs --bulk): how many sites have each
 *             muttype, bulk genotype, depth and count of reads with the bulk's allele. How a
 *             germline variant looks in this cell (dropout, allele balance).
 *
 * collate's sharing test uses them to tell variants shared by several cells from errors
 * that happen to coincide. */
#ifndef SCANTK_PACK_BG_H
#define SCANTK_PACK_BG_H

#include <stdint.h>
#include <htslib/faidx.h>

#include "gvcf_pile.h"

#define BG_EXCLUDE_BP 10   /* noise leaves out positions this close to a bulk variant site */

/* A bulk variant site (from bulk/CHROM.genotyped.vcf.gz): one per alt allele in its genotype. */
typedef struct { long long pos, end; char *ref, *alt; int het; } bsite_t;
typedef struct {
    bsite_t *v; size_t n;
    long long *win; size_t nwin;   /* merged exclusion windows: pairs [a, b], 1-based, inclusive */
} bsites_t;

/* Counts; merged across chromosomes. */
typedef struct {
    uint64_t *noise, *germ;
    long long n_block, n_excluded, n_noctx, n_germ, n_germ_unresolved, n_bulk_sites;
} bgacc_t;

/* One chromosome's scan: records come in position order. */
typedef struct {
    faidx_t *fai; const char *chrom;
    char *seq; long long sb, se;    /* reference cache: 0-based [sb, se) */
    bsites_t S; size_t wi, gi;
} bgscan_t;

/* The union of the bulks' variant sites on chrom. 0, or -1 (an error was printed). */
int bg_load_bulk(const char *tool, char **bulks, int nb, const char *chrom, bsites_t *S);
void bg_free_sites(bsites_t *S);

int bg_acc_init(bgacc_t *a);
void bg_acc_add(bgacc_t *dst, const bgacc_t *src);
void bg_acc_free(bgacc_t *a);

/* Tallies one GVCF record (parse_sample() already called). 0, or -1 on error. */
int bg_record(bgscan_t *s, bgacc_t *a, rec_t *x);
void bg_scan_free(bgscan_t *s);

/* Writes the tables (BGZF text); the germline table only if germ_path. 0, or -1. */
int bg_write(const char *tool, const bgacc_t *a, const char *noise_path, const char *germ_path);

/* The bin labels, for the manifest. */
#define BG_BINS_JSON "\"depth_bins\": \"0-249 exact, then 250-299, 300-399, ... 9900-9999, 10000+\", " \
                     "\"nonref_bins\": \"0-19 exact, 20+\", \"alt_bins\": \"0-249 exact, 250+\", " \
                     "\"contexts\": \"reference trinucleotide, collapsed to a C or T middle base (32)\""

#endif
