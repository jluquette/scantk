/* hc-score's computation as a function (hc_score_core.c), for scantk hc-score (one chromosome
 * from files) and scantk refine (every chromosome of a cell, several at once, in one process).
 * Reentrant: no global state, so calls may run in parallel threads. */
#ifndef SCANTK_HC_SCORE_CORE_H
#define SCANTK_HC_SCORE_CORE_H

#include <stddef.h>

/* stages, for the progress callback */
enum { HCS_LOAD = 0, HCS_AB_FIT, HCS_AB_ESTIMATES, HCS_MUT_MODELS, HCS_OUTPUT, HCS_DONE };

typedef struct {
    const char *chrom;            /* rows of other chromosomes are skipped */
    const char *amp;              /* "PTA" or "MDA" */
    int nthreads, seed, nrandom, nbest, nruns, keepdb, hex;
    double min_alt[2], min_dp[2], min_bdp[2], max_balt[2], cigq;   /* [0] SNVs, [1] indels */
    /* when not NULL, read before each slice of the mutation models (most of the work) as the
     * thread count from then on, so a caller can give a running chromosome threads that others
     * have freed (results do not depend on it) */
    const int *live_threads;
    /* called from the calling thread: stage (HCS_*) and the fraction of it done (0..1) */
    void (*progress)(void *ctx, int stage, double frac);
    void *progress_ctx;
} hc_score_opts;

/* SCAN2's defaults (hc-score's option defaults) for chrom and amp. */
void hc_score_opts_init(hc_score_opts *o, const char *chrom, const char *amp);

/* Text tables, in memory (plain text, not compressed):
 *   sites: hc-sites' 18 columns (a header line starting with '#' allowed)
 *   cell_cigars, bulk_cigars[0..nbulk): count-cigars' 7 columns
 * Writes the score table to out_path (BGZF, tabix-indexed: out_path.tbi). On success returns 0
 * and sets *fit_tsv (the fit table: header and one line) and *summary (a one-line report),
 * both malloc'd, and stage_cpu[0..5) when not NULL: the process's CPU seconds in each stage
 * (load, AB fit, AB estimates, mutation models, CIGAR scores and output; meaningful only when
 * nothing else runs in the process). On failure returns -1 with a message in err. */
int hc_score_run(const hc_score_opts *o, const char *sites, size_t sites_len,
                 const char *cell_cigars, size_t cell_cigars_len,
                 const char *const *bulk_cigars, const size_t *bulk_cigars_len, int nbulk,
                 const char *out_path, char **fit_tsv, char **summary, double *stage_cpu,
                 char *err, size_t errlen);

#endif
