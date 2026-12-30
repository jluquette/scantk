/* scantk hc-score: pass 2 of rough calling on one chromosome's site table (scantk hc-sites), from
 * files. The computation is hc_score_run() (c/rough/hc_score_core.c), which scantk refine also
 * calls for every chromosome of a cell; see there for what it computes. */
#define _POSIX_C_SOURCE 200809L
#include <getopt.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/hts.h>
#include <htslib/kstring.h>

#include "../rough/hc_score_core.h"
#include "tools.h"

#define TOOL "hc-score"

/* the whole (possibly BGZF-compressed) text file, in s */
static int slurp(const char *path, kstring_t *s)
{
    htsFile *fp = hts_open(path, "r");
    if (!fp) { tool_err(TOOL, "cannot open %s", path); return -1; }
    kstring_t l = {0};
    while (hts_getline(fp, 2, &l) >= 0) { kputsn(l.s, l.l, s); kputc('\n', s); }
    free(l.s);
    hts_close(fp);
    if (!s->s) kputs("", s);
    return 0;
}

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk hc-score -s SITES.tsv.gz -r CHROM --cell-cigars FILE --bulk-cigars FILE [...]\n"
        "                       -o OUT.tsv.gz --fit-out FIT.tsv [options]\n"
        "\n"
        "Pass 2 of rough calling on one chromosome's site table (scantk hc-sites): AB model fit,\n"
        "AB estimates, mutation-model p-values, excess CIGAR scores, SCAN2's static filter tests and\n"
        "a high-sensitivity candidate flag. CIGAR files: count-cigars output; --bulk-cigars may be\n"
        "given more than once (e.g. the bulk's hSNP counts and the cell's own sites).\n"
        "  -@ INT                 threads (results do not depend on it; default 1)\n"
        "  --amp PTA|MDA          amplification (MDA indels: mda.indel.artifact.test NA)\n"
        "  --seed INT             AB fit random starts, as r-scan2 (default 1)\n"
        "  --search thorough|fast AB fit search size, as r-scan2 (default thorough)\n"
        "  --snv-min-sc-alt, --snv-min-sc-dp, --snv-min-bulk-dp, --snv-max-bulk-alt,\n"
        "  --indel-min-sc-alt, --indel-min-sc-dp, --indel-min-bulk-dp, --indel-max-bulk-alt\n"
        "                         SCAN2's defaults 2, 6, 11, 0 and 2, 10, 11, 0\n"
        "  --cigar-q FLOAT        CIGAR score quantile cutoff (default 0.05)\n"
        "  --keep-dbsnp           do not exclude dbSNP sites from candidate (default: exclude)\n"
        "  --hex                  write numbers as exact C hex floats (identity checks)\n");
}

int hc_score_main(int argc, char **argv)
{
    enum { O_CELLCIG = 1000, O_BULKCIG, O_FIT, O_AMP, O_SEED, O_SEARCH, O_SNV_ALT, O_SNV_DP, O_SNV_BDP,
           O_SNV_BALT, O_IND_ALT, O_IND_DP, O_IND_BDP, O_IND_BALT, O_CIGQ, O_KEEPDB, O_HEX };
    static const struct option lopts[] = {
        {"sites", required_argument, NULL, 's'}, {"region", required_argument, NULL, 'r'},
        {"output", required_argument, NULL, 'o'}, {"cell-cigars", required_argument, NULL, O_CELLCIG},
        {"bulk-cigars", required_argument, NULL, O_BULKCIG}, {"fit-out", required_argument, NULL, O_FIT},
        {"amp", required_argument, NULL, O_AMP}, {"seed", required_argument, NULL, O_SEED},
        {"search", required_argument, NULL, O_SEARCH},
        {"snv-min-sc-alt", required_argument, NULL, O_SNV_ALT}, {"snv-min-sc-dp", required_argument, NULL, O_SNV_DP},
        {"snv-min-bulk-dp", required_argument, NULL, O_SNV_BDP}, {"snv-max-bulk-alt", required_argument, NULL, O_SNV_BALT},
        {"indel-min-sc-alt", required_argument, NULL, O_IND_ALT}, {"indel-min-sc-dp", required_argument, NULL, O_IND_DP},
        {"indel-min-bulk-dp", required_argument, NULL, O_IND_BDP}, {"indel-max-bulk-alt", required_argument, NULL, O_IND_BALT},
        {"cigar-q", required_argument, NULL, O_CIGQ}, {"keep-dbsnp", no_argument, NULL, O_KEEPDB}, {"hex", no_argument, NULL, O_HEX},
        {"help", no_argument, NULL, 'h'}, {NULL, 0, NULL, 0}};
    const char *sites = NULL, *chrom = NULL, *output = NULL, *cellcig = NULL, *fitout = NULL, *amp = "PTA";
    const char *bulkcig[16]; int nbulkcig = 0;
    int nthreads = 1, seed = 1, nrandom = 256, nbest = 5, nruns = 2, keepdb = 0, hex = 0, c;
    double min_alt[2] = {2, 2}, min_dp[2] = {6, 10}, min_bdp[2] = {11, 11}, max_balt[2] = {0, 0}, cigq = 0.05;
    while ((c = getopt_long(argc, argv, "s:r:o:@:h", lopts, NULL)) != -1) {
        switch (c) {
        case 's': sites = optarg; break;
        case 'r': chrom = optarg; break;
        case 'o': output = optarg; break;
        case '@': nthreads = atoi(optarg); break;
        case O_CELLCIG: cellcig = optarg; break;
        case O_BULKCIG: if (nbulkcig < 16) bulkcig[nbulkcig++] = optarg; break;
        case O_FIT: fitout = optarg; break;
        case O_AMP: amp = optarg; break;
        case O_SEED: seed = atoi(optarg); break;
        case O_SEARCH:
            if (strcmp(optarg, "fast") == 0) { nrandom = 64; nbest = 3; nruns = 3; }
            else if (strcmp(optarg, "thorough") != 0) { tool_err(TOOL, "--search: thorough or fast"); return 2; }
            break;
        case O_SNV_ALT: min_alt[0] = atof(optarg); break;
        case O_SNV_DP: min_dp[0] = atof(optarg); break;
        case O_SNV_BDP: min_bdp[0] = atof(optarg); break;
        case O_SNV_BALT: max_balt[0] = atof(optarg); break;
        case O_IND_ALT: min_alt[1] = atof(optarg); break;
        case O_IND_DP: min_dp[1] = atof(optarg); break;
        case O_IND_BDP: min_bdp[1] = atof(optarg); break;
        case O_IND_BALT: max_balt[1] = atof(optarg); break;
        case O_CIGQ: cigq = atof(optarg); break;
        case O_KEEPDB: keepdb = 1; break;
        case O_HEX: hex = 1; break;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (!sites || !chrom || !output || !cellcig || !nbulkcig || !fitout || optind != argc) { usage(stderr); return 2; }
    if (strcmp(amp, "PTA") != 0 && strcmp(amp, "MDA") != 0) { tool_err(TOOL, "--amp: PTA or MDA"); return 2; }
    if (nthreads < 1) nthreads = 1;
    hc_score_opts o;
    hc_score_opts_init(&o, chrom, amp);
    o.nthreads = nthreads; o.seed = seed; o.nrandom = nrandom; o.nbest = nbest; o.nruns = nruns;
    o.keepdb = keepdb; o.hex = hex; o.cigq = cigq;
    for (int t = 0; t < 2; t++) {
        o.min_alt[t] = min_alt[t]; o.min_dp[t] = min_dp[t]; o.min_bdp[t] = min_bdp[t]; o.max_balt[t] = max_balt[t];
    }
    int ret = 1;
    kstring_t st = {0}, ct = {0}, bt[16] = {{0}};
    const char *bp[16]; size_t bl[16];
    char *fit = NULL, *summary = NULL, err[1024];
    double sc[5];
    if (slurp(sites, &st) < 0 || slurp(cellcig, &ct) < 0) goto done;
    for (int k = 0; k < nbulkcig; k++) {
        if (slurp(bulkcig[k], &bt[k]) < 0) goto done;
        bp[k] = bt[k].s; bl[k] = bt[k].l;
    }
    if (hc_score_run(&o, st.s, st.l, ct.s, ct.l, bp, bl, nbulkcig, output, &fit, &summary, sc, err, sizeof err) < 0) {
        tool_err(TOOL, "%s", err); goto done;
    }
    {
        FILE *ff = fopen(fitout, "w");
        if (!ff) { tool_err(TOOL, "cannot create %s", fitout); goto done; }
        fputs(fit, ff);
        if (fclose(ff) != 0) { tool_err(TOOL, "cannot write %s", fitout); goto done; }
    }
    fprintf(stderr, "scantk hc-score: %s; CPU s: load %.1f, AB fit %.1f, AB estimates %.1f, mutation models %.1f, "
            "CIGAR scores and output %.1f\n", summary, sc[0], sc[1], sc[2], sc[3], sc[4]);
    ret = 0;
 done:
    free(st.s); free(ct.s);
    for (int k = 0; k < nbulkcig; k++) free(bt[k].s);
    free(fit); free(summary);
    return ret;
}
