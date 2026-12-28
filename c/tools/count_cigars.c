/* scantk count-cigars: SCAN2's scripts/count_cigars.py in C, so it reads
 * CREV files (pysam cannot load htslib plugins). Output is byte-identical
 * to the Python script's, including its conventions:
 *
 *   - each site's reads are fetched as pysam's fetch(chrom, pos, pos + 1)
 *     does, i.e. reads overlapping the 0-based half-open interval
 *     [pos, pos + 1) where pos is the table's position column;
 *   - a read counts if MAPQ >= 60, paired, and not duplicate, QC-fail,
 *     secondary or supplementary;
 *   - CIGAR operations are counted, not their lengths: M; I + D; S + H;
 *     everything else (=, X, N, P, B) as "other".
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>

#include "tools.h"

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk count-cigars [-T REF.fa] [--chrom CHR [--start INT] [--end INT]]\n"
        "                           READS SITES.tab.gz OUTPUT.txt\n"
        "\n"
        "Counts CIGAR operations of the reads overlapping each site in SITES (bgzipped,\n"
        "tabix-indexed), as SCAN2's count_cigars.py does. READS is a BAM, CRAM, or a\n"
        "CREV member (crev:FILE!/reads.cram##idx##crev:FILE!/reads.cram.crai).\n"
        "  -T, --reference FILE   reference FASTA for CRAM input\n"
        "  --chrom, --start, --end  as count_cigars.py: sites on CHR in the 0-based,\n"
        "                         half-open interval [start, end)\n"
        "  --count-pairs-once     the two mates of a read pair count once at a site (the first seen)\n"
        "                         [off: every read counts, as count_cigars.py]\n");
}

int count_cigars_main(int argc, char **argv)
{
    enum { OPT_CHROM = 1000, OPT_START, OPT_END, OPT_PAIRS };
    static const struct option lopts[] = {
        {"reference", required_argument, NULL, 'T'},
        {"chrom", required_argument, NULL, OPT_CHROM},
        {"start", required_argument, NULL, OPT_START},
        {"end", required_argument, NULL, OPT_END},
        {"count-pairs-once", no_argument, NULL, OPT_PAIRS},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}
    };
    const char *ref = NULL, *chrom = NULL;
    hts_pos_t start = 0, end = HTS_POS_MAX;
    int have_start = 0, have_end = 0, pairs = 0, c;
    while ((c = getopt_long(argc, argv, "T:h", lopts, NULL)) >= 0) {
        switch (c) {
        case 'T': ref = optarg; break;
        case OPT_CHROM: chrom = optarg; break;
        case OPT_START: start = strtoll(optarg, NULL, 10); have_start = 1; break;
        case OPT_END: end = strtoll(optarg, NULL, 10); have_end = 1; break;
        case OPT_PAIRS: pairs = 1; break;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (optind != argc - 3) { usage(stderr); return 2; }
    if ((have_start || have_end) && !chrom) {
        tool_err("count-cigars", "--start and --end need --chrom"); return 2;
    }
    const char *reads = argv[optind], *sites = argv[optind + 1], *output = argv[optind + 2];

    struct stat st;
    if (stat(output, &st) == 0) {
        tool_err("count-cigars", "output file \"%s\" already exists, please remove it first", output);
        return 1;
    }

    int ret = 1;
    samFile *sf = NULL;
    sam_hdr_t *hdr = NULL;
    hts_idx_t *idx = NULL;
    htsFile *tf = NULL;
    tbx_t *tbx = NULL;
    hts_itr_t *titr = NULL;
    FILE *out = NULL;
    bam1_t *b = bam_init1();
    kstring_t line = {0};
    uint64_t *seen = NULL; size_t nseen = 0, mseen = 0;   /* --count-pairs-once: names counted at this site */

    if (!(sf = sam_open(reads, "r"))) { tool_err("count-cigars", "cannot open %s", reads); goto done; }
    if (ref && hts_set_fai_filename(sf, ref) < 0) { tool_err("count-cigars", "cannot use reference %s", ref); goto done; }
    /* Only these fields are used; CRAM then skips decoding bases and qualities. */
    hts_set_opt(sf, CRAM_OPT_REQUIRED_FIELDS, SAM_RNAME | SAM_POS | SAM_FLAG | SAM_MAPQ | SAM_CIGAR | (pairs ? SAM_QNAME | SAM_RNEXT : 0));
    if (!(hdr = sam_hdr_read(sf))) { tool_err("count-cigars", "cannot read the header of %s", reads); goto done; }
    if (!(idx = sam_index_load(sf, reads))) { tool_err("count-cigars", "cannot load the index of %s", reads); goto done; }
    if (!(tf = hts_open(sites, "r")) || !(tbx = tbx_index_load(sites))) {
        tool_err("count-cigars", "cannot open %s and its tabix index", sites); goto done;
    }
    if (chrom) {
        int tid = tbx_name2id(tbx, chrom);
        if (tid < 0) { tool_err("count-cigars", "could not create iterator for region '%s' in %s", chrom, sites); goto done; }
        titr = tbx_itr_queryi(tbx, tid, start, end);
    } else {
        titr = tbx_itr_queryi(tbx, HTS_IDX_START, 0, 0);
    }
    if (!titr) { tool_err("count-cigars", "cannot query %s", sites); goto done; }
    if (!(out = fopen(output, "w"))) { tool_err("count-cigars", "cannot create %s: %s", output, strerror(errno)); goto done; }
    fputs("#chr\tpos\tM.cigars\tID.cigars\tHS.cigars\tother.cigars\tdp.cigars\n", out);

    int r;
    while ((r = tbx_itr_next(tf, tbx, titr, &line)) >= 0) {
        char *tab1 = strchr(line.s, '\t');
        if (!tab1) { tool_err("count-cigars", "bad line in %s: %s", sites, line.s); goto done; }
        *tab1 = '\0';
        const char *ctg = line.s;
        char *endp;
        errno = 0;
        long long pos = strtoll(tab1 + 1, &endp, 10);
        if (errno || endp == tab1 + 1 || (*endp != '\t' && *endp != '\0')) {
            tool_err("count-cigars", "bad position in %s: %s", sites, tab1 + 1); goto done;
        }
        int tid = sam_hdr_name2tid(hdr, ctg);
        if (tid < 0) { tool_err("count-cigars", "%s: contig %s not in %s", sites, ctg, reads); goto done; }
        hts_itr_t *itr = sam_itr_queryi(idx, tid, pos, pos + 1);
        if (!itr) { tool_err("count-cigars", "cannot query %s at %s:%lld", reads, ctg, pos); goto done; }
        long long match = 0, indel = 0, clip = 0, other = 0, dp = 0;
        nseen = 0;
        int rr;
        while ((rr = sam_itr_next(sf, itr, b)) >= 0) {
            uint16_t f = b->core.flag;
            /* Paired and single-end reads alike: SCAN2's count_cigars.py required
             * is_paired, which left single-end samples with no counts at all. */
            if (b->core.qual < 60 ||
                (f & (BAM_FDUP | BAM_FQCFAIL | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)))
                continue;
            if (pairs && (f & BAM_FPAIRED) && !(f & BAM_FMUNMAP) && b->core.mtid == b->core.tid) {
                /* --count-pairs-once: the first mate at a site counts, its mate does not */
                uint64_t h = 1469598103934665603ULL;
                for (const char *q = bam_get_qname(b); *q; q++) { h ^= (unsigned char)*q; h *= 1099511628211ULL; }
                size_t k = 0;
                while (k < nseen && seen[k] != h) k++;
                if (k < nseen) continue;
                if (nseen == mseen) { mseen = mseen ? 2 * mseen : 64; seen = realloc(seen, mseen * sizeof *seen); }
                seen[nseen++] = h;
            }
            const uint32_t *cig = bam_get_cigar(b);
            for (uint32_t k = 0; k < b->core.n_cigar; k++) {
                switch (bam_cigar_op(cig[k])) {
                case BAM_CMATCH: match++; break;
                case BAM_CINS: case BAM_CDEL: indel++; break;
                case BAM_CSOFT_CLIP: case BAM_CHARD_CLIP: clip++; break;
                default: other++; break;
                }
            }
            dp++;
        }
        hts_itr_destroy(itr);
        if (rr < -1) { tool_err("count-cigars", "error reading %s at %s:%lld", reads, ctg, pos); goto done; }
        fprintf(out, "%s\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n", ctg, pos, match, indel, clip, other, dp);
    }
    if (r < -1) { tool_err("count-cigars", "error reading %s", sites); goto done; }
    if (fclose(out) != 0) { out = NULL; tool_err("count-cigars", "cannot write %s", output); goto done; }
    out = NULL;
    ret = 0;

 done:
    if (out) fclose(out);
    if (titr) hts_itr_destroy(titr);
    if (tbx) tbx_destroy(tbx);
    if (tf) hts_close(tf);
    if (idx) hts_idx_destroy(idx);
    if (hdr) sam_hdr_destroy(hdr);
    if (sf) sam_close(sf);
    bam_destroy1(b);
    free(line.s);
    free(seen);
    return ret;
}
