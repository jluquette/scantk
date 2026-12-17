/* scantk crev make: write a CREV file for one cell from its BAM or CRAM.
 *
 * Scheme K (lossless for SCAN2): keeps every read that HaplotypeCaller,
 * samtools depth, the binned read counts or the CIGAR counts can use, with
 * bases, qualities, CIGAR, flags, mate fields and names unchanged; drops
 * unmapped, secondary, QC-fail, duplicate and MAPQ-0 reads, and every tag
 * except RG. Members:
 *
 *   manifest.json     what the file holds and how it was made
 *   reads.cram        the kept reads, CRAM 3.1 against the given reference
 *   reads.cram.crai   its index
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/thread_pool.h>
#include <htslib/sam.h>

#include "../crev/zipwrite.h"
#include "tools.h"

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: scantk crev make [-@ THREADS] -T REF.fa -o OUT.crev IN.bam\n"
        "\n"
        "Writes the CREV file for one cell (scheme K: lossless for SCAN2).\n"
        "  -T, --reference FILE   reference FASTA (with .fai); also used to read IN if it is a CRAM\n"
        "  -o, --output FILE      the CREV file to write; written whole, then renamed into place\n"
        "  -@, --threads INT      extra threads for CRAM compression [0]\n");
}

static void json_str(kstring_t *s, const char *v)
{
    kputc('"', s);
    for (const unsigned char *p = (const unsigned char *)v; *p; p++) {
        if (*p == '"' || *p == '\\') { kputc('\\', s); kputc(*p, s); }
        else if (*p < 0x20) ksprintf(s, "\\u%04x", *p);
        else kputc(*p, s);
    }
    kputc('"', s);
}

static char *abspath(const char *p)
{
    char *r = realpath(p, NULL);
    return r ? r : strdup(p);
}

enum { N_INPUT, N_KEPT, N_UNMAPPED, N_SECONDARY, N_QCFAIL, N_DUP, N_MAPQ0, N_COUNTS };

int crev_make_main(int argc, char **argv)
{
    static const struct option lopts[] = {
        {"reference", required_argument, NULL, 'T'},
        {"output", required_argument, NULL, 'o'},
        {"threads", required_argument, NULL, '@'},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}
    };
    const char *ref = NULL, *out = NULL;
    int threads = 0, c;
    while ((c = getopt_long(argc, argv, "T:o:@:h", lopts, NULL)) >= 0) {
        switch (c) {
        case 'T': ref = optarg; break;
        case 'o': out = optarg; break;
        case '@': threads = atoi(optarg); break;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (!ref || !out || optind != argc - 1) { usage(stderr); return 2; }
    const char *in = argv[optind];

    kstring_t tmp_cram = {0}, tmp_crai = {0}, tmp_out = {0}, manifest = {0};
    ksprintf(&tmp_cram, "%s.tmp.reads.cram", out);
    ksprintf(&tmp_crai, "%s.crai", tmp_cram.s);
    ksprintf(&tmp_out, "%s.tmp", out);
    int ret = 1;
    samFile *fin = NULL, *fout = NULL;
    sam_hdr_t *hdr = NULL;
    bam1_t *b = bam_init1();
    long long n[N_COUNTS] = {0};
    htsThreadPool pool = {NULL, 0};

    if (!(fin = sam_open(in, "r"))) { tool_err("crev make", "cannot open %s: %s", in, strerror(errno)); goto done; }
    if (hts_set_fai_filename(fin, ref) < 0) { tool_err("crev make", "cannot use reference %s", ref); goto done; }
    if (!(hdr = sam_hdr_read(fin))) { tool_err("crev make", "cannot read the header of %s", in); goto done; }
    if (!(fout = sam_open(tmp_cram.s, "wc"))) { tool_err("crev make", "cannot create %s: %s", tmp_cram.s, strerror(errno)); goto done; }
    if (hts_set_fai_filename(fout, ref) < 0 || hts_set_opt(fout, CRAM_OPT_VERSION, "3.1") < 0) {
        tool_err("crev make", "cannot set up CRAM 3.1 output against %s", ref); goto done;
    }
    if (threads > 0) {
        if (!(pool.pool = hts_tpool_init(threads))) { tool_err("crev make", "cannot start threads"); goto done; }
        hts_set_opt(fin, HTS_OPT_THREAD_POOL, &pool);
        hts_set_opt(fout, HTS_OPT_THREAD_POOL, &pool);
    }
    if (sam_hdr_write(fout, hdr) < 0) { tool_err("crev make", "cannot write the header"); goto done; }

    int r;
    while ((r = sam_read1(fin, hdr, b)) >= 0) {
        n[N_INPUT]++;
        uint16_t f = b->core.flag;
        if (f & BAM_FUNMAP) { n[N_UNMAPPED]++; continue; }
        if (f & BAM_FSECONDARY) { n[N_SECONDARY]++; continue; }
        if (f & BAM_FQCFAIL) { n[N_QCFAIL]++; continue; }
        if (f & BAM_FDUP) { n[N_DUP]++; continue; }
        if (b->core.qual == 0) { n[N_MAPQ0]++; continue; }
        /* Keep RG only. */
        uint8_t *rg = bam_aux_get(b, "RG");
        char *rgv = rg ? strdup(bam_aux2Z(rg)) : NULL;
        b->l_data = (int)(bam_get_aux(b) - b->data);
        if (rgv) {
            int ok = bam_aux_append(b, "RG", 'Z', (int)strlen(rgv) + 1, (uint8_t *)rgv) == 0;
            free(rgv);
            if (!ok) { tool_err("crev make", "out of memory"); goto done; }
        }
        if (sam_write1(fout, hdr, b) < 0) { tool_err("crev make", "cannot write %s", tmp_cram.s); goto done; }
        n[N_KEPT]++;
    }
    if (r < -1) { tool_err("crev make", "error reading %s (record %lld)", in, n[N_INPUT] + 1); goto done; }
    if (sam_close(fout) < 0) { fout = NULL; tool_err("crev make", "cannot finish %s", tmp_cram.s); goto done; }
    fout = NULL;
    if (sam_index_build3(tmp_cram.s, tmp_crai.s, 0, threads) < 0) {
        tool_err("crev make", "cannot index %s", tmp_cram.s); goto done;
    }

    /* manifest.json */
    char *ain = abspath(in), *aref = abspath(ref);
    struct stat st;
    long long in_size = stat(in, &st) == 0 ? (long long)st.st_size : -1;
    char when[32];
    time_t now = time(NULL);
    struct tm tm;
    gmtime_r(&now, &tm);
    strftime(when, sizeof(when), "%Y-%m-%dT%H:%M:%SZ", &tm);
    kputs("{\n  \"format\": \"crev\",\n  \"format_version\": 1,\n  \"scheme\": \"K\",\n", &manifest);
    kputs("  \"made_by\": \"scantk crev make\",\n  \"scantk_version\": ", &manifest);
    json_str(&manifest, SCANTK_VERSION);
    kputs(",\n  \"created\": ", &manifest); json_str(&manifest, when);
    kputs(",\n  \"source\": {\"path\": ", &manifest); json_str(&manifest, ain);
    ksprintf(&manifest, ", \"size\": %lld},\n", in_size);
    kputs("  \"reference\": {\"path\": ", &manifest); json_str(&manifest, aref);
    kputs("},\n", &manifest);
    ksprintf(&manifest,
        "  \"reads\": {\"input\": %lld, \"kept\": %lld, \"dropped\": {\"unmapped\": %lld, "
        "\"secondary\": %lld, \"qc_fail\": %lld, \"duplicate\": %lld, \"mapq_0\": %lld}},\n",
        n[N_INPUT], n[N_KEPT], n[N_UNMAPPED], n[N_SECONDARY], n[N_QCFAIL], n[N_DUP], n[N_MAPQ0]);
    kputs("  \"tags_kept\": [\"RG\"],\n", &manifest);
    kputs("  \"members\": {\"reads\": \"reads.cram\", \"reads_index\": \"reads.cram.crai\"},\n", &manifest);
    kputs("  \"cram_version\": \"3.1\"\n}\n", &manifest);
    free(ain); free(aref);

    crev_zip *z = crev_zip_create(tmp_out.s);
    if (!z) { tool_err("crev make", "cannot create %s: %s", tmp_out.s, strerror(errno)); goto done; }
    if (crev_zip_add_bytes(z, "manifest.json", manifest.s, manifest.l) < 0 ||
        crev_zip_add_file(z, "reads.cram.crai", tmp_crai.s) < 0 ||
        crev_zip_add_file(z, "reads.cram", tmp_cram.s) < 0) {
        tool_err("crev make", "cannot write %s: %s", tmp_out.s, strerror(errno));
        crev_zip_abort(z);
        goto done;
    }
    if (crev_zip_close(z) < 0) { tool_err("crev make", "cannot finish %s: %s", tmp_out.s, strerror(errno)); goto done; }
    if (rename(tmp_out.s, out) < 0) { tool_err("crev make", "cannot rename %s to %s: %s", tmp_out.s, out, strerror(errno)); goto done; }
    fprintf(stderr, "crev make: %s: kept %lld of %lld reads\n", out, n[N_KEPT], n[N_INPUT]);
    ret = 0;

 done:
    if (fout) sam_close(fout);
    if (fin) sam_close(fin);
    if (hdr) sam_hdr_destroy(hdr);
    bam_destroy1(b);
    if (pool.pool) hts_tpool_destroy(pool.pool);
    unlink(tmp_cram.s);
    unlink(tmp_crai.s);
    if (ret != 0) unlink(tmp_out.s);
    free(tmp_cram.s); free(tmp_crai.s); free(tmp_out.s); free(manifest.s);
    return ret;
}
