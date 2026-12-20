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
#include <htslib/hts.h>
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
} gvcf_t;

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
    if (split_cols(&g->r) < 0) { tool_err(TOOL, "%s: cannot parse: %.80s", g->name, g->r.line.s); return -1; }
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
        "\n"
        "With -r CHROM, both GVCFs must be whole-chromosome per-base GVCFs: one record at every position\n"
        "from 1 to the chromosome's length (hc writes them over N bases too). hc may run per chromosome\n"
        "or split however the user likes, but split parts must be gathered into whole chromosomes first.\n");
}

int hc_sites_main(int argc, char **argv)
{
    enum { OPT_HAPLOID = 1000, OPT_WINDOW, OPT_PARTIAL };
    static const struct option lopts[] = {
        {"cell", required_argument, NULL, 'c'}, {"bulk", required_argument, NULL, 'b'},
        {"phased", required_argument, NULL, 'p'}, {"output", required_argument, NULL, 'o'},
        {"region", required_argument, NULL, 'r'}, {"haploid", required_argument, NULL, OPT_HAPLOID},
        {"indel-window", required_argument, NULL, OPT_WINDOW}, {"partial", no_argument, NULL, OPT_PARTIAL},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}};
    const char *cell = NULL, *bulk = NULL, *phased = NULL, *output = NULL, *region = NULL;
    char *haploid_arg = strdup("");
    int window = 10, partial = 0, c;
    while ((c = getopt_long(argc, argv, "c:b:p:o:r:h", lopts, NULL)) != -1) {
        switch (c) {
        case 'c': cell = optarg; break;
        case 'b': bulk = optarg; break;
        case 'p': phased = optarg; break;
        case 'o': output = optarg; break;
        case 'r': region = optarg; break;
        case OPT_HAPLOID: free(haploid_arg); haploid_arg = strdup(optarg); break;
        case OPT_WINDOW: window = atoi(optarg); break;
        case OPT_PARTIAL: partial = 1; break;
        case 'h': usage(stdout); free(haploid_arg); return 0;
        default: usage(stderr); free(haploid_arg); return 2;
        }
    }
    if (!cell || !bulk || !phased || !output || !region || optind != argc) { usage(stderr); free(haploid_arg); return 2; }
    char *hap[64]; int nhap = 0;
    for (char *t = strtok(haploid_arg, ","); t && nhap < 64; t = strtok(NULL, ",")) hap[nhap++] = t;

    int ret = 1;
    gvcf_t gc, gb, gb2;
    memset(&gc, 0, sizeof gc); memset(&gb, 0, sizeof gb); memset(&gb2, 0, sizeof gb2);
    hsnps_t hs = {0};
    BGZF *out = NULL;
    kstring_t o = {0};
    long long n_rows = 0, n_hsnp = 0, n_cand = 0, n_cell_missing = 0;

    int whole = strchr(region, ':') == NULL;
    if (!whole)
        fprintf(stderr, "scantk hc-sites: WARNING: %s is part of a chromosome; AB fits, phasing and the CIGAR "
                "null use whole chromosomes, so results depend on the split. Use whole chromosomes for real runs.\n",
                region);
    if (gvcf_open(&gc, cell, region, whole && !partial) < 0 || gvcf_open(&gb, bulk, region, whole && !partial) < 0
        || gvcf_open(&gb2, bulk, region, 0) < 0)
        goto done;
    if (load_hsnps(phased, region, &hs) < 0) goto done;
    if (!(out = bgzf_open(output, "w"))) { tool_err(TOOL, "cannot create %s", output); goto done; }
    const char *hdr = "#chr\tpos\tdbsnp\trefnt\taltnt\tmuttype\tsc.gt\tscref\tscalt\tsc.allele\t"
                      "bulk.gt\tbref\tbalt\tbalt.lowmq\tbulk.allele\tbulk.indel.near\tphased.gt\ttraining.site\n";
    if (bgzf_write(out, hdr, strlen(hdr)) < 0) goto werr;

    size_t hi = 0;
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
        if (!has_hsnp && !has_call) continue;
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
                if (bgzf_write(out, o.s, o.l) < 0) goto werr;
                n_rows++;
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
    if (bgzf_close(out) < 0) { out = NULL; goto werr; }
    out = NULL;
    {
        tbx_conf_t conf = tbx_conf_vcf;
        conf.preset = TBX_GENERIC; conf.sc = 1; conf.bc = 2; conf.ec = 2; conf.meta_char = '#'; conf.line_skip = 0;
        if (tbx_index_build(output, 0, &conf) < 0) { tool_err(TOOL, "cannot index %s", output); goto done; }
    }
    fprintf(stderr, "scantk hc-sites: %lld rows: %lld hSNPs, %lld cell alleles with alt reads; "
            "%lld hSNPs outside the cell's GVCF\n", n_rows, n_hsnp, n_cand, n_cell_missing);
    ret = 0;
    goto done;

 werr:
    tool_err(TOOL, "cannot write %s", output);
 done:
    if (out) bgzf_close(out);
    gvcf_close(&gc); gvcf_close(&gb); gvcf_close(&gb2);
    for (size_t i = 0; i < hs.n; i++) { free(hs.v[i].ref); free(hs.v[i].alt); free(hs.v[i].gt); }
    free(hs.v);
    free(o.s);
    free(haploid_arg);
    return ret;
}
