/* The CREV writer of scantk crev make, with hooks for tools that do more in the same pass. */
#ifndef SCANTK_CREV_BUILD_H
#define SCANTK_CREV_BUILD_H

#include <htslib/kstring.h>
#include <htslib/sam.h>

#include "../crev/zipwrite.h"
#include "depth_track.h"

typedef struct {
    const char *tool;        /* for messages */
    const char *made_by;     /* the manifest's made_by */
    const char *in, *ref, *out;
    int threads, scheme, strong, ghosts;   /* scheme: 0 K, 1 W0, 2 W, 3 I (needs select) */
    /* every input record, before it is dropped or changed; < 0 stops with an error */
    int (*on_read)(void *ctx, const sam_hdr_t *hdr, const bam1_t *b);
    /* after the last record: append whole lines ("  \"key\": value,\n") to the manifest */
    int (*on_done)(void *ctx, const sam_hdr_t *hdr, kstring_t *manifest_extra);
    /* add members to the file, after manifest.json */
    int (*add_members)(void *ctx, crev_zip *z);
    void *ctx;
    /* NULL: every record of o->in, in file order. Else only the records overlapping these spans (one
     * per contig, in the input's contig order), read through o->in's index; the depth tracks count
     * only inside them (scantk pack: the GVCFs' coverage, padded) */
    const crev_span_t *spans; int nspans;
    /* scheme I: after the dropped reads are left out and the tags cut to RG, keep the read (1; it may add
     * tags) or leave it out (0); < 0 stops with an error. NULL: keep every read */
    int (*select)(void *ctx, const sam_hdr_t *hdr, bam1_t *b);
    /* 1: OUT.tmp already exists (a CREV holding members written before, e.g. scantk hcpileup's GVCFs): add to
     * it (crev_zip_append) instead of creating it. On failure it is put back as it was, not removed. */
    int append;
    /* 1 (needs spans): the reads go to one CRAM per span's contig, members reads/CONTIG.cram and .crai (CREV
     * format 3); 0: one reads.cram (format 2) */
    int per_contig;
} crev_build_t;

int crev_build(const crev_build_t *o);

#endif
