/* Per-position read depth, counted while a CREV is written (crev_build), stored as members
 * depth/CHROM.u16.gz (+ .gzi), one per contig that has records.
 *
 * The rules are SCAN2's depth profile: samtools depth -a --min-MQ 60
 *   --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY
 * that is, reads with MAPQ >= 60 and none of those flags, every base quality, the bases of M, =
 * and X operations (deletions and reference skips are not counted; mates are counted twice where
 * they overlap, as samtools depth does without -s).
 *
 * Format: for positions 1..contig length, the depth as a uint16 little-endian (clamped at
 * 65535): position p is at uncompressed offset 2 * (p - 1). BGZF, with a .gzi index so that
 * readers seek with bgzf_useek.
 *
 * With spans (scantk pack: the reads were read only over spans), a contig's track counts only the bases
 * inside its span and is 0 outside it: inside, every read that covers a position was read, so the
 * depth is exact; outside, only some were. */
#ifndef SCANTK_DEPTH_TRACK_H
#define SCANTK_DEPTH_TRACK_H

#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>

#include "../crev/zipwrite.h"

#define DEPTH_TRACK_RULES "samtools depth -a --min-MQ 60 --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"

/* a stretch of a contig, 0-based, [beg, end) */
typedef struct { int tid; long long beg, end; } crev_span_t;

typedef struct {
    const char *tool, *out;     /* temporary files are OUT.tmp.depth.N.u16.gz */
    int tid;                    /* the contig being counted, -1 before the first */
    long long len;              /* its length */
    long long base;             /* 0-based position of d[0]: every position before it is written */
    int32_t *d; size_t cap;     /* depth changes: d[i] at base + i */
    long long hi;               /* end (exclusive) of the furthest counted read */
    int32_t run;                /* the depth at base, before d[0] */
    BGZF *fp;
    kstring_t ob;               /* output buffer */
    int n; char **names, **paths;   /* contigs written */
    long long reads;
    const crev_span_t *spans; int nspans;   /* NULL: whole contigs */
    long long wlo, whi;         /* the counted window of the current contig */
    int direct;                 /* dtrack_direct: members written straight into the CREV being built */
} dtrack_t;

int dtrack_init(dtrack_t *t, const char *tool, const char *out);
/* count only inside these spans (kept by the caller until dtrack_free) */
void dtrack_set_spans(dtrack_t *t, const crev_span_t *spans, int nspans);
/* every record, in coordinate order */
int dtrack_read(dtrack_t *t, const sam_hdr_t *hdr, const bam1_t *b);
/* after the last record */
int dtrack_finish(dtrack_t *t);

/* scantk hcpileup's single pass: each contig's track is written as member depth/CONTIG.u16.gz (and .gzi) of
 * the CREV being built ("crevout:", c/crev/hfile_crevout.c), no temporary files; the caller opens each
 * contig and adds whole units' depth changes in position order. */
void dtrack_direct(dtrack_t *t);
/* the contig tid (named name, len bases) from here on; counts inside [wlo, whi) (0-based) */
int dtrack_open(dtrack_t *t, int tid, const char *name, long long len, long long wlo, long long whi);
/* depth changes d[0..n) at positions from, from + 1, ... (0-based; nothing is added below from later) and
 * `reads` more reads counted */
int dtrack_add(dtrack_t *t, long long from, const int32_t *d, size_t n, long long reads);
/* the counted window's end (before the contig's last reads are added) */
void dtrack_set_end(dtrack_t *t, long long whi);
/* closes the current contig (its members are then complete) */
int dtrack_close(dtrack_t *t);
/* manifest line, and the members */
void dtrack_manifest(const dtrack_t *t, kstring_t *m);
int dtrack_add_members(const dtrack_t *t, crev_zip *z);
/* removes the temporary files */
void dtrack_free(dtrack_t *t);

#endif
