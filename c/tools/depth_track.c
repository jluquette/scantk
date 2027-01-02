/* Per-position read depth for a CREV (see depth_track.h). */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "depth_track.h"
#include "tools.h"

#define FLUSH_AT 65536   /* positions written at a time, once reads are this far past base */

int dtrack_init(dtrack_t *t, const char *tool, const char *out)
{
    memset(t, 0, sizeof *t);
    t->tool = tool; t->out = out; t->tid = -1;
    return 0;
}

void dtrack_set_spans(dtrack_t *t, const crev_span_t *spans, int nspans) { t->spans = spans; t->nspans = nspans; }

static int put(dtrack_t *t, int32_t v)
{
    uint16_t u = v < 0 ? 0 : v > 65535 ? 65535 : (uint16_t)v;
    char c[2] = {(char)(u & 0xff), (char)(u >> 8)};
    kputsn(c, 2, &t->ob);
    if (t->ob.l >= 1 << 20) {
        if (bgzf_write(t->fp, t->ob.s, t->ob.l) < 0) { tool_err(t->tool, "cannot write the depth of %s", t->names[t->n - 1]); return -1; }
        t->ob.l = 0;
    }
    return 0;
}

/* Write every position before `upto` (0-based, at most the contig's length). */
static int flush_to(dtrack_t *t, long long upto)
{
    if (upto > t->len) upto = t->len;
    if (upto <= t->base) return 0;
    size_t k = (size_t)(upto - t->base);
    for (size_t i = 0; i < k; i++) {
        if (i < t->cap) { t->run += t->d[i]; }
        if (put(t, t->run) < 0) return -1;
    }
    if (k < t->cap) {   /* keep the changes at and after upto */
        memmove(t->d, t->d + k, (t->cap - k) * sizeof *t->d);
        memset(t->d + (t->cap - k), 0, k * sizeof *t->d);
    } else if (t->cap) memset(t->d, 0, t->cap * sizeof *t->d);
    t->base = upto;
    return 0;
}

static int close_contig(dtrack_t *t)
{
    if (t->tid < 0) return 0;
    if (flush_to(t, t->len) < 0) return -1;
    if (t->ob.l && bgzf_write(t->fp, t->ob.s, t->ob.l) < 0) { tool_err(t->tool, "cannot write the depth of %s", t->names[t->n - 1]); return -1; }
    t->ob.l = 0;
    if (bgzf_flush(t->fp) < 0 || bgzf_index_dump(t->fp, t->paths[t->n - 1], ".gzi") < 0) {
        tool_err(t->tool, "cannot index the depth of %s", t->names[t->n - 1]); return -1;
    }
    int e = bgzf_close(t->fp);
    t->fp = NULL;
    if (e < 0) { tool_err(t->tool, "cannot finish the depth of %s", t->names[t->n - 1]); return -1; }
    t->tid = -1;
    return 0;
}

static int start_contig(dtrack_t *t, int tid, const char *name, long long len);

static int open_contig(dtrack_t *t, const sam_hdr_t *hdr, int tid)
{
    if (start_contig(t, tid, sam_hdr_tid2name(hdr, tid), (long long)sam_hdr_tid2len(hdr, tid)) < 0) return -1;
    if (t->spans) {
        t->wlo = t->whi = 0;   /* a contig without a span: reads are never read there, but count nothing */
        for (int i = 0; i < t->nspans; i++)
            if (t->spans[i].tid == tid) { t->wlo = t->spans[i].beg; t->whi = t->spans[i].end < t->len ? t->spans[i].end : t->len; }
    }
    return 0;
}

static int start_contig(dtrack_t *t, int tid, const char *name, long long len)
{
    kstring_t p = {0};
    if (t->direct) ksprintf(&p, "crevout:depth/%s.u16.gz", name);
    else ksprintf(&p, "%s.tmp.depth.%d.u16.gz", t->out, t->n);
    char **nn = realloc(t->names, (size_t)(t->n + 1) * sizeof *nn);
    if (nn) t->names = nn;
    char **np = realloc(t->paths, (size_t)(t->n + 1) * sizeof *np);
    if (np) t->paths = np;
    if (!nn || !np) { free(p.s); tool_err(t->tool, "out of memory"); return -1; }
    t->names[t->n] = strdup(name);
    t->paths[t->n] = p.s;
    t->n++;
    if (!(t->fp = bgzf_open(p.s, "w")) || bgzf_index_build_init(t->fp) < 0) {
        tool_err(t->tool, "cannot create %s", p.s); return -1;
    }
    t->tid = tid; t->len = len;
    t->base = 0; t->hi = 0; t->run = 0;
    t->wlo = 0; t->whi = t->len;
    if (t->d) memset(t->d, 0, t->cap * sizeof *t->d);
    return 0;
}

int dtrack_read(dtrack_t *t, const sam_hdr_t *hdr, const bam1_t *b)
{
    int tid = b->core.tid;
    if (tid < 0) return 0;
    if (tid != t->tid) {
        for (int i = 0; i < t->n; i++)
            if (strcmp(t->names[i], sam_hdr_tid2name(hdr, tid)) == 0) {
                tool_err(t->tool, "the reads are not sorted by coordinate (%s again after another contig)", t->names[i]); return -1;
            }
        if (close_contig(t) < 0 || open_contig(t, hdr, tid) < 0) return -1;
    }
    long long s = b->core.pos;
    if (s < t->base) {
        tool_err(t->tool, "the reads are not sorted by coordinate (at %s:%lld)", t->names[t->n - 1], s + 1); return -1;
    }
    uint16_t f = b->core.flag;
    if (b->core.qual < 60 || (f & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY))) return 0;
    t->reads++;
    if (s - t->base >= FLUSH_AT && flush_to(t, s) < 0) return -1;
    long long e = bam_endpos(b);
    if (e > t->len) e = t->len;
    size_t need = (size_t)(e - t->base) + 1;
    if (need > t->cap) {
        size_t nc = t->cap ? t->cap : 1 << 17;
        while (nc < need) nc *= 2;
        int32_t *d = realloc(t->d, nc * sizeof *d);
        if (!d) { tool_err(t->tool, "out of memory"); return -1; }
        memset(d + t->cap, 0, (nc - t->cap) * sizeof *d);
        t->d = d; t->cap = nc;
    }
    const uint32_t *c = bam_get_cigar(b);
    long long p = s;
    for (uint32_t i = 0; i < b->core.n_cigar; i++) {
        int op = bam_cigar_op(c[i]);
        long long l = bam_cigar_oplen(c[i]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            long long a = p, z = p + l;
            if (z > t->whi) z = t->whi;
            if (a < t->wlo) a = t->wlo;
            if (a < z) { t->d[a - t->base]++; t->d[z - t->base]--; }
            p += l;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) p += l;
    }
    if (e > t->hi) t->hi = e;
    return 0;
}

int dtrack_finish(dtrack_t *t) { return close_contig(t); }

void dtrack_direct(dtrack_t *t) { t->direct = 1; }

int dtrack_open(dtrack_t *t, int tid, const char *name, long long len, long long wlo, long long whi)
{
    if (close_contig(t) < 0 || start_contig(t, tid, name, len) < 0) return -1;
    t->wlo = wlo < 0 ? 0 : wlo; t->whi = whi < t->len ? whi : t->len;
    return 0;
}

void dtrack_set_end(dtrack_t *t, long long whi) { t->whi = whi < t->len ? whi : t->len; }

int dtrack_close(dtrack_t *t) { return close_contig(t); }

int dtrack_add(dtrack_t *t, long long from, const int32_t *d, size_t n, long long reads)
{
    if (t->tid < 0) { tool_err(t->tool, "depth added with no contig open"); return -1; }
    if (from < t->base) { tool_err(t->tool, "depth added out of order (at %s:%lld)", t->names[t->n - 1], from + 1); return -1; }
    t->reads += reads;
    if (!n) return 0;
    if (from - t->base >= FLUSH_AT && flush_to(t, from) < 0) return -1;
    size_t need = (size_t)(from - t->base) + n;
    if (need > t->cap) {
        size_t nc = t->cap ? t->cap : 1 << 17;
        while (nc < need) nc *= 2;
        int32_t *x = realloc(t->d, nc * sizeof *x);
        if (!x) { tool_err(t->tool, "out of memory"); return -1; }
        memset(x + t->cap, 0, (nc - t->cap) * sizeof *x);
        t->d = x; t->cap = nc;
    }
    int32_t *o = t->d + (from - t->base);
    for (size_t i = 0; i < n; i++) o[i] += d[i];
    if (from + (long long)n > t->hi) t->hi = from + (long long)n;
    return 0;
}

void dtrack_manifest(const dtrack_t *t, kstring_t *m)
{
    ksprintf(m, "  \"depth\": {\"rules\": \"%s\", \"reads\": %lld, \"format\": \"depth/CHROM.u16.gz: uint16 little-endian "
             "per position from 1 (clamped at 65535), BGZF with .gzi\", \"contigs\": [", DEPTH_TRACK_RULES, t->reads);
    for (int i = 0; i < t->n; i++) ksprintf(m, "%s\"%s\"", i ? ", " : "", t->names[i]);
    kputs("]},\n", m);
}

int dtrack_add_members(const dtrack_t *t, crev_zip *z)
{
    kstring_t a = {0}, b = {0};
    int ret = 0;
    if (t->direct) return 0;   /* already members */
    for (int i = 0; i < t->n && ret == 0; i++) {
        a.l = b.l = 0;
        ksprintf(&a, "depth/%s.u16.gz", t->names[i]);
        ksprintf(&b, "%s.gzi", t->paths[i]);
        if (crev_zip_add_file(z, a.s, t->paths[i]) < 0) ret = -1;
        kputs(".gzi", &a);
        if (ret == 0 && crev_zip_add_file(z, a.s, b.s) < 0) ret = -1;
    }
    free(a.s); free(b.s);
    return ret;
}

void dtrack_free(dtrack_t *t)
{
    if (t->fp) bgzf_close(t->fp);
    for (int i = 0; i < t->n; i++) {
        if (!t->direct) { unlink(t->paths[i]); kstring_t g = {0}; ksprintf(&g, "%s.gzi", t->paths[i]); unlink(g.s); free(g.s); }
        free(t->paths[i]); free(t->names[i]);
    }
    free(t->paths); free(t->names); free(t->d); free(t->ob.s);
    memset(t, 0, sizeof *t);
}
