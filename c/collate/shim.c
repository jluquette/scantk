/* C side of scantk collate (Rust): htslib calls that are macros or need structs, and the CREV
 * pieces (crev: URLs, the zip writer and member listing), behind a small plain-C interface. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include "../crev/hfile_backend.h"
#include "../crev/zipmember.h"
#include "../crev/zipwrite.h"

void sk_init(void) { crev_register(); }

/* A tabix-indexed text file (path may be a crev: URL with ##idx##), queried by region. */
typedef struct { htsFile *fp; tbx_t *tbx; hts_itr_t *itr; kstring_t line; } sk_tbx;

sk_tbx *sk_tbx_open(const char *path)
{
    sk_tbx *t = calloc(1, sizeof *t);
    if (!t) return NULL;
    if (!(t->fp = hts_open(path, "r")) || !(t->tbx = tbx_index_load3(path, NULL, HTS_IDX_SILENT_FAIL))) {
        if (t->fp) hts_close(t->fp);
        free(t);
        return NULL;
    }
    return t;
}

/* 0, or -1 if the region is unknown to the index (no records: also 0, then no lines). */
int sk_tbx_query(sk_tbx *t, const char *region)
{
    if (t->itr) { hts_itr_destroy(t->itr); t->itr = NULL; }
    t->itr = tbx_itr_querys(t->tbx, region);
    return t->itr ? 0 : -1;
}

/* Next line of the query: 1 with *line and *len set (valid until the next call), 0 at the end, -1 on error. */
int sk_tbx_next(sk_tbx *t, const char **line, size_t *len)
{
    if (!t->itr) return 0;
    int r = tbx_itr_next(t->fp, t->tbx, t->itr, &t->line);
    if (r < -1) return -1;
    if (r == -1) return 0;
    *line = t->line.s; *len = t->line.l;
    return 1;
}

/* The header lines (starting with '#'), joined with newlines; newly allocated. */
char *sk_tbx_header(sk_tbx *t)
{
    kstring_t h = {0}, line = {0};
    BGZF *fp = hts_get_bgzfp(t->fp);
    if (!fp || bgzf_seek(fp, 0, SEEK_SET) < 0) return NULL;
    while (bgzf_getline(fp, '\n', &line) >= 0 && line.l && line.s[0] == '#') { kputsn(line.s, line.l, &h); kputc('\n', &h); }
    free(line.s);
    if (!h.s) kputs("", &h);
    return h.s;
}

/* Builds PATH.tbi for a bgzipped VCF. */
int sk_tbx_index_vcf(const char *path) { return tbx_index_build(path, 0, &tbx_conf_vcf); }

void sk_tbx_close(sk_tbx *t)
{
    if (!t) return;
    if (t->itr) hts_itr_destroy(t->itr);
    if (t->tbx) tbx_destroy(t->tbx);
    if (t->fp) hts_close(t->fp);
    free(t->line.s);
    free(t);
}

/* BGZF files. */
void *sk_bgzf_open(const char *path, const char *mode) { return bgzf_open(path, mode); }
int sk_bgzf_write(void *fp, const void *data, size_t n) { return bgzf_write((BGZF *)fp, data, n) == (ssize_t)n ? 0 : -1; }
/* Reads up to n bytes: the count, 0 at the end, -1 on error. */
long sk_bgzf_read(void *fp, void *data, size_t n) { return (long)bgzf_read((BGZF *)fp, data, n); }
int sk_bgzf_close(void *fp) { return bgzf_close((BGZF *)fp); }

/* A depth track (scantk's depth/CHROM.u16.gz, see c/tools/depth_track.h): the depths at positions
 * beg1 .. beg1 + n - 1 (1-based) into out. 0, or -1 if it cannot be read or is too short. */
int sk_depth_read(const char *url, long beg1, size_t n, uint16_t *out)
{
    BGZF *fp = bgzf_open(url, "r");
    if (!fp) return -1;
    int ret = -1;
    if (bgzf_index_load(fp, url, ".gzi") == 0 && bgzf_useek(fp, (off_t)(beg1 - 1) * 2, SEEK_SET) == 0) {
        size_t want = 2 * n, got = 0;
        uint8_t *b = (uint8_t *)out;
        while (got < want) {
            ssize_t k = bgzf_read(fp, b + got, want - got);
            if (k <= 0) break;
            got += (size_t)k;
        }
        if (got == want) {
            for (size_t i = 0; i < n; i++) out[i] = (uint16_t)(b[2 * i] | (b[2 * i + 1] << 8));
            ret = 0;
        }
    }
    bgzf_close(fp);
    return ret;
}

/* Member names of a CREV/zip file, joined with newlines; newly allocated, NULL with errno set on failure. */
char *sk_zip_list(const char *path)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) return NULL;
    crev_entry *e = NULL;
    uint64_t n = 0, cd = 0;
    int r = crev_list_members(fd, &e, &n, &cd);
    close(fd);
    if (r < 0) return NULL;
    kstring_t s = {0};
    kputs("", &s);
    for (uint64_t i = 0; i < n; i++) { kputs(e[i].name, &s); kputc('\n', &s); }
    crev_free_entries(e, n);
    return s.s;
}

/* A member's bytes, read whole into newly allocated memory (*len set); NULL with errno set on failure. */
void *sk_zip_read(const char *path, const char *member, size_t *len)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) return NULL;
    crev_member m;
    void *buf = NULL;
    if (crev_find_member(fd, member, &m) == 0 && (buf = malloc(m.size ? m.size : 1))) {
        size_t got = 0;
        while (got < m.size) {
            ssize_t k = pread(fd, (char *)buf + got, m.size - got, (off_t)(m.offset + got));
            if (k <= 0) { free(buf); buf = NULL; if (k == 0) errno = EIO; break; }
            got += (size_t)k;
        }
        *len = (size_t)m.size;
    }
    int e = errno;
    close(fd);
    errno = e;
    return buf;
}

/* The zip writer (zipwrite.h), re-exported for Rust. */
void *sk_zip_create(const char *path) { return crev_zip_create(path); }
void *sk_zip_append(const char *path) { return crev_zip_append(path); }
int sk_zip_add_bytes(void *z, const char *name, const void *data, size_t len) { return crev_zip_add_bytes((crev_zip *)z, name, data, len); }
int sk_zip_add_file(void *z, const char *name, const char *src) { return crev_zip_add_file((crev_zip *)z, name, src); }
size_t sk_zip_remove_prefix(void *z, const char *prefix) { return crev_zip_remove_prefix((crev_zip *)z, prefix); }
int sk_zip_close(void *z) { return crev_zip_close((crev_zip *)z); }
void sk_zip_abort(void *z) { crev_zip_abort((crev_zip *)z); }

void sk_free(void *p) { free(p); }

/* Reference sequence (faidx). */
#include <htslib/faidx.h>
void *sk_fai_load(const char *path) { return fai_load(path); }
void sk_fai_destroy(void *fai) { fai_destroy((faidx_t *)fai); }
/* Length of a sequence, or -1. */
long sk_fai_len(void *fai, const char *chrom) { return (long)faidx_seq_len((faidx_t *)fai, chrom); }
/* Bases [beg0, end0] (0-based, inclusive), newly allocated; *len set. NULL on error. */
char *sk_fai_fetch(void *fai, const char *chrom, long beg0, long end0, long *len)
{
    hts_pos_t l = 0;
    char *s = faidx_fetch_seq64((faidx_t *)fai, chrom, beg0, end0, &l);
    *len = (long)l;
    return s;
}
