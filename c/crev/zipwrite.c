/* Writing a CREV file (an uncompressed ZIP); see zipwrite.h. */
#define _POSIX_C_SOURCE 200809L
#include "zipwrite.h"
#include "zipmember.h"

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include <zlib.h>

#define Z32 0xffffffffu

typedef struct {
    char *name;
    uint64_t size, offset;
    uint32_t crc;
    uint16_t dos_time, dos_date;
    int dead;      /* replaced by a later member of the same name */
} entry;

struct crev_zip {
    int fd;
    uint64_t pos;
    entry *e;
    size_t n, cap;
    uint16_t dos_time, dos_date;
    int force64;   /* ZIP64 records even when not needed (tests) */
    char *lock;    /* appending: the lock file, removed when done */
    uint64_t orig_size;
    int streaming;       /* a member begun by crev_zip_begin, not yet ended */
    uint64_t sdata;      /* where its data starts */
    unsigned long scrc;  /* its CRC so far */
};

static unsigned char *put16(unsigned char *p, uint16_t v) { p[0] = v & 0xff; p[1] = v >> 8; return p + 2; }
static unsigned char *put32(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; i++) p[i] = (v >> (8 * i)) & 0xff;
    return p + 4;
}
static unsigned char *put64(unsigned char *p, uint64_t v) { return put32(put32(p, (uint32_t)v), (uint32_t)(v >> 32)); }

static int write_all(crev_zip *z, const void *buf, size_t n)
{
    const unsigned char *b = buf;
    while (n > 0) {
        ssize_t w = write(z->fd, b, n);
        if (w < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        b += w; n -= (size_t)w; z->pos += (uint64_t)w;
    }
    return 0;
}

static void set_time(crev_zip *z)
{
    time_t now = time(NULL);
    struct tm tm;
    localtime_r(&now, &tm);
    z->dos_time = (uint16_t)(tm.tm_hour << 11 | tm.tm_min << 5 | tm.tm_sec / 2);
    z->dos_date = (uint16_t)((tm.tm_year - 80) << 9 | (tm.tm_mon + 1) << 5 | tm.tm_mday);
    /* Test hook: real CREVs pass 4 GB, so ZIP64 must be exercised on small files. */
    const char *f = getenv("SCANTK_CREV_FORCE_ZIP64");
    z->force64 = f && *f && strcmp(f, "0") != 0;
}

crev_zip *crev_zip_create(const char *path)
{
    crev_zip *z = calloc(1, sizeof(*z));
    if (!z) return NULL;
    z->fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (z->fd < 0) { int s = errno; free(z); errno = s; return NULL; }
    set_time(z);
    return z;
}

char *crev_lock_path(const char *path)
{
    size_t n = strlen(path);
    char *l = malloc(n + 6);
    if (l) { memcpy(l, path, n); memcpy(l + n, ".lock", 6); }
    return l;
}

crev_zip *crev_zip_append(const char *path)
{
    crev_zip *z = calloc(1, sizeof(*z));
    if (!z) return NULL;
    z->fd = -1;
    int s, lfd = -1;
    if (!(z->lock = crev_lock_path(path))) goto fail;
    lfd = open(z->lock, O_WRONLY | O_CREAT | O_EXCL, 0644);
    if (lfd < 0) {
        s = errno; free(z->lock); free(z);
        errno = s == EEXIST ? EBUSY : s;
        return NULL;
    }
    z->fd = open(path, O_RDWR);
    if (z->fd < 0) goto fail;
    struct stat st;
    if (fstat(z->fd, &st) < 0) goto fail;
    z->orig_size = (uint64_t) st.st_size;
    char buf[64];
    int len = snprintf(buf, sizeof buf, "%ld %llu\n", (long) getpid(), (unsigned long long) z->orig_size);
    if (write(lfd, buf, (size_t) len) != len) goto fail;
    close(lfd);
    lfd = -1;
    crev_entry *ce;
    uint64_t n, cd_off;
    if (crev_list_members(z->fd, &ce, &n, &cd_off) < 0) goto fail;
    z->e = calloc(n ? n : 1, sizeof(entry));
    if (!z->e) { crev_free_entries(ce, n); goto fail; }
    z->cap = n ? n : 1;
    for (uint64_t i = 0; i < n; i++) {
        if (ce[i].method != 0) { crev_free_entries(ce, n); errno = EINVAL; goto fail; }   /* must be stored */
        entry *e = &z->e[z->n++];
        e->name = ce[i].name; ce[i].name = NULL;
        e->size = ce[i].size; e->offset = ce[i].local; e->crc = ce[i].crc;
        e->dos_time = ce[i].dos_time; e->dos_date = ce[i].dos_date;
    }
    crev_free_entries(ce, n);
    /* New members go after the old end, so the old central directory stays whole until the new one
       is written; crev_zip_abort() truncates back. */
    z->pos = z->orig_size;
    if (lseek(z->fd, (off_t) z->pos, SEEK_SET) < 0) goto fail;
    set_time(z);
    return z;
 fail:
    s = errno;
    if (lfd >= 0) close(lfd);
    if (z->fd >= 0) close(z->fd);
    if (z->lock) { unlink(z->lock); free(z->lock); }
    for (size_t i = 0; i < z->n; i++) free(z->e[i].name);
    free(z->e);
    free(z);
    errno = s;
    return NULL;
}

/* Writes a local header; the CRC is patched in by finish_entry(). stream: the size is not known yet
   (ZIP64 sizes reserved, patched by crev_zip_end). */
static int start_entry_x(crev_zip *z, const char *name, uint64_t size, int stream)
{
    if (z->streaming) { errno = EBUSY; return -1; }
    if (z->n == z->cap) {
        size_t cap = z->cap ? 2 * z->cap : 8;
        entry *e = realloc(z->e, cap * sizeof(*e));
        if (!e) return -1;
        z->e = e; z->cap = cap;
    }
    for (size_t i = 0; i < z->n; i++)
        if (!z->e[i].dead && strcmp(z->e[i].name, name) == 0) z->e[i].dead = 1;
    entry *e = &z->e[z->n];
    if (!(e->name = strdup(name))) return -1;
    e->size = size;
    e->offset = z->pos;
    e->crc = 0;
    e->dos_time = z->dos_time;
    e->dos_date = z->dos_date;
    e->dead = 0;
    z->n++;
    size_t nlen = strlen(name);
    int z64 = z->force64 || size >= Z32 || stream;
    unsigned char h[30 + 20], *p = h;
    p = put32(p, 0x04034b50u);
    p = put16(p, z64 ? 45 : 20);           /* version needed */
    p = put16(p, 0);                       /* flags */
    p = put16(p, 0);                       /* stored */
    p = put16(p, z->dos_time);
    p = put16(p, z->dos_date);
    p = put32(p, 0);                       /* CRC, patched later */
    p = put32(p, z64 ? Z32 : (uint32_t)size);
    p = put32(p, z64 ? Z32 : (uint32_t)size);
    p = put16(p, (uint16_t)nlen);
    p = put16(p, z64 ? 20 : 0);
    if (write_all(z, h, 30) < 0 || write_all(z, name, nlen) < 0) return -1;
    if (z64) {
        p = h;
        p = put16(p, 0x0001); p = put16(p, 16);
        p = put64(p, size); p = put64(p, size);
        if (write_all(z, h, 20) < 0) return -1;
    }
    return 0;
}

static int finish_entry(crev_zip *z, uint32_t crc);
static int start_entry(crev_zip *z, const char *name, uint64_t size) { return start_entry_x(z, name, size, 0); }

int crev_zip_begin(crev_zip *z, const char *name)
{
    if (start_entry_x(z, name, 0, 1) < 0) return -1;
    z->streaming = 1;
    z->sdata = z->pos;
    z->scrc = crc32(0L, Z_NULL, 0);
    return 0;
}

int crev_zip_stream(crev_zip *z, const void *data, size_t len)
{
    if (!z->streaming) { errno = EINVAL; return -1; }
    const unsigned char *b = data;
    for (size_t left = len; left > 0; ) {   /* crc32 takes a uInt length */
        uInt k = left > (1u << 30) ? (1u << 30) : (uInt)left;
        z->scrc = crc32(z->scrc, b, k);
        b += k; left -= k;
    }
    return write_all(z, data, len);
}

int crev_zip_end(crev_zip *z)
{
    if (!z->streaming) { errno = EINVAL; return -1; }
    z->streaming = 0;
    entry *e = &z->e[z->n - 1];
    e->size = z->pos - z->sdata;
    unsigned char b[16];
    put64(put64(b, e->size), e->size);   /* the local header's ZIP64 extra: after the 30 bytes, name, tag and length */
    if (pwrite(z->fd, b, 16, (off_t)(e->offset + 30 + strlen(e->name) + 4)) != 16) return -1;
    return finish_entry(z, (uint32_t)z->scrc);
}

static int finish_entry(crev_zip *z, uint32_t crc)
{
    entry *e = &z->e[z->n - 1];
    e->crc = crc;
    unsigned char b[4];
    put32(b, crc);
    if (pwrite(z->fd, b, 4, (off_t)(e->offset + 14)) != 4) return -1;
    return 0;
}

size_t crev_zip_remove_prefix(crev_zip *z, const char *prefix)
{
    size_t k = 0, l = strlen(prefix);
    for (size_t i = 0; i < z->n; i++)
        if (!z->e[i].dead && strncmp(z->e[i].name, prefix, l) == 0) { z->e[i].dead = 1; k++; }
    return k;
}

int crev_zip_add_bytes(crev_zip *z, const char *name, const void *data, size_t len)
{
    if (start_entry(z, name, len) < 0 || write_all(z, data, len) < 0) return -1;
    return finish_entry(z, (uint32_t)crc32(0L, data, (uInt)len));
}

int crev_zip_add_file(crev_zip *z, const char *name, const char *src)
{
    int fd = open(src, O_RDONLY);
    if (fd < 0) return -1;
    struct stat st;
    if (fstat(fd, &st) < 0) goto fail;
    if (start_entry(z, name, (uint64_t)st.st_size) < 0) goto fail;
    size_t bufsize = 4 << 20;
    unsigned char *buf = malloc(bufsize);
    if (!buf) goto fail;
    uLong crc = crc32(0L, Z_NULL, 0);
    uint64_t total = 0;
    for (;;) {
        ssize_t r = read(fd, buf, bufsize);
        if (r < 0) {
            if (errno == EINTR) continue;
            free(buf); goto fail;
        }
        if (r == 0) break;
        crc = crc32(crc, buf, (uInt)r);
        if (write_all(z, buf, (size_t)r) < 0) { free(buf); goto fail; }
        total += (uint64_t)r;
    }
    free(buf);
    close(fd);
    if (total != (uint64_t)st.st_size) { errno = EIO; return -1; }  /* file changed while copied */
    return finish_entry(z, (uint32_t)crc);
 fail:
    { int s = errno; close(fd); errno = s; }
    return -1;
}

static void free_zip(crev_zip *z)
{
    for (size_t i = 0; i < z->n; i++) free(z->e[i].name);
    free(z->e);
    free(z->lock);
    free(z);
}

int crev_zip_close(crev_zip *z)
{
    uint64_t cd_start = z->pos, nlive = 0;
    int ret = 0;
    if (z->streaming) { crev_zip_abort(z); errno = EINVAL; return -1; }
    for (size_t i = 0; i < z->n; i++) nlive += !z->e[i].dead;
    for (size_t i = 0; i < z->n && ret == 0; i++) {
        entry *e = &z->e[i];
        if (e->dead) continue;
        size_t nlen = strlen(e->name);
        int zsize = z->force64 || e->size >= Z32, zoff = z->force64 || e->offset >= Z32;
        uint16_t xlen = (zsize || zoff) ? (uint16_t)(4 + 16 * zsize + 8 * zoff) : 0;
        unsigned char h[46 + 28], *p = h;
        p = put32(p, 0x02014b50u);
        p = put16(p, 3 << 8 | 45);             /* made by: Unix, spec 4.5 */
        p = put16(p, xlen ? 45 : 20);
        p = put16(p, 0);
        p = put16(p, 0);
        p = put16(p, e->dos_time);
        p = put16(p, e->dos_date);
        p = put32(p, e->crc);
        p = put32(p, zsize ? Z32 : (uint32_t)e->size);
        p = put32(p, zsize ? Z32 : (uint32_t)e->size);
        p = put16(p, (uint16_t)nlen);
        p = put16(p, xlen);
        p = put16(p, 0);                        /* comment */
        p = put16(p, 0);                        /* disk */
        p = put16(p, 0);                        /* internal attributes */
        p = put32(p, (uint32_t)0100644 << 16);  /* external: regular file, rw-r--r-- */
        p = put32(p, zoff ? Z32 : (uint32_t)e->offset);
        if (write_all(z, h, 46) < 0 || write_all(z, e->name, nlen) < 0) { ret = -1; break; }
        if (xlen) {
            p = h;
            p = put16(p, 0x0001); p = put16(p, (uint16_t)(xlen - 4));
            if (zsize) { p = put64(p, e->size); p = put64(p, e->size); }
            if (zoff) p = put64(p, e->offset);
            if (write_all(z, h, xlen) < 0) { ret = -1; break; }
        }
    }
    uint64_t cd_size = z->pos - cd_start;
    int z64 = z->force64 || cd_start >= Z32 || cd_size >= Z32 || nlive >= 0xffff;
    if (ret == 0 && z64) {
        uint64_t z64_pos = z->pos;
        unsigned char h[56 + 20], *p = h;
        p = put32(p, 0x06064b50u);
        p = put64(p, 44);                        /* size of the rest of this record */
        p = put16(p, 3 << 8 | 45);
        p = put16(p, 45);
        p = put32(p, 0); p = put32(p, 0);        /* disks */
        p = put64(p, nlive); p = put64(p, nlive);
        p = put64(p, cd_size);
        p = put64(p, cd_start);
        p = put32(p, 0x07064b50u);               /* locator */
        p = put32(p, 0);
        p = put64(p, z64_pos);
        p = put32(p, 1);
        if (write_all(z, h, 76) < 0) ret = -1;
    }
    if (ret == 0) {
        unsigned char h[22], *p = h;
        p = put32(p, 0x06054b50u);
        p = put16(p, 0); p = put16(p, 0);
        p = put16(p, z64 ? 0xffff : (uint16_t)nlive);
        p = put16(p, z64 ? 0xffff : (uint16_t)nlive);
        p = put32(p, z64 ? Z32 : (uint32_t)cd_size);
        p = put32(p, z64 ? Z32 : (uint32_t)cd_start);
        p = put16(p, 0);
        if (write_all(z, h, 22) < 0) ret = -1;
    }
    if (ret == 0 && z->lock && fsync(z->fd) < 0) ret = -1;
    int save = errno;
    if (ret < 0 && z->lock) {   /* appending: put the file back as it was */
        if (ftruncate(z->fd, (off_t) z->orig_size) == 0) unlink(z->lock);
    }
    if (close(z->fd) < 0 && ret == 0) { ret = -1; save = errno; }
    if (ret == 0 && z->lock) unlink(z->lock);
    free_zip(z);
    errno = save;
    return ret;
}

void crev_zip_abort(crev_zip *z)
{
    if (z->lock && ftruncate(z->fd, (off_t) z->orig_size) == 0) unlink(z->lock);
    close(z->fd);
    free_zip(z);
}
