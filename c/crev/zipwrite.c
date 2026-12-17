/* Writing a CREV file (an uncompressed ZIP); see zipwrite.h. */
#define _POSIX_C_SOURCE 200809L
#include "zipwrite.h"

#include <errno.h>
#include <fcntl.h>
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
} entry;

struct crev_zip {
    int fd;
    uint64_t pos;
    entry *e;
    size_t n, cap;
    uint16_t dos_time, dos_date;
    int force64;   /* ZIP64 records even when not needed (tests) */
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

crev_zip *crev_zip_create(const char *path)
{
    crev_zip *z = calloc(1, sizeof(*z));
    if (!z) return NULL;
    z->fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (z->fd < 0) { int s = errno; free(z); errno = s; return NULL; }
    time_t now = time(NULL);
    struct tm tm;
    localtime_r(&now, &tm);
    z->dos_time = (uint16_t)(tm.tm_hour << 11 | tm.tm_min << 5 | tm.tm_sec / 2);
    z->dos_date = (uint16_t)((tm.tm_year - 80) << 9 | (tm.tm_mon + 1) << 5 | tm.tm_mday);
    /* Test hook: real CREVs pass 4 GB, so ZIP64 must be exercised on small files. */
    const char *f = getenv("SCANTK_CREV_FORCE_ZIP64");
    z->force64 = f && *f && strcmp(f, "0") != 0;
    return z;
}

/* Writes a local header; the CRC is patched in by finish_entry(). */
static int start_entry(crev_zip *z, const char *name, uint64_t size)
{
    if (z->n == z->cap) {
        size_t cap = z->cap ? 2 * z->cap : 8;
        entry *e = realloc(z->e, cap * sizeof(*e));
        if (!e) return -1;
        z->e = e; z->cap = cap;
    }
    entry *e = &z->e[z->n];
    if (!(e->name = strdup(name))) return -1;
    e->size = size;
    e->offset = z->pos;
    e->crc = 0;
    z->n++;
    size_t nlen = strlen(name);
    int z64 = z->force64 || size >= Z32;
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

static int finish_entry(crev_zip *z, uint32_t crc)
{
    entry *e = &z->e[z->n - 1];
    e->crc = crc;
    unsigned char b[4];
    put32(b, crc);
    if (pwrite(z->fd, b, 4, (off_t)(e->offset + 14)) != 4) return -1;
    return 0;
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
    free(z);
}

int crev_zip_close(crev_zip *z)
{
    uint64_t cd_start = z->pos;
    int ret = 0;
    for (size_t i = 0; i < z->n && ret == 0; i++) {
        entry *e = &z->e[i];
        size_t nlen = strlen(e->name);
        int zsize = z->force64 || e->size >= Z32, zoff = z->force64 || e->offset >= Z32;
        uint16_t xlen = (zsize || zoff) ? (uint16_t)(4 + 16 * zsize + 8 * zoff) : 0;
        unsigned char h[46 + 28], *p = h;
        p = put32(p, 0x02014b50u);
        p = put16(p, 3 << 8 | 45);             /* made by: Unix, spec 4.5 */
        p = put16(p, xlen ? 45 : 20);
        p = put16(p, 0);
        p = put16(p, 0);
        p = put16(p, z->dos_time);
        p = put16(p, z->dos_date);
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
    int z64 = z->force64 || cd_start >= Z32 || cd_size >= Z32 || z->n >= 0xffff;
    if (ret == 0 && z64) {
        uint64_t z64_pos = z->pos;
        unsigned char h[56 + 20], *p = h;
        p = put32(p, 0x06064b50u);
        p = put64(p, 44);                        /* size of the rest of this record */
        p = put16(p, 3 << 8 | 45);
        p = put16(p, 45);
        p = put32(p, 0); p = put32(p, 0);        /* disks */
        p = put64(p, z->n); p = put64(p, z->n);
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
        p = put16(p, z64 ? 0xffff : (uint16_t)z->n);
        p = put16(p, z64 ? 0xffff : (uint16_t)z->n);
        p = put32(p, z64 ? Z32 : (uint32_t)cd_size);
        p = put32(p, z64 ? Z32 : (uint32_t)cd_start);
        p = put16(p, 0);
        if (write_all(z, h, 22) < 0) ret = -1;
    }
    int save = errno;
    if (close(z->fd) < 0 && ret == 0) { ret = -1; save = errno; }
    free_zip(z);
    errno = save;
    return ret;
}

void crev_zip_abort(crev_zip *z)
{
    close(z->fd);
    free_zip(z);
}
