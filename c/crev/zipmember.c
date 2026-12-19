/* Finding a member of a CREV file (an uncompressed ZIP); see zipmember.h. */
#define _POSIX_C_SOURCE 200809L
#include "zipmember.h"

#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

#define SIG_LOCAL     0x04034b50u
#define SIG_CENTRAL   0x02014b50u
#define SIG_EOCD      0x06054b50u
#define SIG_Z64_LOC   0x07064b50u
#define SIG_Z64_EOCD  0x06064b50u

static uint16_t le16(const unsigned char *p) { return (uint16_t)(p[0] | p[1] << 8); }
static uint32_t le32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
static uint64_t le64(const unsigned char *p) { return le32(p) | (uint64_t)le32(p + 4) << 32; }

static int read_at(int fd, void *buf, size_t n, uint64_t off)
{
    unsigned char *b = buf;
    while (n > 0) {
        ssize_t r = pread(fd, b, n, (off_t)off);
        if (r < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (r == 0) { errno = EINVAL; return -1; }  /* truncated file */
        b += r; n -= (size_t)r; off += (uint64_t)r;
    }
    return 0;
}

/* Locates the central directory: its offset, size and entry count. */
static int find_central(int fd, uint64_t *cd_off, uint64_t *cd_size, uint64_t *n_entries)
{
    struct stat st;
    if (fstat(fd, &st) < 0) return -1;
    uint64_t fsize = (uint64_t)st.st_size;
    if (fsize < 22) { errno = EINVAL; return -1; }
    /* The end record is 22 bytes plus a comment of at most 65535 bytes. */
    uint64_t tail = fsize < 22 + 65535 ? fsize : 22 + 65535;
    unsigned char *buf = malloc(tail);
    if (!buf) return -1;
    if (read_at(fd, buf, tail, fsize - tail) < 0) { free(buf); return -1; }
    int64_t at = -1;
    for (int64_t i = (int64_t)tail - 22; i >= 0; i--)
        if (le32(buf + i) == SIG_EOCD && (uint64_t)i + 22 + le16(buf + i + 20) == tail) { at = i; break; }
    if (at < 0) { free(buf); errno = EINVAL; return -1; }
    const unsigned char *e = buf + at;
    *n_entries = le16(e + 10);
    *cd_size = le32(e + 12);
    *cd_off = le32(e + 16);
    uint64_t eocd_pos = fsize - tail + (uint64_t)at;
    free(buf);
    if (*n_entries == 0xffff || *cd_size == 0xffffffffu || *cd_off == 0xffffffffu) {
        unsigned char loc[20], z[56];
        if (eocd_pos < 20 || read_at(fd, loc, 20, eocd_pos - 20) < 0) return -1;
        if (le32(loc) != SIG_Z64_LOC) { errno = EINVAL; return -1; }
        if (read_at(fd, z, 56, le64(loc + 8)) < 0) return -1;
        if (le32(z) != SIG_Z64_EOCD) { errno = EINVAL; return -1; }
        *n_entries = le64(z + 32);
        *cd_size = le64(z + 40);
        *cd_off = le64(z + 48);
    }
    return 0;
}

int crev_find_member(int fd, const char *name, crev_member *m)
{
    uint64_t cd_off, cd_size, n;
    if (find_central(fd, &cd_off, &cd_size, &n) < 0) return -1;
    if (cd_size > (1u << 30)) { errno = EINVAL; return -1; }
    unsigned char *cd = malloc(cd_size ? cd_size : 1);
    if (!cd) return -1;
    if (read_at(fd, cd, cd_size, cd_off) < 0) { free(cd); return -1; }
    size_t name_len = strlen(name), p = 0;
    int found = 0;
    uint64_t size = 0, local = 0;
    uint16_t method = 0;
    for (uint64_t i = 0; i < n && !found; i++) {
        if (p + 46 > cd_size || le32(cd + p) != SIG_CENTRAL) break;
        const unsigned char *c = cd + p;
        uint16_t nlen = le16(c + 28), xlen = le16(c + 30), clen = le16(c + 32);
        if (p + 46 + nlen + xlen + clen > cd_size) break;
        if (nlen == name_len && memcmp(c + 46, name, name_len) == 0) {
            found = 1;
            method = le16(c + 10);
            uint64_t csize = le32(c + 20);
            size = le32(c + 24);
            local = le32(c + 42);
            /* ZIP64 extra field: the 64-bit values present are those whose
               32-bit fields are all ones, in this order. */
            const unsigned char *x = c + 46 + nlen, *xend = x + xlen;
            while (x + 4 <= xend) {
                uint16_t id = le16(x), len = le16(x + 2);
                const unsigned char *v = x + 4, *vend = v + len;
                if (vend > xend) break;
                if (id == 0x0001) {
                    if (size == 0xffffffffu && v + 8 <= vend) { size = le64(v); v += 8; }
                    if (csize == 0xffffffffu && v + 8 <= vend) { csize = le64(v); v += 8; }
                    if (local == 0xffffffffu && v + 8 <= vend) { local = le64(v); v += 8; }
                }
                x = vend;
            }
            if (csize != size) method = 0xffff;
        }
        p += 46 + nlen + xlen + clen;
    }
    free(cd);
    if (!found) { errno = ENOENT; return -1; }
    if (method != 0) { errno = EINVAL; return -1; }  /* must be stored */
    unsigned char lh[30];
    if (read_at(fd, lh, 30, local) < 0) return -1;
    if (le32(lh) != SIG_LOCAL) { errno = EINVAL; return -1; }
    m->offset = local + 30 + le16(lh + 26) + le16(lh + 28);
    m->size = size;
    return 0;
}

void crev_free_entries(crev_entry *entries, uint64_t n)
{
    if (!entries) return;
    for (uint64_t i = 0; i < n; i++) free(entries[i].name);
    free(entries);
}

int crev_list_members(int fd, crev_entry **entries, uint64_t *n_out, uint64_t *cd_off_out)
{
    uint64_t cd_off, cd_size, n;
    *entries = NULL; *n_out = 0;
    if (find_central(fd, &cd_off, &cd_size, &n) < 0) return -1;
    if (cd_size > (1u << 30) || n > cd_size / 46 + 1) { errno = EINVAL; return -1; }
    unsigned char *cd = malloc(cd_size ? cd_size : 1);
    crev_entry *e = calloc(n ? n : 1, sizeof(*e));
    if (!cd || !e) { free(cd); free(e); errno = ENOMEM; return -1; }
    if (read_at(fd, cd, cd_size, cd_off) < 0) { int s = errno; free(cd); free(e); errno = s; return -1; }
    size_t p = 0;
    uint64_t i;
    for (i = 0; i < n; i++) {
        if (p + 46 > cd_size || le32(cd + p) != SIG_CENTRAL) break;
        const unsigned char *c = cd + p;
        uint16_t nlen = le16(c + 28), xlen = le16(c + 30), clen = le16(c + 32);
        if (p + 46 + nlen + xlen + clen > cd_size) break;
        crev_entry *t = &e[i];
        if (!(t->name = strndup((const char *) c + 46, nlen))) break;
        t->method = le16(c + 10);
        t->dos_time = le16(c + 12);
        t->dos_date = le16(c + 14);
        t->crc = le32(c + 16);
        uint64_t csize = le32(c + 20);
        t->size = le32(c + 24);
        t->local = le32(c + 42);
        const unsigned char *x = c + 46 + nlen, *xend = x + xlen;
        while (x + 4 <= xend) {
            uint16_t id = le16(x), len = le16(x + 2);
            const unsigned char *v = x + 4, *vend = v + len;
            if (vend > xend) break;
            if (id == 0x0001) {
                if (t->size == 0xffffffffu && v + 8 <= vend) { t->size = le64(v); v += 8; }
                if (csize == 0xffffffffu && v + 8 <= vend) { csize = le64(v); v += 8; }
                if (t->local == 0xffffffffu && v + 8 <= vend) { t->local = le64(v); v += 8; }
            }
            x = vend;
        }
        if (csize != t->size) t->method = 0xffff;
        p += 46 + nlen + xlen + clen;
    }
    free(cd);
    if (i < n) { crev_free_entries(e, n); errno = EINVAL; return -1; }
    *entries = e; *n_out = n; *cd_off_out = cd_off;
    return 0;
}

int crev_parse_url(const char *url, char **path, char **member)
{
    if (strncmp(url, "crev:", 5) != 0) { errno = EINVAL; return -1; }
    const char *s = url + 5, *bang = strstr(s, "!/");
    if (!bang || bang == s || bang[2] == '\0') { errno = EINVAL; return -1; }
    *path = strndup(s, (size_t)(bang - s));
    *member = strdup(bang + 2);
    if (!*path || !*member) { free(*path); free(*member); errno = ENOMEM; return -1; }
    return 0;
}
