/* The "crev:" URL scheme for htslib: reads a member of a CREV file in place.
 *
 *   samtools view crev:/data/cell1.crev!/reads.cram
 *
 * opens the member reads.cram of /data/cell1.crev. htslib finds the CRAM
 * index the usual way, by adding ".crai" to the URL, so it reads the member
 * reads.cram.crai of the same file.
 *
 * Built two ways from this file:
 *   - as an htslib plugin (hfile_crev.so, or .bundle on macOS) that samtools,
 *     bcftools and other htslib programs load from HTS_PATH;
 *   - into scantk's own C programs, which call crev_register() at startup.
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <htslib/hfile.h>

#include "hfile_backend.h"
#include "zipmember.h"

typedef struct {
    hFILE base;
    int fd;
    uint64_t start, size, pos;
} hFILE_crev;

static ssize_t crev_read(hFILE *fpv, void *buffer, size_t nbytes)
{
    hFILE_crev *fp = (hFILE_crev *)fpv;
    if (fp->pos >= fp->size) return 0;
    uint64_t left = fp->size - fp->pos;
    if (nbytes > left) nbytes = (size_t)left;
    ssize_t n;
    do n = pread(fp->fd, buffer, nbytes, (off_t)(fp->start + fp->pos));
    while (n < 0 && errno == EINTR);
    if (n > 0) fp->pos += (uint64_t)n;
    return n;
}

static ssize_t crev_write(hFILE *fpv, const void *buffer, size_t nbytes)
{
    (void)fpv; (void)buffer; (void)nbytes;
    errno = EROFS;
    return -1;
}

static off_t crev_seek(hFILE *fpv, off_t offset, int whence)
{
    hFILE_crev *fp = (hFILE_crev *)fpv;
    int64_t base;
    switch (whence) {
    case SEEK_SET: base = 0; break;
    case SEEK_CUR: base = (int64_t)fp->pos; break;
    case SEEK_END: base = (int64_t)fp->size; break;
    default: errno = EINVAL; return -1;
    }
    int64_t to = base + (int64_t)offset;
    if (to < 0) { errno = EINVAL; return -1; }
    fp->pos = (uint64_t)to;
    return (off_t)to;
}

static int crev_close(hFILE *fpv)
{
    return close(((hFILE_crev *)fpv)->fd);
}

static const struct hFILE_backend crev_backend = {
    crev_read, crev_write, crev_seek, NULL, crev_close
};

static hFILE *crev_open(const char *url, const char *mode)
{
    if (strchr(mode, 'w') || strchr(mode, 'a') || strchr(mode, '+')) {
        errno = EROFS;  /* CREV files are written whole by scantk crev make */
        return NULL;
    }
    char *path = NULL, *member = NULL;
    if (crev_parse_url(url, &path, &member) < 0) return NULL;
    int fd = open(path, O_RDONLY);
    crev_member m;
    int ok = fd >= 0 && crev_find_member(fd, member, &m) == 0;
    int save = errno;
    free(path); free(member);
    if (!ok) {
        if (fd >= 0) close(fd);
        errno = save;
        return NULL;
    }
    hFILE_crev *fp = (hFILE_crev *)hfile_init(sizeof(hFILE_crev), mode, 0);
    if (!fp) { save = errno; close(fd); errno = save; return NULL; }
    fp->fd = fd;
    fp->start = m.offset;
    fp->size = m.size;
    fp->pos = 0;
    fp->base.backend = &crev_backend;
    return &fp->base;
}

static hFILE *crev_vopen(const char *url, const char *mode, va_list args)
{
    (void)args;
    return crev_open(url, mode);
}

static const struct hFILE_scheme_handler crev_handler = {
    crev_open, hfile_always_local, "scantk crev", 2000 + 50, crev_vopen
};

/* For scantk's own programs. htslib builds its table of URL schemes (and
 * loads plugins from HTS_PATH) on first use, and refuses registrations made
 * before then, so make it build the table first. If the plugin has already
 * registered "crev", this registration of the same priority is ignored. */
void crev_register(void)
{
    (void)hfile_has_plugin("crev");
    hfile_add_scheme_handler("crev", &crev_handler);
}

/* For htslib's plugin loader. */
int hfile_plugin_init(struct hFILE_plugin *self)
{
    self->name = "scantk crev";
    hfile_add_scheme_handler("crev", &crev_handler);
    return 0;
}
