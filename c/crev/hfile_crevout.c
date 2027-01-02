/* The "crevout:" URL scheme for htslib, in-process only: "crevout:NAME" opened for writing streams a new
 * member NAME into the CREV being built (crevout_begin). One member at a time, written front to back
 * (no seeking): what BGZF output and hts_idx_save need. scantk hcpileup writes its GVCF members and their
 * indexes this way, straight into the CREV. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <string.h>

#include "hfile_backend.h"
#include "hfile_crevout.h"

static crev_zip *sink;
static int member_open;

typedef struct { hFILE base; } hFILE_crevout;

static ssize_t out_read(hFILE *fp, void *buf, size_t n) { (void)fp; (void)buf; (void)n; errno = EBADF; return -1; }
static ssize_t out_write(hFILE *fp, const void *buf, size_t n)
{
    (void)fp;
    return crev_zip_stream(sink, buf, n) < 0 ? -1 : (ssize_t)n;
}
static off_t out_seek(hFILE *fp, off_t off, int whence) { (void)fp; (void)off; (void)whence; errno = ESPIPE; return -1; }
static int out_close(hFILE *fp)
{
    (void)fp;
    member_open = 0;
    return crev_zip_end(sink);
}

static const struct hFILE_backend crevout_backend = { out_read, out_write, out_seek, NULL, out_close };

static hFILE *crevout_open(const char *url, const char *mode)
{
    if (!sink) { errno = ENOENT; return NULL; }
    if (member_open) { errno = EBUSY; return NULL; }
    if (!strchr(mode, 'w') || strchr(mode, '+')) { errno = EINVAL; return NULL; }
    const char *name = url + strlen("crevout:");
    if (!*name) { errno = EINVAL; return NULL; }
    if (crev_zip_begin(sink, name) < 0) return NULL;
    hFILE_crevout *fp = (hFILE_crevout *)hfile_init(sizeof *fp, mode, 0);
    if (!fp) { int s = errno; crev_zip_end(sink); errno = s; return NULL; }
    fp->base.backend = &crevout_backend;
    member_open = 1;
    return &fp->base;
}

static hFILE *crevout_vopen(const char *url, const char *mode, va_list args)
{
    (void)args;
    return crevout_open(url, mode);
}

static const struct hFILE_scheme_handler crevout_handler = {
    crevout_open, hfile_always_local, "scantk crevout", 2000 + 50, crevout_vopen
};

int crevout_begin(const char *path)
{
    if (sink) { errno = EBUSY; return -1; }
    (void)hfile_has_plugin("crevout");   /* htslib builds its scheme table first (see crev_register) */
    hfile_add_scheme_handler("crevout", &crevout_handler);
    if (!(sink = crev_zip_create(path))) return -1;
    member_open = 0;
    return 0;
}

int crevout_finish(void)
{
    if (!sink) { errno = EINVAL; return -1; }
    crev_zip *z = sink;
    sink = NULL;
    if (member_open) { member_open = 0; crev_zip_abort(z); errno = EINVAL; return -1; }
    return crev_zip_close(z);
}
