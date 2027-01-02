/* The "crevout:" URL scheme for htslib, in-process only: "crevout:NAME" opened for writing streams a new
 * member NAME into the CREV being built (crevout_begin), written front to back (no seeking): what BGZF
 * output and hts_idx_save need. scantk hcpileup writes its members this way, straight into the CREV.
 *
 * One member streams at a time. A member opened while another streams (an index written alongside its
 * file, as htslib's CRAM writer does with its .crai) is held in memory and added when it is closed, or,
 * if the other is still streaming then, as soon as that one ends. Such members are meant to be small. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "hfile_backend.h"
#include "hfile_crevout.h"

static crev_zip *sink;
static int member_open;           /* a member is streaming */
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;

/* members held in memory: open (closed = 0) or waiting for the streaming member to end */
typedef struct held { char *name; char *b; size_t n, m; int closed; struct held *next; } held_t;
static held_t *held;
static int held_open;

typedef struct { hFILE base; held_t *h; } hFILE_crevout;

/* the closed held members, in the order they were opened (under mu, no member streaming) */
static int flush_held(void)
{
    int ret = 0;
    held_t **pp = &held;
    while (*pp) {
        held_t *h = *pp;
        if (!h->closed) { pp = &h->next; continue; }
        if (ret == 0 && crev_zip_add_bytes(sink, h->name, h->b, h->n) < 0) ret = -1;
        *pp = h->next;
        free(h->name); free(h->b); free(h);
    }
    return ret;
}

static ssize_t out_read(hFILE *fp, void *buf, size_t n) { (void)fp; (void)buf; (void)n; errno = EBADF; return -1; }
static ssize_t out_write(hFILE *fp, const void *buf, size_t n)
{
    held_t *h = ((hFILE_crevout *)fp)->h;
    if (h) {
        if (h->n + n > h->m) {
            size_t m = h->m ? h->m : 1 << 16;
            while (m < h->n + n) m *= 2;
            char *b = realloc(h->b, m);
            if (!b) { errno = ENOMEM; return -1; }
            h->b = b; h->m = m;
        }
        memcpy(h->b + h->n, buf, n); h->n += n;
        return (ssize_t)n;
    }
    pthread_mutex_lock(&mu);
    int r = crev_zip_stream(sink, buf, n);
    pthread_mutex_unlock(&mu);
    return r < 0 ? -1 : (ssize_t)n;
}
static off_t out_seek(hFILE *fp, off_t off, int whence) { (void)fp; (void)off; (void)whence; errno = ESPIPE; return -1; }
static int out_close(hFILE *fp)
{
    held_t *h = ((hFILE_crevout *)fp)->h;
    pthread_mutex_lock(&mu);
    int r = 0;
    if (h) { h->closed = 1; held_open--; }
    else { member_open = 0; r = crev_zip_end(sink); }
    if (!member_open && flush_held() < 0) r = -1;
    pthread_mutex_unlock(&mu);
    return r;
}

static const struct hFILE_backend crevout_backend = { out_read, out_write, out_seek, NULL, out_close };

static hFILE *crevout_open(const char *url, const char *mode)
{
    if (!strchr(mode, 'w') || strchr(mode, '+')) { errno = EINVAL; return NULL; }
    const char *name = url + strlen("crevout:");
    if (!*name) { errno = EINVAL; return NULL; }
    pthread_mutex_lock(&mu);
    if (!sink) { pthread_mutex_unlock(&mu); errno = ENOENT; return NULL; }
    held_t *h = NULL;
    if (member_open) {
        if (!(h = calloc(1, sizeof *h)) || !(h->name = strdup(name))) { free(h); pthread_mutex_unlock(&mu); errno = ENOMEM; return NULL; }
        held_t **pp = &held;
        while (*pp) pp = &(*pp)->next;
        *pp = h; held_open++;
    } else if (crev_zip_begin(sink, name) < 0) { pthread_mutex_unlock(&mu); return NULL; }
    else member_open = 1;
    pthread_mutex_unlock(&mu);
    hFILE_crevout *fp = (hFILE_crevout *)hfile_init(sizeof *fp, mode, 0);
    if (!fp) {
        int s = errno;
        pthread_mutex_lock(&mu);
        if (h) { h->closed = 1; h->n = 0; held_open--; }   /* dropped below: an empty member is still added */
        else { member_open = 0; crev_zip_end(sink); }
        pthread_mutex_unlock(&mu);
        errno = s;
        return NULL;
    }
    fp->base.backend = &crevout_backend;
    fp->h = h;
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
    pthread_mutex_lock(&mu);
    crev_zip *z = sink;
    int bad = member_open || held_open;
    if (!bad && flush_held() < 0) bad = 1;
    sink = NULL;
    while (held) { held_t *h = held; held = h->next; free(h->name); free(h->b); free(h); }
    held_open = 0;
    pthread_mutex_unlock(&mu);
    if (bad) { member_open = 0; crev_zip_abort(z); errno = EINVAL; return -1; }
    return crev_zip_close(z);
}
