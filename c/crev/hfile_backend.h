/* The parts of htslib's internal hfile_internal.h (htslib 1.24) that an hFILE
 * backend needs. htslib does not install that header, but plugins depend on
 * it, and these declarations are part of htslib's stable plugin interface
 * (plugin API version 1). Copied from htslib:
 *
 *   Copyright (C) 2013-2016, 2019 Genome Research Ltd.
 *   Author: John Marshall <jm18@sanger.ac.uk>
 *
 *   Permission is hereby granted, free of charge, to any person obtaining a
 *   copy of this software and associated documentation files (the
 *   "Software"), to deal in the Software without restriction, including
 *   without limitation the rights to use, copy, modify, merge, publish,
 *   distribute, sublicense, and/or sell copies of the Software, and to permit
 *   persons to whom the Software is furnished to do so, subject to the
 *   following conditions:
 *
 *   The above copyright notice and this permission notice shall be included
 *   in all copies or substantial portions of the Software.
 *
 *   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
 *   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 *   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN
 *   NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
 *   DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
 *   OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
 *   USE OR OTHER DEALINGS IN THE SOFTWARE.
 */
#ifndef SCANTK_CREV_HFILE_BACKEND_H
#define SCANTK_CREV_HFILE_BACKEND_H

#include <stdarg.h>
#include <sys/types.h>
#include <htslib/hfile.h>

struct hFILE_backend {
    ssize_t (*read)(hFILE *fp, void *buffer, size_t nbytes);
    ssize_t (*write)(hFILE *fp, const void *buffer, size_t nbytes);
    off_t (*seek)(hFILE *fp, off_t offset, int whence);
    int (*flush)(hFILE *fp);
    int (*close)(hFILE *fp);
};

hFILE *hfile_init(size_t struct_size, const char *mode, size_t capacity);
void hfile_destroy(hFILE *fp);

struct hFILE_scheme_handler {
    hFILE *(*open)(const char *filename, const char *mode);
    int (*isremote)(const char *filename);
    const char *provider;
    int priority;  /* >= 2000: vopen is present */
    hFILE *(*vopen)(const char *filename, const char *mode, va_list args);
};

int hfile_always_local(const char *fname);
void hfile_add_scheme_handler(const char *scheme, const struct hFILE_scheme_handler *handler);

struct hFILE_plugin {
    int api_version;
    void *obj;
    const char *name;
    void (*destroy)(void);
};

int hfile_plugin_init(struct hFILE_plugin *self);
void crev_register(void);

#endif
