/* meta/sample.json of a CREV (see crev_meta.h), and scantk crev set. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "../crev/zipmember.h"
#include "../crev/zipwrite.h"
#include "crev_meta.h"
#include "tools.h"

int crev_meta_valid(const char *v)
{
    size_t n = v ? strlen(v) : 0;
    if (n < 1 || n > 200) return 0;
    for (size_t i = 0; i < n; i++) {
        unsigned char c = (unsigned char)v[i];
        if (c <= ' ' || c >= 127 || c == '"' || c == '\\') return 0;
    }
    return 1;
}

void crev_meta_json(kstring_t *s, const char *sample, const char *donor)
{
    ksprintf(s, "{\"sample\": \"%s\", \"donor\": ", sample);
    if (donor) ksprintf(s, "\"%s\"}\n", donor); else kputs("null}\n", s);
}

/* the value of "key" in a flat JSON object of strings and nulls (values hold no '"' or '\\'): newly
 * allocated, NULL for null; *ok = 0 if the key is missing or the value unreadable */
static char *field(const char *js, const char *key, int *ok)
{
    char pat[64];
    snprintf(pat, sizeof pat, "\"%s\"", key);
    const char *p = strstr(js, pat);
    if (!p) { *ok = 0; return NULL; }
    p += strlen(pat);
    while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r') p++;
    if (*p++ != ':') { *ok = 0; return NULL; }
    while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r') p++;
    if (strncmp(p, "null", 4) == 0) return NULL;
    if (*p != '"') { *ok = 0; return NULL; }
    const char *e = strchr(p + 1, '"');
    if (!e) { *ok = 0; return NULL; }
    return strndup(p + 1, (size_t)(e - p - 1));
}

int crev_meta_read(const char *tool, const char *crev, char **sample, char **donor)
{
    *sample = *donor = NULL;
    int fd = open(crev, O_RDONLY);
    if (fd < 0) { tool_err(tool, "%s: %s", crev, strerror(errno)); return -1; }
    crev_member m;
    if (crev_find_member(fd, CREV_META_MEMBER, &m) < 0) {
        int e = errno;
        close(fd);
        if (e == ENOENT) return 1;
        tool_err(tool, "%s: %s", crev, e == EINVAL ? "not a CREV file (stored ZIP)" : strerror(e));
        return -1;
    }
    char *js = m.size < 65536 ? malloc(m.size + 1) : NULL;
    if (!js || pread(fd, js, m.size, (off_t)m.offset) != (ssize_t)m.size) {
        tool_err(tool, "%s: cannot read %s", crev, CREV_META_MEMBER); free(js); close(fd); return -1;
    }
    close(fd);
    js[m.size] = '\0';
    int ok = 1;
    *sample = field(js, "sample", &ok);
    *donor = field(js, "donor", &ok);
    free(js);
    if (!ok || !*sample) {
        tool_err(tool, "%s: %s is not readable", crev, CREV_META_MEMBER);
        free(*sample); free(*donor); *sample = *donor = NULL;
        return -1;
    }
    return 0;
}

int crev_set_main(int argc, char **argv)
{
    if (argc < 3 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        fprintf(stderr,
                "Usage: scantk crev set FILE.crev donor=ID\n\n"
                "Changes the donor recorded in FILE.crev (meta/sample.json; scantk collate takes each\n"
                "sample's donor from it). The new record is appended: the rest of the file is not rewritten,\n"
                "and manifest.json is unchanged. ID: 1-200 printable characters, no whitespace, '\"' or '\\'.\n"
                "One writer at a time, as scantk crev add (FILE.crev.lock).\n");
        return 2;
    }
    const char *crev = argv[1], *donor = NULL;
    for (int i = 2; i < argc; i++) {
        if (strncmp(argv[i], "donor=", 6) == 0) donor = argv[i] + 6;
        else { tool_err("crev set", "expected donor=ID, got '%s' (only the donor can be set)", argv[i]); return 2; }
    }
    if (!crev_meta_valid(donor)) {
        tool_err("crev set", "donor '%s': use 1-200 printable characters, no whitespace, '\"' or '\\'", donor ? donor : "");
        return 2;
    }
    char *sample = NULL, *old = NULL;
    int r = crev_meta_read("crev set", crev, &sample, &old);
    if (r != 0) {
        if (r == 1) tool_err("crev set", "%s has no %s (not made by scantk hcpileup)", crev, CREV_META_MEMBER);
        return 1;
    }
    if (old && strcmp(old, donor) == 0) {
        fprintf(stderr, "scantk crev set: %s: donor is already %s\n", crev, donor);
        free(sample); free(old); return 0;
    }
    kstring_t js = {0};
    crev_meta_json(&js, sample, donor);
    crev_zip *z = crev_zip_append(crev);
    if (!z) {
        if (errno == EBUSY) tool_err("crev set", "%s.lock exists: another process is writing %s", crev, crev);
        else tool_err("crev set", "%s: %s", crev, strerror(errno));
        free(js.s); free(sample); free(old); return 1;
    }
    if (crev_zip_add_bytes(z, CREV_META_MEMBER, js.s, js.l) < 0) {
        tool_err("crev set", "%s: %s", crev, strerror(errno));
        crev_zip_abort(z); free(js.s); free(sample); free(old); return 1;
    }
    if (crev_zip_close(z) < 0) {
        tool_err("crev set", "%s: %s (file left as it was)", crev, strerror(errno));
        free(js.s); free(sample); free(old); return 1;
    }
    fprintf(stderr, "scantk crev set: %s (%s): donor %s -> %s\n", crev, sample, old ? old : "(none)", donor);
    free(js.s); free(sample); free(old);
    return 0;
}
