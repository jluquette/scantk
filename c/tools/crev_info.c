/* scantk crev info FILE.crev: print the CREV's manifest.json (its scheme,
 * format version, source, read counts, ...) for people, then every file in the CREV
 * (pack's, pack --is-bulk's and crev add's too); --json: the manifest as stored, for jq. */
#define _POSIX_C_SOURCE 200809L  /* pread() under -std=c11 on glibc */
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "../crev/zipmember.h"
#include "crev_meta.h"
#include "tools.h"

/* Human-readable rendering: a small JSON walker (the manifest is ours, but
 * any valid JSON is handled). Objects become indented "key: value" lines,
 * arrays of scalars one comma-separated line, integers get digit groups. */
typedef struct { const char *p, *end; int bad; } jcur;

static void jspace(jcur *c) { while (c->p < c->end && strchr(" \t\r\n", *c->p)) c->p++; }

static void jstring(jcur *c, FILE *out)  /* at '"': prints the unescaped string */
{
    c->p++;
    while (c->p < c->end && *c->p != '"') {
        if (*c->p == '\\' && c->p + 1 < c->end) {
            c->p++;
            char e = *c->p;
            if (e == 'u' && c->p + 4 < c->end) {
                unsigned v = (unsigned)strtoul((char[]){c->p[1], c->p[2], c->p[3], c->p[4], 0}, NULL, 16);
                fputc(v < 0x80 ? (int)v : '?', out);
                c->p += 4;
            } else fputc(e == 'n' ? '\n' : e == 't' ? '\t' : e, out);
        } else fputc(*c->p, out);
        c->p++;
    }
    if (c->p < c->end) c->p++; else c->bad = 1;
}

static void jscalar(jcur *c, FILE *out)
{
    if (*c->p == '"') { jstring(c, out); return; }
    const char *s = c->p;
    while (c->p < c->end && !strchr(",}] \t\r\n", *c->p)) c->p++;
    size_t n = (size_t)(c->p - s);
    int integer = n > 0;
    for (size_t i = 0; i < n; i++) if (!(s[i] >= '0' && s[i] <= '9') && !(i == 0 && s[i] == '-')) integer = 0;
    if (!integer) { fwrite(s, 1, n, out); return; }
    size_t lead = s[0] == '-', digits = n - lead;
    if (lead) fputc('-', out);
    for (size_t i = 0; i < digits; i++) {
        if (i && (digits - i) % 3 == 0) fputc(',', out);
        fputc(s[lead + i], out);
    }
}

static void jvalue(jcur *c, FILE *out, int indent);

static void jobject(jcur *c, FILE *out, int indent)  /* at '{' */
{
    c->p++;
    for (;;) {
        jspace(c);
        if (c->p >= c->end) { c->bad = 1; return; }
        if (*c->p == '}') { c->p++; return; }
        if (*c->p == ',') { c->p++; continue; }
        if (*c->p != '"') { c->bad = 1; return; }
        fprintf(out, "%*s", 2 * indent, "");
        jstring(c, out);
        jspace(c);
        if (c->p >= c->end || *c->p != ':') { c->bad = 1; return; }
        c->p++;
        jspace(c);
        if (c->p < c->end && *c->p == '{') { fputs(":\n", out); jobject(c, out, indent + 1); }
        else { fputs(": ", out); jvalue(c, out, indent + 1); fputc('\n', out); }
        if (c->bad) return;
    }
}

#define ARRAY_SHOWN 25   /* longer arrays (e.g. thousands of contigs) end in "... and N more" */
static FILE *jsink(void) { static FILE *f; if (!f) f = fopen("/dev/null", "w"); return f; }

static void jvalue(jcur *c, FILE *out, int indent)  /* a scalar or an array, on the current line */
{
    jspace(c);
    if (c->p >= c->end) { c->bad = 1; return; }
    if (*c->p == '{') { fputc('\n', out); jobject(c, out, indent); return; }
    if (*c->p != '[') { jscalar(c, out); return; }
    c->p++;
    long n = 0;
    for (;;) {
        jspace(c);
        if (c->p >= c->end) { c->bad = 1; return; }
        if (*c->p == ']') {
            c->p++;
            if (n > ARRAY_SHOWN) fprintf(out, ", [ ... and %ld more ]", n - ARRAY_SHOWN);
            return;
        }
        if (*c->p == ',') { c->p++; continue; }
        FILE *o = n < ARRAY_SHOWN || !jsink() ? out : jsink();
        if (n > 0 && n < ARRAY_SHOWN) fputs(", ", out);
        n++;
        jvalue(c, o, indent);
        if (c->bad) return;
    }
}

/* The "files" section: every ZIP member, including those pack and crev add write after
 * crev make (the manifest's "members" names only the reads). Index files (.tbi .csi .crai .gzi of a
 * member present) are folded into their file's size. Top-level files one per line; a directory's
 * files one per line when it has at most 8, else a count with the first and last names. */
static int is_index_of(const crev_entry *e, uint64_t n, uint64_t i)
{
    static const char *sfx[] = {".tbi", ".csi", ".crai", ".gzi"};
    size_t l = strlen(e[i].name);
    for (size_t k = 0; k < sizeof sfx / sizeof *sfx; k++) {
        size_t s = strlen(sfx[k]);
        if (l <= s || strcmp(e[i].name + l - s, sfx[k])) continue;
        for (uint64_t j = 0; j < n; j++)
            if (j != i && strlen(e[j].name) == l - s && !strncmp(e[j].name, e[i].name, l - s)) return (int)j + 1;
    }
    return 0;
}

static void human(uint64_t b, char *out, size_t n)
{
    const char *u[] = {"B", "kB", "MB", "GB", "TB"};
    double v = (double)b;
    int k = 0;
    while (v >= 1000 && k < 4) { v /= 1000; k++; }
    if (k == 0) snprintf(out, n, "%llu B", (unsigned long long)b);
    else snprintf(out, n, "%.1f %s", v, u[k]);
}

static const char *dirname_of(const char *name, size_t *len)  /* top directory, or NULL */
{
    const char *s = strchr(name, '/');
    if (!s) return NULL;
    *len = (size_t)(s - name);
    return name;
}

static int print_files(int fd)
{
    crev_entry *e;
    uint64_t n, cd;
    if (crev_list_members(fd, &e, &n, &cd) < 0) return -1;
    uint64_t *size = calloc(n ? n : 1, sizeof *size);
    char *idx = calloc(n ? n : 1, 1), *done = calloc(n ? n : 1, 1);
    if (!size || !idx || !done) { free(size); free(idx); free(done); crev_free_entries(e, n); return -1; }
    for (uint64_t i = 0; i < n; i++) size[i] = e[i].size;
    for (uint64_t i = 0; i < n; i++) {
        int j = is_index_of(e, n, i);
        if (j) { idx[i] = 1; size[j - 1] += e[i].size; idx[j - 1] |= 2; }
    }
    char h[32];
    printf("files (in the CREV; sizes include indexes, \"+ index\" when one is there):\n");
    for (uint64_t i = 0; i < n; i++) {  /* top-level files */
        size_t dl;
        if ((idx[i] & 1) || dirname_of(e[i].name, &dl)) continue;
        human(size[i], h, sizeof h);
        printf("  %-40s %10s%s\n", e[i].name, h, idx[i] & 2 ? "  + index" : "");
    }
    for (uint64_t i = 0; i < n; i++) {  /* directories, in order of first appearance */
        size_t dl;
        const char *d = dirname_of(e[i].name, &dl);
        if (!d || done[i] || (idx[i] & 1)) continue;
        uint64_t cnt = 0, tot = 0, first = i, last = i;
        int anyidx = 0;
        for (uint64_t j = i; j < n; j++) {
            size_t l2;
            const char *d2 = dirname_of(e[j].name, &l2);
            if (!d2 || l2 != dl || strncmp(d2, d, dl)) continue;
            done[j] = 1;
            if (idx[j] & 1) continue;
            cnt++; tot += size[j]; last = j; anyidx |= idx[j] & 2;
        }
        if (cnt <= 8) {
            for (uint64_t j = i; j < n; j++) {
                size_t l2;
                const char *d2 = dirname_of(e[j].name, &l2);
                if (!d2 || l2 != dl || strncmp(d2, d, dl) || (idx[j] & 1)) continue;
                human(size[j], h, sizeof h);
                printf("  %-40s %10s%s\n", e[j].name, h, idx[j] & 2 ? "  + index" : "");
            }
        } else {
            char label[64];
            human(tot, h, sizeof h);
            snprintf(label, sizeof label, "%.*s/ (%llu files)", (int)dl, d, (unsigned long long)cnt);
            printf("  %-40s %10s%s  %s ... %s\n", label, h, anyidx ? "  + indexes" : "",
                   e[first].name + dl + 1, e[last].name + dl + 1);
        }
    }
    free(size); free(idx); free(done);
    crev_free_entries(e, n);
    return 0;
}

int crev_info_main(int argc, char **argv)
{
    int json = 0;
    if (argc >= 2 && strcmp(argv[1], "--json") == 0) { json = 1; argc--; argv++; }
    if (argc != 2 || argv[1][0] == '-') {
        fprintf(argc == 2 && strcmp(argv[1], "-h") && strcmp(argv[1], "--help") ? stderr : stdout,
                "Usage: scantk crev info [--json] FILE.crev\n\n"
                "Prints what the CREV file's manifest records: format version, scheme, source\n"
                "BAM, reference, read counts (kept, dropped, ghosts) and members, then every file\n"
                "in it, including those pack and crev add wrote, with sizes; and the sample, its donor\n"
                "(meta/sample.json; scantk crev set changes it) and kind (bulk if it has bulk/ members).\n"
                "  --json   the manifest itself (JSON), exactly as stored\n");
        return argc == 2 && (!strcmp(argv[1], "-h") || !strcmp(argv[1], "--help")) ? 0 : 2;
    }
    const char *path = argv[1];
    int fd = open(path, O_RDONLY);
    if (fd < 0) { tool_err("crev info", "cannot open %s: %s", path, strerror(errno)); return 1; }
    crev_member m;
    if (crev_find_member(fd, "manifest.json", &m) < 0) {
        tool_err("crev info", "%s: %s", path, errno == ENOENT ? "no manifest.json: not a CREV file"
                 : errno == EINVAL ? "not a CREV file (not a ZIP with stored members)" : strerror(errno));
        close(fd);
        return 1;
    }
    if (m.size > (64u << 20)) { tool_err("crev info", "%s: manifest too large", path); close(fd); return 1; }
    char *buf = malloc(m.size ? m.size : 1);
    ssize_t got = buf ? pread(fd, buf, m.size, (off_t)m.offset) : -1;
    if (got < 0 || (uint64_t)got != m.size) {
        tool_err("crev info", "cannot read the manifest of %s", path);
        close(fd);
        free(buf);
        return 1;
    }
    if (json) {
        fwrite(buf, 1, m.size, stdout);
    } else {
        jcur c = {buf, buf + m.size, 0};
        jspace(&c);
        if (c.p < c.end && *c.p == '{') jobject(&c, stdout, 0); else c.bad = 1;
        if (c.bad) { tool_err("crev info", "%s: the manifest is not valid JSON; try --json", path); free(buf); close(fd); return 1; }
        /* meta/sample.json (editable: scantk crev set), and the kind collate gives the sample */
        char *ms = NULL, *md = NULL;
        int r = crev_meta_read("crev info", path, &ms, &md);
        int isbulk = 0;
        crev_entry *e; uint64_t ne, cd;
        if (crev_list_members(fd, &e, &ne, &cd) == 0) {
            for (uint64_t i = 0; i < ne; i++) if (strncmp(e[i].name, "bulk/", 5) == 0) isbulk = 1;
            crev_free_entries(e, ne);
        }
        if (r == 0) printf("sample (%s): %s, donor %s, %s\n", CREV_META_MEMBER, ms, md ? md : "(none)", isbulk ? "bulk (has bulk/)" : "cell");
        else if (r == 1) printf("sample: no %s (not made by scantk hcpileup)\n", CREV_META_MEMBER);
        free(ms); free(md);
        if (print_files(fd) < 0) { tool_err("crev info", "cannot list the files of %s", path); free(buf); close(fd); return 1; }
    }
    close(fd);
    free(buf);
    return fflush(stdout) == 0 ? 0 : 1;
}
