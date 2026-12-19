/* scantk crev info FILE.crev: print the CREV's manifest.json (its scheme,
 * format version, source, read counts, ...), as stored, for people or jq. */
#define _POSIX_C_SOURCE 200809L  /* pread() under -std=c11 on glibc */
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "../crev/zipmember.h"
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

static void jvalue(jcur *c, FILE *out, int indent)  /* a scalar or an array, on the current line */
{
    jspace(c);
    if (c->p >= c->end) { c->bad = 1; return; }
    if (*c->p == '{') { fputc('\n', out); jobject(c, out, indent); return; }
    if (*c->p != '[') { jscalar(c, out); return; }
    c->p++;
    int first = 1;
    for (;;) {
        jspace(c);
        if (c->p >= c->end) { c->bad = 1; return; }
        if (*c->p == ']') { c->p++; return; }
        if (*c->p == ',') { c->p++; continue; }
        if (!first) fputs(", ", out);
        first = 0;
        jvalue(c, out, indent);
        if (c->bad) return;
    }
}

int crev_info_main(int argc, char **argv)
{
    int json = 0;
    if (argc >= 2 && strcmp(argv[1], "--json") == 0) { json = 1; argc--; argv++; }
    if (argc != 2 || argv[1][0] == '-') {
        fprintf(argc == 2 && strcmp(argv[1], "-h") && strcmp(argv[1], "--help") ? stderr : stdout,
                "Usage: scantk crev info [--json] FILE.crev\n\n"
                "Prints what the CREV file's manifest records: format version, scheme, source\n"
                "BAM, reference, read counts (kept, dropped, ghosts) and members.\n"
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
    close(fd);
    if (got < 0 || (uint64_t)got != m.size) {
        tool_err("crev info", "cannot read the manifest of %s", path);
        free(buf);
        return 1;
    }
    if (json) {
        fwrite(buf, 1, m.size, stdout);
    } else {
        jcur c = {buf, buf + m.size, 0};
        jspace(&c);
        if (c.p < c.end && *c.p == '{') jobject(&c, stdout, 0); else c.bad = 1;
        if (c.bad) { tool_err("crev info", "%s: the manifest is not valid JSON; try --json", path); free(buf); return 1; }
    }
    free(buf);
    return fflush(stdout) == 0 ? 0 : 1;
}
