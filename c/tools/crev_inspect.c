/* scantk crev cat CREV MEMBER: a member's bytes on stdout (-z: decompressed).
 * scantk crev inspect CREV [WHAT]: scantk refine's results stored in a cell's CREV (refine/):
 *   (none)    overview: the run, the summary and burden tables, calls per mutation type
 *   summary | burden | calls | fits | manifest | members    one of them in full
 * Tables are printed with aligned columns; `crev cat` gives them as stored (TSV). */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <zlib.h>

#include "../crev/zipmember.h"
#include "tools.h"

/* the whole member, newly allocated (NUL-terminated); NULL with errno set on failure */
static char *read_member(const char *crev, const char *name, size_t *len)
{
    int fd = open(crev, O_RDONLY);
    if (fd < 0) return NULL;
    crev_member m;
    char *buf = NULL;
    if (crev_find_member(fd, name, &m) == 0 && (buf = malloc(m.size + 1))) {
        size_t got = 0;
        while (got < m.size) {
            ssize_t k = pread(fd, buf + got, m.size - got, (off_t)(m.offset + got));
            if (k <= 0) { free(buf); buf = NULL; if (k == 0) errno = EIO; break; }
            got += (size_t)k;
        }
        if (buf) { buf[m.size] = '\0'; *len = (size_t)m.size; }
    }
    int e = errno;
    close(fd);
    errno = e;
    return buf;
}

/* gzip (one or more members, as BGZF) to stdout */
static int gunzip_out(const char *buf, size_t len)
{
    z_stream z;
    memset(&z, 0, sizeof z);
    if (inflateInit2(&z, 16 + MAX_WBITS) != Z_OK) return -1;
    z.next_in = (Bytef *)buf; z.avail_in = (uInt)len;
    unsigned char out[65536];
    int ret = 0;
    while (z.avail_in > 0) {
        z.next_out = out; z.avail_out = sizeof out;
        int r = inflate(&z, Z_NO_FLUSH);
        fwrite(out, 1, sizeof out - z.avail_out, stdout);
        if (r == Z_STREAM_END) { if (z.avail_in > 0 && inflateReset(&z) != Z_OK) { ret = -1; break; } }
        else if (r != Z_OK) { ret = -1; break; }
    }
    inflateEnd(&z);
    return ret;
}

int crev_cat_main(int argc, char **argv)
{
    int dec = 0, c;
    while ((c = getopt(argc, argv, "zh")) != -1) {
        if (c == 'z') dec = 1;
        else { fprintf(c == 'h' ? stdout : stderr, "Usage: scantk crev cat [-z] CREV MEMBER\n  -z  decompress a gzip/BGZF member\n"); return c == 'h' ? 0 : 2; }
    }
    if (argc - optind != 2) { fprintf(stderr, "Usage: scantk crev cat [-z] CREV MEMBER\n"); return 2; }
    size_t len;
    char *b = read_member(argv[optind], argv[optind + 1], &len);
    if (!b) {
        tool_err("crev cat", "%s: %s", argv[optind], errno == ENOENT ? "no such member (scantk crev inspect CREV members lists them)" : strerror(errno));
        return 1;
    }
    int r = dec ? gunzip_out(b, len) : (fwrite(b, 1, len, stdout) == len ? 0 : -1);
    free(b);
    if (r < 0) { tool_err("crev cat", "%s: %s: %s", argv[optind], argv[optind + 1], dec ? "not gzip data" : "write error"); return 1; }
    return 0;
}

/* a TSV table with aligned columns; skip lines starting with "##" */
static void print_table(const char *text, const char *indent)
{
    size_t w[128] = {0};
    for (int pass = 0; pass < 2; pass++) {
        const char *p = text;
        while (*p) {
            const char *e = strchr(p, '\n');
            size_t l = e ? (size_t)(e - p) : strlen(p);
            if (!(l >= 2 && p[0] == '#' && p[1] == '#') && l > 0) {
                if (pass) fputs(indent, stdout);
                int k = 0;
                const char *f = p;
                while (f <= p + l && k < 128) {
                    const char *t = memchr(f, '\t', (size_t)(p + l - f));
                    size_t fl = t ? (size_t)(t - f) : (size_t)(p + l - f);
                    const char *v = f;
                    size_t vl = fl;
                    if (vl >= 2 && v[0] == '"' && v[vl - 1] == '"') { v++; vl -= 2; }   /* R's fwrite quotes strings */
                    if (!pass) { if (vl > w[k]) w[k] = vl; }
                    else printf("%.*s%*s", (int)vl, v, t ? (int)(w[k] - vl + 2) : 0, "");
                    k++;
                    if (!t) break;
                    f = t + 1;
                }
                if (pass) putchar('\n');
            }
            p = e ? e + 1 : p + l;
        }
    }
}

/* calls per muttype: counts the muttype column of calls.tsv */
static void calls_by_type(const char *text)
{
    const char *nl = strchr(text, '\n');
    if (!nl) { printf("  0 calls\n"); return; }
    int col = -1, k = 0;
    for (const char *f = text; f < nl; k++) {
        const char *t = memchr(f, '\t', (size_t)(nl - f));
        size_t fl = t ? (size_t)(t - f) : (size_t)(nl - f);
        if ((fl == 7 && strncmp(f, "muttype", 7) == 0) || (fl == 9 && strncmp(f, "\"muttype\"", 9) == 0)) col = k;
        if (!t) break;
        f = t + 1;
    }
    long snv = 0, indel = 0, other = 0;
    for (const char *p = nl + 1; *p; ) {
        const char *e = strchr(p, '\n');
        size_t l = e ? (size_t)(e - p) : strlen(p);
        if (l > 0) {
            const char *f = p;
            for (int j = 0; j < col && f; j++) { f = memchr(f, '\t', (size_t)(p + l - f)); if (f) f++; }
            if (f && *f == '"') f++;
            if (f && strncmp(f, "snv", 3) == 0 && (f[3] == '\t' || f[3] == '"')) snv++;
            else if (f && strncmp(f, "indel", 5) == 0 && (f[5] == '\t' || f[5] == '"')) indel++;
            else other++;
        }
        p = e ? e + 1 : p + l;
    }
    printf("  %ld calls: %ld SNVs, %ld indels", snv + indel + other, snv, indel);
    if (other) printf(", %ld other", other);
    printf("  (scantk crev cat CREV refine/calls.tsv)\n");
}

/* a JSON string or number field of the manifest, crudely (scantk writes it, one field per line) */
static void json_field(const char *js, const char *key, char *out, size_t n)
{
    char pat[64];
    snprintf(pat, sizeof pat, "\"%s\": ", key);
    const char *p = strstr(js, pat);
    out[0] = '\0';
    if (!p) return;
    p += strlen(pat);
    if (*p == '"') p++;
    size_t i = 0;
    while (*p && *p != '"' && *p != ',' && *p != '\n' && i + 1 < n) out[i++] = *p++;
    out[i] = '\0';
}

int crev_inspect_main(int argc, char **argv)
{
    const char *usage = "Usage: scantk crev inspect CREV [summary|burden|calls|fits|manifest|members]\n"
        "scantk refine's results in a cell's CREV (refine/ members): an overview, or one table in full.\n";
    if (argc < 2 || argc > 3 || strcmp(argv[1], "-h") == 0) { fputs(usage, argc == 2 ? stdout : stderr); return argc == 2 ? 0 : 2; }
    const char *crev = argv[1], *what = argc == 3 ? argv[2] : NULL;
    int fd = open(crev, O_RDONLY);
    if (fd < 0) { tool_err("crev inspect", "%s: %s", crev, strerror(errno)); return 1; }
    crev_entry *ce; uint64_t n, cd;
    if (crev_list_members(fd, &ce, &n, &cd) < 0) { tool_err("crev inspect", "%s: not a CREV (%s)", crev, strerror(errno)); close(fd); return 1; }
    close(fd);
    int ret = 0;
    if (what && strcmp(what, "members") == 0) {
        for (uint64_t i = 0; i < n; i++) if (strncmp(ce[i].name, "refine/", 7) == 0) printf("%12llu  %s\n", (unsigned long long)ce[i].size, ce[i].name);
        crev_free_entries(ce, n);
        return 0;
    }
    size_t len;
    char *man = read_member(crev, "refine/manifest.json", &len);
    if (!man) { tool_err("crev inspect", "%s: no refine results (run scantk refine on it)", crev); crev_free_entries(ce, n); return 1; }
    if (what && strcmp(what, "manifest") == 0) { fputs(man, stdout); }
    else if (what && strcmp(what, "fits") == 0) {
        int header = 0;
        for (uint64_t i = 0; i < n; i++) {
            size_t l = strlen(ce[i].name);
            if (strncmp(ce[i].name, "refine/", 7) != 0 || l < 8 || strcmp(ce[i].name + l - 8, ".fit.tsv") != 0) continue;
            char *f = read_member(crev, ce[i].name, &len);
            if (!f) continue;
            char *body = header ? strchr(f, '\n') : f;
            if (body) { if (header) body++; fputs(body, stdout); }
            header = 1;
            free(f);
        }
    } else if (what && strcmp(what, "summary") != 0 && strcmp(what, "burden") != 0 && strcmp(what, "calls") != 0) {
        fputs(usage, stderr); ret = 2;
    } else if (what) {
        char m[64]; snprintf(m, sizeof m, "refine/%s.tsv", what);
        char *t = read_member(crev, m, &len);
        if (!t) { tool_err("crev inspect", "%s: no %s", crev, m); ret = 1; }
        else { print_table(t, ""); free(t); }
    } else {
        char cell[256], amp[16], genome[32], fdr[32], wall[32], cpu[32], thr[16], fin[32];
        json_field(man, "cell", cell, sizeof cell); json_field(man, "amp", amp, sizeof amp);
        json_field(man, "genome", genome, sizeof genome); json_field(man, "target_fdr", fdr, sizeof fdr);
        json_field(man, "wall_s", wall, sizeof wall); json_field(man, "cpu_s", cpu, sizeof cpu);
        json_field(man, "threads", thr, sizeof thr); json_field(man, "finished_unix", fin, sizeof fin);
        int nchr = 0;
        for (const char *p = man; (p = strstr(p, "\"chrom\": ")); p++) nchr++;
        time_t ft = (time_t)atoll(fin);
        char ts[64] = "?";
        struct tm tmv;
        if (ft && localtime_r(&ft, &tmv)) strftime(ts, sizeof ts, "%Y-%m-%d %H:%M", &tmv);
        printf("%s: scantk refine of %s, %s; %s, %s, target FDR %s; %d chromosomes; %s threads, %s s wall, %s CPU s\n",
               crev, cell, ts, amp, genome, fdr, nchr, thr, wall, cpu);
        const char *names[2] = {"summary", "burden"};
        for (int k = 0; k < 2; k++) {
            char m[64]; snprintf(m, sizeof m, "refine/%s.tsv", names[k]);
            char *t = read_member(crev, m, &len);
            if (t) { printf("\n%s:\n", names[k]); print_table(t, "  "); free(t); }
        }
        char *c = read_member(crev, "refine/calls.tsv", &len);
        if (c) { printf("\ncalls:\n"); calls_by_type(c); free(c); }
        printf("\nMore: scantk crev inspect CREV summary|burden|calls|fits|manifest|members; scantk crev cat [-z] CREV MEMBER\n");
    }
    free(man);
    crev_free_entries(ce, n);
    return ret;
}
