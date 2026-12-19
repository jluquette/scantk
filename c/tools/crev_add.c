/* scantk crev add: add (or replace) members of an existing CREV file.
 * scantk crev recover: undo an add that was killed, from its lock file. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "../crev/zipwrite.h"
#include "tools.h"

int crev_add_main(int argc, char **argv)
{
    if (argc < 3 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        fprintf(stderr,
                "Usage: scantk crev add [--wait SECONDS] FILE.crev NAME=PATH [NAME=PATH ...]\n\n"
                "Adds each file PATH to FILE.crev as member NAME (stored, uncompressed), replacing a\n"
                "member of the same name. One writer at a time: FILE.crev.lock marks an add in\n"
                "progress; --wait waits up to SECONDS for it to go (default: fail at once). If an add\n"
                "is killed, `scantk crev recover FILE.crev` puts the file back.\n");
        return 2;
    }
    long wait = 0;
    if (strcmp(argv[1], "--wait") == 0) {
        char *end = NULL;
        if (argc >= 5) wait = strtol(argv[2], &end, 10);
        if (argc < 5 || end == argv[2] || *end != '\0' || wait < 0) {
            tool_err("crev add", "--wait needs a number of seconds, then FILE.crev NAME=PATH ...");
            return 2;
        }
        argc -= 2;
        argv += 2;
    }
    const char *crev = argv[1];
    for (int i = 2; i < argc; i++) {
        const char *eq = strchr(argv[i], '=');
        if (!eq || eq == argv[i] || eq[1] == '\0') {
            tool_err("crev add", "expected NAME=PATH, got '%s'", argv[i]);
            return 2;
        }
    }
    crev_zip *z = crev_zip_append(crev);
    for (long waited = 0; !z && errno == EBUSY && waited < wait; waited++) {
        sleep(1);
        z = crev_zip_append(crev);
    }
    if (!z) {
        if (errno == EBUSY)
            tool_err("crev add", "%s.lock exists: another process is adding to %s, or one was killed "
                     "(then run `scantk crev recover %s`)", crev, crev, crev);
        else
            tool_err("crev add", "%s: %s", crev, errno == EINVAL ? "not a CREV file (stored ZIP)" : strerror(errno));
        return 1;
    }
    for (int i = 2; i < argc; i++) {
        const char *eq = strchr(argv[i], '=');
        char *name = strndup(argv[i], (size_t) (eq - argv[i]));
        if (!name || crev_zip_add_file(z, name, eq + 1) < 0) {
            tool_err("crev add", "%s: %s", eq + 1, strerror(errno));
            free(name);
            crev_zip_abort(z);
            return 1;
        }
        free(name);
    }
    if (crev_zip_close(z) < 0) {
        tool_err("crev add", "%s: %s (file left as it was)", crev, strerror(errno));
        return 1;
    }
    return 0;
}

int crev_recover_main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "Usage: scantk crev recover FILE.crev\n\n"
                        "Undoes an interrupted `scantk crev add`: truncates FILE.crev to its size before\n"
                        "the add (from FILE.crev.lock) and removes the lock.\n");
        return 2;
    }
    char *lock = crev_lock_path(argv[1]);
    FILE *f = lock ? fopen(lock, "r") : NULL;
    if (!f) {
        tool_err("crev recover", "%s.lock: %s", argv[1], strerror(errno));
        free(lock);
        return 1;
    }
    long pid;
    unsigned long long size;
    int ok = fscanf(f, "%ld %llu", &pid, &size) == 2;
    fclose(f);
    if (!ok) {
        tool_err("crev recover", "%s: cannot read the lock", lock);
        free(lock);
        return 1;
    }
    if (pid > 0 && kill((pid_t) pid, 0) == 0) {
        tool_err("crev recover", "process %ld, which holds %s, is still running", pid, lock);
        free(lock);
        return 1;
    }
    if (truncate(argv[1], (off_t) size) < 0 || unlink(lock) < 0) {
        tool_err("crev recover", "%s: %s", argv[1], strerror(errno));
        free(lock);
        return 1;
    }
    fprintf(stderr, "scantk crev recover: %s restored to %llu bytes\n", argv[1], size);
    free(lock);
    return 0;
}
