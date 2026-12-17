/* Finding a member of a CREV file.
 *
 * A CREV file is a ZIP archive whose members are all stored uncompressed, so
 * each member is one contiguous byte range of the file. Readers find the
 * range from the ZIP central directory (ZIP64 included) and read it in place.
 */
#ifndef SCANTK_CREV_ZIPMEMBER_H
#define SCANTK_CREV_ZIPMEMBER_H

#include <stdint.h>

typedef struct {
    uint64_t offset;  /* first byte of the member's data in the file */
    uint64_t size;    /* the member's length */
} crev_member;

/* Finds member `name` in the ZIP file open on `fd`. Returns 0 on success.
 * On failure returns -1 with errno set: ENOENT if there is no such member,
 * EINVAL if the file is not a ZIP or the member is compressed, or the errno
 * of a failed read. */
int crev_find_member(int fd, const char *name, crev_member *m);

/* Splits a CREV URL "crev:PATH!/MEMBER" into newly allocated PATH and MEMBER
 * strings. Returns 0 on success, -1 (errno EINVAL or ENOMEM) otherwise. */
int crev_parse_url(const char *url, char **path, char **member);

#endif
