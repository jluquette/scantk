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

/* One entry of the central directory, as crev_list_members() returns it. */
typedef struct {
    char *name;        /* NUL-terminated, newly allocated */
    uint64_t size;     /* uncompressed length */
    uint64_t local;    /* offset of the member's local header */
    uint32_t crc;
    uint16_t method;   /* 0: stored; 0xffff if compressed and uncompressed sizes differ */
    uint16_t dos_time, dos_date;
} crev_entry;

/* Reads the whole central directory of the ZIP file open on `fd`: *entries
 * (newly allocated; free with crev_free_entries()) and *n. Also gives the
 * offset of the central directory (*cd_off), where member data ends. Returns
 * 0, or -1 with errno set (EINVAL if the file is not a readable ZIP). */
int crev_list_members(int fd, crev_entry **entries, uint64_t *n, uint64_t *cd_off);
void crev_free_entries(crev_entry *entries, uint64_t n);

/* Splits a CREV URL "crev:PATH!/MEMBER" into newly allocated PATH and MEMBER
 * strings. Returns 0 on success, -1 (errno EINVAL or ENOMEM) otherwise. */
int crev_parse_url(const char *url, char **path, char **member);

#endif
