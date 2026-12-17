/* Writing a CREV file: a ZIP archive with every member stored (uncompressed),
 * so readers find each member as one byte range (zipmember.h). ZIP64 records
 * are written when a size or offset needs them. */
#ifndef SCANTK_CREV_ZIPWRITE_H
#define SCANTK_CREV_ZIPWRITE_H

#include <stddef.h>
#include <stdint.h>

typedef struct crev_zip crev_zip;

/* Creates `path` for writing. Returns NULL with errno set on failure. */
crev_zip *crev_zip_create(const char *path);

/* Adds a member from memory, or from the file `src`. Return 0, or -1 with
 * errno set. */
int crev_zip_add_bytes(crev_zip *z, const char *name, const void *data, size_t len);
int crev_zip_add_file(crev_zip *z, const char *name, const char *src);

/* Writes the central directory and closes the file. Returns 0, or -1 with
 * errno set. Frees z either way. */
int crev_zip_close(crev_zip *z);

/* Closes and frees z without finishing the archive. */
void crev_zip_abort(crev_zip *z);

#endif
