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

/* Opens the existing CREV (stored ZIP) `path` to add members. Takes the lock
 * file PATH.lock (one writer per CREV): returns NULL with errno EBUSY if it
 * exists. New members are written after the file's old end, so the old
 * central directory stays valid until crev_zip_close() writes the new one;
 * crev_zip_abort(), or a failed close, truncates the file back and removes the
 * lock. A member added under an existing name replaces it (the old bytes stay,
 * unreferenced). The lock holds "PID ORIGINAL_SIZE" for recovery after a
 * crash. Returns NULL with errno set on failure. */
crev_zip *crev_zip_append(const char *path);

/* PATH.lock, newly allocated. */
char *crev_lock_path(const char *path);

/* Adds a member from memory, or from the file `src`. Return 0, or -1 with
 * errno set. */
int crev_zip_add_bytes(crev_zip *z, const char *name, const void *data, size_t len);
int crev_zip_add_file(crev_zip *z, const char *name, const char *src);

/* Streams one member whose size is not known in advance: crev_zip_begin, any number of
 * crev_zip_stream, then crev_zip_end (which writes its size and CRC into the local header).
 * No other member can be added in between. Return 0, or -1 with errno set. */
int crev_zip_begin(crev_zip *z, const char *name);
int crev_zip_stream(crev_zip *z, const void *data, size_t len);
int crev_zip_end(crev_zip *z);

/* Drops every member whose name starts with prefix from the archive's directory (its bytes stay,
 * unreferenced, as for a replaced member). Returns the number dropped. */
size_t crev_zip_remove_prefix(crev_zip *z, const char *prefix);

/* Writes the central directory and closes the file. Returns 0, or -1 with
 * errno set. Frees z either way. */
int crev_zip_close(crev_zip *z);

/* Closes and frees z without finishing the archive. */
void crev_zip_abort(crev_zip *z);

#endif
