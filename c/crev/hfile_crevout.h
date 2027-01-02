/* "crevout:NAME": htslib output streamed as member NAME of the CREV being built (hfile_crevout.c). */
#ifndef SCANTK_CREV_HFILE_CREVOUT_H
#define SCANTK_CREV_HFILE_CREVOUT_H

#include "zipwrite.h"

/* Creates the CREV `path` and makes "crevout:NAME" write member NAME of it. 0, or -1 with errno set. */
int crevout_begin(const char *path);
/* Writes its central directory and closes it (a member still open is an error). 0, or -1 with errno. */
int crevout_finish(void);

#endif
