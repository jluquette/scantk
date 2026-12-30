/* meta/sample.json: the editable description of a CREV's sample.
 *
 *   {"sample": "NAME", "donor": "ID"}        (donor null when pack was given none)
 *
 * scantk pack writes it (the sample from its GVCFs, the donor from --donor or, with -b, the bulk's);
 * scantk crev set rewrites it. It is kept out of manifest.json so that editing it leaves the manifest,
 * and the manifest hash that collate records for each input, unchanged. */
#ifndef SCANTK_CREV_META_H
#define SCANTK_CREV_META_H

#include <htslib/kstring.h>

#define CREV_META_MEMBER "meta/sample.json"

/* Reads `crev`'s meta/sample.json: *sample and *donor newly allocated (*donor NULL if null). Returns 0,
 * 1 if the CREV has no meta/sample.json, -1 on error (message printed for `tool`). */
int crev_meta_read(const char *tool, const char *crev, char **sample, char **donor);

/* Appends the JSON text of meta/sample.json to s. */
void crev_meta_json(kstring_t *s, const char *sample, const char *donor);

/* A donor ID or sample name is 1-200 printable ASCII characters, none of them whitespace, '"' or '\\'.
 * Returns 1 if so. */
int crev_meta_valid(const char *v);

#endif
