/* scantk-tools: scantk's C programs, run through bin/scantk. */
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "../crev/hfile_backend.h"
#include "tools.h"

void tool_err(const char *tool, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "scantk %s: ", tool);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
}

int main(int argc, char **argv)
{
    crev_register();   /* crev: URLs work without the htslib plugin */
    if (argc >= 2 && strcmp(argv[1], "crev-make") == 0) return crev_make_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "crev-info") == 0) return crev_info_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "crev-add") == 0) return crev_add_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "crev-recover") == 0) return crev_recover_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "crev-set") == 0) return crev_set_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "crev-cat") == 0) return crev_cat_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "crev-inspect") == 0) return crev_inspect_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "count-cigars") == 0) return count_cigars_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "hc-sites") == 0) return hc_sites_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "hc-score") == 0) return hc_score_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "pack") == 0) return pack_main(argc - 1, argv + 1);
    if (argc >= 2 && strcmp(argv[1], "libscantk-check") == 0) return libscantk_check_main(argc - 1, argv + 1);
    fprintf(stderr, "Usage: scantk-tools crev-make|crev-info|crev-add|crev-recover|crev-set|crev-cat|crev-inspect|count-cigars|hc-sites|hc-score|pack|libscantk-check ...\n");
    return 2;
}
