#ifndef SCANTK_TOOLS_H
#define SCANTK_TOOLS_H

#ifndef SCANTK_VERSION
#define SCANTK_VERSION "development"
#endif

void tool_err(const char *tool, const char *fmt, ...);

int crev_make_main(int argc, char **argv);
int crev_info_main(int argc, char **argv);
int count_cigars_main(int argc, char **argv);
int libscantk_check_main(int argc, char **argv);
int crev_add_main(int argc, char **argv);
int crev_recover_main(int argc, char **argv);
int crev_set_main(int argc, char **argv);
int crev_cat_main(int argc, char **argv);
int crev_inspect_main(int argc, char **argv);
int hc_sites_main(int argc, char **argv);
int hc_score_main(int argc, char **argv);
int pack_main(int argc, char **argv);

#endif
