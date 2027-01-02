/* tool_err: scantk's C tools' error messages (scantk-tools, and pack inside scantk-hc-rs hcpileup). */
#include <stdarg.h>
#include <stdio.h>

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
