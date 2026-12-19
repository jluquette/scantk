#!/bin/bash
# build-rmath.sh R_SOURCE OUT: build R's standalone math library (libRmath.a) from R's source.
#
# scantk's rough calling (scantk hc, pass 2) takes the binomial density from R's own dbinom(), so
# its mutation-model p-values equal r-scan2's bit for bit. R_SOURCE is an unpacked R source tree or
# its .tar.gz (use the same R version as r-scan2's R; 4.5.3 here). Writes OUT/include/Rmath.h,
# OUT/include/Rconfig.h and OUT/lib/libRmath.a. Needs only a C compiler ($CC, default cc; $CFLAGS,
# default -O2): this replaces R's full configure, which needs Fortran, X11 headers and more.
#
# libRmath is GPL-2 or later (R's license). scantk's own code is BSD-3; scantk binaries that link
# libRmath fall under the GPL when distributed.
set -euo pipefail

if [ $# -ne 2 ]; then
    echo "usage: $0 R_SOURCE_DIR_OR_TARBALL OUT_PREFIX" >&2
    exit 2
fi
SRC=$1
OUT=$(mkdir -p "$2" && cd "$2" && pwd)
CC=${CC:-cc}
CFLAGS=${CFLAGS:--O2}
AR=${AR:-ar}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

if [ -f "$SRC" ]; then
    tar -xzf "$SRC" -C "$WORK"
    SRC=$(echo "$WORK"/R-*)
fi
[ -f "$SRC/src/nmath/standalone/Makefile.in" ] || { echo "$SRC is not an R source tree" >&2; exit 2; }
VERSION=$(cat "$SRC/VERSION" | awk '{print $1}')

# Features of this C library that nmath tests for (what R's configure would find).
have() {   # have NAME 'C statement': define NAME if the statement compiles and links
    printf '#include <math.h>\nint main(void) { volatile double x = 0.25; long double l = 0.25L; (void) l; %s; return 0; }\n' "$2" \
        > "$WORK/t.c"
    if $CC $CFLAGS "$WORK/t.c" -o "$WORK/t" -lm >/dev/null 2>&1; then echo "#define $1 1"; fi
}
{
    echo "/* config.h for R's standalone nmath, made by scantk's scripts/build-rmath.sh */"
    echo "#define IEEE_754 1"
    echo "#define HAVE_LONG_DOUBLE 1"
    echo "#define HAVE_WORKING_ISFINITE 1"
    echo "#define HAVE_WORKING_LOG1P 1"
    echo "#define HAVE_VISIBILITY_ATTRIBUTE 1"
    have HAVE_NEARBYINT 'x = nearbyint(x)'
    have HAVE_LOG1PL 'l = log1pl(l)'
    have HAVE_COSPI 'x = cospi(x)'
    have HAVE_SINPI 'x = sinpi(x)'
    have HAVE_TANPI 'x = tanpi(x)'
    have HAVE_ATANPI 'x = atanpi(x)'
    have HAVE___COSPI 'x = __cospi(x)'
    have HAVE___SINPI 'x = __sinpi(x)'
    have HAVE___TANPI 'x = __tanpi(x)'
} > "$WORK/config.h"

mkdir -p "$OUT/include" "$OUT/lib"
sed -e "s/@PACKAGE_VERSION@/$VERSION/" -e 's/@RMATH_HAVE_WORKING_LOG1P@/# define HAVE_WORKING_LOG1P 1/' \
    "$SRC/src/include/Rmath.h0.in" > "$OUT/include/Rmath.h"
cat > "$OUT/include/Rconfig.h" <<'EOF'
/* Rconfig.h for R's standalone nmath, made by scantk's scripts/build-rmath.sh */
#ifndef R_RCONFIG_H
#define R_RCONFIG_H
#ifndef R_CONFIG_H
#define IEEE_754 1
#define R_INLINE inline
#define HAVE_VISIBILITY_ATTRIBUTE 1
#ifndef DONT_USE_FC_LEN_T
#define FC_LEN_T size_t
#endif
#endif
#endif
EOF

# The sources that R's own standalone Makefile builds.
SOURCES=$(sed -n '/^SOURCES_NMATH = /,/^SOURCES = /p' "$SRC/src/nmath/standalone/Makefile.in" \
    | grep -v '^SOURCES = ' | sed -e 's/SOURCES_NMATH = //' -e 's/\\//g')
mkdir -p "$WORK/obj"
for f in $SOURCES; do
    $CC $CFLAGS -DMATHLIB_STANDALONE -DHAVE_CONFIG_H -I"$WORK" -I"$OUT/include" -I"$SRC/src/include" \
        -c "$SRC/src/nmath/$f" -o "$WORK/obj/${f%.c}.o"
done
rm -f "$OUT/lib/libRmath.a"
$AR rcs "$OUT/lib/libRmath.a" "$WORK"/obj/*.o
echo "libRmath $VERSION: $OUT/lib/libRmath.a ($(ls "$WORK/obj" | wc -l | tr -d ' ') objects)"
