# Builds scantk's Java tools with plain javac against the GATK jar
# (an external, pinned dependency; see bin/scantk for how it is found).
GATK_JAR ?= $(shell bin/scantk --print-gatk-jar)
JAVAC ?= javac
JAR ?= jar
SRC := $(shell find java/hc/src -name '*.java')
RESOURCES := $(shell find java/hc/resources -type f)
TEST_SRC := $(shell find java/hc/test -name '*.java')

# Native PairHMM (java/hc/native): a JNI library. JNI headers come from
# $JAVA_HOME, or from the JDK that runs `java`.
CC ?= cc
JAVA_HOME ?= $(shell java -XshowSettings:properties -version 2>&1 | awk '$$1 == "java.home" {print $$3}')
ifeq ($(shell uname -s),Darwin)
  JNI_OS := darwin
  NATIVE_LIB := build/libscantkhc.dylib
  SHARED := -dynamiclib
else
  JNI_OS := linux
  NATIVE_LIB := build/libscantkhc.so
  SHARED := -shared
endif
# No fused multiply-add and no fast-math: results must equal Java's bit for bit.
NATIVE_CFLAGS := -O3 -std=c11 -fPIC -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror

# C tools (c/): CREV files and the read counts SCAN2 takes from BAMs. They
# link htslib: from $HTSLIB_PREFIX, else the installation that provides the
# htsfile on PATH (e.g. the pipeline's conda environment). On macOS they are
# built for the architecture of that libhts, since the htslib plugin must load
# into its samtools.
HTSLIB_PREFIX ?= $(shell p=$$(command -v htsfile) && dirname "$$(dirname "$$p")")
C_CFLAGS := -O2 -std=c11 -fPIC -ffp-contract=off -Wall -Wextra -Werror -I"$(HTSLIB_PREFIX)/include"
ifeq ($(shell uname -s),Darwin)
  HTS_ARCH := $(shell lipo -archs "$(HTSLIB_PREFIX)/lib/libhts.dylib" 2>/dev/null | awk '{print $$1}')
  C_ARCH := $(if $(HTS_ARCH),-arch $(HTS_ARCH))
  PLUGIN := build/hfile_crev.bundle
  PLUGIN_LDFLAGS := -bundle -undefined dynamic_lookup
else
  C_ARCH :=
  PLUGIN := build/hfile_crev.so
  PLUGIN_LDFLAGS := -shared
endif
CREV_SRC := c/crev/zipmember.c c/crev/hfile_crev.c
TOOLS_SRC := c/tools/main.c c/tools/tool_err.c c/tools/crev_make.c c/tools/crev_info.c c/tools/crev_add.c c/tools/crev_meta.c c/tools/crev_inspect.c c/tools/count_cigars.c c/tools/hc_sites.c c/tools/gvcf_pile.c c/tools/pack.c c/tools/pack_scan.c c/tools/pack_bg.c c/tools/depth_track.c c/tools/hc_score.c c/rough/hc_score_core.c \
	c/tools/libscantk_check.c c/crev/zipwrite.c $(CREV_SRC)
C_HDR := $(wildcard c/crev/*.h c/tools/*.h c/rough/*.h)

# scantk collate (rust/collate): Rust, calling htslib and the CREV code through c/collate/shim.c.
# Built when cargo is on PATH (or CARGO is set); it uses no crates, so it builds offline.
CARGO ?= cargo
COLLATE := $(if $(shell command -v $(CARGO) 2>/dev/null),build/scantk-collate)
COLLATE_C_SRC := c/collate/shim.c c/collate/targeted.c c/tools/gvcf_pile.c c/crev/zipwrite.c c/rough/hc_score_core.c $(CREV_SRC)

# libscantk (c/libscantk, a git submodule shared with r-scan2): the AB model, mutation models and
# CIGAR scores. Built for the same architecture as the C tools.
LIBSCANTK := c/libscantk/libscantk.a
LIBSCANTK_SRC := $(wildcard c/libscantk/src/*.c c/libscantk/src/*.h c/libscantk/include/scantk/*.h)
# BLAS and LAPACK for libscantk: Accelerate on macOS; elsewhere set BLAS_LIBS if not -llapack -lblas.
ifeq ($(shell uname -s),Darwin)
  BLAS_LIBS ?= -framework Accelerate
else
  BLAS_LIBS ?= -llapack -lblas
endif
# R's dbinom(), from R's standalone math library (GPL-2+), so that the mutation-model p-values equal
# r-scan2's. Built by scripts/build-rmath.sh from R's source: set R_SOURCE to R-$(R_VERSION).tar.gz
# (https://cran.r-project.org/src/base/R-4/R-$(R_VERSION).tar.gz), or RMATH_PREFIX to a build of it.
R_VERSION := 4.5.3
RMATH_PREFIX ?= build/rmath
RMATH_LIB := $(RMATH_PREFIX)/lib/libRmath.a

# The Rust scantk hc (scantk-hc-rs, bin/scantk's default hc when built): Linux x86_64 with cargo; it also
# needs libdeflate (htslib's, under HTSLIB_PREFIX) and the JDK's libjvm. Elsewhere scantk hc runs on the JVM.
RUST_HC := $(if $(and $(COLLATE),$(filter Linux-x86_64,$(shell uname -s)-$(shell uname -m))),build/scantk-hc-rs)

all: build/scantk-hc.jar $(NATIVE_LIB) build/scantk-tools $(PLUGIN) $(COLLATE) $(RUST_HC)

build/libscantkcollate.a: $(COLLATE_C_SRC) $(C_HDR) $(LIBSCANTK) $(RMATH_LIB)
	@test -f "$(HTSLIB_PREFIX)/include/htslib/tbx.h" || { echo "htslib not found: set HTSLIB_PREFIX or put htsfile on PATH" >&2; exit 2; }
	mkdir -p build/collate-obj
	for f in $(COLLATE_C_SRC); do $(CC) $(C_ARCH) $(C_CFLAGS) -Ic/libscantk/include -I"$(RMATH_PREFIX)/include" -c $$f -o build/collate-obj/$$(basename $$f .c).o || exit 1; done
	ar rcs $@.new build/collate-obj/shim.o build/collate-obj/targeted.o build/collate-obj/gvcf_pile.o build/collate-obj/zipwrite.o build/collate-obj/zipmember.o build/collate-obj/hfile_crev.o build/collate-obj/hc_score_core.o && mv $@.new $@

build/scantk-collate: build/libscantkcollate.a $(wildcard rust/collate/src/*.rs) rust/collate/Cargo.toml rust/collate/build.rs
	SCANTK_C_LIB_DIR="$(abspath build)" HTSLIB_PREFIX="$(HTSLIB_PREFIX)" CARGO_TARGET_DIR="$(abspath build/rust)" \
		SCANTK_LINK_ARGS="$(abspath $(LIBSCANTK)) $(abspath $(RMATH_LIB)) $(BLAS_LIBS) -lm -pthread" \
		$(CARGO) build --release --offline --manifest-path rust/collate/Cargo.toml
	cp build/rust/release/scantk-collate $@.new && mv $@.new $@

# Rust scantk hc, stage 1 prototype (docs/notes/rust-hc.md): htslib reads into an embedded JVM.
# pack's pass (scantk hcpileup runs it in the same process): these C files, linked into scantk-hc-rs
HCRS_PACK_SRC := c/tools/pack.c c/tools/pack_scan.c c/tools/pack_bg.c c/tools/depth_track.c c/tools/crev_make.c c/tools/crev_meta.c \
	c/tools/tool_err.c c/tools/gvcf_pile.c c/crev/zipwrite.c c/crev/zipmember.c c/crev/hfile_crevout.c
# Intel GKL 0.9.1's PairHMM and Smith-Waterman kernels (the ones GATK 4.7.0.0 runs): the git submodule
# third_party/gkl (tag 0.9.1), copied to build/gkl with patches/gkl/*.patch applied. scantk's own C entry points
# are in c/gkl_pairhmm and c/gkl_sw. Compiled with GKL's flags.
GKL_NATIVE := third_party/gkl/src/main/native
GKL_PATCHES := $(sort $(wildcard patches/gkl/*.patch))
GKL_F := -O3 -fPIC -fwrapv -fno-strict-overflow -fno-delete-null-pointer-checks -fno-exceptions -fno-rtti
build/gkl/.prepared: $(GKL_PATCHES) $(wildcard $(GKL_NATIVE)/pairhmm/* $(GKL_NATIVE)/smithwaterman/* $(GKL_NATIVE)/common/*)
	@test -f $(GKL_NATIVE)/pairhmm/avx_impl.cc || { echo "third_party/gkl is empty: run git submodule update --init" >&2; exit 2; }
	rm -rf build/gkl.tmp && mkdir -p build/gkl.tmp
	cp -R $(GKL_NATIVE)/pairhmm $(GKL_NATIVE)/smithwaterman $(GKL_NATIVE)/common build/gkl.tmp/
	for p in $(GKL_PATCHES); do patch -s -p1 -d build/gkl.tmp < $$p || exit 1; done
	touch build/gkl.tmp/.prepared && rm -rf build/gkl && mv build/gkl.tmp build/gkl

build/libscantkhcrs.a: c/hc/shim.c $(HCRS_PACK_SRC) $(C_HDR) build/gkl/.prepared $(wildcard c/gkl_sw/*.cc c/gkl_pairhmm/*.cc)
	@test -f "$(JAVA_HOME)/include/jni.h" || { echo "jni.h not found under JAVA_HOME=$(JAVA_HOME)" >&2; exit 2; }
	mkdir -p build/hcrs-obj
	$(CC) $(C_ARCH) $(C_CFLAGS) -I"$(JAVA_HOME)/include" -I"$(JAVA_HOME)/include/$(JNI_OS)" -c c/hc/shim.c -o build/hcrs-obj/shim.o
	$(CXX) $(GKL_F) -Ibuild/gkl/smithwaterman \
		-mavx -mavx2 -mavx512f -mavx512dq -mavx512vl -mavx512bw -c c/gkl_sw/sk_gkl_sw_avx512.cc -o build/hcrs-obj/gkl_sw_avx512.o
	$(CXX) $(GKL_F) -Ibuild/gkl/smithwaterman -mavx -mavx2 -c c/gkl_sw/sk_gkl_sw_avx2.cc -o build/hcrs-obj/gkl_sw_avx2.o
	$(CXX) -O3 -fPIC -fwrapv -fno-exceptions -fno-rtti -c build/gkl/smithwaterman/smithwaterman_common.cc -o build/hcrs-obj/gkl_sw_common.o
	$(CXX) $(GKL_F) -Ibuild/gkl/pairhmm -Ibuild/gkl/common -c c/gkl_pairhmm/sk_gkl_pairhmm.cc -o build/hcrs-obj/gkl_ph_sk.o
	$(CXX) $(GKL_F) -Ibuild/gkl/common -mavx -c build/gkl/pairhmm/avx_impl.cc -o build/hcrs-obj/gkl_ph_avx.o
	$(CXX) $(GKL_F) -mavx -mavx2 -mavx512f -mavx512dq -mavx512vl \
		-Ibuild/gkl/common -c build/gkl/pairhmm/avx512_impl.cc -o build/hcrs-obj/gkl_ph_avx512.o
	$(CXX) $(GKL_F) -Ibuild/gkl/common -c build/gkl/pairhmm/pairhmm_common.cc -o build/hcrs-obj/gkl_ph_common.o
	for f in $(HCRS_PACK_SRC); do $(CC) $(C_ARCH) $(C_CFLAGS) -c $$f -o build/hcrs-obj/pack_$$(basename $$f .c).o || exit 1; done
	ar rcs $@.new build/hcrs-obj/pack_*.o build/hcrs-obj/shim.o build/hcrs-obj/gkl_sw_avx512.o build/hcrs-obj/gkl_sw_avx2.o build/hcrs-obj/gkl_sw_common.o \
		build/hcrs-obj/gkl_ph_sk.o build/hcrs-obj/gkl_ph_avx.o build/hcrs-obj/gkl_ph_avx512.o build/hcrs-obj/gkl_ph_common.o && mv $@.new $@

build/scantk-hc-rs: build/libscantkhcrs.a $(wildcard rust/hc/src/*.rs rust/hc/src/asm/*.rs) rust/hc/Cargo.toml rust/hc/build.rs
	SCANTK_C_LIB_DIR="$(abspath build)" HTSLIB_PREFIX="$(HTSLIB_PREFIX)" JAVA_HOME="$(JAVA_HOME)" CARGO_TARGET_DIR="$(abspath build/rust)" \
		$(CARGO) build --release --offline --manifest-path rust/hc/Cargo.toml
	cp build/rust/release/scantk-hc-rs $@.new && mv $@.new $@

build/scantk-tools: $(TOOLS_SRC) $(C_HDR) $(LIBSCANTK) $(RMATH_LIB)
	@test -f "$(HTSLIB_PREFIX)/include/htslib/sam.h" || { echo "htslib not found: set HTSLIB_PREFIX or put htsfile on PATH" >&2; exit 2; }
	mkdir -p build
	$(CC) $(C_ARCH) $(C_CFLAGS) -Ic/libscantk/include -I"$(RMATH_PREFIX)/include" -o $@.new $(TOOLS_SRC) \
		$(LIBSCANTK) $(RMATH_LIB) $(BLAS_LIBS) -L"$(HTSLIB_PREFIX)/lib" -Wl,-rpath,"$(HTSLIB_PREFIX)/lib" -lhts -lz -lm -pthread
	mv $@.new $@   # a new file, renamed: running scantk-tools processes keep the old one

$(LIBSCANTK): $(LIBSCANTK_SRC)
	@test -f c/libscantk/Makefile || { echo "c/libscantk is empty: run git submodule update --init" >&2; exit 2; }
	$(MAKE) -C c/libscantk clean
	$(MAKE) -C c/libscantk libscantk.a CC="$(CC) $(C_ARCH)" CFLAGS="-O2 -fPIC"

$(RMATH_LIB):
	@test -n "$(R_SOURCE)" || { echo "libRmath not found in $(RMATH_PREFIX): set R_SOURCE=path/to/R-$(R_VERSION).tar.gz (https://cran.r-project.org/src/base/R-4/R-$(R_VERSION).tar.gz) or RMATH_PREFIX" >&2; exit 2; }
	CC="$(CC) $(C_ARCH)" CFLAGS="-O2 -fPIC" scripts/build-rmath.sh "$(R_SOURCE)" "$(RMATH_PREFIX)"

# The crev: URL scheme as an htslib plugin, for samtools (HTS_PATH=build:).
$(PLUGIN): $(CREV_SRC) $(C_HDR)
	@test -f "$(HTSLIB_PREFIX)/include/htslib/hfile.h" || { echo "htslib not found: set HTSLIB_PREFIX or put htsfile on PATH" >&2; exit 2; }
	mkdir -p build
	$(CC) $(C_ARCH) $(C_CFLAGS) $(PLUGIN_LDFLAGS) -o $@ $(CREV_SRC)

build/scantk-hc.jar: $(SRC) $(RESOURCES) java/hc/MANIFEST.MF
	@test -n "$(GATK_JAR)" || { echo "GATK jar not found" >&2; exit 2; }
	rm -rf build/classes && mkdir -p build/classes
	$(JAVAC) --release 17 -Xlint:-options -cp "$(GATK_JAR)" -d build/classes $(SRC)
	cp -R java/hc/resources/. build/classes/
	# a new file, then rename: a JVM running from the old jar (any node) keeps its copy
	rm -f $@.new && $(JAR) --create --file $@.new --manifest java/hc/MANIFEST.MF -C build/classes . && mv -f $@.new $@

# Unit tests: plain Java programs (java/hc/test), run by TestMain.
build/test-classes/.built: build/scantk-hc.jar $(TEST_SRC)
	rm -rf build/test-classes && mkdir -p build/test-classes
	$(JAVAC) --release 17 -Xlint:-options -cp "build/scantk-hc.jar:$(GATK_JAR)" -d build/test-classes $(TEST_SRC)
	touch $@

$(NATIVE_LIB): java/hc/native/pairhmm.c java/hc/native/sw.c java/hc/native/fpu.c
	@test -f "$(JAVA_HOME)/include/jni.h" || { echo "jni.h not found under JAVA_HOME=$(JAVA_HOME)" >&2; exit 2; }
	mkdir -p build
	$(CC) $(NATIVE_CFLAGS) -fwrapv -I"$(JAVA_HOME)/include" -I"$(JAVA_HOME)/include/$(JNI_OS)" $(SHARED) -o $@ java/hc/native/pairhmm.c java/hc/native/sw.c java/hc/native/fpu.c

.PHONY: all test e2e clean
# Unit tests, then the CREV checks (tests/crev/run.sh; needs samtools).
test: build/test-classes/.built $(NATIVE_LIB) build/scantk-tools $(PLUGIN)
	build/scantk-tools libscantk-check
	bin/scantk _test
	tests/crev/run.sh
	tests/preset/run.sh

# End-to-end check on the bundled NA12878 slice (about a minute), then the hc tests (seconds).
e2e: build/scantk-hc.jar $(NATIVE_LIB) build/scantk-tools $(RUST_HC)
	tests/e2e/run.sh
	tests/hc/per_contig_random.sh
	tests/hc/hc_sites.sh
	tests/hc/pack_read_span.sh
	tests/hc/hcpileup.sh
	tests/hc/units.sh

clean:
	rm -rf build
