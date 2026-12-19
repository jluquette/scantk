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
C_CFLAGS := -O2 -std=c11 -fPIC -Wall -Wextra -Werror -I"$(HTSLIB_PREFIX)/include"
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
TOOLS_SRC := c/tools/main.c c/tools/crev_make.c c/tools/crev_info.c c/tools/count_cigars.c c/crev/zipwrite.c $(CREV_SRC)
C_HDR := $(wildcard c/crev/*.h c/tools/*.h)

all: build/scantk-hc.jar $(NATIVE_LIB) build/scantk-tools $(PLUGIN)

build/scantk-tools: $(TOOLS_SRC) $(C_HDR)
	@test -f "$(HTSLIB_PREFIX)/include/htslib/sam.h" || { echo "htslib not found: set HTSLIB_PREFIX or put htsfile on PATH" >&2; exit 2; }
	mkdir -p build
	$(CC) $(C_ARCH) $(C_CFLAGS) -o $@ $(TOOLS_SRC) -L"$(HTSLIB_PREFIX)/lib" -Wl,-rpath,"$(HTSLIB_PREFIX)/lib" -lhts -lz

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
	$(JAR) --create --file $@ --manifest java/hc/MANIFEST.MF -C build/classes .

# Unit tests: plain Java programs (java/hc/test), run by TestMain.
build/test-classes/.built: build/scantk-hc.jar $(TEST_SRC)
	rm -rf build/test-classes && mkdir -p build/test-classes
	$(JAVAC) --release 17 -Xlint:-options -cp "build/scantk-hc.jar:$(GATK_JAR)" -d build/test-classes $(TEST_SRC)
	touch $@

$(NATIVE_LIB): java/hc/native/pairhmm.c
	@test -f "$(JAVA_HOME)/include/jni.h" || { echo "jni.h not found under JAVA_HOME=$(JAVA_HOME)" >&2; exit 2; }
	mkdir -p build
	$(CC) $(NATIVE_CFLAGS) -I"$(JAVA_HOME)/include" -I"$(JAVA_HOME)/include/$(JNI_OS)" $(SHARED) -o $@ $<

.PHONY: all test e2e clean
# Unit tests, then the CREV checks (tests/crev/run.sh; needs samtools).
test: build/test-classes/.built $(NATIVE_LIB) build/scantk-tools $(PLUGIN)
	bin/scantk _test
	tests/crev/run.sh

# End-to-end check on the bundled NA12878 slice (about a minute).
e2e: build/scantk-hc.jar $(NATIVE_LIB) build/scantk-tools
	tests/e2e/run.sh

clean:
	rm -rf build
