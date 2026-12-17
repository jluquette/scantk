# Builds scantk's Java tools with plain javac against the GATK jar
# (an external, pinned dependency; see bin/scantk for how it is found).
GATK_JAR ?= $(shell bin/scantk --print-gatk-jar)
JAVAC ?= javac
JAR ?= jar
SRC := $(shell find java/hc/src -name '*.java')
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

all: build/scantk-hc.jar $(NATIVE_LIB)

build/scantk-hc.jar: $(SRC) java/hc/MANIFEST.MF
	@test -n "$(GATK_JAR)" || { echo "GATK jar not found" >&2; exit 2; }
	rm -rf build/classes && mkdir -p build/classes
	$(JAVAC) --release 17 -Xlint:-options -cp "$(GATK_JAR)" -d build/classes $(SRC)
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
test: build/test-classes/.built $(NATIVE_LIB)
	bin/scantk _test

# End-to-end check on the bundled NA12878 slice (about a minute).
e2e: build/scantk-hc.jar $(NATIVE_LIB)
	tests/e2e/run.sh

clean:
	rm -rf build
