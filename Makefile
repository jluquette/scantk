# Builds scantk's Java tools with plain javac against the GATK jar
# (an external, pinned dependency; see bin/scantk for how it is found).
GATK_JAR ?= $(shell bin/scantk --print-gatk-jar)
JAVAC ?= javac
JAR ?= jar
SRC := $(shell find java/hc/src -name '*.java')
TEST_SRC := $(shell find java/hc/test -name '*.java')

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

.PHONY: test e2e clean
test: build/test-classes/.built
	bin/scantk _test

# End-to-end check on the bundled NA12878 slice (about a minute).
e2e: build/scantk-hc.jar
	tests/e2e/run.sh

clean:
	rm -rf build
