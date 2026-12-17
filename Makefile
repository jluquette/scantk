# Builds scantk's Java tools with plain javac against the GATK jar
# (an external, pinned dependency; see bin/scantk for how it is found).
GATK_JAR ?= $(shell bin/scantk --print-gatk-jar)
JAVAC ?= javac
JAR ?= jar
SRC := $(shell find java/hc/src -name '*.java')

build/scantk-hc.jar: $(SRC) java/hc/MANIFEST.MF
	@test -n "$(GATK_JAR)" || { echo "GATK jar not found" >&2; exit 2; }
	rm -rf build/classes && mkdir -p build/classes
	$(JAVAC) --release 17 -Xlint:-options -cp "$(GATK_JAR)" -d build/classes $(SRC)
	$(JAR) --create --file $@ --manifest java/hc/MANIFEST.MF -C build/classes .

.PHONY: clean
clean:
	rm -rf build
