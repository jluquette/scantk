# scantk

Tools for SCAN2 somatic mutation calling in single cells.

scantk is where SCAN2's heavy computation is moving: fast command-line tools
for each step, with the R package [r-scan2](https://github.com/jluquette/r-scan2)
kept for plotting, quality control and exploration. The SCAN2 pipeline will
also move here.

**Status: early development.** Nothing here is ready for production use.

## Tools

| Command | What it does | Status |
|---|---|---|
| `scantk hc` | Variant discovery for SCAN2. Replaces GATK HaplotypeCaller in the pipeline's cross-sample panel and call_mutations steps; output must be identical to GATK HaplotypeCaller run with SCAN2's arguments. | GATK's HaplotypeCaller engine driven by scantk's own walker; several MAPQ thresholds from one pass over the reads; output identical |

## Requirements

- Java 17 or later
- GATK **4.7.0.0** exactly (for example `conda install -c bioconda gatk4==4.7.0.0`).
  `scantk hc` uses GATK's engine and refuses any other version, because its
  output is only tested against this one. GATK is found through the `gatk`
  launcher on `PATH`, or set `SCANTK_GATK_JAR` to its `gatk-package-*-local.jar`.

## Build

```bash
make
```

This compiles the Java tools with `javac` against the GATK jar and writes
`build/scantk-hc.jar`, and compiles scantk's native PairHMM with `cc` into
`build/libscantkhc.dylib` (macOS) or `.so` (Linux). No other downloads are
needed.

**Native PairHMM.** Where GATK has no AVX PairHMM (Apple silicon), it falls
back to a slow Java one. `scantk hc` then uses its own C PairHMM instead
(NEON on Apple silicon), which gives the same likelihoods bit for bit, so the
same calls. Where GATK uses its AVX PairHMM (most Linux servers), `scantk hc`
keeps it. `--java-options -Dscantk.pairhmm=gatk` keeps GATK's PairHMM
everywhere.

**On a Mac, use an arm64 Java.** An x86-64 Java (for example from an
`osx-64` conda environment) runs under Rosetta, which is much slower, and gets
only the scalar C PairHMM. Run `make` natively too (`/usr/bin/make`, not an
`osx-64` conda `make`): `cc` builds for the architecture of the program that
runs it.

```bash
make test   # unit tests, seconds
make e2e    # one scantk hc pass vs two GATK runs on a bundled NA12878 slice, about a minute
```

CI runs both on Linux x86-64 and macOS Apple silicon; see `tests/README.md`.

## Usage

```bash
bin/scantk hc [--java-options "-Xmx8g"] -R ref.fa -I cell.bam -I bulk.bam -L 22 -O out.vcf.gz [HaplotypeCaller arguments]

# SCAN2's two calls (MAPQ 1 and 60) from one pass over the reads; each output
# is identical to a separate run at that threshold
bin/scantk hc -R ref.fa -I cell.bam -I bulk.bam -L 22 \
    --minimum-mapping-quality 1 -O mmq1.vcf.gz --mmq-output 60:mmq60.vcf.gz
bin/scantk version
```

## License

See [LICENSE](LICENSE).
