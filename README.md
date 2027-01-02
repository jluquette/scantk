# scantk

Tools for SCAN2 somatic mutation calling in single cells.

scantk is where SCAN2's heavy computation is moving: fast command-line tools
for each step, with the R package [r-scantk](https://github.com/jluquette/r-scantk) (`library(scantk)`; formerly r-scan2)
kept for plotting, quality control and exploration. The SCAN2 pipeline has
moved here too, as [`scwga-pipeline/`](scwga-pipeline) (imported from
parklab/SCAN2 with its history).

**Status: early development.** Nothing here is ready for production use.

## Tools

| Command | What it does | Status |
|---|---|---|
| `scantk hc` | Variant discovery for SCAN2. Replaces GATK HaplotypeCaller in the pipeline's cross-sample panel and call_mutations steps; output must be identical to GATK HaplotypeCaller run with SCAN2's arguments. | GATK's HaplotypeCaller engine driven by scantk's own walker; several MAPQ thresholds from one pass over the reads; output identical |
| `scantk crev make` | Writes a cell's CREV file from its BAM (see below). | schemes K (lossless for SCAN2), W0 and W (weak/strong qualities) |
| `scantk count-cigars` | SCAN2's `count_cigars.py` in C, reading BAM, CRAM or CREV. | output identical to the script's |
| `scantk gatk` | Any GATK tool, able to read CREV files. | |

## Requirements

- Java 17 or later
- GATK **4.7.0.0** exactly (for example `conda install -c bioconda gatk4==4.7.0.0`).
  `scantk hc` uses GATK's engine and refuses any other version, because its
  output is only tested against this one. GATK is found through the `gatk`
  launcher on `PATH`, or set `SCANTK_GATK_JAR` to its `gatk-package-*-local.jar`.
- htslib (1.19 or later) for the C tools, found through `htsfile` on `PATH`
  or `HTSLIB_PREFIX`; samtools for `make test`.
- BLAS and LAPACK (Accelerate on macOS; `-llapack -lblas` elsewhere, or set
  `BLAS_LIBS`), for [libscantk](https://github.com/jluquette/libscantk), the
  numerical core scantk shares with r-scantk (a git submodule: clone with
  `--recurse-submodules`, or run `git submodule update --init`). The Rust hc
  also needs Intel GKL 0.9.1's PairHMM and Smith-Waterman kernels, the git
  submodule `third_party/gkl` (fetched the same way; local changes are diffs
  in `patches/gkl`).
- R's source, version **4.5.3**
  ([R-4.5.3.tar.gz](https://cran.r-project.org/src/base/R-4/R-4.5.3.tar.gz)):
  `make R_SOURCE=path/to/R-4.5.3.tar.gz` builds R's standalone math library
  from it (`scripts/build-rmath.sh`, C compiler only; or set `RMATH_PREFIX` to
  an existing build). scantk takes `dbinom()` from it so that its
  mutation-model p-values equal r-scantk's bit for bit. That library is
  GPL-2 or later: scantk's own code is BSD-3, but scantk binaries built with
  it fall under the GPL when distributed.

## Build

```bash
make
```

This compiles the Java tools with `javac` against the GATK jar and writes
`build/scantk-hc.jar`, compiles scantk's native PairHMM with `cc` into
`build/libscantkhc.dylib` (macOS) or `.so` (Linux), and builds the C tools
(`build/scantk-tools`) and the htslib plugin for CREV files
(`build/hfile_crev.bundle` on macOS, `.so` on Linux) against htslib. No other
downloads are needed. On macOS the C tools are built for the architecture of
that htslib, since the plugin must load into its samtools.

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
make test   # unit tests and CREV checks, about a minute
make e2e    # scantk hc on BAMs and on CREV files vs two GATK runs, on a bundled NA12878 slice, about a minute
```

CI runs both on Linux x86-64 and macOS Apple silicon; see `tests/README.md`.

## Usage

```bash
bin/scantk hc [-@ THREADS] [--java-options "-Xmx8g"] -R ref.fa -I cell.bam -I bulk.bam -L 22 -O out.vcf.gz [HaplotypeCaller arguments]

# -@ N (or --threads N): N threads in one process; the output is the same for any N. Without -Xmx
# in --java-options the heap is max(3 GB, 1 GB + 0.5 GB per thread); very deep CRAMs may need more.

# SCAN2's two calls (MAPQ 1 and 60) from one pass over the reads; each output
# is identical to a separate run at that threshold
bin/scantk hc -R ref.fa -I cell.bam -I bulk.bam -L 22 \
    --minimum-mapping-quality 1 -O mmq1.vcf.gz --mmq-output 60:mmq60.vcf.gz
bin/scantk version
```

## CREV files

A CREV file holds what SCAN2 needs from one cell, in one file: for QC,
small-variant detection and a rough copy-number profile. It is not meant to
replace the cell's BAM or CRAM for other analyses (structural variants, for
example). Format: a ZIP archive whose members are all stored uncompressed, so
programs read each member in place:

| Member | Holds |
|---|---|
| `manifest.json` | what the file holds and how it was made |
| `reads.cram`, `reads.cram.crai` | the reads, CRAM 3.1, and their index |

`scantk crev make` writes scheme **K**, lossless for SCAN2: it keeps every
read that HaplotypeCaller, the depth profile, the binned counts or the CIGAR
counts can use, every field unchanged, and drops unmapped, secondary, QC-fail,
duplicate and MAPQ-0 reads and every tag except `RG`.

`--scheme W0` and `--scheme W` keep the same reads and fields but store base
qualities in two levels, which makes the file several times smaller: a base
below Q18 becomes Q11 (Q2 if below Q10), any other becomes Q37
(`--strong-q`). Bases that differ from the reference keep their exact
quality, and in W so do inserted bases. HaplotypeCaller's output on W0/W
CREVs is close to, not identical to, its output on the BAM, so discovery
reads BAMs (or K CREVs). The depth profile, binned counts and CIGAR counts do
not look at base qualities and are identical from every scheme.

`scantk crev add FILE.crev NAME=PATH ...` adds members to a CREV (or
replaces one of the same name), for the results scantk stores alongside the
reads. One writer at a time: `FILE.crev.lock` marks an add in progress, and
new members go after the file's old end, so the file stays readable until the
add finishes. If an add is killed, `scantk crev recover FILE.crev` truncates
the file back and removes the lock.

```bash
bin/scantk crev make -@ 4 -T ref.fa -o cell.crev cell.bam
bin/scantk crev make -@ 4 --scheme W0 -T ref.fa -o cell.w0.crev cell.bam

# Java (scantk hc, scantk gatk): a crev: URI naming the reads member
bin/scantk hc -R ref.fa -I crev:/data/cell.crev!/reads.cram ...

# htslib (samtools): load scantk's plugin, and name the index explicitly
export HTS_PATH=$(bin/scantk crev htspath)
samtools view -T ref.fa "$(bin/scantk crev url cell.crev)" 22:1000000-1001000
```

htslib's CRAM decoder breaks one tie differently from its own encoder (and
from htsjdk): for mates that start at the same position but end apart, the
sign of TLEN can come back flipped. htsjdk, and so `scantk hc` and
`scantk gatk`, reads every field exactly; through samtools, TLEN of those
reads is the only difference. Nothing SCAN2 runs through htslib uses TLEN.

## License

See [LICENSE](LICENSE). The pipeline in [`scwga-pipeline/`](scwga-pipeline)
keeps SCAN2's own terms (its README: freely available for non-commercial use)
until its license is decided; the LICENSE file does not cover that directory.
