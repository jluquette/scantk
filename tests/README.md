# Tests

| Command | What it checks | Time |
|---|---|---|
| `make test` | unit tests (`java/hc/test`): the one-pass sample split against GATK's `splitBySample`, random-state save/restore, the read splitter; then `tests/crev/run.sh`: CREV files made from the bundled slice (with and without ZIP64 records) hold exactly the reads SCAN2 can use, read through htsjdk and through htslib's plugin; W0 and W CREVs hold the same reads with qualities rewritten as `tests/crev/expect_quals.py` computes them; and samtools depth, binned-count read selection and `scantk count-cigars` give the same results from K, W0 and W CREVs as from BAMs; and a CREV of a recalibrated copy of one slice, made with `--bqsr-table`, gives back its recalibrated qualities exactly when ApplyBQSR re-applies the stored table | about a minute |
| `make e2e` | `tests/e2e/run.sh`: on a bundled NA12878 slice, `scantk hc` on the BAMs and on CREV files, each against two `gatk HaplotypeCaller` runs (MAPQ 60 and 1), record for record | about a minute |
| `tests/pipeline/compare_runs.sh A B` | two runs of `scwga-pipeline`, output by output (R objects slot by slot, tables, VCF records) | minutes |
| `tests/exact/run.sh` | the exactness harness below, on large local data | up to an hour per set |

CI (`.github/workflows/ci.yml`) runs `make`, `make test` and `make e2e` on
Linux x86-64 and macOS Apple silicon for every pull request and push to main.
GATK is the reference on the machine running the test: on Linux it picks its
AVX PairHMM, on Apple silicon the Java one. The test data is described in
`tests/data/na12878/README.md`.


## Exactness harness (`tests/exact`)

`scantk hc` must produce exactly the variant records that GATK 4.7.0.0
HaplotypeCaller produces with the SCAN2 pipeline's arguments. The harness
checks this region by region:

```bash
cp tests/exact/env.local.example tests/exact/env.local   # edit the paths
source tests/exact/env.local
tests/exact/run.sh tests/exact/sets/hg38_call.conf   out/hg38call            # quick, MAPQ 60 and 1
tests/exact/run.sh -m 60 tests/exact/sets/hg38_panel.conf out/hg38panel      # makepanel uses MAPQ 60 only
tests/exact/run.sh -s full tests/exact/sets/lodato_b37.conf out/lodato       # 1 Mb regions
tests/exact/run.sh -1 tests/exact/sets/hg38_call.conf out/hg38call           # one pass for both thresholds
```

With `-1`, a single `scantk hc` run per region calls at every threshold
(`--minimum-mapping-quality <lowest> --mmq-output <other>:<path>`), and each
output is compared with its own separate GATK run.

For each region and mapping-quality threshold, both programs get the
arguments of the pipeline's `gatk_scatter` rule (`snakemake/snakefile.gatk4_joint`):
the BAMs through `--arguments_file` in the pipeline's order,
`--dont-use-soft-clipped-bases`, `--dbsnp`, `--minimum-mapping-quality`,
`--min-base-quality-score` (the pipeline default, 10),
`--emit-ref-confidence NONE`, `-L` and `-R`. `vcf_records_equal.py` then
compares the outputs: the `#CHROM` line and every record must match byte for
byte; `##` header lines may differ (they name the program and command line).

GATK baselines are cached in `OUTDIR/baseline`; delete them to re-record.
`gatk` on `PATH` must be 4.7.0.0. The harness exits 1 if any comparison fails.

`hg38_downsample` is the negative control for one-pass calling: a build in
which the engines share GATK's global random state (instead of each keeping
its own) gives different records on every region of this set.

| Set | Samples | Reference | Purpose |
|---|---|---|---|
| `hg38_call` | h25 (cell) + hunamp (bulk) | hg38, chr22 | the call_mutations step; the run behind r-scan2's hg38_tiny test data |
| `hg38_panel` | h24, h25 + hunamp | hg38, chr22 | the makepanel step (MAPQ 60) |
| `lodato_b37` | 12 samples (3 bulks, 9 MDA neurons), 3 brains | hs37d5, chr22 | a panel-sized joint call |
| `hg38_downsample` | h25 + hunamp, at most 3 reads per alignment start | hg38, chr22 | forces GATK's downsampler to draw random numbers; with `-1`, checks each engine keeps its own random state |

Quick mode uses two or three 200 kb regions per set. Full mode uses all 34
1 Mb analysis regions of the hg38 pipeline run for the hg38 sets, six 200 kb
regions for `lodato_b37` (12 samples are slow), and three 1 Mb regions for
`hg38_downsample`. Each set is sized to finish within about an hour with
GATK baselines cached; keep new sets within that.
