# Tests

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
```

For each region and mapping-quality threshold, both programs get the
arguments of the pipeline's `gatk_scatter` rule (`snakemake/snakefile.gatk4_joint`):
the BAMs through `--arguments_file` in the pipeline's order,
`--dont-use-soft-clipped-bases`, `--dbsnp`, `--minimum-mapping-quality`,
`--min-base-quality-score` (the pipeline default, 10),
`--emit-ref-confidence NONE`, `-L` and `-R`. `vcf_records_equal.py` then
compares the outputs: the `#CHROM` line and every record must match byte for
byte; `##` header lines may differ (they name the program and command line).

GATK baselines are cached in `OUTDIR/baseline`; delete them to re-record.
`gatk` on `PATH` must be 4.7.0.0.

| Set | Samples | Reference | Purpose |
|---|---|---|---|
| `hg38_call` | h25 (cell) + hunamp (bulk) | hg38, chr22 | the call_mutations step; the run behind r-scan2's hg38_tiny test data |
| `hg38_panel` | h24, h25 + hunamp | hg38, chr22 | the makepanel step (MAPQ 60) |
| `lodato_b37` | 12 samples (3 bulks, 9 MDA neurons), 3 brains | hs37d5, chr22 | a panel-sized joint call |

Quick mode uses three 200 kb regions per set; full mode uses 1 Mb regions
(for the hg38 sets, all 34 analysis regions of the pipeline run).
