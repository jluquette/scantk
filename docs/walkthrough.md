# scantk walkthrough: a three-step run by hand

Data: chr22:20-30 Mb from Lodato et al. 2015. hc runs once per sample with threads (`-@`); collate runs as
two 5 Mb regions so its parallel jobs show. The paths are those on HMS O2 for now; this file will become the
demo run users follow.

Samples (all CRAMs):
- **The run:** donor 4643, with bulk 4643_liver and cells 4643_neuron1..3.
- **Cross-sample panel:** donor 1465, with 1465_heart (its bulk) and 1465_neuron12.

The steps:
1. **Per sample:** `scantk hc -@ N` on the sample's CRAM (one process, N threads; the output is the same
   for any N), then `scantk pack` stores the GVCF and the reads in the sample's CREV.
   - A CREV is one file holding the reads (W qualities by default), the GVCFs and the evidence tables. It is
     the sample's long-term copy, for later runs' panels.
   - For the donor's bulk, `pack --is-bulk` also genotypes it.
   - Every CREV records its sample and donor (`meta/sample.json`). The bulk is given `--donor`; each cell
     takes its bulk's donor through `pack -b`. collate gives every sample its role from these.
2. **Collate:** `scantk collate region` per region, across the run's samples and the panel, then
   `scantk collate gather` per chromosome.
3. **Refine:** `scantk refine` per cell: every chromosome, then the genome-wide FDR, calls and burdens.
   The results go into the cell's CREV (`refine/` members); `scantk crev inspect` shows them.

The run's own samples are always read from their CRAMs, never from the binned (W) reads in their CREVs.
Panel samples are read from their CREVs.

## Setup

```bash
source ~/scan2.sh
scantk preset activate hs37d5          # ref, dbsnp, eagle, chunks (trace=yes prints each command; --no-trace)
W=/n/data1/hms/dbmi/park/jluquette/claude/scantk/scan2/runs/walkthrough_chr22_v5
C=/n/data1/hms/dbmi/park/jluquette/claude/scantk/scan2/data/lodato2015_chr22/hs37d5
L=22:20000001-30000000
R1=22:20000001-25000000
R2=22:25000001-30000000
CELLS="4643_neuron1 4643_neuron2 4643_neuron3"
mkdir -p $W && cd $W && mkdir -p bulk hc crev collate refine
```

On O2, until the rust-hc branch is merged: the `scantk` on PATH (scantk-ireads) runs the Java hc. To
use the Rust hc, run each `scantk hc` below as `$HC hc` (every other command stays `scantk`):

```bash
HC=/n/data1/hms/dbmi/park/jluquette/claude/scantk/scan2/src/scantk-rusthc/bin/scantk
```

Below, `&` runs a command in the background and `wait` waits for all of them. `hc -@ 4` uses 4 threads.

`scantk hc` runs without a JVM (build/scantk-hc-rs, built by `make` on Linux x86_64 with cargo; same
output as the Java hc, which runs where it is not built or with `SCANTK_RUST_HC=0`). It needs about 0.5 GB
of memory with one thread and about 3 GB with 32 on a whole chromosome; `--java-options` is accepted and
ignored.

## 1. Bulks: hc, then pack --is-bulk

`pack --is-bulk` stores the GVCF in the bulk's CREV (`hc/22.g.vcf.gz`; GVCF pieces given as several `-g`
are joined). While it reads the CRAM, it also runs GenotypeGVCFs on that GVCF and stores three
members:
- `bulk/22.genotyped.vcf.gz`, used by collate gather;
- `bulk/22.forced.vcf.gz`, the sites each cell's `hc --bulk` forces;
- `bulk/22.interval.txt`.

1465's bulk is needed too, because its neuron's hc and pack take it as `--bulk`.

Each bulk gets a donor ID. A study prefix keeps IDs from different studies apart.

```bash
for b in 4643_liver 1465_heart; do
    scantk hc -@ 4 -I $C/$b.chr22.cram -L $L -O hc/$b.22.g.vcf.gz > hc/$b.22.log 2>&1 &
done; wait
for b in 4643_liver 1465_heart; do
    scantk pack --is-bulk --donor lodato2015:${b%_*} -@ 2 -g hc/$b.22.g.vcf.gz \
        -o bulk/$b.crev $C/$b.chr22.cram > bulk/$b.pack.log 2>&1 &
done; wait
scantk crev info bulk/4643_liver.crev    # donor lodato2015:4643, bulk; scheme W; hc/22.g.vcf.gz; bulk/ genotyped, forced, interval
```

## 2. Step 1, per cell: hc (with the donor's bulk), then pack

```bash
for c in $CELLS; do
    scantk hc -@ 4 -I $C/$c.chr22.cram --bulk bulk/4643_liver.crev -L $L -O hc/$c.22.g.vcf.gz > hc/$c.22.log 2>&1 &
done
# the panel neuron: the same recipe, with ITS OWN donor's bulk
scantk hc -@ 4 -I $C/1465_neuron12.chr22.cram --bulk bulk/1465_heart.crev -L $L -O hc/1465_neuron12.22.g.vcf.gz > hc/1465_neuron12.22.log 2>&1 &
wait
for c in $CELLS; do
    scantk pack -@ 2 -b bulk/4643_liver.crev -g hc/$c.22.g.vcf.gz \
        -o crev/$c.crev $C/$c.chr22.cram > crev/$c.pack.log 2>&1 &
done
scantk pack -@ 2 -b bulk/1465_heart.crev -g hc/1465_neuron12.22.g.vcf.gz \
    -o crev/1465_neuron12.crev $C/1465_neuron12.chr22.cram > crev/1465_neuron12.pack.log 2>&1 &
wait
```

Each cell's CREV now records its bulk's donor: lodato2015:4643 for the 4643 neurons, lodato2015:1465 for
1465_neuron12. If a donor ID is wrong, change it with `scantk crev set FILE.crev donor=ID`.

The 1465_heart CREV from step 1 is already a packed sample. It serves as a panel sample as it is.

## 3. Step 2: collate, one job per region, then gather

collate takes every sample's role from its CREV:
- `--bulk 4643_liver` names the run's bulk. Its donor, lodato2015:4643, is the run's donor.
- The run's donor's other samples are the run's cells.
- Every other donor's samples are panel samples, bulks included.
- A run cell must have been packed against the run's bulk (`pack -b`). Otherwise collate stops: its donor
  ID is probably wrong.

Each sample is `--sample CREV`, or `--sample CREV,READS` to read the reads from READS instead of the CREV.
Use absolute paths.
- The run's bulk and cells give their CRAM; collate refuses their W reads.
- Panel samples give only their CREV.
- For many samples, or paths with commas, use `--samples-file FILE` (lines `CREV` or `CREV<TAB>READS`).

```bash
S="--sample $W/bulk/4643_liver.crev,$C/4643_liver.chr22.cram"
for c in $CELLS; do S="$S --sample $W/crev/$c.crev,$C/$c.chr22.cram"; done
S="$S --sample $W/bulk/1465_heart.crev --sample $W/crev/1465_neuron12.crev"
scantk collate region -@ 2 -r $R1 -o collate/22.part1.collate --bulk 4643_liver $S > collate/22.part1.log 2>&1 &
scantk collate region -@ 2 -r $R2 -o collate/22.part2.collate --bulk 4643_liver $S > collate/22.part2.log 2>&1 &
wait
scantk collate view --manifest collate/22.part1.collate        # each sample's role, donor and kind (bulk/cell)
scantk collate view --sample 1465_neuron12 collate/22.part1.collate | head
scantk collate gather -o collate/22.json collate/22.part1.collate collate/22.part2.collate
```

To see the refusal, drop `,$C/...cram` from a 4643 cell. collate then says that cell's reads are in a W
CREV, which only panel samples may use.

What the panel role does:
- Panel samples' GVCFs and evidence go to the reassembly step, and their reads assemble there.
- They are counted at every catalog site, so the panel columns (other donors with alt reads) can be built.
- They never add a catalog allele of their own, and they are not in the sharing test, the 1-read filter or the
  SNV quality gate.
- They are never refined or called.
- The manifest records each one's kind: 1465_heart is a bulk (it has `bulk/` members), 1465_neuron12 a cell.

collate also warns when donor IDs look wrong:
- a panel sample packed against the run's bulk;
- one donor ID whose samples are tied to two different bulks (two individuals sharing an ID, or a donor
  with two bulks).

A second bulk of the run's donor is treated as a cell for now.

## 4. Step 3: refine (the run's cells only)

One `scantk refine` per cell does every chromosome of the collate run (several at once, sharing the
`-@` threads) and then the genome-wide step (FDR, calls, burdens; r-scantk's functions in R). It writes
nothing but the cell's CREV: the `refine/` members, replacing an earlier refine's. The preset gives
`--ref` (needed with `--amp MDA`, for the MDA indel artifact test).

```bash
F="--snv-min-sc-alt 2 --snv-min-sc-dp 6 --snv-min-bulk-dp 11 --snv-max-bulk-alt 0 --indel-min-sc-alt 2 --indel-min-sc-dp 10 --indel-min-bulk-dp 11 --indel-max-bulk-alt 0"
for c in $CELLS; do
    scantk refine --collate collate --crev crev/$c.crev --genome hs37d5 --amp MDA -@ 4 $F > refine/$c.log 2>&1 &
done; wait
```

On a terminal, refine draws a progress display (overall, and one bar per running chromosome);
redirected, it prints a line per chromosome and a status line a minute. The results:

```bash
scantk crev inspect crev/4643_neuron1.crev            # the run, summary and burden tables, calls per type
scantk crev inspect crev/4643_neuron1.crev calls      # summary|burden|calls|fits|manifest|members
scantk crev cat crev/4643_neuron1.crev refine/calls.tsv > 4643_neuron1.calls.tsv
scantk crev cat -z crev/4643_neuron1.crev refine/22.score.tsv.gz | head
```

In R, the r-scantk package reads the same members straight from the CREV:

```r
library(scantk)
r <- crev_refine("crev/4643_neuron1.crev")       # list: manifest, calls, burden, summary, objects
r$burden
score22 <- crev_read("crev/4643_neuron1.crev", "refine/22.score.tsv.gz")   # any member; see crev_members()
```

Run time depends strongly on the CPU: on O2, refine takes about twice the CPU time on the 2016
Broadwell nodes (compute-h-17-*) as on current ones, with identical results. Compare timings on one
node type.

**Gap:** the panel does not filter these calls yet.
- refine's csf.test takes `--panel PANEL.tab.gz`. Today that table comes from a side route: collate →
  VCF → classic `make_panel.R`.
- A native panel table built from the gathered collate files is not wired in. scan2/tools/collate_inttab.py
  already computes the needed columns (unique.donors, unique.cells, max.out).
