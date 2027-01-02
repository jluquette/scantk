# scantk hc development log

Decisions made while developing `scantk hc`, especially ones taken without
waiting for review. Each entry: the question, options, the choice and why, and
how to undo it.

## 2026-12-17

**Full exactness sets must finish within about an hour.** The first Lodato full
set (three 1 Mb regions, 12 samples) needed ~2.5 h per one-pass region. Replaced
with six 200 kb regions (the three quick regions plus 25.0, 35.0, 45.0 Mb).
Undo: edit `REGIONS_FULL` in `tests/exact/sets/lodato_b37.conf`.

**Forced-downsampling set as a permanent negative control.** With SCAN2's
settings the downsampler rarely draws random numbers, so the normal sets don't
exercise per-engine random state. `hg38_downsample` sets
`--max-reads-per-alignment-start 3`; a build that shares random state between
engines fails all of its comparisons.

**No idle-machine timing for S3.** One pass over the reads is expected to cost
about the same as two separate runs (input decoding is a small share);
measured timing is deferred to S5.

**Separate worktree per stage while tests run.** Building S4 in the S3
checkout replaced `build/scantk-hc.jar` under the running S3 full checks for
about a minute (02:53:50–02:54:43). S4 now builds in its own git worktree
(`scantk-s4`). The two S3 one-pass jobs that started in that window
(hg38_call chr22:29000001-30000000, lodato_b37 22:20000001-20200000) were rerun
with the S3 jar: identical at both thresholds (1,572/1,613 and 747/780
records), so every S3 result comes from the S3 build alone.

**Profile of `scantk hc` (S3 code, MAPQ 60, Java PairHMM).** Share of CPU
samples (JFR); `s4prof/stages.py` assigns each sample to a stage, counting
everything under `isActive` as activity detection:

| Stage | Lodato, 12 samples, 200 kb | hg38, 2 samples, 1 Mb |
|---|---|---|
| PairHMM read likelihoods | 65.2% | 41.8% |
| assembly | 12.8% | 22.7% |
| isActive: per-sample pileup split | 11.5% | 10.5% |
| isActive: its own genotyping (AF/QUAL per locus) | 3.6% | 9.5% |
| output QUAL/AF, PL, marginalization, annotations | 1.3% | 2.9% |
| everything else (I/O, locus iteration, trimming, realignment) | 5.6% | 12.6% |

So skipping output QUAL/PL/annotations in favour of DP/AD cutoffs would save
1–3%: not worth giving up exactness for. AD itself
needs assembly and PairHMM, which are most of the time.

**S4: one-pass per-sample pileup split (exact).** Activity detection called
GATK's `ReadPileup.splitBySample`, which filters the whole pileup once per
sample (~11% of CPU, even with 2 samples). `SampleSplitEvaluator` rewraps
each locus's pileup as a `SampleSplitPileup`, whose `splitBySample` looks up
each read's sample once and builds the same map: samples collected into a
HashSet in pileup order, a HashMap filled in that set's order, each sample's
elements in pileup order, and the same `ReadMissingReadGroup` error. No GATK
internals patched; only a public method overridden. Full harness 120/120
identical (run with all four sets at once on a loaded machine: 75 min; one set
at a time fits within the hour). Speedup is measured in S5 on an idle machine.
Undo: pass `b.engine` instead of `new SampleSplitEvaluator(b.engine)` in
`ScantkHC.traverse`.

**S5 timing (idle machine, one run each, seconds; outputs all identical).**

| | GATK MAPQ 60 + MAPQ 1 | S3 one pass | S4 one pass |
|---|---|---|---|
| hg38 chr22:20.0–21.0 Mb, 2 samples | 82 + 93 = 175 | 166 (−5%) | 152 (−13%) |
| Lodato 22:20.0–20.2 Mb, 12 samples | 168 + 187 = 355 | 346 (−3%) | 336 (−5%) |

An S4 profile of the Lodato region puts the split at 2.0% of CPU samples (was
11.5%). The wall-time gain over S3 on Lodato (3%) is below that difference;
the S3 Lodato profile ran on a heavily loaded machine, which may have inflated
the split's share, and each timing is a single run. The remaining split cost
is mostly the HashSet of sample names and the read-group lookup per read;
not worth more work now. The big costs are PairHMM and assembly, which only
the non-exact phase (MAPQ 1 reads at PairHMM only) can cut.

**S5 repeats (three runs each of S3 and S4, same machine, sequential).**

| Region | GATK MAPQ 60 + 1 (1 run) | S3 mean (range) | S4 mean (range) | S4 vs S3 |
|---|---|---|---|---|
| hg38, 1 Mb, 2 samples | 175 s | 168 s (162–175) | 158 s (152–165) | −6% |
| Lodato, 200 kb, 12 samples | 355 s | 372 s (346–392) | 343 s (329–363) | −8% |

S4 was faster than S3 in all six paired runs. Run-to-run spread is about ±6%
and later runs were slower (possibly thermal), so one pass vs GATK's two runs
is "about the same", as expected. All outputs identical.

**CI before S7 (Joe, 2026-12-17).** GitHub Actions on Linux x86-64 and macOS
Apple silicon: build, unit tests (`make test`), and an end-to-end check
(`make e2e`) kept under 2 minutes at Joe's request: a 25 kb NA12878 window
(b37 22:25,300,001-25,325,000; bulk, PTA C1, MDA C1 from Gonzalez-Pena 2021),
68 records at MAPQ 60 and 73 at MAPQ 1 with 25 indels; 32 s on the M3 Pro with
all three runs at once. The reference is GATK on the machine running the test
(Joe's definition of exact), so no baselines are stored. The reference slice
keeps contig 22 at full length with N outside a 45 kb window; GATK calls
identically on the slices and the full files. Each unit test was checked to
fail on a deliberately broken copy of the code it tests.

## S7: native PairHMM, exact phase (2026-12-17)

**Design.** `NativePairHMM` extends GATK's `LoglessPairHMM` and replaces only
`computeLog10Likelihoods`. Java keeps everything outside the grid, using GATK's
own code: transition probabilities, match/mismatch priors (with the tristate
correction), the initial deletion row and the final log10 (so `Math.log10` is
the same JVM's). C (`java/hc/native/pairhmm.c`, JNI) fills the grid and returns
each haplotype's final sum, with the same operations in the same order;
compiled with `-ffp-contract=off` and no fast-math, so no fused multiply-add.
On arm64 it computes 4 haplotypes at once (two float64x2 streams, so the serial
deletion chain along a row does not stall the vector unit); elsewhere a scalar
loop. It is swapped in by reflection (`PairHMMLikelihoodCalculationEngine.pairHMM`)
only when GATK itself chose `LoglessPairHMM`: on machines where GATK uses its
AVX PairHMM, scantk keeps it, so scantk always matches GATK on the machine it
runs on. `-Dscantk.pairhmm=gatk` turns it off.

**Rosetta (decision, logged while Joe reviewed PR 6).** The conda environment
used for all earlier runs (`env-scan2orig`) is `osx-64`: its Java, `make` and
`samtools` run under Rosetta. Earlier exactness results stand (GATK and scantk
always shared the JVM), but earlier timings are Rosetta timings. With Joe's
permission (2026-12-17) I installed conda-forge openjdk 17.0.21.1
(`h76c2db1_18`, osx-arm64; the same Zulu build) in `env-jdk-arm`. S7 is
measured on it, with GATK re-run on it as the reference; GATK on x86 and arm64
Java is compared too, since `Math` intrinsics may round differently.

**Unit test** (`native-pairhmm`, about 4 s on arm64): 3,000 random calls through
`computeLog10Likelihoods`, `NativePairHMM` vs `LoglessPairHMM`: 89,435
likelihoods with identical bits, among them 4,142 zero sums (log10 = -inf,
which GATK accepts) and 133 subnormal sums; also scalar vs vector C on every
call. Checked to fail on a build with fused multiply-add (a last-digit
difference at trial 30) and on an arm64 build without NEON.

**End-to-end** on arm64: identical 68 and 73 records; scantk 8 s, GATK 7 + 13 s.

**Quick harness on arm64** (all four sets, one pass, GATK re-run on the same
arm64 Java as the reference): 22/22 identical (hg38call 6, hg38panel 6,
hg38ds 4, lodato 6). Rough times with the four sets running at once: Lodato
regions 94/149/227 s for scantk against 325/516/927 s for GATK's two runs.

**S7 timing and memory (idle machine, 2026-12-17).** Same regions and settings
as S5 (`-Xmx4g`, one GC thread). Seconds; GATK is MAPQ 60 + MAPQ 1 (two
runs); scantk is one pass, 3 runs each (mean, range). Peak RSS from
`/usr/bin/time -l`; live heap = largest heap occupancy after a GC (GC log).

| Region | GATK, Rosetta Java | GATK, arm64 Java | scantk S4, arm64 | scantk S7 (NEON), arm64 |
|---|---|---|---|---|
| hg38 1 Mb (2 samples) | 83 + 95 = 178 | 51 + 59 = 110 | 104 (98-110) | **61** (61-61) |
| Lodato 200 kb (12 samples) | 184 + 203 = 387 | 111 + 124 = 235 | 217 (202-243) | **89** (88-89) |

- S7 vs GATK on the same arm64 Java: 1.8x (hg38), 2.65x (Lodato); vs the
  Rosetta GATK used so far: 2.9x and 4.4x. NEON alone (S7 vs S4): 1.7x, 2.45x,
  as expected from PairHMM's share of the profile (42%, 65%).
- arm64 Java alone makes GATK 1.6x faster than under Rosetta, and GATK's calls
  were identical on the two Javas on both regions.
- Memory: live heap is small: GATK 75-88 MB (hg38) and 145-158 MB (Lodato) per
  run; scantk's one pass 107-113 MB on both (one engine per threshold). Peak
  RSS was 0.7-1.25 GB for every program, mostly heap the JVM grew into under
  -Xmx4g rather than needed; S7 does not change memory use. Next: the smallest
  -Xmx with identical output.
- All 24 scantk outputs identical to GATK on the arm64 Java.

## C1: CREV files and the pipeline (2026-12-17)

Joe's decisions: C1 is the pipeline integration (absorbing S6), a parallel
path through the SCAN2 pipeline using `scantk hc` and CREV files, identical
to the GATK path. The pipeline moves into this repository as
`scwga-pipeline/` (git subtree of parklab/SCAN2 f0c8f3f, history kept).
dbSNP must be bgzipped and tabixed. Discovery (`scantk hc`) reads the full
BAMs in production; `--hc-input crev` exists to test that a K CREV loses
nothing. Depth, binned counts and CIGAR counts read CREVs, and must stay
exact for W/W0 CREVs later or they go back to BAMs.

Decisions made while building it:

- **Format.** A stored (uncompressed) ZIP: `manifest.json`, `reads.cram`
  (CRAM 3.1), `reads.cram.crai`. Stored members can be read in place with
  pread, no extraction. ZIP64 records are written when needed;
  `SCANTK_CREV_FORCE_ZIP64=1` forces them so tests exercise that path on
  small files. The zip is assembled by copying the finished CRAM into it
  (temp file + copy); writing the CRAM straight into the zip would save one
  pass of I/O, left for later.
- **Scheme K** keeps names and soft clips (both can change HC output) and
  supplementary reads; it drops unmapped, secondary, QC-fail, duplicate and
  MAPQ-0 reads and all tags but RG. No SCAN2 step can see the dropped reads.
- **htslib reading.** An hFILE plugin for `crev:PATH!/MEMBER` URLs
  (`build/hfile_crev.bundle`/`.so`, loaded through HTS_PATH; scantk's own C
  tools also register it directly). htslib's `cram_index_load` only looks
  for a local index file or downloads remote ones, so the URL names the index
  member with `##idx##` (`scantk crev url`).
- **Java reading.** A read-only NIO filesystem provider for `crev:` URIs;
  htsjdk finds `reads.cram.crai` as the sibling path. `scantk gatk TOOL`
  runs any GATK tool with it on the class path.
- **MD/NM.** htslib adds MD and NM tags when decoding CRAM; comparisons use
  `--input-fmt-option decode_md=0`. htsjdk does not add them.
- **TLEN.** htslib's CRAM decoder breaks one tie differently from its
  encoder: for mates starting at the same position but ending apart, the
  encoder makes the READ1 mate positive and the decoder (cram_decode.c) may
  give the sign to the other. Such pairs are stored "attached" (TLEN
  recomputed, not stored), so samtools reading the CREV shows a flipped TLEN
  sign for them: 20 reads in the PTA slice, 240 in the MDA slice, nothing
  else different. htsjdk's `computeInsertSize` uses the READ1 tie rule and
  returns every field exactly, so `scantk hc` and GATK see the original
  reads. Nothing SCAN2 runs through htslib (samtools depth, binned counts,
  count-cigars) reads TLEN. `tests/crev/run.sh` checks htsjdk for exact
  equality and htslib for equality except exactly that. A plain CRAM written by `samtools view -C`
  from the PTA slice flips the same 20 signs, so this is htslib's CRAM
  round trip, not the CREV; a report to htslib needs Joe's approval.
- **count_cigars.py** was ported to C (`scantk count-cigars`) because pysam
  bundles its own htslib built without plugins, so it cannot read CREVs.
  Output identical to the script's on all test data.
- **Plugin registration.** htslib ignores a scheme registered before its
  scheme table exists (it warned "Couldn't register scheme handler").
  `crev_register` now calls `hfile_has_plugin` first so the table (and any
  HTS_PATH plugins) are loaded.
- **Eagle on hs37d5** works now (commit "Allow Eagle2 phasing on hs37d5");
  a genome-aware option and README notes for the b37 panel remain to do.

Checks: `tests/crev/run.sh` (ZIP structure, reads via htsjdk and htslib,
samtools depth, binned-count read selection, count-cigars, with and without
ZIP64) passes; `make e2e` now also runs `scantk hc` on CREVs (one ZIP64):
68 and 73 records identical to GATK.

## W0 and W CREV schemes (2026-12-17)

Joe's requirement: depth, binned counts and CIGAR counts must come from the
CREV exactly, even with W0/W qualities, or those steps keep reading BAMs.

- **Definitions** are the ones the accuracy tests used (`pena/trim2.py`):
  same reads and fields as K; a base below Q10 becomes Q2, below Q18 Q11,
  else the strong value (`--strong-q`, default 37, NovaSeq's top bin).
  Bases that differ from the reference keep their exact quality (the test
  script kept them exactly with `--exact-mm`; that is what scantk does), and
  W also keeps inserted bases exact. Q11/Q2 keep HaplotypeCaller's
  `--min-base-quality-score 10` and its Q18 floor behaving as before.
- **Mismatches** are found against the reference given with `-T`, one
  contig loaded at a time (input is coordinate-sorted), not from MD tags,
  which BAMs may lack and K drops.
- **Why the three readers stay exact:** none of them reads base qualities.
  The pipeline's `samtools depth` has no `-q` (minimum base quality 0); the
  binned-count selection filters on flags and MAPQ; count_cigars.py on MAPQ
  and flags. W0/W change nothing else.
- **Pipeline:** `--crev-scheme K|W0|W` (default K). `--hc-input crev`
  requires K, since HaplotypeCaller's output depends on qualities.
- **Tests:** `tests/crev/run.sh` builds W0 and W CREVs of the three slice
  BAMs. Their reads, through htsjdk, must equal the K reads with qualities
  rewritten by `tests/crev/expect_quals.py` (pure Python from the SAM text
  and the reference, written apart from the C code); depth, binned counts
  and CIGAR counts from W0/W must equal the BAMs'. On the slice every read's
  qualities changed and W differs from W0 in 130-160 reads per cell, so the
  check is not trivially passing.
- **Pipeline check:** Lodato 1465 chr22:20-30 Mb, `call_mutations` with
  `--crev --crev-scheme W0` (HC on the BAMs): 33 of 33 outputs identical to
  the GATK run, as with K. `compare_rda.R` now compares named lists key by
  key, and `compare_runs.sh` also skips `create_date`, `scripts` and
  `resources` (when and from which checkout the run started).
- **Sizes, whole chr22 (MB), BAM / K / W0 / W:** Gonzalez-Pena PTA C1
  408/166/46.3/46.5; MDA C1 201/48.1/28.6/28.7; bulk 412/154/36.7/36.9;
  Lodato 1465_neuron8 1396/366/47.6/47.8; 1465_heart 1844/488/58.1/58.3.
  W0 is 12-59% of K and 3-14% of the BAM; W costs about 0.5% more; 0.2-0.6%
  of bases keep an exact quality. All five BAMs hold recalibrated
  full-range qualities, which K stores badly; raw NovaSeq 4-bin data would
  give a smaller K and a less extreme ratio (not measured). `crev make`: at
  most 66 s on one thread, peak RSS 0.65-1.4 GB; W0/W hold one reference
  contig in memory (about 250 MB for chr1).
- **Known limit:** W0/W bin QUAL as stored. In a recalibrated BAM that is
  the recalibrated quality, not the tested design (bin the original `OQ`
  and store the recalibration table, re-applied on reading). That is the
  next branch (`crev make --bqsr-table`, approved 2026-12-17). Depth,
  binned counts and CIGAR counts are exact either way.

## E1: joint activity from single-sample runs (2026-12-17)

**Question.** Within one SCAN2 run, can each cell's part of joint active-region
detection be computed once, alone, and combined later with output identical to
joint calling (`gatk4_joint`, i.e. `scantk hc` joint)?

**How isActive works (GATK 4.7.0.0).** At each position, for each sample alone:
reference-versus-any log10 likelihoods from that sample's pileup, plus soft-clip
observations (alt elements next to a soft clip). The samples are then combined as
a fake two-allele site by the activity genotyper; activity = qualToProb(QUAL).
The combination uses the likelihoods as integer PLs (GenotypeBuilder.PL), and
the soft-clip running average is fed sample by sample in split order.

**The one cross-sample coupling** is downsampling: `--max-reads-per-alignment-start`
(default 50) caps reads per start position across all samples together, with
random draws in read order. Single-sample dumps are made without downsampling;
the joint step recomputes a sample-position from its pileup wherever the joint
pileup differs (checked by depth and an order-sensitive pileup hash).

**Code (branch `e1-activity`, experimental options of `scantk hc`).**
`--activity-dump PREFIX` (single-sample run), `--activity-replay PREFIX` (one
per sample), `--activity-verify`, `--region-log PREFIX`; `ActivityEvaluator`
rebuilds isActive from per-sample parts with GATK's own objects.

**Test.** Gonzalez-Pena NA12878, b37 22:30,000,001-31,000,000, pipeline HC
arguments (MAPQ 1 and 60 in one run). Two within-run sets: bulk + 10 PTA cells,
bulk + 10 MDA cells.

| | PTA mmq1 | PTA mmq60 | MDA mmq1 | MDA mmq60 |
|---|---|---|---|---|
| VCF records, replay vs joint | 2,585 identical | 2,363 identical | 2,297 identical | 2,003 identical |
| Regions (active), replay vs joint | 7,481 (4,653) identical | 7,539 (4,626) identical | 7,601 (4,642) identical | 8,021 (3,714) identical |
| Sample-positions taken from dumps | 98.3% | 98.9% | 99.7% | 100% |
| Recomputed (joint downsampling changed the pileup) | 182,604 | 116,727 | 22,812 | 0 |
| Dump likelihoods differing from joint, same pileup | 0 | 0 | 0 | 0 |

Only the `##scantkCommandLine` header line differs. With `--activity-verify`,
the rebuilt activity equals the engine's at every position (0 differences).

**Size of the per-cell activity file** (3 integer PLs per covered position, plus
rare soft-clip observations): 2.0-2.5 MB per Mb per MAPQ threshold as gzipped
varints; 1.3-1.5 MB with columnar xz. Genome-wide about 4 GB per cell per
threshold. MAPQ 1 and 60 streams are identical at only 21% (PTA C1) and 55%
(bulk) of positions.

**Timing.** Single-sample runs 1.1 min each; joint over 11 samples 36.8 min
(PTA) and 17.3 min (MDA) for this 1 Mb.

## E2: exact joint step from K CREVs and per-cell activity files (2026-12-17)

**Design.** `scantk hc --activity-regions --activity-replay PREFIX...` replaces
GATK's AssemblyRegionIterator with `FileActivityRegionIterator`: activity at
every interval position from the per-cell PL files (no pileups), GATK's
BandPassActivityProfile and region rules, reads given to regions exactly as
GATK does. Cross-cell downsampling (50 reads per start) is handled by
`OverflowTracker` ahead of the downsampler: at a start with more than 50 reads,
each sample with reads there is stale over their span, and its pileup column is
rebuilt from the downsampled reads with AlignmentStateMachine (LIBS's per-read
logic). Reads are pulled exactly as far as LIBS would have pulled them when
each region is called (next covered position plus one look-ahead read), because
the downsampler and QD jitter share GATK's random generator. Per-cell pass:
`--activity-dump --activity-only --max-reads-per-alignment-start 0`.

**Test** (b37 22:30,000,001-30,250,000, Gonzalez-Pena; per-cell dumps from
BAMs, joint from K CREVs; baseline = joint `scantk hc` from BAMs).

| | PTA (bulk + 10) | MDA (bulk + 10) |
|---|---|---|
| Records mmq1 / mmq60 | 656 / 591, identical to a baseline run | 558 / 508, identical |
| Regions | identical | identical |
| Sample-positions rebuilt (stale) | 1.5% / 1.1% | 0.06% / 0 |
| Wall, baseline vs E2 | 509 s vs 497 s | 237 s vs 229 s |
| Peak RSS, baseline vs E2 | 1.27 vs 1.37 GB | 1.24 vs 1.24 GB |
| Max heap after GC | 728 vs 803 MB | 632 vs 547 MB |

Per-cell activity pass: 12 s wall per cell (about 3 s CPU, the rest JVM
start), peak RSS 0.49 GB; files 0.5 MB per threshold per cell for 250 kb.
K CREVs (whole chr22): 23 s per sample, peak 600 MB.

**Profile, PTA baseline (JFR, `e2/tools/prof.py`):** assembly 62.5% of CPU,
realignment to best haplotype 11.3%, activity 12.9% (split 5.8%, combine 7.0%),
PairHMM 5.5% (native), locus iteration 2.6%. E2 removes the split and locus
iteration; its activity cost is the combine (6.0% PTA, 10.9% MDA). Sampled
allocation about 280 GB per PTA run: assembly 53%, PairHMM 24%, realignment 11%.

**Correction: not nondeterminism; K CREVs change the multi-sample merge order.**
An earlier version of this entry blamed JFR. Grouped by input, every run is
repeatable: all K-CREV runs (baseline and E2) give one output, and all BAM runs
(scantk hc and stock GATK, with or without JFR) give another, the GATK one.
Checks: 12 in-place re-calls of the site's region with shifted identity hashes
(`--debug-region`) never changed; forced C1-only and C2-only JIT changed nothing.

Cause: htsjdk's MergingSamRecordIterator merges the 11 inputs with
SAMRecordCoordinateComparator (start, then strand, name, flags, MAPQ, mate,
TLEN), but each BAM's order at tied starts does not follow that comparator. The
merged order therefore depends on every record in each file. The K CREV drops
duplicates and MAPQ-0 reads (GATK filters them only after the merge), so the
merged order at tied starts changes: 31 swaps among 2,435 reads at 22:30159500-30160300.
The 50-per-start downsampler keeps reads by input order, so different reads are
kept: one read of DP and rank sums at 22:30159867 and 22:30212194. Merging BAMs
filtered with `samtools view -F 1024 -q 1` reproduces the CREV order exactly.
Every kept record decodes identical to the BAM except the dropped NH tag.

Size of the dropped reads on chr22: 4.2% of records (bulk), 25.5-29.5% (PTA),
11.6% (MDA). Kept as ghost records (name, flag, position, MAPQ, CIGAR, mate
fields, TLEN, RG; no SEQ/QUAL/other tags): 7.2 MB for PTA C1 against its 166 MB
CREV (+4.3%). Fix not yet chosen.

## Ghost records in CREVs; E2 exact from K CREVs (2026-12-17)

Joe chose ghost records. `crev make` now keeps the reads SCAN2 never uses
(unmapped with a position, secondary, QC fail, duplicate, MAPQ 0) as ghosts:
name, flags, position, MAPQ, CIGAR, mate fields, TLEN and RG; SEQ and QUAL `*`.
Reads without a position are still dropped. Manifest `format_version` 2, with
`reads.ghosts` and `reads.ghosts_kept`. Ghosts stay optional (Joe: keep them
while exact output is the goal; after many approximations they may stop being
worth it): `crev make --no-ghosts`, `scan2 --crev-no-ghosts` (warns with
`--hc-input crev`). Depth, binned counts and count-cigars already exclude every
ghost by flag or MAPQ.

Size on the 21 chr22 CREVs: +0.8% bulk, +3.9-9.7% PTA, +3.9-9.2% MDA, +5.2%
in all (interleaved ghosts compress worse than the 4.3% a separate file of them
suggested for PTA C1).

Checks: tests/crev/run.sh adds a merged-order check (the three test samples
read at once through htsjdk equal the BAMs' records, ghosts included, in order).
11-sample merge at 22:30159500-30160300: 0 of 2,435 reads out of order (31
before). E2 on 22:30,000,001-30,250,000 from ghost CREVs, against scantk hc on
the BAMs: PTA 656/591 records and MDA 558/508, identical at both thresholds,
regions identical; PTA mmq60 also equals stock GATK.

`scantk crev info [--json] FILE` prints the manifest, readable by default.

## E3: joint step from W CREVs (2026-12-17)

Principle (Joe): K CREVs exist only in the per-cell step; the joint step works
from long-term storage (W CREVs) plus per-cell sidecars. E3 measures what W
qualities cost at the joint step and whether assembly survives them.

GATK 4.7 assembly uses base qualities only through Q >= 10 cuts (k-mer filter
`qual >= minBaseQualityToUseInAssembly`; tail clipping at minBaseQualityScore - 1),
which W/W0 levels (2 / 11 / strong) preserve. New: the region log records each
region's haplotype count and an order-independent fingerprint (taken in NativePairHMM).

Bulk + 10 PTA, 22:30,000,001-30,250,000, against exact (K CREVs; identical to the
earlier BAM run). Chr22 CREVs for the set: K 2,518 MB, W0 695 MB, W 698 MB.
`s` = regions from the per-cell activity sidecar (made from K).

| | W0 / W | W0s / Ws |
|---|---|---|
| Region bounds same, mmq60 / mmq1 | 84.7% / 57.0% | 99.9% / 99.6% |
| Same-bounds active regions with identical haplotype sets | 100% (727 / 490) | 100% (881 / 966) |
| Records lost+gained, mmq60 / mmq1 | 1 / 10 | 1 / 1 |
| Records with a GT change, mmq60 / mmq1 | 2.9% / 4.2% | 2.9% / 2.6% |
| Cell genotypes changed, mmq60 / mmq1 | 18 / 31 of ~7,000 | 18 / 18 |
| Per-cell AD unchanged / off by 1 / 2-5 / >5 (mmq60, Ws) | | 97.5% / 2.2% / 0.3% / 0 |

W and W0 give the same results (W's exact insertion qualities buy nothing here).
Changed genotypes are borderline calls: 35 of 36 in single cells, exact GQ
mostly <= 6 (e.g. 1/1 vs 0/1 at AD 1,11 with AD unchanged). INFO annotations
change at nearly every record (BaseQRankSum etc.), QUAL at ~43% (95th pct |dQUAL| ~25).
Wall time and RSS about equal to exact (490-530 s, 1.2-1.35 GB).

Conclusions: assembly is exact from W reads; regions are (nearly) exact with the
activity sidecar (the few differences: stale positions rebuilt from W quals);
what W loses lands in PairHMM likelihoods and quality-based annotations, mostly
at low-GQ single-cell genotypes and one-read AD shifts. Script:
scratchpad e3/tools/vcfcmp.py.

## Two-phase design and E4 plan (2026-12-17)

Governing goal (Joe, "extremely critical"): split `scantk hc` into a per-cell
phase with full information (the BAM; no K CREV needed) and a joint phase on a
cut-down source (likely W CREVs) plus optional sidecars. Push as much work as
possible per cell. Purpose: (1) SCAN2 runs of 100s-1000s of cells, with rich
sidecars for the best approximation of joint calling; (2) cross-sample panels
from old data, where less fidelity is tolerated. Exact output (scantk_joint)
is only the reference.

Design:
- Per cell (BAM): single-cell HC (assembly, PairHMM); writes per-site evidence
  for its alleles, indel evidence windows, optionally the activity profile.
- Joint (W CREVs + evidence): union of alleles; SNVs merged GVCF-style, with
  targeted CREV rescoring for cells lacking evidence for an allele (fixes
  GVCF's AD loss); indels reassembled (Joe: worth some performance), using
  reads only from cells whose indel evidence window covers the site; all cells
  scored against the new haplotypes; joint genotyping and annotation.
- Indel evidence windows (Joe): kept only where they contain indels, stored in
  the CREV as a tabix-indexed member; a panel bitmap (bins x cells) can skip
  cells cheaply.

E4a: GVCF + GenotypeGVCFs floor vs exact (SNVs and indels separately); indel
window counts per cell per Mb under a few definitions, and cells kept per joint
indel site. E4b: joint prototype, compared with exact step by step (floor,
+rescoring, +indel reassembly, +activity sidecar), with storage and joint cost.
Also recorded in the plan doc's "Incremental calling" tab.

## E4a: the GVCF floor and indel evidence windows (2026-12-17)

Bulk + 10 PTA, 22:30,000,001-30,250,000; exact = scantk hc joint from K CREVs.
Scripts (scratchpad): e4a/{gvcf.sh, joint.sh, events.sh}, e4a/tools/{indel_events.py, screen.py};
vcfcmp.py gained --only snv|indel.

Floor = per-cell stock GATK GVCF (BP_RESOLUTION, as gatk4_gvcf) + CombineGVCFs + GenotypeGVCFs, mmq60:

| | SNVs | Indels |
|---|---|---|
| Records exact / floor | 430 / 421 | 161 / 156 |
| Lost / gained / alleles changed | 24 / 15 / 0 | 13 / 8 / 38 positions |
| Cell genotypes changed | 7.4% (mostly 0/1 -> ./.) | 16.9% (mostly 0/1 -> 0/0) |
| Per-cell alt AD unchanged | 82.6% | 63.4% |

SNV no-calls: a cell whose own run lacked the allele has only a NON_REF block,
PL 0,0,X, so GenotypeGVCFs gives ./. GQ 0 even with alt reads (AD kept).
Indels are worse: alleles differ at 38 of 161 positions (assembly context).
Joint step cost: 24 s CPU vs 539 s exact (both mmq), about 22x less.
Per-cell stock GATK: 312 + 361 s CPU for both mmq (not yet scantk-optimized).

Indel evidence windows (mmq60; mmq1 similar, ~1.3-1.5x more windows):

| Definition, pad 25 | Windows/Mb | KB/cell chr22 (zlib BED) | Alt-read cells kept | Sites with an alt cell kept | Cells kept/site (of 11) |
|---|---|---|---|---|---|
| A: any read with an indel | 1,091 | 262 | 93.9% | 97.5% | 8.4 |
| B: same event in >= 2 reads | 441 | 108 | 73.2% | 96.9% | 6.2 |
| B': events within 10 bp, >= 2 reads | 506 | 124 | 83.1% | 96.9% | 7.1 |
| C: indel in the cell's own GVCF | 377 (region) | small | 69.6% | 98.1% | 5.9 |

- Storage is negligible either way: A is ~0.4% of a cell's W CREV (~63 MB chr22).
- 2-6 exact indel sites have alt reads but no CIGAR indel within 25 bp in any
  cell (BWA soft-clips or mismatches; e.g. 30151315 in 9 cells + bulk); C (the
  cell's own assembly) catches most of them. A union of A and C looks best.
- Screening saves little at this test region's sites: 101 of 161 are germline
  (in every cell). The saving is at rare/somatic indels and large panels.

## E4b: joint-phase prototype from W CREVs (2026-12-17)

Built from GATK machinery to measure accuracy first (scripts: scratchpad e4b/;
new scantk hc --assembly-screen keeps only listed samples' reads in an assembly region).
- Union: every alt allele in any cell's GVCF (1,290 positions at mmq60, 251 with indels).
- Rescoring: per cell, stock HC on its W CREV at positions where its GVCF lacks a
  union allele, --alleles union, --min-pruning 1e6 (no assembly), GVCF; patched into
  the cell's GVCF; then CombineGVCFs + GenotypeGVCFs.
- Indel intervals (union indels +-50 bp, 205 intervals, 23 kb): discovery from
  screened cells' W reads (windows: any indel read or own GVCF indel, pad 25; 7.7 of
  11 cells kept), then a scoring pass over all cells with the discovered alleles forced.

Cell genotypes changed vs exact, mmq60 (mmq1 similar):

| Step | SNV GT | Indel GT | Indel positions with changed alleles | Indel alt AD unchanged |
|---|---|---|---|---|
| (i) GVCF floor | 7.4% | 16.9% | 38 | 63% |
| (ii) + targeted rescoring | 2.2% | 5.5% | 15 | 73% |
| (iii) + indel reassembly, scoring with assembly pruned | 4.3% | 5.7% | 27 | 80% |
| (iii) unscreened discovery | 4.7% | 5.6% | 26 | 80% |
| diagnostic: scoring pass with full assembly | 1.7% | 1.1% | 28* | 94% |

* mostly forced noise alleles at repeats (SCAN2 trims alleles no genotype carries)
  and low-threshold SNVs forced into calls (62 gained SNVs).

Findings:
- Rescoring is the big win (the GVCF no-call fix).
- Reassembly with forced alleles and no assembly in the scoring pass makes things
  worse: each allele gets its own ref+1 haplotype, so reads carrying nearby phased
  variants score badly (AD jumps >5 at SNVs inside intervals). With full haplotypes,
  genotypes inside intervals come out close to exact. Next: reuse the screened
  discovery's haplotypes (not alleles) to score all cells; needs a callRegion hook.
- Screening costs no accuracy here (screened ~ unscreened).
- The activity sidecar (--activity-replay with -L intervals) gave identical output;
  unverified whether it engaged.
- Cost is not representative: 11-22 separate JVMs; rescoring took 265-395 s CPU per
  MAPQ vs 539 s for exact (both MAPQs). Each cell lacks most union alleles (970 of
  1,290 positions) because every PTA cell's GVCF has its own noise alleles: rescoring
  grows with cells x union, so the union must be filtered to supported alleles.

## E4b v2: haplotype reuse at indels, filtered union, read-gated rescoring (2026-12-17)

Changes (scripts in scratchpad e4b/, outputs e4b/v2/):
- Haplotype reuse: `scantk hc --assembly-screen F --screen-assembly-only` leaves screened-out
  cells' reads out of local assembly only; every cell is genotyped against the haplotypes.
  Implemented by shadowing GATK 4.7's ReadThreadingAssembler (one marked line; scantk's jar
  precedes GATK's on the classpath) with a ThreadLocal read screen (ScantkAssemblyScreen).
  With no screen set, output is byte-identical to the unshadowed run.
- Union filter: a GVCF lumps all non-reference reads, so GVCF-only rules are either lossy or
  keep 82-85%. With a W-CREV pileup (samtools mpileup through the crev plugin, BQ >= 10):
  keep an allele if its finding cells' PL0 sum >= 10 or another cell has >= 1 read showing
  the same allele. Lossless here (0 of 639 / 714 exact alleles lost) but keeps 88%: PTA
  noise alleles have real, often recurrent reads; exact calling rejects them only at QUAL 30.
- Read-gated rescoring: a lacking cell is rescored only where its pileup shows the allele
  (otherwise its GVCF block already genotypes it correctly). Rescored (cell, position) pairs
  fall to 23-25%; per cell 970 -> 194 positions (562 -> 74 outside indel intervals).
  Rescoring now grows with cells that show an allele, not cells x union.

Cell genotypes changed vs exact (mmq60; mmq1 similar):

| Step | SNV GT | SNV alt AD unchanged | Indel GT | Indel positions with changed alleles | Indel alt AD unchanged |
|---|---|---|---|---|---|
| (i) GVCF floor | 7.4% | 82.6% | 16.9% | 38 | 63.4% |
| (ii) v1 rescoring (all lacking cells) | 2.2% | 84.2% | 5.5% | 15 | 73.2% |
| (ii) v2 read-gated rescoring | 2.7% | 82.3% | 9.5% | 24 | 70.2% |
| (iii) v2 + indel reassembly with haplotype reuse (screened) | 2.1% | 85.2% | 1.2% | 4 | 93.8% |
| (iii) same, unscreened assembly | 2.1% | 85.3% | 1.1% | 3 | 93.9% |

- Read-gated rescoring alone is weaker at indels (pileup allele matching of indels is
  approximate), but reassembly covers indels, so (iii) beats v1 everywhere.
- Screening again costs no accuracy, and here saves no CPU (7.9 of 11 cells kept;
  most indel sites are germline).
- Joint CPU per MAPQ (mmq60): rescoring 143 s (11 JVMs), merge 32 s, indel intervals 91 s,
  pileups ~55 s: about 320 s, vs 539 s for exact at both MAPQs. Still JVM- and
  tool-overhead dominated; not yet a cost result. A cost test needs a lean single-process
  joint step and more cells.

## Lean joint step: `scantk combine` (2026-12-18)

`scantk combine` (ScantkCombine; first named `scantk joint`, renamed because the exact path is
`--gatk scantk_joint`) does the E4b v2 joint phase in one JVM per MAPQ: candidates from the
per-cell GVCFs, one pileup pass over all W CREVs, the read-gated allele filter, in-process
rescoring (one single-sample HC engine per cell, forced union alleles, `--min-pruning 1000000`,
BP_RESOLUTION, records patched into the cell's GVCF stream), screened indel reassembly (one
multi-sample HC engine over the indel intervals, assembly from screened cells only, QUAL >= 30
calls replace the merge inside), and GATK's GenotypeGVCFsEngine + ReferenceConfidenceVariantContextMerger
in process elsewhere. HC arguments are parsed from `--hc-args` with barclay into
HaplotypeCallerArgumentCollection and AssemblyRegionArgumentCollection.

Checks:
- Without `--cell-reads` it is CombineGVCFs + GenotypeGVCFs: 627/627 records equal in QUAL, GT,
  AD, DP at mmq1; 576/577 at mmq60 (22:30085166, a homopolymer multi-allelic indel, keeps one
  extra low-AC allele; CombineGVCFs merges twice, combine once). Inputs are merged in sample-name
  order and a cell's new record replaces its earlier overlapping ones, as CombineGVCFs does.
- 11 cells, 250 kb: equals the E4b v2 prototype except 2 of ~7,000 cell genotypes per MAPQ.
  Fixed on the way: the prototype's pileup support check sent SNVs at positions with a longer
  REF (a co-located deletion) to the indel-read count.
- e2e (CI) now also checks one cell's GVCF from one `scantk hc` pass against `gatk
  HaplotypeCaller -ERC BP_RESOLUTION` at MAPQ 60 and 1: identical.

### Cost test: bulk + 10 PTA + 10 MDA, 22:30,000,001-31,000,000 (4 x 250 kb)

| | CPU (s) | Notes |
|---|---|---|
| Exact (`scantk hc` joint on the BAMs, both MAPQs in one pass) | 6,368 | regions 1,351 / 2,431 / 1,828 / 758; peak RSS <= 0.95 GB |
| Per-cell phase (`scantk hc` GVCF, both MAPQs, 21 cells) | 1,314 | mean 63 s per cell per Mb with 8 at once; 44-61 s alone |
| `scantk combine` (both MAPQs, 4 regions) | 2,763 | mmq60 1,095 + mmq1 1,668; peak RSS 1.8-2.8 GB (-Xmx3000M) |

- Region 1 is the 11-cell test region: exact 539 s (11 cells) -> 1,351 s (21 cells), 2.5x for 1.9x cells.
- Two-phase total 4,077 s vs exact 6,368 s (1.6x). `combine` alone costs 2.1x the per-cell phase.
- Accuracy vs exact, cell genotypes changed at shared records: SNV 1.75% (mmq60) / 2.16% (mmq1),
  indel 0.53% / 0.91%; records lost/gained SNV 116/80 of 1,872 (mmq60), indel 18/15 of 954.
- Per 250 kb: union alleles 1,800-3,000, lacking positions per cell 160-440, indel intervals
  250-350 with 9-14 of 21 cells kept for assembly.

### Profiles (JFR; Java samples plus native samples inside NEON PairHMM and compression)

`scantk combine`, all 8 runs (shares of sampled CPU):

| Stage | Share | Inside |
|---|---|---|
| Indel intervals | 76.4% | PairHMM 67.2%, assembly 3.2%, isActive 2.4%, realignment 1.5% |
| Rescoring | 18.6% | PairHMM 8.3%, assembly 2.7%, GVCF reading 1.8%, realignment 1.3%, ref-conf model 1.0% |
| Pileup, candidates, filter, GenotypeGVCFs | 4.8% | mostly GVCF reading |

The joint step is dominated by PairHMM at indel intervals: every cell's reads are scored against
the reassembled haplotypes, even cells whose own GVCF already holds the allele (most intervals are
germline or noise indels). Assembly is only 6%.

Per-cell `scantk hc` GVCF, 1 Mb, run alone:

| Cell | CPU (wall) | Assembly | PairHMM | Ref-conf model | GVCF writing | Other |
|---|---|---|---|---|---|---|
| Bulk | 53 s (33 s) | 24.8% | 17.4% | 25.2% | 8.1% | pileups 6.5%, callRegion other 5.6% |
| PTA C1 | 61 s (39 s) | 33.8% | 28.0% | 13.2% | 5.1% | annotations 4.5%, realignment 4.2% |
| MDA C1 | 44 s (24 s) | 26.9% | 24.7% | 17.1% | 10.9% | callRegion other 4.0% |

Sampled CPU is only 14-23 s of the 44-61 s: the rest is JIT compilation, GC and JVM startup, which a
1 Mb run does not amortize. So 63 s/Mb overstates the per-cell cost; the steady-state rate
needs a longer run.

## Accuracy ceiling of scantk hc + combine: K/W x reassembly scope (2026-12-18)

New `scantk combine` knobs: `--no-read-gate` (rescore wherever a cell's GVCF lacks a union
allele) and `--reassembly-scope indel|lacking|all` (where joint reassembly with every cell
genotyped replaces the GVCF merge: union indels; also union sites where some cell lacks an
allele, +-50 bp; the whole interval). Rescoring now skips positions inside reassembly intervals
(their merge output was discarded anyway); default output unchanged at both MAPQs.

Bulk + 10 PTA, 250 kb, against exact; "max" = `--no-read-gate --min-finder-pl 0 --no-screen`.
Cell genotypes changed at shared records (SNV / indel); combine CPU per MAPQ.

| Setting | mmq60 SNV | mmq60 indel | mmq1 SNV | mmq1 indel | CPU mmq60 / mmq1 |
|---|---|---|---|---|---|
| Defaults (W, indel scope, read gate, screened) | 2.06% | 1.17% | 2.11% | 1.42% | 115 / 166 s |
| max, W, scope indel | 1.72% | 1.17% | 1.43% | 1.36% | 165 / 207 s |
| max, W, scope lacking | 0.47% | 1.11% | 0.43% | 1.13% | 166 / 230 s |
| max, W, scope all | 0.21% | 0.46% | 0.31% | 0.78% | 280 / 374 s |
| max, K, scope indel | 1.66% | 0.75% | 1.37% | 0.82% | 173 / 212 s |
| max, K, scope lacking | 0.26% | 0.69% | 0.27% | 0.53% | 165 / 255 s |
| max, K, scope all | 0 (identical) | 0 | 0 | 0 | 291 / 378 s |
| E3 joint HC from W + activity sidecar | 0.21% | 0.46% | 0.15% | 0.52% | |

- K + scope all is record-for-record identical to exact (591 and 656 records). Not guaranteed in
  general (combine merges cells in sample-name order, not the pipeline's -I order, and does not
  replay GATK's random state), but here the differences never came into play. W + scope all is
  identical to E3's joint run from W.
- Reassembly scope is the knob that matters: SNV changes 1.7% -> 0.3% -> 0 (K) as it widens.
  The SNV gap at scope indel is the GVCF merge itself (per-cell haplotypes and regions).
- Scope lacking costs no more than max at scope indel (rescoring is replaced by reassembly; 562 /
  619 intervals instead of ~200) and cuts SNV changes 4-5x. Its CPU is all reassembly PairHMM,
  which proposal A (score only lacking cells) targets.
- W vs K adds ~0.2% SNV and ~0.3-0.6% indel at every scope. The activity sidecar helps W at
  mmq1 (combine does not use it yet).
- Read gate, finder filter and screening together cost 0.3-0.7% SNV and nothing at indels.

## Proposal A (score only lacking cells against pooled haplotypes) and B (QUAL bound) (2026-12-18)

Built: `--reassembly-genotyping joint|patch` (named `all|lacking` when first built) and `--min-qual-bound N` (+ `--qual-bound-read-phred`, 45).
`patch`: the multi-sample engine only assembles (the shadowed assembler records each region's
haplotypes and returns the reference alone, so no PairHMM); each cell lacking a union allele in a
region is then genotyped alone (BP_RESOLUTION, union alleles forced) against the recorded haplotypes
over the same region spans, and its records at the lacking positions are patched into the GVCF merge.
Padded spans matched in every case (0 misses).

Bulk + 10 PTA, 250 kb, W CREVs, against exact; cell genotypes changed SNV / indel, combine CPU:

| Setting | mmq60 | mmq1 | CPU mmq60 / mmq1 |
|---|---|---|---|
| defaults (scope indel, joint reassembly) | 2.06% / 1.17% | 2.11% / 1.42% | 115 / 166 s |
| defaults + A (patch) | 2.30% / 6.70% | 2.33% / 6.12% | 126 / 155 s |
| max, scope lacking, joint genotyping | 0.47% / 1.11% | 0.43% / 1.13% | 166 / 230 s |
| max, scope lacking + A (patch) | 0.70% / 1.49% | 0.56% / 2.09% | 255 / 338 s |
| max, scope all + A (patch, K) | 0.48% / 0.68% | 0.46% / 1.31% | 378 / 457 s |
| defaults + B (30) | 2.04% / 1.18% | 2.09% / 1.42% | 127 / 168 s |
| max, scope lacking + B (30) | 0.47% / 0.94% | 0.43% / 1.24% | 155 / 235 s |

- A is slower and less accurate. Nearly every cell lacks some union allele in nearly every region
  (5,600 single-cell scorings over ~560 regions at max settings; ~1,000 over ~200 even with the
  read gate), so A does about as much PairHMM as joint genotyping, plus per-cell reference-confidence
  work. Scoring without the forced union alleles changed neither cost nor accuracy (tested, removed).
- A loses accuracy at indels (6.7% vs 1.2% at defaults): cells that hold the allele keep their own
  GVCF representation of nearby indels, and the merge mixes representations that joint
  reassembly would unify.
- The joint step's PairHMM is not duplicated work: it scores reads against pooled haplotypes the
  per-cell step never saw. Cutting it needs fewer regions or fewer reads per region, not fewer cells.
- B at 30 drops 40-290 alleles per run; accuracy unchanged within noise, CPU change small (-7% at
  max/scope lacking mmq60, noise elsewhere).
- Both left as knobs, off by default.

## Where joint-reassembly PairHMM work goes (2026-12-18)

`scantk combine --diagnostics FILE` (output unchanged) writes, per assembled region and cell: non-ref
haplotypes, their events, haplotype bases, reads and read bases, and the reads overlapping an event
(+-1 bp). An observe mode of the assembler hook builds the event maps. Analysis: grid/tools/diag.py
in the scratchpad (not committed). Work proxy: read bases x haplotype bases (before HC's trimming).
Bulk + 10 PTA, 250 kb, W CREVs, defaults (194-220 regions) and max/scope lacking (577-648 regions).

- Reads overlapping no haplotype difference: 24-30% of reads, 16-19% of PairHMM work.
- Haplotypes per region: regions with more than 64 non-ref haplotypes (about a third of regions)
  carry 80-92% of the work; 15 (defaults, mmq60) to 126 (scope lacking, mmq1) regions hit GATK's
  cap of 128. Regions with up to 32 haplotypes are about half of all regions and 4-9% of work.
  One individual has at most 2 germline haplotypes per region plus rare somatic ones.
- Cell screens from the cell's own GVCF over the region (skipped share of work; skipped cells that
  exact genotypes non-ref, of ~1,300-2,900):
  - no variant record: 31-45% of work; 190-390 missed;
  - no variant record and non-ref AD <= 1: 7-14%; 70-200 missed;
  - no variant record and non-ref AD == 0: <1%; 0-2 missed;
  - no variant record and min GQ >= 20: 18-22%; 1-3 missed;
  - all three: 5-9%; 1-2 missed.
- Native PairHMM (option 3): already NEON, 4 haplotypes per pass, double precision, bit-identical to
  GATK's Java. Further speed means giving that up: single precision with double fallback (GATK's Intel
  path; ~2x lanes) and fused multiply-add.

## Haplotype cap, identical-haplotype skipping, GQ cell screen (2026-12-18)

New `scantk combine` knobs (all for joint reassembly):
- `--max-haplotypes N` (128 = HaplotypeCaller's default): haplotypes taken per assembly graph. Calls
  from joint reassembly now carry INFO `SCANTK_NHAP` (non-ref haplotypes assembled in the region)
  and `SCANTK_HAPCAP` (the region reached N), for filtering.
- `--skip-identical-haplotypes` (approximation; scantk's native PairHMM only, so not on x86 where
  GATK's AVX PairHMM is kept): a read is not scored against a haplotype identical to the reference
  haplotype over the read +-10 bp; it gets the reference likelihood times len(ref)/len(hap).
  Positions come from the likelihood matrix's reads (the PairHMM's processed copies are unaligned).
- `--screen-ref-gq G`: a cell whose GVCF has no variant record and GQ >= G throughout an assembly
  region feeds assembly but is left out of PairHMM; its genotype in that region's calls is 0/0 with
  PL/GQ/DP/AD from its GVCF reference record; AC/AN/AF recomputed.

Bulk + 10 PTA, 250 kb, W CREVs, against exact (cell GTs changed SNV / indel), combine CPU (8 runs
at once, so CPU totals only):

| Setting | mmq60 | mmq1 | CPU mmq60 / mmq1 |
|---|---|---|---|
| defaults | 2.06 / 1.17% | 2.11 / 1.42% | 120 / 171 s |
| + cap 32 | 2.07 / 1.35% | 2.11 / 1.62% | 90 / 117 s |
| + cap 16 | 2.10 / 1.41% | 2.17 / 1.98% | 83 / 111 s |
| + cap 8 | 2.14 / 2.14% | 2.18 / 2.55% | 78 / 94 s |
| + skip identical | 2.06 / 1.17% | 2.11 / 1.42% | 110 / 150 s |
| + GQ screen 20 | 2.06 / 1.23% | 2.11 / 1.62% | 135 / 161 s |
| max, scope lacking | 0.47 / 1.11% | 0.43 / 1.13% | 161 / 244 s |
| + cap 32 | 0.50 / 1.46% | 0.43 / 1.44% | 117 / 144 s |
| + cap 16 | 0.54 / 1.41% | 0.52 / 1.85% | 111 / 116 s |
| + skip identical | 0.47 / 1.17% | 0.43 / 1.18% | 164 / 200 s |
| + GQ screen 20 | 0.47 / 1.17% | 0.43 / 1.34% | 200 / 242 s |

- Cap: 32 cuts combine CPU 25-41% for +0.0-0.03% SNV and +0.2-0.35% indel changes; 16 cuts 31-52%.
  At the default 128, 17 calls (defaults, mmq60) carry SCANTK_HAPCAP.
- Skip identical: 27-31% of read-haplotype pairs skipped (GATK trims regions to ~40-230 bp around
  the variants first, so fewer than the pre-trim estimate); output unchanged except +0.05% indel
  at max/mmq1; CPU -8 to -18% (noisy).
- GQ screen: 40-45% of cell-regions screened, accuracy about unchanged, but CPU went up 12-24%:
  per-region GVCF queries (11 cells x every region, and per call for screened cells) cost more
  than the PairHMM saved. Needs the GVCF records held in memory (they are already read in stage 1)
  before it can pay; not done.
- A bug found and fixed on the way: the skip path multiplied a near-2^1020 sum before dividing.

### GQ screen fix and all three knobs together (2026-12-18)

The screen now reads each cell's GVCF forward once per interval (a cursor; assembly regions come in
order) instead of an index query per region and per call. Output unchanged (8 runs identical).

| Setting (W, 11 cells, 250 kb) | mmq60 SNV / indel | mmq1 SNV / indel | CPU mmq60 / mmq1 |
|---|---|---|---|
| defaults | 2.06 / 1.17% | 2.11 / 1.42% | 120 / 171 s |
| + GQ screen 20 | 2.06 / 1.23% | 2.11 / 1.62% | 122 / 156 s |
| + cap 32 + skip | 2.07 / 1.35% | 2.11 / 1.62% | 86 / 106 s |
| + cap 32 + skip + screen | 2.07 / 1.41% | 2.11 / 1.83% | 86 / 108 s |
| + cap 16 + skip + screen | 2.10 / 1.47% | 2.17 / 2.14% | 77 / 96 s |
| max, scope lacking | 0.47 / 1.11% | 0.43 / 1.13% | 161 / 244 s |
| + GQ screen 20 | 0.47 / 1.17% | 0.43 / 1.34% | 168 / 214 s |
| + cap 32 + skip | 0.50 / 1.52% | 0.43 / 1.50% | 116 / 116 s |
| + cap 32 + skip + screen | 0.50 / 1.57% | 0.43 / 1.71% | 108 / 128 s |
| + cap 16 + skip + screen | 0.54 / 1.52% | 0.51 / 2.07% | 96 / 111 s |

- All three at cap 32: combine CPU -28 to -48%; SNV changes +0.00-0.03%, indel +0.24-0.58%.
- The screen still saves little (-12% to +4% alone; within noise on top of cap + skip) and costs
  +0.06-0.21% indel. Cap and skip carry the savings.

### Overnight scaling run (started 2026-12-18 03:17)

Joe asked for a ~6 h wall run, not all of chr22 ("full chr22 would be overkill").

- Region 22:21,000,001-31,000,000 (10 Mb, includes the 1 Mb l5 region) in 20 chunks of 500 kb.
- Cell sets ov/sets/5 (bulk + PTA C1-2 + MDA C1-2), 11 (bulk + C1-5 of each), 21 (all).
- Per-cell scantk hc once per cell over the whole 10 Mb (steady-state rate), MAPQ 1 + 60 in one pass;
  exact (scantk hc joint) per chunk per set; combine per chunk per set, defaults and maxc
  (max accuracy: scope lacking, no read gate, finder PL 0, no screen, cap 32, skip), MAPQ 60 and 1.
- Frozen build 4a5bad3 in scratchpad ov/scantk so later builds cannot change it; 10 jobs at a time.
  CPU totals (user+sys) are the cost measure.

### MAPQ 1 as FORMAT fields of the MAPQ 60 output (2026-12-18)

Goal (Joe): drop the separate MAPQ 1 calling; record MAPQ 1 AD/DP in the MAPQ 60 output; in combine,
MAPQ 1 reads are scored by PairHMM, never assembled.

Findings that shaped it:
- r-scan2 uses only the bulk's MAPQ 1 alt count (annotate_gatk_lowmq -> balt.lowmq -> lowmq.test,
  bulk.lowmq rescue filter). Cells' MAPQ 1 columns are unused.
- GATK HaplotypeCaller drops reads below --mapping-quality-threshold-for-genotyping (default 20)
  before genotyping and re-adds them for annotations with no likelihoods, so they count in neither
  AD nor DP (DP is the informative-read count). The reference model filters them too. "MAPQ 1"
  AD/DP have always been MAPQ >= 20 counts; MAPQ 1-19 reads only shape activity and assembly.

Design:
- ScantkLowMq (package haplotypecaller) plus a shadowed HaplotypeCallerGenotypingEngine with one
  hook after makeAnnotatedCall. Around each engine call scantk sets the region's reads with MAPQ
  [n, call MAPQ). They go through the engine's own steps (finalizeRegion, trim to the genotyping
  region = the trimmed haplotypes' extent, stub and genotyping-MAPQ filters, PairHMM with
  filterPoorly, realignment to the best haplotype) and their informative best-allele counts are added
  to AD/DP as AD_MMQn/DP_MMQn. Reference records get the reference model's ref/non-ref counts of
  those reads (realigned reads inside the genotyping window when the region has calls, else the
  region's unrealigned reads, as GATK does).
- scantk hc --minimum-mapping-quality 1 --call-mmq 60: one engine at 60; a filtered tee branch
  (copies only MAPQ 1-59 reads) feeds the hook. --low-mmq-scoring-min overrides the 20.
- scantk combine --mmq 60 --low-mmq 1: rescoring and joint reassembly get the hook (reads from a
  second data source per input, streamed forward: a query on the source an AssemblyRegionIterator
  reads ends its stream, and per-region queries doubled the cost). GVCF-genotyped sites run
  GenotypeGVCFs a second time with AD_MMQn/DP_MMQn swapped into AD/DP, so GATK's own allele
  remapping carries them; random state restored around it (QD jitter).

Results (250 kb, 22:30,000,001-30,250,000):
- hc, bulk and PTA C1: masked output identical to GATK HaplotypeCaller at MAPQ 60 (250,000
  records). Against GATK at MAPQ 1: variant records AD identical 327/329 (bulk), 326/358 (PTA);
  reference positions 99.94% / 99.3% identical; bulk non-ref presence differs at 3 of 249,655.
  Remaining differences: regions active only with MAPQ 1-19 reads (MAPQ 1 run realigns/filters
  there), which needs low-MAPQ assembly to reproduce, ruled out by design.
- combine, 11 cells, W, defaults: masked output identical to the --mmq 60 run (590 records).
  CPU 162 s vs 139 + 193 s for the two separate runs (-51%).
- Bulk MAPQ 1 alt count vs exact MAPQ 1 calling (523 shared sites): alt > 0 agrees 513 (new) vs
  514 (separate MAPQ 1 combine); identical counts 480 vs 494; off by 2+ 10 vs 1 (to inspect).
- Joe (2026-12-18): next, MAPQ 1 only in the bulk's hc run; in combine, compute the bulk's
  AD_MMQ1 by PairHMM wherever it is not known (assembly cost to be designed first).

Large run: frozen build 2f27394 in scratchpad m1/scantk; per-cell hc --call-mmq 60 for 21 cells over
the overnight 10 Mb, then combine --low-mmq 1 per chunk, defaults and maxc, 3 jobs at a time.

Large run results so far (10 Mb, 21 cells; the overnight run's outputs as baseline):
- Per-cell hc --call-mmq 60: masked output identical to the overnight MAPQ 60 GVCF for all 21 cells
  (10,000,000 records each, 0 differ). Against the MAPQ 1 GVCF: bulk reference AD identical 99.73%,
  alt > 0 agrees 99.96%; bulk variant AD identical 14,662/15,122. PTA cells 98.6-99.0% reference AD
  identical, MDA 99.3-99.8%. CPU 4,865 s for 21 cells vs 9,941 s for the two-output build (machine
  heavily loaded by the overnight run, so timings are noisy).
- combine --low-mmq 1, defaults: masked output identical to the overnight MAPQ 60 combine in
  chunks 1-10 (the ones finished then). CPU there 4,622 s vs 3,578 s for MAPQ 60 alone.

### Overnight results (finished 2026-12-18 09:43; 300/300 jobs exit 0)

10 Mb (22:21-31 Mb), CPU = user + sys summed over chunks. The machine was oversubscribed for part of
the run (the no-separate-MAPQ 1 run beside it, load up to ~55 on 12 cores), so CPU is noisy.

| | exact (hc joint) | combine def, 60 + 1 | combine maxc, 60 + 1 |
|---|---|---|---|
| 5 cells | 6,131 s | 1,263 + 2,068 = 3,331 s | 1,367 + 1,923 = 3,290 s |
| 11 cells | 28,009 s | 3,412 + 6,478 = 9,889 s | 3,394 + 5,398 = 8,792 s |
| 21 cells | 102,508 s | 9,708 + 18,145 = 27,852 s | 8,807 + 14,688 = 23,494 s |

Per-cell hc: 473 s/cell (two outputs), 232 s/cell with --call-mmq 60. Peak RSS: hc 1.5 GB,
exact 1.6 GB, combine up to 3.1 GB at 21 cells (-Xmx3000M).
Exact grows ~n^2 (3.7-4.6x per doubling); combine ~n^1.5 (2.7-2.8x).
21 cells, everything: exact 102.5k s vs per-cell hc + single-run combine 4.9k + 12.7k (def) or
11.0k (maxc) = 17.6k / 15.8k s (5.8-6.5x less).

Accuracy vs exact (cell genotype changes):
| | SNV def / maxc | indel def / maxc |
|---|---|---|
| 5, mmq60 | 2.16 / 0.19% | 0.37 / 0.33% |
| 11, mmq60 | 2.26 / 0.32% | 0.51 / 0.50% |
| 21, mmq60 | 2.05 / 0.32% | 0.62 / 0.68% |
| 5, mmq1 | 2.19 / 0.35% | 0.50 / 0.43% |
| 11, mmq1 | 2.53 / 0.57% | 0.72 / 0.80% |
| 21, mmq1 | 2.49 / 0.64% | 0.94 / 1.18% |

Single-run MAPQ 1 (21 cells): combine --low-mmq 1 masked output identical to the MAPQ 60 combine
(def 29,506 and maxc 29,478 records, 0 differ). CPU 12,727 s (def) / 10,965 s (maxc) vs 27,852 /
23,494 s for the two runs (-54%). Bulk MAPQ 1 alt > 0 vs exact on the same sites: def 1.06%
disagree (separate MAPQ 1 combine 0.79%), maxc 0.21% (separate 0.08%). Alt count identical
def 91.2% (93.4%), maxc 94.0% (96.2%). The gap is regions where only MAPQ 1-19 reads make GATK
assemble or realign (by design not assembled).

### Defaults + cap 32 + skip at 10 Mb, 21 cells (2026-12-18)

combine --mmq 60 --low-mmq 1 --max-haplotypes 32 --skip-identical-haplotypes on the single-run GVCFs
(m1/big, setting "cs"). Ran on a quiet machine; def and maxc ran overnight under heavy load.

| Setting | CPU | indel stage | SNV GT chg | indel GT chg | bulk MAPQ 1 alt>0 vs exact |
|---|---|---|---|---|---|
| def | 12,727 s | 11,156 s | 2.05% | 0.62% | 1.09% |
| def + cap 32 + skip | 6,783 s | 4,375 s | 2.06% | 0.75% | 1.11% |
| maxc (max + cap 32 + skip) | 10,965 s | 10,295 s | 0.32% | 0.68% | 0.22% |

Bulk MAPQ 1 disagreements concentrate at GVCF-merged SNV sites where the bulk GVCF lacks the allele
(227 of 270 for def; 0 of 10,057 where the bulk GVCF has it). There, the bulk reference record's
non-ref pileup count misses 12 of 646 exact alt>0 sites vs 129 for the GenotypeGVCFs remapping.

### combine defaults: cap 32 + skip (2026-12-18)

Joe: defaults + cap + skip is the direction; make it the default, keep the accurate settings
available. --max-haplotypes now defaults to 32 and --skip-identical-haplotypes to true.
Most accurate: --max-haplotypes 128 --skip-identical-haplotypes false (plus, for max accuracy,
--reassembly-scope lacking --no-read-gate --min-finder-pl 0 --no-screen).
Checked on 11 cells, 250 kb, --low-mmq 1: no flags == old build with explicit cap 32 + skip;
--max-haplotypes 128 --skip-identical-haplotypes false == old defaults (records identical).

### combine --gatk-accuracy default|max (2026-12-18)

Joe asked for presets that set the accuracy options together. default: --reassembly-scope indel,
read gate on, --min-finder-pl 20, indel-interval screen on, --max-haplotypes 32,
--skip-identical-haplotypes true. max: lacking, gate off, 0, screen off, 128, false. Any of those
options given on its own overrides the preset (the options are null until given); the effective
values are logged. Checked on 11 cells, 250 kb: default == previous defaults; max == old build with
the six options given; max + --max-haplotypes 32 --skip-identical-haplotypes true == old maxc;
--no-screen alone == old build with it; a bad preset is refused.

### Ghosts off by default (2026-12-18)

Joe: --no-ghosts is the production default; ghosts are only for work that must stay exact. They
keep their value later: e.g. once happy with pipeline v2.1, a new feature on top of it that must
preserve 2.1's output would use ghost CREVs for optimization and testing.
`crev make` now writes no ghosts unless --ghosts (--no-ghosts still accepted); the pipeline's
--crev-ghosts keeps them (--crev-no-ghosts still accepted; crev_ghosts defaults to false), and
--hc-input crev without --crev-ghosts warns. tests/crev and tests/e2e make their CREVs with --ghosts
(they check exact order and output); tests/crev also checks that the default keeps none. Both pass.

## Realigned Gonzalez-Pena chr22 and CREV size by MAPQ cutoff (2026-12-18)

All 21 chr22 BAMs realigned with bwa mem 0.7.19 to hs37d5 + Picard MarkDuplicates (`pena2/align.sh`;
pairs paired-end, unpaired reads and reads without their mate single-end); no failures. Reads MAPQ 60
after realignment (of reads CREVs keep or would ghost): bulk 88.7%, PTA 90.9%, MDA 90.1% (MDA was
~40% with the submitters' alignment). The original SRA-aligned BAMs were then deleted (Joe's OK).

W CREVs of whole chr22 at MAPQ cutoffs (mean MB; change vs cutoff 1 without ghosts). Ghost versions
keep reads below the cutoff as ghosts (made by flagging them QC-fail), as exactness work would need.

| | cutoff 1 | 20 | 40 | 60 |
|---|---|---|---|---|
| Bulk, no ghosts | 25.9 | 24.9 (-4.0%) | 23.9 (-7.6%) | 23.1 (-10.8%) |
| Bulk, ghosts | 37.8 (+46%) | 37.6 | 37.1 | 36.8 (+42%) |
| PTA (10), no ghosts | 56.3 | 55.4 (-1.5%) | 53.9 (-4.3%) | 51.8 (-7.9%) |
| PTA, ghosts | 67.7 (+20%) | 67.5 | 66.7 | 65.5 (+16%) |
| MDA (10), no ghosts | 32.4 | 31.9 (-1.6%) | 31.2 (-3.9%) | 29.8 (-8.1%) |
| MDA, ghosts | 36.6 (+13%) | 36.7 | 36.5 | 36.1 (+11%) |

So on properly aligned data a MAPQ cutoff saves at most ~8-11% (cutoff 60); turning ghosts off saves
more (13-46%), which is already the default. Scripts: `crevq/one.sh`.

## Umbreit et al. 2020 RPE-1 data (started 2026-12-18)

PRJNA602546 (ENA run table: `umbreit/ena.tsv`). 82 single cells (40 bridge daughters in 20 sister
pairs, 12 granddaughters in 3 quartets, 10 micronucleated G2 mothers, 20 micronucleus daughters in 10
pairs; NovaSeq ~30x and HiSeq 4-15x) for scaling `combine`. SRA holds them aligned (bwa mem 0.7.12, hg38
+ sponge). Region dumps from SRA are too slow (~6 min per Mb per cell, ~100 s with 8 streams), so
`umbreit/get.sh` downloads each run's .sra from the NCBI S3 mirror (~50-65 MB/s; ~1 TB in all),
extracts chr22 with a local sam-dump, deletes the .sra and realigns (`umbreit/align.sh`: bwa mem 0.7.19,
Broad hg38 alt-aware, MarkDuplicates, keep chr22). Bulk (decision): the deep Bridge Population 5a bulk is
a 160 GB file, too big for this disk, so the bulk is a pool of the HiSeq bulks of populations 1a, 2b, 4b
(~39x); each population's clonal mutations sit at ~1/6 VAF in it. Mechanical daughters (~4x) and the
Zhang-era cells are left out.

## New baseline inputs on the realigned Gonzalez-Pena BAMs (2026-12-18)

In `p2/` (scratchpad), frozen build b6b71be (`p2/scantk`), all at `nice 10` beside the Umbreit download:
- indel events, whole chr22, 21 cells (`p2/events.sh`, as e4a): 1.30M event lines in all;
- W CREVs without ghosts, whole chr22: the cutoff-1 CREVs of the MAPQ-cutoff run, linked (`p2/crev/`);
- per-cell GVCFs over the overnight 10 Mb (22:21-31 Mb), every cell `--call-mmq 60` (AD_MMQ1/DP_MMQ1
  kept for cells too: Joe decided 2026-12-18 not to drop them, as they may be useful downstream).
  CPU (user+sys) per cell: bulk 153 s, PTA mean 275 s, MDA mean 188 s; peak RSS <= 1.09 GB. (Machine
  shared with the download, so timings are indicative only.)
- exact joint baseline, bulk + 10 PTA, 22:30,000,001-30,250,000, MAPQ 1 + 60 in one pass: 623 s CPU,
  0.80 GB; 640 records at MAPQ 1, 625 at MAPQ 60.
All 22 jobs exited 0. The 10 Mb exact set (~6 h) waits for Joe's OK.

## 2.5 Mb check on the realigned BAMs (2026-12-18)

Exact vs `combine` (single run, `--low-mmq 1`) at 5/11/21 cells on 22:21,000,001-23,500,000 (the overnight
region's first five chunks), realigned Gonzalez-Pena data (`p2/x25/`, build b6b71be), compared with the old
data's outputs cut to the same region (`p2/x25/an.sh`). cs = the defaults (cap 32 + skip); maxc =
`--gatk-accuracy max` + cap 32 + skip. Machine shared with the Umbreit download (load up to ~30), so CPU is
indicative. Conclusion: realigned data behaves like the old data on cost and accuracy; no 10 Mb rerun.

CPU (user+sys, s, summed over 5 chunks) and peak RSS:
```
n   run    new_cpu  new_rss_GB  old_cpu  note
5   exact  1101     1.09        1123     both: MAPQ 1+60 one pass
5   cs     307      2.07        -        old: single run
5   maxc   358      2.06        758      old: separate MAPQ 60 + 1 runs
11  exact  3889     1.03        4068     both: MAPQ 1+60 one pass
11  cs     518      2.25        -        old: single run
11  maxc   703      2.48        1713     old: separate MAPQ 60 + 1 runs
21  exact  13717    0.93        13906    both: MAPQ 1+60 one pass
21  cs     1233     3.46        1229     old: single run
21  maxc   1984     3.07        1773     old: single run
```

Genotype changes vs exact (MAPQ 60 calls):
```
new n5 cs         snv   n=3970   GT 2.31%  lost 67; gained 28    indel n=1184   GT 0.34%  lost 17; gained 7   
new n5 maxc       snv   n=3970   GT 0.19%  lost 45; gained 13    indel n=1184   GT 0.31%  lost 15; gained 6   
old n5 maxc       snv   n=4011   GT 0.20%  lost 34; gained 12    indel n=1169   GT 0.28%  lost 23; gained 8   
new n11 cs        snv   n=4631   GT 2.38%  lost 147; gained 117  indel n=1600   GT 0.50%  lost 50; gained 28  
new n11 maxc      snv   n=4631   GT 0.31%  lost 94; gained 53    indel n=1600   GT 0.46%  lost 43; gained 15  
old n11 maxc      snv   n=4611   GT 0.30%  lost 84; gained 23    indel n=1570   GT 0.52%  lost 39; gained 12  
new n21 cs        snv   n=5616   GT 2.11%  lost 333; gained 214  indel n=2061   GT 0.65%  lost 59; gained 38  
new n21 maxc      snv   n=5616   GT 0.31%  lost 197; gained 76   indel n=2061   GT 0.55%  lost 49; gained 25  
old n21 cs        snv   n=5504   GT 2.48%  lost 300; gained 167  indel n=2020   GT 0.56%  lost 65; gained 38  
old n21 maxc      snv   n=5504   GT 0.30%  lost 173; gained 60   indel n=2020   GT 0.50%  lost 45; gained 22  
```

## A1 and G1: where combine's time goes, germline vs not (2026-12-18)

**A1** (`p2/x25/a1/`): combine (defaults) with and without `--low-mmq 1`, run in pairs under the same load, 2.5 Mb.
The MAPQ 1 work is 10.9% of combine's CPU at 5 cells, 6.6% at 11, 6.2% at 21 (peak RSS 3.08 vs 2.38 GB at 21).
So bulk-only MAPQ 1 (A3) can save at most that; its value is mainly filling the bulk's missing counts (A4).

**G1** (`p2/x25/g1/`): `--diagnostics` now also times each joint-reassembly region (column region_ns) and
each rescoring region (TSV.rescore.tsv); output unchanged (checked: n5 chunk 1 identical with and without, and
identical to the earlier run). Germline = the bulk GVCF calls a non-ref genotype, GQ>=20, DP>=10, alt
AD/DP>=0.2: 2,264 SNVs and 516 indels in 22:21.0-23.5 Mb. A region is germline-indel if it overlaps a germline
indel, germline-SNV if it overlaps only germline SNVs (`g1/an.py`). Share of all combine stage time:

| cells | germline-indel reassembly | germline-SNV reassembly | germline rescoring (indel+SNV) | non-germline reassembly | non-germline rescoring | cells with reads per region (all are genotyped): germline / not |
|---|---|---|---|---|---|---|
| 5 | 17.3% | 3.2% | 5.2% | 23.1% | 8.6% | 4.9 / 1.9 |
| 11 | 15.0% | 4.8% | 5.6% | 28.2% | 7.7% | 10.7 / 5.8 |
| 21 | 10.9% | 4.8% | 6.6% | 30.1% | 8.7% | 20.1 / 13.6 |

Germline sites are ~22-26% of combine and their share falls with more cells. The growing part is
non-germline reassembly: regions grow slowly (1,962 / 2,092 / 2,250) but time per region grows faster than
n (17 / 66 / 211 ms at 5 / 11 / 21 cells): every cell with reads is genotyped in each region (PairHMM against
the haplotypes, whose number also grows with cells), while the screen limits only who assembles (9.75 of 21
cells kept per interval at 21).

## B1: JFR profiles on the realigned data (2026-12-18)

2.5 Mb (22:21.0-23.5 Mb), `p2/x25/b1/`, `e2/tools/prof.py`. Per-cell `hc` (`--call-mmq 60`): assembly 46% (PTA C1),
41% (MDA C1), 38% (bulk); locus iteration/pileups 10-15%; "callRegion: other" 11-15%; annotations 6-7%;
activity 4-5%; read realignment 2-4%; **PairHMM 1.6-2.4%** (native NEON). Max heap after GC 125-179 MB.

`combine`, 21 cells, defaults, `--low-mmq 1`: assembly 18.2%; **activity: split pileup by sample 14.0%**; read
input 9.4%; read realignment to best haplotype 9.2%; locus iteration 5.6%; **PairHMM 4.7%**; other (combine's
own stages, GenotypeGVCFs, not classified by prof.py) 26.2%. Max heap after GC 2.4 GB.

So a GPU PairHMM would save at most ~2% per cell and ~5% in combine: no case for GPU work now. In combine, the
indel stage runs HaplotypeCaller's activity detection over all cells' pileups to build assembly regions
(per-locus work linear in cells), although the indel intervals are already known: a candidate to remove.

## Decisions after G1, and the single-cell-evidence breakdown (2026-12-18)

- Germline-site pruning (G2/G3) is tabled (Joe): germline sites are ~22-26% of combine and shrinking in share.
- Joe: the per-cell `hc` should write activity (approximate is fine now) so combine never recomputes it; combine
  currently reruns HaplotypeCaller's activity detection over all cells (14% of its CPU at 21 cells).
- Joe: the lever is gating which cells assemble and propose haplotypes. Breakdown of joint-reassembly regions
  by cells with indel evidence before assembly (the screen's windows: indel events with >= 1 MAPQ 60 read, or
  an indel allele in the cell's GVCF, padded 25 bp) and cells with alt reads in the region's indel-stage calls
  after (`p2/x25/g1/single.py`, 2.5 Mb):
```
== 21 cells: 2940 joint-reassembly regions, 722 s
  cells with indel evidence before assembly: 0    regions   418 (14.2%)  time  0.3%
      after: no indel-stage call                             418 (100.0%)
  cells with indel evidence before assembly: 1    regions   290 ( 9.9%)  time  1.7%
      after: alt reads in 1 cells (>=2 reads: 1)              89 (30.7%)
      after: alt reads in 2+ cells (>=2 reads: 1)              7 ( 2.4%)
      after: alt reads in 2+ cells (>=2 reads: 2+)            26 ( 9.0%)
      after: no indel-stage call                             168 (57.9%)
  cells with indel evidence before assembly: 2-3  regions   384 (13.1%)  time  5.9%
      after: alt reads in 1 cells (>=2 reads: 1)              78 (20.3%)
      after: alt reads in 2+ cells (>=2 reads: 1)             66 (17.2%)
      after: alt reads in 2+ cells (>=2 reads: 2+)            91 (23.7%)
      after: no indel-stage call                             149 (38.8%)
  cells with indel evidence before assembly: 4+   regions  1848 (62.9%)  time 92.1%
      after: alt reads in 1 cells (>=2 reads: 1)              46 ( 2.5%)
      after: alt reads in 2+ cells (>=2 reads: 0)              1 ( 0.1%)
      after: alt reads in 2+ cells (>=2 reads: 1)             93 ( 5.0%)
      after: alt reads in 2+ cells (>=2 reads: 2+)          1428 (77.3%)
      after: no indel-stage call                             280 (15.2%)
== 11 cells: 2715 joint-reassembly regions, 235 s
  cells with indel evidence before assembly: 0    regions   696 (25.6%)  time  0.6%
      after: no indel-stage call                             696 (100.0%)
  cells with indel evidence before assembly: 1    regions   303 (11.2%)  time  2.6%
      after: alt reads in 1 cells (>=2 reads: 1)              91 (30.0%)
      after: alt reads in 2+ cells (>=2 reads: 1)              5 ( 1.7%)
      after: alt reads in 2+ cells (>=2 reads: 2+)            18 ( 5.9%)
      after: no indel-stage call                             189 (62.4%)
  cells with indel evidence before assembly: 2-3  regions   368 (13.6%)  time  8.3%
      after: alt reads in 1 cells (>=2 reads: 1)              51 (13.9%)
      after: alt reads in 2+ cells (>=2 reads: 1)             61 (16.6%)
      after: alt reads in 2+ cells (>=2 reads: 2+)           116 (31.5%)
      after: no indel-stage call                             140 (38.0%)
  cells with indel evidence before assembly: 4+   regions  1348 (49.7%)  time 88.4%
      after: alt reads in 1 cells (>=2 reads: 1)              18 ( 1.3%)
      after: alt reads in 2+ cells (>=2 reads: 0)              1 ( 0.1%)
      after: alt reads in 2+ cells (>=2 reads: 1)             63 ( 4.7%)
      after: alt reads in 2+ cells (>=2 reads: 2+)          1072 (79.5%)
      after: no indel-stage call                             194 (14.4%)
== 5 cells: 2523 joint-reassembly regions, 64 s
  cells with indel evidence before assembly: 0    regions  1028 (40.7%)  time  1.6%
      after: no indel-stage call                            1028 (100.0%)
  cells with indel evidence before assembly: 1    regions   272 (10.8%)  time  4.7%
      after: alt reads in 1 cells (>=2 reads: 1)              88 (32.4%)
      after: alt reads in 2+ cells (>=2 reads: 1)              6 ( 2.2%)
      after: alt reads in 2+ cells (>=2 reads: 2+)            13 ( 4.8%)
      after: no indel-stage call                             165 (60.7%)
  cells with indel evidence before assembly: 2-3  regions   601 (23.8%)  time 31.7%
      after: alt reads in 1 cells (>=2 reads: 1)              52 ( 8.7%)
      after: alt reads in 2+ cells (>=2 reads: 1)             69 (11.5%)
      after: alt reads in 2+ cells (>=2 reads: 2+)           306 (50.9%)
      after: no indel-stage call                             174 (29.0%)
  cells with indel evidence before assembly: 4+   regions   622 (24.7%)  time 61.9%
      after: alt reads in 1 cells (>=2 reads: 1)               5 ( 0.8%)
      after: alt reads in 2+ cells (>=2 reads: 1)             15 ( 2.4%)
      after: alt reads in 2+ cells (>=2 reads: 2+)           555 (89.2%)
      after: no indel-stage call                              47 ( 7.6%)
```

## Gating replay: stricter cell evidence for joint reassembly (2026-12-18)

`p2/x25/g1/gate.py N` replays definitions of which cells may assemble on the G1 runs (2.5 Mb, defaults). current =
combine's screen (indel event >= 1 MAPQ 60 read, or own GVCF indel, within 25 bp); ev2 = events need >= 2 reads;
match1/match2 = event of the same type and length as a union indel allele within 10 bp (>= 1 / >= 2 reads), or own
GVCF indel; gvcf = own GVCF indel only. Risk is measured on the current output: a "supported allele" has >= 2 alt
reads in some cell; "lost" = no cell allowed to assemble has >= 2 alt reads for it. Offline only: haplotype sets
after gating are not simulated, and alleles assembled from weaker cells could still be found.
```
== 5 cells: 2523 regions; supported alleles 1751 (cell-allele pairs 4848)
  definition cells/region  assembly reads vs current  supported alleles with no allowed supporter  supporting cells not allowed
  current           1.82                     100.0%                               2 ( 0.1%)                220 ( 4.5%)
  ev2               1.40                      86.3%                              12 ( 0.7%)                432 ( 8.9%)
  match1            1.61                      93.9%                               5 ( 0.3%)                289 ( 6.0%)
  match2            1.37                      84.3%                              14 ( 0.8%)                459 ( 9.5%)
  gvcf              1.28                      76.2%                              14 ( 0.8%)                596 (12.3%)
== 11 cells: 2715 regions; supported alleles 2503 (cell-allele pairs 11790)
  definition cells/region  assembly reads vs current  supported alleles with no allowed supporter  supporting cells not allowed
  current           4.18                     100.0%                              15 ( 0.6%)                911 ( 7.7%)
  ev2               2.90                      78.1%                              46 ( 1.8%)               1627 (13.8%)
  match1            3.62                      90.0%                              21 ( 0.8%)               1111 ( 9.4%)
  match2            2.80                      74.5%                              50 ( 2.0%)               1697 (14.4%)
  gvcf              2.52                      62.9%                              53 ( 2.1%)               2242 (19.0%)
== 21 cells: 2940 regions; supported alleles 3404 (cell-allele pairs 23164)
  definition cells/region  assembly reads vs current  supported alleles with no allowed supporter  supporting cells not allowed
  current           7.73                     100.0%                              19 ( 0.6%)               2391 (10.3%)
  ev2               4.93                      72.9%                              92 ( 2.7%)               4168 (18.0%)
  match1            6.61                      87.6%                              49 ( 1.4%)               2887 (12.5%)
  match2            4.75                      69.0%                             106 ( 3.1%)               4299 (18.6%)
  gvcf              4.12                      52.8%                             120 ( 3.5%)               5797 (25.0%)
```
Time by haplotype count per region (from --diagnostics): at 21 cells, regions with 17+ haplotypes are 45% of
regions and 87% of reassembly time, and cost ~2x per read (318 vs 143-175 us/read); 5 cells: 60%. So the lever is
how many haplotypes reach scoring (every cell with reads is scored against all of them), more than how many reads
are assembled. "haps" in the diagnostics can exceed the cap 32 (392 regions at 21 cells): to check.

## Activity regions without recomputing activity (ANO), 2026-12-18

`combine --indel-regions activity|sidecar|intervals` (`ActivitySidecar.java`). sidecar: per-cell approximate
activity files (`--activity`, one per cell), made here from E1 dumps (`hc --activity-dump`) by
`docs/notes/tools/activity_sparsify.py`: only positions where the reference is not the most likely genotype
(PL0 > 0), min(PL1, PL2) < T, or with soft clips; PLs capped at 255; cells without a record count as absent.
intervals: every indel-interval position active (no activity at all). Regions use GATK's BandPassActivityProfile
and region rules; reads from the same filtered, downsampled stream. 2.5 Mb (22:21.0-23.5 Mb), `p2/x25/act/`.

Sidecar size (T = 0): 0.4% (bulk) to 2.9% (PTA) of covered positions, 25-60 KB per Mb per cell (about
75-180 MB per whole genome); T = 10 is 4-8x larger. The exact E1 dump is 1.4 MB per Mb.

| cells | mode | CPU s | indel stage s | peak RSS GB |
|---|---|---|---|---|
| 5 | activity | 307 | 107 | 1.76 |
| 5 | sidecar T0 / T10 | 294 / 296 | 93 / 105 | 1.79 |
| 5 | intervals | 295 | 96 | 1.88 |
| 11 | activity | 630 | 316 | 2.24 |
| 11 | sidecar T0 / T10 | 588 / 594 | 290 / 302 | 2.45 / 2.27 |
| 11 | intervals | 580 | 297 | 2.28 |
| 21 | activity | 1302 | 824 | 3.05 |
| 21 | sidecar T0 / T10 | 1230 / 1200 | 715 / 712 | 2.91 / 3.20 |
| 21 | intervals | 1224 | 670 | 3.16 |

Accuracy against exact is unchanged in every mode (21 cells: SNV GT 2.11%, indel 0.65-0.66%). Against the
activity mode: no SNV changes, indel genotypes 0-0.04%, at most 2 records gained or lost. Saving: 6-8% of
combine CPU at 21 cells (13-19% of the indel stage), less than the 14% the JFR profile gave for activity,
since the per-region work still runs. Timings were taken under heavy load (load average 20-30), one run each.
Decision proposed: intervals mode (no sidecar, no storage) as the default.

## 2026-12-19: future direction: streaming reads into assembly (combine)

Recorded at Joe's request, not scheduled. GATK's read-threading assembly graph only sums k-mer
counts over reads, so reads could in principle be streamed into the graph cell by cell and dropped,
instead of holding every participating cell's reads for the region. Retries at a larger k would
need a second pass over the reads (re-query the BAMs). Before relying on it, check GATK's
ReadThreadingGraph/ReadThreadingAssembler for steps that need all reads at once (non-unique k-mer
detection, dangling-end recovery, pruning) and whether read order changes any output. Heap
profiles show the graph itself is small (~0.1 MB at 83 cells); the cost is the reads.

## 2026-12-19: decisions for scantk hc rough calling (phase 2), from Joe

- Goal: fold as much of SCAN2's per-cell calling as possible into `scantk hc` (rough calls, refined
  later by combine). Not in scope: FDR prior/FDR (need the whole cell, noisy), burdens, signatures,
  permutations; indel calls stay rough (no cross-sample panel per cell).
- Output must not depend on how the user splits the genome. The AB model is fit per chromosome
  (as SCAN2 does), so whole chromosomes are the smallest valid unit. hc supports both internal
  threads (one process per cell, e.g. 16-32 threads) and per-chromosome processes (many 1-thread
  jobs for clusters). Tools must detect sub-chromosome intervals and warn that output then differs,
  recommending internal threading instead of chunking.
- Timing at real depth (Gonzalez-Pena PTA C2, ~32x, chr22:20-30 Mb, light load): 533 s wall,
  571 s CPU, 0.98 GB RSS; bulk (~33x) 192 s wall, 222 s CPU. About 57 CPU-s per Mb for PTA: chr1
  ~4 CPU-h, whole cell ~40-46 CPU-h.
- Storage: the per-cell GVCF and hc's other outputs go into the cell's CREV (one file per cell to
  track). A later `crev compact --archive` keeps only what future cross-sample panels need.
  Avoid concurrent CREV writers (single writer per CREV by design).
- Phasing: from the bulk's own scantk hc GVCF through a rough GenotypeGVCFs, then the phaser.
  Not bcftools (wasted work, indel calls and indel nomenclature differ from GATK).
- C code: shared between r-scan2 and scantk in a new library `libscantk` (scantk replaces SCAN2
  long-term). hc runs two programs: Java pass 1 over the reads, C pass 2 over pass 1's tables.
- Combine memory: drop read tags HaplotypeCaller never reads (verified in the GATK 4.7.0.0 source).
  No "slim stand-in" reads; revisit combine memory after IAP is understood.

## 2026-12-19: phase 2 plan, approved by Joe

`scantk hc -R ref.fa -I cell.bam --bulk bulk.crev -O cell.crev [-@ N | -L <whole chromosome>]`:
pass 1 (Java, over the reads) writes the GVCF, the activity file and tables (candidate sites with
cell and bulk evidence, cell AD at every bulk hSNP, CIGAR counts); pass 2 (C, libscantk) fits the
AB model per chromosome, estimates AB at the candidates, computes abc.pv, lysis.pv and mda.pv,
excess CIGAR scores against all training hSNPs, static filters and a high-sensitivity
`candidate` flag. Everything is stored in the cell's CREV. No FDR, no "rough call".

Steps: P1 libscantk + libRmath in scantk's build; P2 bulk step (bulk hc GVCF with MAPQ 1, rough
GenotypeGVCFs, het hSNPs, phasing, into the bulk CREV); P3 pass 1 tables; P4 threads; P5 pass 2;
P6 CREV append + lock + `hc gather`; P7 one command; P8 validation against full SCAN2 on
Gonzalez-Pena chr22 PTA C2 and MDA.

Decisions (Joe):
- Threads follow HaplotypeCallerSpark's `--strict` mode (FindAssemblyRegionsSpark.getAssemblyRegionsStrict):
  activity per position in parallel chunks, region boundaries in one serial pass per chromosome,
  regions processed in parallel; Java threads, not Spark. GATK's read downsampling draws from one
  shared random generator (order-dependent; GATK issue 5437; state also carries across contigs), so
  every draw is seeded from its genome position instead. Then threads, per-chromosome jobs and a
  whole-genome run give the same output. `--native-pair-hmm-threads` only threads GKL's AVX PairHMM.
- Bulk evidence at the cell's candidates comes from the bulk GVCF, not the bulk's reads (reads cost
  ~+35% CPU per cell; reading a 10 Mb bulk GVCF with all genotypes decoded took 9 s vs 533 s for
  the PTA cell's hc). Indel alleles are normalized before matching; a bulk indel near a cell indel
  marks the site as possibly germline; combine refines.
- The cell's AD is reported at every bulk hSNP, with or without alt reads.
- CIGAR background: all training hSNPs (scoring is fast now).
- dbinom: R's, from a standalone libRmath built from R 4.5.3's source (GPL-2+; scantk's source stays
  BSD, distributed binaries linking it are GPL). libscantk keeps taking dbinom from the caller.

### P1 done: libscantk and R's dbinom in scantk's build (2026-12-19)
- `c/libscantk` is a git submodule (https://github.com/jluquette/libscantk), built for the C tools'
  architecture; BLAS/LAPACK from Accelerate (macOS) or `-llapack -lblas`.
- `scripts/build-rmath.sh` builds R's standalone math library (libRmath.a) from R's source with a C
  compiler only, replacing R's full configure (which needs Fortran, lzma headers and more). Its
  dbinom equals the conda R 4.5.3's bit for bit on a 40,122-point grid (log and linear, n up to
  5000, p down to 1e-300), both with the conda R's compiler/flags and with plain `cc -O2`.
- The Gauss-Hermite rule r-scan2 uses (fastGHQuad::gaussHermiteData(128)) is stored exactly in
  `c/rough/gh128.h`.
- `scantk-tools libscantk-check` (first step of `make test`): 25 of 25 mutation-model values
  identical to r-scan2's; AB log q as expected with Accelerate.
- CI: submodules checked out, R source downloaded once and cached, liblapack/libblas on Linux.

### P6 (first part): adding members to a CREV, one writer at a time (2026-12-19)
- `scantk crev add FILE.crev NAME=PATH ...` (zipwrite.c `crev_zip_append`): reads the central
  directory, writes new members after the old end of the file, then a new central directory, so
  readers see the old archive until the add finishes. A same-named member is replaced (old bytes
  stay, unreferenced; a later compaction can reclaim them).
- `FILE.crev.lock` (created O_EXCL, holds "PID ORIGINAL_SIZE") enforces one writer; a failed add
  truncates back; `scantk crev recover` undoes a killed add when the PID is gone.
- tests/crev/run.sh checks: add + replace on normal and forced-ZIP64 CREVs (Python zipfile:
  members, contents, CRCs, all stored), reads unchanged through samtools, lock refusal, recovery.

### P2: `scantk bulk` (2026-12-19)
`libexec/scantk-bulk` (run as `scantk bulk`), per whole chromosome: scantk hc on the bulk (per-base
GVCF, MAPQ 60 calls with MAPQ 1 counts; the gvcf1.sh flags), a rough GenotypeGVCFs, the
pipeline's bulk filters for phasing (select_analyzable_sites, phasing_prepare_bulk,
phasing_prepare_filter_by_qual: biallelic, called, DP >= 11, GQ >= 30, QUAL >= the chromosome's
5% quantile computed and printed as R's cat(quantile()) does; checked against R), Eagle as in
snakefile.phasing_eagle, then `crev add --wait` of hc/CHROM.g.vcf.gz, bulk/CHROM.genotyped.vcf.gz
and bulk/CHROM.phased.tsv.gz (+ indexes; the phased table has phase_info.tab.gz's columns).
Sub-chromosome -L warns. Each chromosome is its own set of members, so per-chromosome jobs only
queue on the CREV lock (`crev add --wait SECONDS`).

Test: Gonzalez-Pena bulk, 22:20-30 Mb, from the existing bulk GVCF: 34 s (GenotypeGVCFs, filters,
Eagle, CREV add), 10,699 phased hSNPs; QUAL cutoffs SNV 122.64, indel 69.25. Comparison with the
pipeline's phasing (joint QUAL, so the set will differ) waits for the P8 full SCAN2 run on these
samples. The bulk CREV for chr22 (K scheme) took 9 s to make, 112 MB.

### P3: pass 1 tables from the GVCFs, not a new pass over the reads (2026-12-19, decided while Joe was away)
The per-base GVCF that hc already writes has, at every position, HC's own counts: the allele's
AD where HC called it, and AD[REF] / AD[<NON_REF>] (reads with any other base) elsewhere, from the
reads HC keeps (MAPQ 60, base quality 10), in active regions and out of them. That is D2's
"HC's AD in active regions, pileup counts with HC read filters elsewhere". So pass 1 needs no
extra Java pass: `scantk hc-sites` (C) merge-joins the cell's and the bulk's GVCFs by position
(exactly one record per position in BP_RESOLUTION) with the bulk's phased table.

Check on Lodato 4643 neuron3 (t4643_tiny_scantk_modern, 22:30-32.5 Mb), training hSNPs:
GVCF counts = legacy joint-HC counts at 700/918 (76%); combine's rescored counts = legacy at
742/916 (81%); GVCF = combine at 840/922. Differences are a read or two. Good enough for a
high-sensitivity first pass that combine refines.

Rows: every phased hSNP (all of them, D2) and every allele the cell's GVCF calls with >= 1 alt
read. Columns: chr pos dbsnp refnt altnt muttype sc.gt scref scalt sc.allele bulk.gt bref balt
balt.lowmq (bulk AD_MMQ1) bulk.allele bulk.indel.near (largest bulk indel alt count within 10 bp:
Joe's concern about indel naming between cell and bulk) phased.gt training.site. Sub-allele
counts: sc.allele / bulk.allele = 0 when <NON_REF> stood in for the allele.
PTA C2 22:20-30 Mb: 14 s, 16 MB; 10,699 hSNP rows + 10,732 cell alleles.

CIGAR counts: count-cigars (C) at the rows. The bulk's counts at hSNPs are the same for every cell,
so `scantk bulk` stores them (bulk/CHROM.cigars.tsv.gz); a cell then needs the bulk's reads only at
its own alleles (a few thousand sites, 0.65 ms each from the bulk CREV), not a second HC (D1).
Any CREV member opens in htslib as crev:F!/M##idx##crev:F!/M.tbi.

The Gonzalez-Pena bulk is single-end, and SCAN2's count_cigars.py (and ours) counted only paired
reads, so its CIGAR counts were all 0. Joe: not intended. Fixed in both scantk count-cigars and
scwga-pipeline's count_cigars.py (they stay identical): single-end reads count too. Paired samples
are unchanged (tests identical); that bulk now has mean dp.cigars 29 at its hSNPs.
Not in pass 1 yet: mutsig channels (only the MDA indel artifact test uses them) and panel columns.

### P4, slimmed (Joe, 2026-12-19): no threads in hc
Joe: threading was for a single BAM-to-rough-calls `scantk hc`. With hc only writing the GVCF and a
follow-up building the tables, users can parallelize GVCF generation however they like; the
follow-up needs whole chromosomes. So strict-mode threads are dropped (saves the 10-14 h). Kept:
- `--per-contig-random-state` (default true): every contig starts from the random state a run of that
  contig alone has. GATK's downsampler and QD jitter carry one process-wide state from contig to
  contig, so a chromosome's GVCF depended on which chromosomes ran before it in the same job.
  Single-contig runs are unchanged (e2e still identical to GATK); false restores GATK's behavior.
  SCMDA C1 chr21-copy + chr22 test: contig 22 identical to a 22-only run; carried state changes 92
  records. tests/hc/per_contig_random.sh (bundled slice, forced downsampling): 25,000 identical,
  187 differ when carried.
- hc-sites -r CHROM requires both GVCFs to have one record at every position 1..length (hc writes
  records over N bases too); otherwise it refuses, naming the first missing position. --partial for
  tests; -r CHROM:START-END warns. tests/hc/hc_sites.sh (50 kb "mini" chromosome).
Both tests run in `make e2e` (CI).

### P5: pass 2, `scantk hc-score` (2026-12-19)
C, on one chromosome's hc-sites table + count-cigars output for the cell and the bulk: r-scan2's
modern AB fit (gradient descent, whole-chromosome Kalman likelihood, Matern-5/2, thorough search,
seed 1; R's Mersenne-Twister + set.seed scrambling ported so the random starts are R's), Kalman AB
estimates at every row, abc/lysis/mda p-values and betas (libRmath dbinom), excess CIGAR scores
against the chromosome's training sites (D3, legacy=FALSE) and their 5% quantiles, SCAN2's static
filter tests (mode new, pipeline defaults), and `candidate` (D4): not phased/training, not dbSNP,
>= 1 alt read in the cell, bulk alt 0 at MAPQ 60 and 1, bulk depth >= 11, bulk GT 0/0, and for
indels no bulk indel reads within 10 bp. Cell depth, CIGAR and AB tests are written, not required.

Identity (tests/hc/identity_rscan2.R, PTA C2 22:20-30 Mb, 21,431 rows): fit a/b/c/d/logp, the four
CIGAR quantiles, dp, af, bulk.dp/af/binom.prob, ab, gp.mu, gp.sd, the five p-values/betas, both
CIGAR scores and the 10 static tests are bit-identical to r-scan2's functions on the same inputs;
-@ 1 output == -@ 8. Needed: R's quantile arithmetic exactly (1 + (n-1)p), NaN vs NA kept apart,
and -ffp-contract=off for the C tools (clang fused (1-h)q + h x into an FMA: 1 ulp).
3.2 s, 54 MB for the 10 Mb.

Fixes found on the way: hc-sites marked only SNVs as training sites; r-scan2 marks indels too (the
indel CIGAR null needs them). hc-sites' --haploid default was X,Y (wrong for female samples); now
none, set by the follow-up from the sample's sex.
Per-chromosome differences from r-scan2 (by design here): CIGAR null and quantiles per chromosome,
not genome-wide; no panel (csf.test TRUE); mda.indel.artifact.test NA for MDA indels (no mutsig).

### P6/P7: `scantk rough`, the follow-up command (2026-12-19)
`scantk rough -R REF --cell CELL.crev --bulk BULK.crev -L CHROM --gvcf G [--gvcf G2 ...]`, per whole
chromosome after scantk hc: concatenates GVCF parts (users may split hc however they like; parts in
order), hc-sites (refuses anything but a whole-chromosome per-base GVCF), count-cigars on the
cell's CREV reads at every site and on the bulk's CREV reads at the cell's own alleles (the bulk's
hSNP counts come from bulk/CHROM.cigars.tsv.gz), hc-score, then `crev add --wait` into the cell's
CREV: hc/CHROM.g.vcf.gz(.tbi), rough/CHROM.sites.tsv.gz(.tbi), rough/CHROM.abfit.tsv,
rough/CHROM.cigars.tsv.gz, rough/CHROM.bulk_cigars.tsv.gz. --sex male|female is required for X/Y
(male: X and Y haploid). hc-score options pass through. This replaces the planned `hc gather` and
the single `scantk hc` command (no threads in hc, Joe).
tests/hc/hc_sites.sh now also runs rough end to end on the 50 kb mini chromosome (whole GVCF and two
parts; members present; CREV reads unchanged; truncated GVCF refused), in make e2e.

### P8: first comparison with full SCAN2, and pileup rows (2026-12-19)
Gonzalez-Pena NA12878 chr22 (hs37d5): scantk bulk + scantk hc + scantk rough on PTA C2 and MDA C1
vs the scwga-pipeline (GATK4 joint, modern AB mode) on bulk + both cells. hc on PTA C2 in two parts
gives a byte-identical rough table to the whole-chromosome GVCF.
- SCAN2 calls PTA C2: 7 SNVs (MDA C1: none). Without pileup rows 6 were rough candidates; the
  seventh (22:41942744 G>T, 4 alt reads) was only <NON_REF> in the cell's reference block: per-cell
  hc made no allele (2 A + 2 T reads), SCAN2's joint calling did.
- AB fits close to SCAN2's (PTA C2 a -1.595 both, c -1.705 vs -1.778); 25,863 training hSNPs shared.
Pileup rows (hc-sites --reads/-T/--dbsnp; scantk rough by default, --no-pileup to skip): at
reference-block positions with >= 2 <NON_REF> reads, one sequential pass through the cell's reads
adds every non-reference base and every indel (anchored there or one base before) with >= 2 reads.
SCAN2 sites with >= 2 cell alt reads, bulk alt 0, not training, missing from the rough table:
  PTA C2 SNV 69 -> 12 of 2,948 (static-filter-passing 10 -> 1 of 377); indel 484 -> 141 of 1,628 (144 -> 21 of 617)
  MDA C1 SNV 103 -> 6 of 1,285 (9 -> 2 of 95); indel 197 -> 125 of 1,646 (15 -> 3 of 65)
All 7 SCAN2 PTA C2 calls are candidates. Candidates grow (PTA C2 SNV 11.5k -> 225k; Joe: fine,
combine can ignore them). Cost: the pileup itself ~13 s on PTA C2 (first, per-position random
access version > 45 min: CRAM slice decode per query; then tabix bulk lookups parsing 16 kb windows
of per-base GVCF -> bulk records kept in memory during the main loop). rough on PTA C2: 200 s ->
763 s, 150 -> 336 MB: hc-sites 81 s, count-cigars 313 s (random access, 4x rows), hc-score 369 s
(mutation models 80% of it, 1 thread). Next: stream the cell's CIGAR counts in the pileup pass;
bulk CIGAR counts; hc-score threads / abc-only for some rows (Joe deciding).

### Forcing the bulk's sites into per-cell hc (2026-12-20)
Joe: if the bulk is dropped from the per-cell step, combine must fix every germline site per-cell hc
missed, which may be too slow. Test: scantk hc --alleles BULK_NONREF.vcf.gz (GATK force-calling:
positions marked active, alleles injected into assembly and PairHMM; works in BP_RESOLUTION GVCF
mode) with the bulk's 55,744 non-reference chr22 sites (from scantk bulk's GenotypeGVCFs), vs plain hc,
Gonzalez-Pena chr22 (whole; future tests of this kind use 10 Mb, Joe), all four runs side by side.
At the bulk's 39,860 phased SNV hSNPs:
| | own allele in GVCF | alt reads but only <NON_REF> | AD = SCAN2 joint (25,863 shared) | alt = SCAN2 |
|---|---|---|---|---|
| PTA C2 plain / forced | 35,049 / 38,608 | 2,522 / 178 | 22,764 / 23,177 | 24,074 / 24,089 |
| MDA C1 plain / forced | 24,709 / 33,783 | 4,743 / 289 | 24,605 / 24,560 | 25,248 / 24,983 |
Away from the forced positions: 62k (PTA) / 36k (MDA) of 51.2M records differ; called-allele records
22,712 -> 25,077 (PTA), 11,685 -> 12,154 (MDA): forced active regions assemble their neighbourhoods.
Cost: CPU 1,082 -> 1,096 s (+1.4%) PTA, 507 -> 540 s (+6.6%) MDA; peak RSS 1.28 -> 1.52 GB, 1.02 -> 1.45 GB.
Indel hSNPs (5,123 phased; 3,266 shared with SCAN2 training), plain / forced:
| | own allele | alt reads but only <NON_REF> | AD = SCAN2 | alt = SCAN2 |
|---|---|---|---|---|
| PTA C2 | 4,049 / 4,624 | 57 / 1 | 2,243 / 2,568 | 2,498 / 2,758 |
| MDA C1 | 2,825 / 4,353 | 70 / 5 | 2,284 / 2,941 | 2,563 / 3,071 |
Indels gain more than SNVs: forced assembly fixes allele representation, so counts move toward
SCAN2's joint calls (MDA C1 alt agreement 78% -> 94%). Joe: no population-panel forcing; bulk only.
Extra calls away from forced sites (task 1). Forced vs plain call records at the same pos/ref/alt/GT:
PTA C2 2,929 new, 564 lost; MDA C1 752 new, 283 lost. Of the new ones, 2,569 (C2) / 489 (MDA) are
0/0 records that name an alt allele (evidence that would otherwise sit in <NON_REF>): harmless.
Non-reference calls: C2 360 new vs 339 lost; MDA 263 new vs 223 lost; equal shares in the SCAN2 table
(~1/3, nearly all scalt >= 2), median 2-3 alt reads, none SCAN2 filter-pass in either set. Forcing
re-assembles the neighbourhood and shuffles low-evidence calls without a net gain or loss; no SCAN2
call is affected. Decision: force all bulk non-reference sites; no narrowing.
Forcing wired in (task 2): scantk bulk adds bulk/CHROM.forced.vcf.gz(.tbi) (GT="alt" records of
GenotypeGVCFs' output, genotypes dropped); scantk hc --bulk BULK.crev (repeatable) extracts those
members for the -L chromosomes (unzip: conda's bcftools does not load the crev: plugin), merges them
(bcftools concat -a -D) and passes the union to --alleles. 10 Mb check (PTA C2, 22:20-30 Mb): --bulk and
--bulk twice are byte-identical (non-## lines) to the manual --alleles run with the genotyped file;
277 s wall each. tests/hc/hc_sites.sh checks the same on the mini chromosome, plus --bulk without -L.

### scantk pack (2026-12-20)
Step 1 of the three-step model: `scantk hc --bulk` then `scantk pack -T REF -g GVCF [-g ...] -o CELL.crev CELL.bam`.
One pass over the BAM writes the CREV's reads (crev make's code, now crev_build() with hooks), stores
each GVCF as hc/NAME, and builds evidence.tsv.gz (chr pos refnt altnt muttype scref scalt): pileup
alleles at reference-block positions with AD[<NON_REF>] >= 2 that the GVCF does not name. GVCF readers
are worker threads running ahead of the read pass, one chromosome each. Pileup code moved from
hc_sites.c to gvcf_pile.c (hc-sites output on C2 chr22 byte-identical before/after).
chr22 (whole, unforced GVCFs): PTA C2 39.9 s CPU, 21.6 s wall (-@ 4), 36 s CPU / 31 s wall (-@ 0),
0.5-0.8 GB; MDA C1 34 s CPU. Whole genome by x80: ~50 CPU-min per PTA cell (estimate was 1.5 CPU-h).
Reads == crev make's (samtools view md5); two GVCF parts == whole; -@ 0 == -@ 8.
vs hc-sites --reads pileup rows (C2): 228k rows identical with counts; 441 only in pack, all at or
next to an hSNP (hc-sites piles up only away from hSNPs); 4,682 only in hc-sites, all indels the GVCF
already names in padded form (CTTT>CTT vs CT>C): hc-sites duplicates them (interim rough only; not fixed).
Tests: tests/hc/hc_sites.sh (pack section), tests/crev/run.sh PASS (run with env-torch's python3:
env-scan2orig's and env-arm's python stdlib .py files are gone from the scratchpad).

### Rust toolchain (2026-12-20)
Joe approved Rust for combine's non-GATK parts. Downloads (approved): rustup-init (aarch64-apple-darwin,
11,461,264 bytes, sha256 217d1f33...67796f8, matches the published .sha256), stable toolchain via rustup
--profile minimal (rustc/cargo 1.100.1, 469 MB installed in scratchpad/rust), crate libc 0.2.192
(866,801 bytes, sha256 8cccbe50...ba924308). No other crates: htslib (env-r45, 1.25) and scantk's C
through hand-written FFI. Check: a Rust program read a 10 Mb per-base GVCF (10M records) via hts_getline
in 0.46 s.

### combine C1: region job skeleton and viewer (2026-12-20)
Joe approved the C0 formats (binary sample blocks with a Rust viewer; zip container; noise and germline
background tables as specified; the gather table complements the site block; no waiting for the bulk in
scantk, the pipeline orders jobs). Built rust/combine (no crates; FFI to htslib and the CREV code through
c/combine/shim.c; `make` builds it when cargo is on PATH).
- `scantk combine region -r REGION -o OUT.cmx [-b BULK.crev ...] [-@ N] CELL.crev ...`: catalog = union
  of the non-reference alleles any sample's GVCF calls (normalized; a site belongs to the region holding
  its position); per-sample blocks dp, dp1, ref, alt, ref1, alt1, src (GVCF, else pack's evidence, else
  NA for C3); site block with cells_cov/cells_alt/alt_total; empty near-miss table; manifest with each
  CREV's size and manifest checksum. Written to OUT.part and renamed.
- Alignment: every sample block's header carries n_sites and the SHA-256 of the site keys (chr, pos,
  refnt, altnt); the manifest too. Readers check both and refuse a mismatch.
- `scantk combine view [--manifest|--sites|--check|--sample NAME...]`.
- Name clash: `scantk combine` was already the exact pipeline's Java GVCF merge. Decision: only
  `combine region` and `combine view` go to the Rust tool, so nothing existing breaks.
Checks. 10 Mb (22:20-30 Mb), bulk + PTA C2 + MDA C1: 25,933 sites, 4.6 s wall (13 s CPU, -@ 3), 60 MB.
One job == ten 1 Mb jobs, byte for byte (sites and every block). Independent check (bcftools + awk,
tests/combine/check_region.sh): catalog == union of the three GVCFs' alleles; all 47,615 GVCF-named counts
equal. A block from another region file, a site block from another file, a block under another sample's
name and two samples with one name are all refused. Mini end-to-end test: combine PASS.

### Step 2 renamed: combine -> collate (2026-12-20)
Joe chose `collate` for step 2 (joint clashes with the scantk_joint rule; multi, census, recur and share
were also considered). `scantk collate region|view` (gather later), region files `.collate`, code in
rust/collate, c/collate, tests/collate. Plain `scantk combine` is again only the exact pipeline's Java
GVCF merge. Mini test and the 10 Mb checks pass unchanged under the new name.

### pack: background tables (2026-12-20)
`scantk pack` now writes `stats/noise.tsv.gz` always and `stats/germline.tsv.gz` with `-b BULK.crev`
(repeatable; reads each bulk's `bulk/CHROM.genotyped.vcf.gz`, refuses a bulk without it). Tallied by the
GVCF reader threads, from the GVCF only. Noise: reference-block positions away (+-10 bp) from the bulks'
variant sites, by trinucleotide context (32, C/T middle), MAPQ class (60: DP/AD, 1: DP_MMQ1/AD_MMQ1),
depth bin (349) and non-reference reads (0-19, 20+). Germline: at each bulk het/hom-alt allele, the cell's
depth and alt reads (the GVCF's AD for that allele; 0 if the position shows no non-reference read; else
counted as unresolved in the manifest). Manifest `pack.background` has the counts and bin definitions.
Checks: tests/hc/pack_bg_check.sh recounts both tables independently (awk from the GVCF, reference and
bulk VCF): equal on the mini test and on whole chr22 (PTA C2 with hc --bulk: 84,160 noise rows, 5,024
germline rows). Cost: not measurable (chr22 PTA C2, 38.7 vs 36.2 CPU-s at load ~6). Unresolved bulk sites:
C2 1.2%, MDA C1 3.4% with hc --bulk (6.2% / 10.3% without).

### C2: sharing test, first cut (2026-12-20)
`scantk collate region` now needs `-T REF`. Statistic per position: cells with >= 1 non-reference read
(MAPQ 60). Null: each cell's rate for the position's context and depth from its noise table (shrunk to
the depth's all-context rate, 1000 pseudo-positions; sparse depth bins pooled to 10,000 positions);
cells independent; exact Poisson-binomial upper tail (unit-tested against brute force), after a
conservative Poisson screen. Positions a GVCF call covers are skipped; gains take the cells' evidence
alleles there (indels also from the position after the anchor); near misses (p <= 1e-4) and gains without
an evidence allele go to nearmiss.tsv.gz. `--calibrate N:FILE` tests every Nth position away from bulk sites.
Region boundaries: the job also screens the position after its end, so an indel anchored at the last
position gets the same test as in one job.
Data: 10 Gonzalez-Pena PTA cells + bulk, 22:20-30 Mb (hc --bulk ~275 s, pack ~26 s per cell).
Results: 34 s wall (95 CPU-s, -@ 4), 0.7 GB. Ten 1 Mb parts == whole (sites, near misses, every block).
GVCF-named rows still pass check_region (65,489 sites; 227,820 counts).
FINDING, unsolved: the test is badly miscalibrated with 10 cells. At random positions, p <= 1e-6 for
0.16% (1,600x nominal; 1.4e-3 away from homopolymers, 6.3e-3 near runs >= 5). 11,184 sites gained, mostly
noise. With 2 cells it looked fine (discreteness hid it). The outliers have 8-10 cells with 1-3 reads
and a clean bulk (248 of 286): position-specific error (homopolymer indel slippage; depth-1 positions;
others), shared across cells, so cells are not independent. Needs a model change (proposed to Joe).

### Pipeline structure through refine: plan and decisions while Joe is away (2026-12-20)
Joe tabled the sharing-test fixes (plan doc tab "Sharing test calibration (tabled)") and asked to finish
the pipeline structure through refine, deciding and logging here while he is away. Plan: C3 targeted
counts, C5 gather, refine per cell/chromosome (hc-score), refine genome-wide (FDR, rescue, burdens),
Snakemake rules, end-to-end check on 10 Mb. 83-cell exact jobs raised to 8 slots ("8 18") at Joe's request.
Decisions (for review):
- D-a. C4 (indel reassembly) deferred, as recommended: indel counts come from the GVCFs, pack's evidence
  and C3's pileup. Indel calls will be rougher than SCAN2's until C4.
- D-b. C3 counts every sample (bulk too) at every catalog site in one region-job pass over its CREV
  reads, with pack's pileup rules (so they equal the evidence table exactly) and count-cigars' rules for
  CIGAR counts (so they equal count-cigars exactly, including its convention of counting reads over the
  0-based interval [pos, pos+1)). GVCF counts stay preferred where the GVCF names the allele: pileup and
  HaplotypeCaller's realigned AD often differ by a read (1 Mb, PTA C1: SNV ref and alt equal 69.5%,
  within 1 alt read 94%; indels equal 27.9%, within 1 read 94.2%). src records which was used.
- D-c. Evidence rows (src 2) get MAPQ >= 1 counts (ref1/alt1) from the C3 pass: same pileup rules.
- D-d. Gather phases with a copy of scantk bulk's steps 3-4 (libexec/scantk-phase; scantk bulk left
  unchanged). Default: the same sites as scantk bulk, so the phasing equals bulk/CHROM.phased.tsv.gz
  (checked: identical on chr22, 44,983 sites, 21 s) and refine can be compared with SCAN2.
  --phase-cell-germline adds the germline hets found by sharing across cells (Joe's idea that better
  germline calls help phasing), off by default until it is evaluated.
- D-e. Germline classes in gather: the bulk's genotype where bulk/CHROM.genotyped.vcf.gz calls the
  allele (het or homalt); otherwise "het" from the cells when >= 5 cells are covered, >= 60% of them
  show alt reads, and the bulk shows alt reads (germline_src = cells). Thresholds are options
  (--min-cells, --cell-frac). With several bulks, genotypes are merged (highest class); phasing uses the
  first bulk's genotypes (a stated limitation until multiple bulks are designed).
- D-f. gathered/sites.tsv.gz has dbsnp, germline, germline_src (added), bulk_gt (added), phased_gt and
  panel_all (always "." until C6). One gather per chromosome writes CHROM.json (the region files in
  order with checksums) instead of one individual-level file: refine works per chromosome.
C3 built (c/collate/targeted.c, reusing gvcf_pile.c's pile_read). 10 PTA cells + bulk, 22:20-30 Mb:
76,673 sites, 46 s wall (120 CPU-s, -@ 4; +25 CPU-s for the targeted pass over 11 samples), 0.84 GB.
Ten 1 Mb parts == whole. tests/collate/check_targeted.sh: all 700,150 site rows' CIGAR counts equal
count-cigars; all 40,973 evidence rows equal the targeted counts. No src 0 left (PTA C1: GVCF 58,913,
evidence 3,215, targeted 14,545; bulk: GVCF 71,387, targeted 5,286).
Gather built (rust/collate/src/gather.rs, libexec/scantk-phase): 1 Mb test, 2 cells: 925 germline from
the bulk, 746 phased (every phased hSNP in the region found its catalog row), 840 dbSNP IDs, 21 s
(Eagle on chr22 dominates).
Refine per cell/chromosome built (rust/collate/src/refine.rs, `scantk refine`): hc-sites-format table
and CIGAR tables from CHROM.json, then scantk hc-score unchanged. 1 Mb, PTA C1: 1.4 s, AB fit on 420
training hSNPs.
- D-g. refine's table columns (documented in refine.rs): sc.gt is "NA" (hc-score passes it through);
  bulk.gt from gather's bulk_gt (0/0 when covered and not genotyped); bulk.indel.near from the
  catalog's indels only (hc-sites looked at every bulk GVCF indel allele); haploid chromosomes not
  handled yet (training = phased 0|1 or 1|0).

## 2026-12-19: overnight Umbreit exact baseline, sized by calibration (plan and estimate, not a result)

Calibration of the exact MAPQ 60 run (scantk hc, dbSNP, one 50 kb window at chr22:30.00 Mb) by number of
samples: 10 -> 83 s CPU, 21 -> 562 s, 41 -> 1,994 s (0.56-0.89 GB RSS). Cost grows ~n^2 (more reads x more
haplotypes), so the estimate for 83 samples was ~7,600 s per 50 kb, ~42 CPU-h per Mb. The earlier
6 CPU-h/Mb estimate scaled linearly and was wrong. Plan as of 12-19: 10 Mb (chr22:23-33 Mb) in 1 Mb blocks,
each block's GVCFs, exact (50 kb chunks) and combine (250 kb chunks) before the next, ~38 h on 12 slots,
stoppable at any block boundary.

Follow-up (2026-12-23): the Mac's 83-sample exact run over the 10 Mb used 1,559,357 CPU s (~43 CPU-h/Mb, as
estimated). The O2 rerun (x86, GKL AVX-512 PairHMM and Smith-Waterman) used 202,024 CPU s (~5.6 CPU-h/Mb).

## Depth profiles and genome-wide refine (2026-12-20, Joe away)

Region jobs now also write `depth/CELL.tsv.gz`: positions by (cell DP, bulk DP), GVCF DP, clamped at 500,
bulks summed, a position without a record = DP 0 (r-scan2's depth profile from the GVCF instead of
`samtools depth`). tests/collate/check_depth.sh recounts it from the GVCFs with bcftools + awk: equal for
both cells on 22:20-21 Mb (1,000,000 positions). The site block is unchanged by this.
`scantk refine` gained `--annot-out` (talt and unique.cells, counting the bulk as r-scan2 does,
row-aligned with the score table) and `--depth-out` (the cell's depth profile summed over regions).
`libexec/scantk-refine-genome.R` is the genome-wide part for one cell (see its header): candidates,
static filter, resampled training sites, FDR priors and FDR, pass/training.pass, autosomal burdens, all
with r-scan2's own functions.

10 PTA cells + bulk, 22:20-30 Mb, from the step-1 CREVs: region 62 s (0.68 GB), gather 20 s (Eagle;
1.18 GB), refine 21-29 s per cell, refine-genome 8.5-9.6 s and 0.48 GB per cell.

Against the SCAN2 baseline (p8base: whole chr22, PTA C2 + MDA C1 + bulk), C2 in 20-30 Mb:
- SCAN2 passes 2 SNVs there (7 on chr22). We pass 2 other SNVs; SCAN2's two are candidates for us with
  the same counts (alt 4, dp 7) and nearly the same p-values and betas, but lysis FDR 0.034-0.038
  instead of 0.007-0.008. The difference is the FDR prior in the (AF, DP 7) bin: nt/na 2.35/0.65 for
  us vs 3.78/0.22 for SCAN2. Our prior is fit on 10 Mb, SCAN2's on all of chr22; refitting ours with
  only SCAN2's candidate sites leaves it unchanged, so it is the region size, not the larger candidate
  pool. Expected to settle on whole-genome runs; to check on a whole chromosome.
- Our candidate pool is ~12x SCAN2's (17,574 vs 1,467 SNV+indel; 891 shared): every GVCF ALT allele of
  any of 10 cells plus sharing gains, vs GenotypeGVCFs' calls for 2 cells. 12,500 of our SNV candidates
  have cell alt <= 2. They do not change the prior (above), but they make the tables larger.
- AB estimates at the 6,437 shared training sites agree once phase orientation is matched (Eagle labelled
  haplotypes the other way at half the sites): correlation 0.989, median |d gp.mu| 0.013.
- C7 passes 0 and C2 2 SNVs, others 8-32: 10 Mb is small for per-cell priors and burdens (indel burdens
  are NA: 27 resampled germline indels < 100).

Decisions:
- D-g. refine's table columns (documented in refine.rs): sc.gt "NA"; bulk.gt from gather's bulk_gt
  (0/0 when covered and not genotyped); bulk.indel.near from the catalog's indels only; haploid
  chromosomes not handled yet (training = phased 0|1 or 1|0).
- D-h. Depth profile from GVCF DP (not samtools depth): no extra pass over reads, and consistent with
  the counts used. GVCF DP counts reads HC kept (MAPQ >= 20 by default, filtered reads out), so
  callable bp can be a little lower than SCAN2's; to check on a whole chromosome.
- D-i. unique.donors = 1 (no cross-sample panel yet): shared indels are suppressed as SCAN2 does for one
  individual. csf.test stays TRUE.
- D-j. Not built yet: sensitivity models, mutation signature rescue (needs all cells; r-scan2's
  mutsig_rescue() takes SCAN2 objects, so it needs a thin adapter), sex chromosome burdens.
- D-k. refine-genome is an R script (r-scan2's functions) and not C: it is 8-10 s per cell on 10 Mb;
  port later only if profiling says so.

## Pipeline rules: --pipeline three_step (2026-12-20, Joe away)

scwga-pipeline: `scan2 config --pipeline three_step` (default classic, unchanged) includes
snakemake/snakefile.three_step in place of snakefile.call_mutations: bulk CREV + scantk bulk per chromosome;
scantk hc --bulk per cell and chromosome; scantk pack per cell; collate region per 10 Mb
(`--three-step-region-mb`); gather per chromosome; refine per cell and chromosome; refine-genome per
cell. Outputs: three_step/calls/CELL.{calls,burden,summary}.tsv and CELL.rda. A hidden
`--three-step-test-region CHROM:START-END` limits hc, pack (--partial) and collate to one region, for tests.

- D-l. **Not run under Snakemake yet: the pipeline's Python environment is broken.** env-scan2orig lost
  its Python sources (0 .py files in its stdlib, dated 2026-12-20 00:00; also the encodings caches and
  the os.py landmark). Most likely macOS's daily /tmp purge, which deletes files under /private/tmp not
  accessed for 3 days: Python reads cached .pyc files and never the .py sources, so they aged out. The
  same purge emptied the old r-scan2 checkouts (work/r-scan2, r-scan2). I restored 3,591 sourceless .pyc
  files from __pycache__ (adds files only), but that is not enough; the environment needs reinstalling
  (a download: needs Joe's OK). The running 83-cell scheduler is unaffected (its modules are loaded), and
  the chr1 chain after it does not use Python. **Anything in the scratchpad untouched for 3 days can be
  deleted this way**: scantk work is pushed; primary data is in /Users/jluquette/claude.
- D-m. Instead of the Snakemake test, every rule's command was run by hand on the same data (r10 above:
  10 cells, 10 Mb) and on whole chr22 (below). Snakemake parsing of the new file is untested.

## Whole chr22 vs the SCAN2 baseline, same cells (2026-12-20, Joe away)

p8test/w22: PTA C2 + MDA C1 + bulk, all of chr22, from the BAMs: hc 1,242 s (C2) and 591 s (C1),
1.9 GB; pack 33 s and 28 s; six 10 Mb collate regions 75 s; gather 21 s; refine 41 s and 21 s;
refine-genome 10 s and 4 s. Compared with p8base's scan2_object.rda (`p8test/w22/compare.R`):
- Callable bp per depth quartile within 0.2% of SCAN2's (GVCF depth profile, D-h, is fine).
- Training sites: 96% shared (26,592 vs 26,934 SNVs).
- C2 SNV passes: 29 ours vs 7 SCAN2, 5 shared. Of SCAN2's other two, one has FDR 0.082 for us
  (prior na 1.71 vs 0.10 at AF 0.5, DP 10: on a whole chromosome our larger candidate pool does raise
  the artifact prior, correcting the 10 Mb note above) and one is not in our table (no cell row).
- **The baseline has a bug that explains 23 of our 24 extra SNV passes**: p8base ran from the
  work/scantk-run checkout, whose count_cigars.py still requires r.is_paired; the Gonzalez-Pena bulk BAM
  is single-end, so all 63,361 bulk CIGAR rows are 0 and SCAN2's CIGAR tests are NA at 55% of its
  candidates (they can never pass). scantk-p2's count_cigars.py has the fix. A fair baseline needs a
  rerun with the fixed script (needs the pipeline's Python environment, D-l).
- **Fixed here (D-n): bulk alt at alleles the bulk's GVCF does not name.** Region jobs took the bulk's
  alt from the targeted pileup (0 where reads show an insertion as mismatches at read starts) and left
  MAPQ 1 alt NA in reference blocks with <NON_REF> reads at MAPQ < 60 only (hc-score's lowmq test passes
  NA). Now: a reference block's NA alt1 comes from the pileup (any sample), and the bulk's alt and alt1
  at unnamed alleles are at least its <NON_REF> reads there (conservative: with max bulk alt 0 it only
  removes candidates). C2 indel candidates 8,430 -> 6,047, indel passes 22 -> 10; SNV candidates
  13,212 -> 12,522.
- Left: 5 extra passes (4 indels, 1 SNV) where SCAN2's joint HaplotypeCaller assigns bulk reads to the
  allele by reassembly but the bulk's reads show nothing at that position (e.g. 22:24930919 G>T: no T in
  any bulk read; SCAN2 bulk alt 3). Only C4-style reassembly of the bulk at catalog sites can see these.
  Recommend C4 (or a bulk reassembly pass at candidate sites) before trusting indel calls.
- Indel sensitivity/burdens: NA on chr22 alone (< 100 resampled germline indels), as in SCAN2.

## Correction to D-h: GVCF depth is not identical to the BAM depth profile (2026-12-20, Joe asked)

The pipeline's depth profile is `samtools depth -a --min-MQ 60 --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY`
on the BAMs (all base qualities, deletions not counted). The three-step tables use GVCF DP instead, which is
HaplotypeCaller's count (its read filters, no soft-clipped bases, downsampling). Measured on whole chr22 against
p8base's depth tables (same cells): **not identical**. The (cell DP, bulk DP) table differs in 14,035 of 251,001
cells for PTA C2 (0.65% of positions moved) and 15,266 for MDA C1 (0.43%); mean cell DP 16.737 vs 16.719 (C2),
8.151 vs 8.174 (C1); bulk mean equal to 0.01; positions with bulk DP >= 11 differ by 0.01%; callable bp per
quartile within 0.2%. Options for Joe: keep GVCF DP, or have pack count samtools-depth-identical depth in its
single pass over the reads (it already reads every read) and store it in the CREV for collate to use.

## --pipeline three_step under Snakemake (2026-12-20)

New pipeline Python environment, built with miniforge (Joe: miniforge, never micromamba; environments in
/Users/jluquette/claude so the /tmp purge cannot delete them): /Users/jluquette/claude/envs/scan2-pipe (see its
README). Java and GATK for scantk hc come from env-jdk-arm and the GATK 4.7.0.0 jar, as the 83-cell jobs.
p8test/pipe3: `scan2 config --pipeline three_step --three-step-test-region 22:20000001-30000000`, 10 PTA cells,
bulk CREV reused: 43 jobs, 1,260 s wall at --joblimit 4 (8 cores busy with the 83-cell jobs). All 10 GVCFs equal
the hand-run ones (body) and the site catalog equals c2cells/whole.collate. Calls: C1 31 SNVs + 1 indel, C2 2 SNVs,
C7 none (candidates lower than r10's only because of D-n). Fix found: the target rule must sit in the Snakefile
(as the classic pipeline's call_mutations rule); in the included file Snakemake took the bulk CREV rule as default.

## D-o: exact depth profiles from the reads (2026-12-20, Joe: "calculate the exact depth in pack")

Every CREV now carries per-position depth tracks, counted in crev_build's one pass over the reads (so
both `crev make`, used for the bulk, and `pack`, for cells, write them): members `depth/CHROM.u16.gz`
(+ `.gzi`), uint16 little-endian per position from 1 (clamped at 65535), BGZF, seekable by position
with bgzf_useek. Rules = SCAN2's depth profile: `samtools depth -a --min-MQ 60 --excl-flags
UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY` (M/=/X bases; deletions and skips not counted; overlapping
mates counted twice, as samtools depth without -s). Manifest key `depth` (rules, reads counted, contigs).
Decisions: raw u16 rather than delta coding (delta saved only 16%: 9.8 vs 8.2 MB for C2 chr22) because
raw allows random access; tracks are always written (cost ~1 s per chr22 cell; ~10 MB per chr22 PTA
cell, about 0.6 GB per genome); collate uses the tracks only when every sample's CREV has them, else
GVCF DP as before (older CREVs), and says which in the region manifest's depth_profile note.

Checks: the C2 (PTA), C1 (MDA) and bulk (single-end) tracks equal `samtools depth` (samtools 1.25) at all
51,304,566 chr22 positions. Whole chr22 rerun (p8test/w22d, bulk CREV given the track with crev add): the
(cell depth, bulk depth) tables are identical to p8base's SCAN2 depth tables for both cells (0 of
251,001 cells differ; GVCF DP differed in 14,035 / 15,266). Calls unchanged; C2 callable bp q1 and q2-3
now equal SCAN2's exactly. pack wall time 34 s / 28 s (was ~30 s). tests/collate/check_depth.sh now
recounts from BAMs with samtools depth (GVCF inputs still use DP); hc_sites.sh uses it: PASS.

## Experiments A and B (2026-12-20; plan doc tab "Expts: Dec 20")

A: p8base2 = p8base with count_cigars.py fixed for single-end reads (copy with times kept, scripts copied with
times kept, only count_cigars.py new; bulk cigars.tab.gz removed and rebuilt with --forcerun, --rerun-triggers
mtime): 14 jobs (bulk CIGAR count, pregenotype, excess CIGAR scores, call_mutations, summary), ~2 min. GATK, phasing,
depth and AB model reused. Needed the scan2-pipe env first on PATH (count_cigars.py uses `/usr/bin/env python`).
The call_mutations_benchmarks job fails (collect_benchmarks.sh cannot read scan.yaml's analysis with the
damaged env); timing only, skipped. Bulk CIGAR rows with counts: 63,351 of 63,362 (was 0). Fixed SCAN2: C2 23 SNV
(was 7), C1 1 SNV (was 0), no indels.
B (p8base2/compare_B.R, B_differences.tsv): C2 ours 39 (29 SNV, 10 indel) vs 23, 21 shared; C1 2 vs 1, 1 shared.
Causes: all 10 indels pass only in ours because SCAN2 sets unique.cells 0 without a panel and so suppresses all
indels, while our refine-genome counts the run's cells + bulk (decision for Joe); 7 SNVs are the FDR prior (same
lysis pv/beta, na differs up to 7x, all near the 1% cut); 1 SNV + 5 indels need bulk reassembly (C4); 2 SNVs are the
CIGAR HS cut; 1 C1 SNV has 5 cell alt reads in our GVCF vs 2 in SCAN2's joint calling.

## Indels without a panel: match SCAN2 (2026-12-20, Joe: "Yes, match SCAN2")

refine-genome now sets unique.cells and unique.donors to 0, as SCAN2's annotate_gatk_panel does without a
panel, so call_mutations' rule (max unique.cells <= 2) suppresses all indels. collate's count of the run's cells
+ bulk with alt reads is kept as run.unique.cells (not a panel; for later). Whole chr22 (p8test/w22d/v2): SNV calls
unchanged (C2 29, C1 2); indels 10 -> 0 for C2, 0 for C1, as fixed SCAN2; indel burden rows ncalls 0, burden NA/0/0
(SCAN2: NaN/0/0).

## C-a and bulk rescoring (2026-12-20)

Goal set by Joe: match old SCAN2 output as closely as possible with a pipeline that scales to 1000s of cells;
improvements over SCAN2 are tabled (Feature requests: "Improve assembly evidence at questionable loci").

C-a (p8test/ca; GATK 4.6.2 jar now kept in /Users/jluquette/claude/envs/gatk-4.6.2.0, env-scan2orig's copy was
purged). At the 6 sites where SCAN2's bulk had alt reads and ours had none: GATK on the bulk alone calls nothing;
the bulk alone forced to the cell alleles (--alleles) gives exactly the joint (bulk+C2+C1) bulk AD, which equals
the baseline's. At 22:24930919 the raw bulk BAM has no T base; GATK's 3 alt reads end in the 20-T run just
before the site (two with a soft-clipped T, one with no base there).

Rescoring (p8test/brescore): GATK on the bulk alone, forced to every C2/C1 catalog allele in 22:20-30 Mb, at
MAPQ 60 (bref/balt/bulk.gt) and MAPQ 1 (balt.lowmq); bulk columns and tests recomputed as hc_score.c.
- Agreement of "bulk has alt reads" with SCAN2 at SCAN2 bulk 0/0 sites, pileup -> rescored: C2 SNV 98.25 -> 98.46%,
  C2 indel 75.4 -> 88.8%, C1 SNV 99.74 -> 99.48%, C1 indel 89.8 -> 96.0%. Taking the larger of the two counts is
  worse for indels. The rest is joint calling with the cells' haplotypes (bulk-alone forcing misses some
  single alt reads next to other variants, which the pileup and SCAN2 both count).
- Calls (whole chr22, 20-30 Mb patched): C2 loses exactly 22:24930919 (SCAN2 rejects it), nothing else changes;
  C1 unchanged. Rescoring only indels changes no calls (indels are suppressed without a panel).
- Cost: 34 CPU-min per 10 Mb for both passes, under 0.9 GB per 1 Mb job. With -L windows of +-150 bp around the
  catalog sites (0.25 Mb of 1 Mb), the counts are identical at all 1,251 sites and CPU drops 35 s -> 23 s.

## Joint reassembly back in collate (C4, every sample participating; 2026-12-20)

Joe: reassembly is the meat of collate; bring ScantkCombine back with every cell in reassembly and PairHMM
(the maximum baseline to work backward from with IAP, informed allele pruning: now meaning pruning as many
participants as possible from reassembly, informed by single-cell metrics).

`scantk collate region --reassembly all` (the default; `none` keeps the old behaviour) runs `scantk combine`
over its region with every sample's GVCF slice (written from the CREV and tabix-indexed: combine reads GVCFs
only as files) and reads (crev:...!/reads.cram), settings --gatk-accuracy max --reassembly-scope all
--no-screen --no-read-gate --min-finder-pl 0, --mmq 60 --low-mmq 1, and --dbsnp (now a collate option).
Its AD and AD_MMQ1 replace the other counts (src 4) at the alleles it reports, with its genotype in a new
block column gt; alleles only it finds join the catalog (source "reassembly"); combine.log is kept in the
region file. refine treats src 4 as the sample's own call and takes the bulk's genotype from it.
The Snakemake rule passes --reassembly (config three_step_reassembly, default all), --dbsnp and -Xmx.
hc_sites mini test: PASS with --reassembly none (two regions == whole does not hold with reassembly).

Results, bulk + C2 + C1, 22:20-30 Mb (p8test/w22r; other chr22 regions from w22d), against fixed SCAN2:
- bulk alt, ref and genotype equal at 100% of shared sites (SNV and indel; before: SNV ~97%, indel 76-92%);
  cell alt 99.8-99.9%, cell ref 99.3-99.9%, bulk MAPQ 1 alt ~99%.
- calls: C2 loses 22:24930919, as SCAN2; nothing else changes. The other C2 difference in the region,
  22:22830035, is a CIGAR HS-score case (same counts).
- cost: 683 s for the reassembly (one combine, single thread), 1.8 GB.

Cost, bulk + 10 PTA cells (pipe3's CREVs), 22:20-30 Mb as ten 1 Mb jobs (p8test/r10s): 4.64 CPU-h in all,
13-43 min per 1 Mb job (single thread), at most 2.8 GB; 25,141 records. collate without reassembly: 128
CPU-s for the 10 Mb. So 3.7x the samples cost 21x the reassembly CPU (775 -> 16,700 s): superlinear. Naive
genome scale for 10 cells: ~1,350 CPU-h. The same 10 Mb as one job (p8test/r10) runs on one core for hours:
pipeline regions for reassembly must be small (or combine threaded).
- The single 10 Mb job (p8test/r10): 13,895 CPU-s (3.9 CPU-h), 3.5 GB, 25,145 records (ten 1 Mb jobs: 16,699
  CPU-s, 25,141 records; the split costs ~20% more: padding at the cuts, JVM starts, and 13 busy processes on
  12 cores for part of the run).

## IAP first tests: maxc, default and H2 inside collate (2026-12-20)

Gonzalez-Pena bulk + PTA C1-C10 (pipe3's CREVs), 22:20-30 Mb as ten 1 Mb collate jobs (p8test/iap; scheduler
slots = 12 minus running chr22 jobs, at least 4). New: `collate region --reassembly maxc|default|h2` and
`--indel-events-dir` (indel events per sample for combine's screen; made from each CREV's reads.cram with
p8test/iap/events.awk, identical to the Dec 18 files); combine `--always-sample NAME` (never screened, read
gate off for it, never dropped by --screen-ref-gq) and FORMAT SCR on --screen-ref-gq genotypes, which
collate ignores (the cell keeps its other counts). maxc/default add --max-haplotypes 32
--skip-identical-haplotypes; h2 = default + --screen-ref-gq 20 + --always-sample for the bulks.
SCANTK_COLLATE_KEEP=1 keeps combine's files (debugging).

| set | CPU (10 Mb) | peak RSS |
|---|---|---|
| all (everyone, baseline), 10 cells | 16,699 s (4.64 h) | 2.8 GB |
| maxc, 10 | 5,088 s (1.41 h) | 2.9 GB |
| default, 10 | 3,463 s (0.96 h) | 2.9 GB |
| h2, 10 | 3,515 s (0.98 h) | 3.3 GB |
| default, 5 | 1,636 s | 2.2 GB |
| h2, 5 | 1,736 s | 2.9 GB |

Counts vs the 10-cell baseline (SNV / indel): candidate sites (cell alt >= 2, bulk alt 0), cell ref+alt
equal: maxc 96.1 / 88.8%, default 92.6 / 88.3%. Germline hets, cell alt equal: maxc 87.9 / 92.7%,
default 78.7 / 92.5%. Bulk alt>0 equal: maxc 99.97 / 99.56%, default 99.67 / 99.46%. h2 vs default:
cells 99.98% equal (SNV), bulk alt>0 99.84%; no gain.

Bug found (combine rescoring with the read gate off: --no-read-gate, so maxc, or --always-sample): at
22:22554091 (every sample 1/1; C2's GVCF also has a 2-read G), the bulk rescored alone comes out
0/0 AD 1,0 DP 1 and C1 a no-call; without the gate-off rescoring both are 1/1 (0,18 / 0,9). Not the
haplotype cap or --screen-ref-gq (checked). Repro: p8test/iap/dbg (h2 command with/without
--always-sample, or with --no-read-gate). So h2's bulk numbers are not yet a test of the idea.

Calls (refine-genome on 10 Mb) churn: default vs baseline differ at 101 of ~185 calls, 40 of them with
identical counts in both runs (the 10 Mb fit moves). Calls on 10 Mb are a weak measure here; counts are
the measure until runs cover a chromosome.

### Cause of the rescoring bug (2026-12-20)

Not lost reads: combine's rescoring runs HC with `--min-pruning 1000000` (no assembly, E4b's choice for
speed), so its only haplotypes are the reference with one forced allele inserted at a time. At
22:22554091 the bulk is hom-alt at 7 germline SNVs within 160 bp (22553987, 22554027, 22554040, 22554070,
22554091, 22554112, 22554151; earlier misread as a PTA artifact cluster); no haplotype carries them
together, so all 76 reads are uninformative (AD 1,0, DP 1). Plain GATK 4.6.2 on the bulk BAM with the same
--alleles: 0,18 (right); adding --min-pruning 1000000: 1,0 DP 1 (the bug, reproduced). All 7 alleles were
already forced, so forcing more cannot fix it; the sample's own multi-variant haplotypes need assembly.
Hits every rescoring near the sample's other variants: always with the read gate off (maxc, h2's bulk),
less often with it on (default).

## Shared-assembly rescoring (s0, s1, s2), 2026-12-21

Exp 1-3 (`--rescore-assembly pooled`, collate e1-e3) ran one assembly per rescored sample and region:
with the bulk and 4 lacking cells in a region, 5 assemblies of nearly the same reads. Exp 1 over
22:20-30 Mb (bulk + 10 PTA) cut bulk-alt sites missed against everyone-assembles from 203 (default) to
128 (maxc 57), cell counts unchanged, but cost 6-8x default's CPU, more than everyone-assembles. Exp 2-3
were stopped part way.

New `--rescore-assembly shared` (collate `--reassembly s0|s1|s2`), designed with Joe:
- (a) regions: positions some sample lacks, outside indel intervals, +-25 bp, merged, cut into
  assembly regions with every position active. A cell lacks an allele when its GVCF has no record
  of it but its reads show it; the bulk (`--always-sample`) lacks every union allele its GVCF lacks.
- (b) one assembly per region: the bulk plus, for each allele lacked there, the top K finders (cells
  whose GVCF holds it, by GVCF AD, then PL[0]); lacking cells do not take part. Recorded with
  ScantkHaplotypeReuse, not genotyped. --max-num-haplotypes-in-population 32 (GATK applies it per
  k-mer graph, so a region can end with more; the indel stage is the same).
- (c) each lacking sample (bulk and lacking cells; finders only where they lack) scored with its own
  reads against the recorded haplotypes, forced union alleles added, BP_RESOLUTION.
- `--min-cell-alt-reads 2`: a union allele no cell supports with 2+ alt reads (pileup or GVCF AD) is
  dropped from rescoring, indel intervals and combine's output, unless the bulk's GVCF holds it.
  Check on 22:20-30 Mb against everyone-assembles: drops 6,572 of 76,770 alleles, 0 of 182 calls, 39 of
  51,752 candidates; without the bulk exemption it would drop 295 of 9,749 bulk het sites (Joe: exempt).
  collate still lists dropped sites from the GVCF union and pileup: dropping them there is not done yet.
- `--locus-metrics FILE` (collate stores it as reassembly/locus_metrics.tsv): one row per union
  allele: status, activity counts (GVCF cells, alt-read cells, max/sum cell alt reads, bulk GVCF/alt/
  depth, lacking cells), the region (loci, participants, finders, assembly reads, haplotypes, cap,
  ms), scoring (samples, reads, ms) and the bulk's counts after rescoring.

22:22554091 window: s0-s2 give the bulk 0/18 (right), whole window 17 s (default 29 s, e1 70 s).

Pieces 22:22-23 Mb and 22:24-25 Mb, bulk + 10 PTA, against everyone-assembles (3,966 bulk-alt sites
at loci where some cell has 2+ alt reads):

| | bulk-alt sites missed (1 read) | SNV cand. ref+alt equal | CPU m22 / m24 (s) |
|---|---|---|---|
| default | 78 (40) | 91.87% | 302 / 347 |
| e1 | 41 (27) | 91.90% | 2156 / 2524 |
| s0 | 44 (28) | 91.81% | 351 / 409 |
| s1 | 26 (15) | 91.95% | 355 / 429 |
| s2 | 26 (15) | 91.95% | 371 / 432 |
| maxc | 14 (9) | 95.58% | 436 / 538 |
| all (baseline) | 0 | - | 1423 / 1721 |

s1 costs 1.18-1.24x default's CPU, below maxc, and misses a third of default's bulk evidence. s2 = s1:
K=2 adds 0.13 finders per region (most alleles have one GVCF holder). Metrics (s1, both pieces): 3,110
regions, 2.24 participants, 155 assembly reads, median 3 haplotypes (9.4% at the cap), 2.67 scored
samples per region; assembly 37 s and scoring 74 s of the 333 s rescore stage: the rest is per-sample
engine setup and per-region read queries, the next thing to cut.

### Shared scoring reads: one forward stream per sample (2026-12-21)

Timers on s1, 22:22-23 Mb: rescore 86.9 s = scoring read queries 59.6 s (one CRAM query per scored
sample per region, ~3,700: each seeks and decodes a whole container for ~65 reads), pair-HMM 13.8 s,
assembly ~10 s, phase (a) region stream 3.2 s (all samples, one forward pass: left as is), engine
setup 0.1 s. New ReadCursor: one forward query per sample and contig, a held window, each region given
copies of the reads overlapping its padded span (same transformer, filters, downsampler). Output
identical on m22 and m24 (all 11 samples' counts; locus metrics apart from times); read queries
59.6 -> 3.3 s, rescore 86.9 -> 29.9 s. SCANTK_QUERY_PER_REGION=1 restores the old queries.

Same-load timing (two jobs at a time): CPU m22 default 229 s, s1 226 s; m24 default 253 s, s1 269 s.
s1 now costs about what default does, with a third of default's missed bulk evidence.

### 1-read filter in collate's catalog (2026-12-21)

combine's --min-cell-alt-reads only removed alleles from combine: 401 of the 425 it dropped on the two
s1 pieces were still in the region file with GVCF/pileup counts, and sharing-test sites (no GVCF
record) never reach combine. New `collate region --min-cell-alt-reads N` (default 2, 0 = off): after
all counts, a site is dropped unless some cell has N+ alt reads (MAPQ 60, final counts) or the bulk's
GVCF names the allele; blocks are rewritten with the kept rows, the manifest records the rule and
count. s1 on m22+m24: 1,109 of 15,139 sites dropped (400 combine had dropped, 645 GVCF alleles that
combine kept, 64 sharing-test only). The 645: combine's rule counts the GVCF AD and pileup at any
MAPQ, collate's final count is MAPQ 60, so combine still rescores them. Kept rows identical to the
unfiltered run. Against everyone-assembles on the two pieces: 0 of 47 calls and 12 of 18,394
candidate rows fall on dropped sites; 11 dropped sites had 2-3 cell alt reads there (4 of them with
bulk alt > 0). Refine was not rerun: on 2 Mb its model fits are not comparable to the 10 Mb baseline.

### combine's 1-read check counts GVCF AD where the GVCF calls the allele (2026-12-21)

combine's --min-cell-alt-reads took max(pileup, GVCF AD) per cell, so 643 alleles with a raw pileup
of 2+ but HaplotypeCaller AD < 2 were rescored and then dropped by collate. Now a cell whose GVCF calls
the allele counts its GVCF AD; others their pileup (Joe approved). s1 on m22+m24: combine drops 1,028
alleles (was 425); rescore 30.5 -> 29.4 s and 53.7 -> 47.2 s; CPU 218/262 -> 222/260 s (the indel
stage dominates). Not output-identical: different alleles in a shared assembly change its haplotypes.
One site leaves the region file (22:22794122 A>T); 166 rows at 36 positions change counts (75 cell alt,
3 bulk alt). Against everyone-assembles: bulk-alt sites missed 29 both; SNV candidates ref+alt equal
91.99 -> 92.00%, indel 89.76 -> 89.65%, indel germline het alt equal 94.98 -> 94.85%.

### Profile of combine's joint indel stage (s1, m22+m24, 2026-12-21)

Java Flight Recorder (JDK 17, settings=profile), main-thread samples: indel stage 66-69% of combine,
rescoring 17-23%, genotyping 4-6%. Inside the indel stage: pair-HMM (our NativePairHMM) 69-72%, CRAM
reading ~9%, assembly ~9%, Smith-Waterman (Java) ~6%, genotyping ~2%, activity profile <1%.
Per-region counts (combine --diagnostics, via the new SCANTK_COMBINE_EXTRA debug hook in collate):
2,446 regions, 193 s; region time tracks read bases x haplotype bases (r = 0.87). Regions with a
haplotype record (1,431) score all 11 samples; the screen (8.1 of 11 samples) only limits assembly.
Regions with 17+ haplotypes: 38% of regions, 87% of the time (32+: 10% of regions, 28%). Reads
overlapping no haplotype event: 56% of reads, 21% of pair-HMM work. Top 10% of regions: 42% of time.

### Indel-stage read drops and SNVs inside indel intervals (2026-12-21)

New experimental combine `--indel-score-drop nonpart|nooverlap|noindel` (reads removed after assembly,
before the pair-HMM; counted nowhere). s1, m22/m24, ten runs at once (busy machine): indel stage
193/199 s with none; nonpart (11% of reads) 182/199; nooverlap (49%) 173/192; noindel (12%) 170/179;
all three (65%) 147/169. Count rows changed vs none: nonpart 1,239 (108 lose all alt), nooverlap 31
(0), noindel 6,865 (186 lose all alt: HaplotypeCaller credits reads with no I/D/S op to indels after
realignment), all 7,385. Read pruning is not the lever: the cost sits in high-haplotype regions where
reads are informative.
SNVs inside indel intervals (1,791 of 8,207 SNV alleles; 23% of SNV candidates): with the indel
stage vs combine --no-indel (s1 rescoring covers them), against everyone-assembles: candidate cell
rows alt equal 98.23% vs 95.65% (closer in 69 rows vs 18); all cell rows 97.11% vs 92.01%. Indel
alleles: candidates alt equal 98.56% vs 94.61% (113 vs 10). The joint indel stage materially corrects
nearby SNVs and indels. Without it combine takes ~104 s vs ~151 s per piece (rescore grows to 77/113 s).

### High-haplotype regions vs repeat context (2026-12-21, Joe away)

Joe suspects 17-32 haplotype regions are mostly artifacts, often in homopolymers, and may be worth
masking; next brainstorm looks at examples. Reference context of the 2,446 indel-stage regions (s1,
m22+m24; longest homopolymer, longest 2-4 bp STR in the region span):

| haplotypes | regions | homopolymer >= 8 | hp >= 8 or STR >= 12 bp |
|---|---|---|---|
| 0-4 | 1,212 | 8.8% | 10.8% |
| 5-16 | 310 | 57.7% | 64.8% |
| 17-31 | 680 | 79.7% | 87.2% |
| 32+ | 244 | 46.3% | 49.2% |

Of the time in 17+ haplotype regions: homopolymer >= 8 72%, STR >= 12 bp 8%, neither 20%. The 32+
regions are less often homopolymers (median longest run 7): a separate kind to look at. Ten example
regions (top time per context) for the brainstorm: p8test/iap/prof/jfr/high_hap_examples.tsv
(scratchpad); per-region read/haplotype counts in m22.diag.tsv, m24.diag.tsv there.

### Alleles per cell in high-haplotype regions; classic SCAN2 is biallelic-only (2026-12-21)

Classic SCAN2 (parklab/SCAN2 f0c8f3f, snakefile.call_mutations select_analyzable_sites): bcftools view
--trim-alt-alleles --include '(TYPE="snp" | TYPE="indel") & N_ALT=1 & bulk GT != mis'. Tested with
bcftools 1.25: N_ALT is evaluated before trimming, so a joint record with 2+ ALTs is dropped even if
only one ALT appears in any genotype. Our collate/refine have no such rule: in s1 (10 Mb) 12.3% of
catalog positions carry 2+ alleles (1 of 191 calls is at one). A north-star gap to raise with Joe.
Per-cell GVCFs record alleles, not haplotype counts. Alleles per cell from the cells' GVCF variant
records in the 2,446 indel-stage regions (m22+m24), cell-regions with a GVCF record holding 2+ ALT
alleles each with AD >= 2: 0-4 haplotypes 0.1%, 5-16 4.4%, 17-31 23.2%, 32+ 7.4%; 3+ distinct alleles
with AD >= 2: 0.0%, 3.7%, 15.2%, 12.7%. Of 924 regions with 17+ haplotypes, 53% have at least one
cell with such a multiallelic record (38% two or more cells); of 1,212 with 0-4, 1.1%.
Tables: p8test/iap/prof/percell/percell.tsv (scratchpad).

### scantk hc: SCANTK_HC_NHAP on GVCF variant records; haplotypes per cell (2026-12-21)

Joe's Dec 18 request (an INFO tag with assembled haplotypes) went into combine's joint records only
(SCANTK_NHAP/SCANTK_HAPCAP). scantk hc now writes SCANTK_HC_NHAP (non-reference haplotypes of the
cell's own region, as the pair-HMM scored them; variant records only; own name so combine's merge never
mixes it with SCANTK_NHAP). Reran hc (three_step args, -L piece +-10 kb) for C1-C10 on m22/m24: records
identical to the pipe3 GVCFs apart from the tag (all 10 cells, both pieces).
Cell variant records with alt AD >= 2, cell haplotypes (median / % >= 5) by joint region class:
SNV: joint 0-4 1 / 2.3%, 5-16 2 / 21.8%, 17-31 5 / 52.4%, 32+ 7 / 66.7%, outside indel regions 1 / 21.8%;
indel: 0-4 1 / 3.2%, 5-16 2 / 14.6%, 17-31 3 / 40.7%, 32+ 5 / 55.4%.
Joint 17+ regions (922 with a cell record): per cell median 3 own haplotypes (38% >= 5, 16.5% >= 10);
largest single cell per region median 7 vs joint median 31; 44.5% of regions have a cell with >= 10.
So many haplotypes do arise within single cells there, but the joint count is mostly the union.
Tables: p8test/iap/prof/percell/nhap_regions.tsv, new GVCFs in percell/hc (scratchpad).

### OPEN: over-pruning in very large datasets (2026-12-21)

Classic SCAN2 drops joint records with N_ALT >= 2. The chance a position collects a second allele
somewhere grows with cell count: at 1000s of cells nearly every homopolymer position would be dropped,
far more than in the 10-50-cell runs SCAN2 was built on. Any pruning that predicts or copies this rule
(especially from the cohort-wide GVCF allele union) needs a guard against over-pruning at scale.
Joe: keep resurfacing this until it is addressed. Per-cell evidence is preferred over union-based rules.

### Predicting multiallelic loci before the indel stage (2026-12-21)

Goal (Joe): classic SCAN2 drops joint records with N_ALT >= 2; can we predict them early, skip the
compute, and leave nearby sites unchanged? Data: s1, bulk + PTA C1-C10, 22:22-23 and 22:24-25 Mb.
Label = combine.vcf record at the catalog position (kept with SCANTK_COLLATE_KEEP): 9,408 positions;
335 multi (321 indels), 5,065 biallelic, 4,008 with no joint record (QUAL < 30). 0 of 49 calls multi.
Predictors (recall / precision / biallelic positions wrongly flagged / calls flagged):
GVCF union 2+ alleles AD>=2 97.6 / 36 / 412 / 0; a cell record 2+ ALT 78 / 37 / 344 / 0;
2+ such cells 60 / 48 / 194 / 0; hp>=8|STR>=12 97 / 13 / 1,024 / 3; cell SCANTK_HC_NHAP>=5 75 / 6.5 / 1,997 / 4.
Indel-stage time (m22/m24 diagnostics): regions where every position is multi 4.3%; regions with any
multi position 24.5%; 17-31-haplotype regions are 59% of time and only 215 of 680 contain a multi position.
Experiment: combine --exclude-positions (new, experimental) drops every union allele at listed positions
before the intervals/rescoring. Collate CPU (user, both pieces): base 580 s, oracle (the 335 true multi)
538 s (-7%), union predictor (907 positions) 485 s (-16%). Runs are deterministic (base == earlier run).
Counts at NON-excluded positions vs base: oracle cell candidates 99.19% equal, bulk gt 100%, 0 of 50 call
positions changed; union predictor 98.52%, bulk gt 99.98%, 2 call positions with ref-count changes of 1
(alt unchanged); changes concentrate within 300 bp of excluded positions (SNV 97.7% equal there).
The union predictor also removes 412 positions that classic SCAN2 keeps (biallelic joint records).
Conclusion: the multiallelic lever is small (<= ~7% of collate CPU with a perfect predictor); the
expensive high-haplotype regions mostly end in biallelic records. Over-pruning at scale applies here too.

### High-haplotype example: the graph behind "31 haplotypes" (2026-12-21)

NativePairHMM: debug dump (SCANTK_DUMP_PREFIX + SCANTK_DUMP_POS; SCANTK_DUMP_GRAPH copies GATK's
--graph-output per haplotype set, as GATK overwrites it per region). Example 22:22069826-22069930 (s1
combine, bulk + C1-C10, -L 22:22069780-22069980 reproduces the region: 31 haplotypes, 65 events).
The seq graph has 8 events: one real (3 bp deletion in a T8 homopolymer, k-mer support 191; VCF
22069876 ATTT>A QUAL 3765; reads alt/ref 105/112 in all 11 samples) and 7 single-base side branches,
each on a k-mer edge of support 1 (2-6 alt-informative reads in 1-5 samples: sequencing errors).
144 source-sink paths; --max-haplotypes 32 keeps 32; trimmed to the pair-HMM window they collapse to
20 distinct haplotypes. Almost no read has a unique best haplotype (1 of 496): reads tie across all
haplotypes that differ only outside them. So the haplotype count is combinatorial (2^branches) from
low-support error branches, which will grow with cell count; pruning (min k-mer support / adaptive
pruning by sample count) is the lever rather than multiallelic prediction. Figure and scripts:
p8test/iap/multi/fig2 (graph.py, reads.py, fig.R, assembly_example.png).

## 2026-12-21: samples+1 noise branches (measurements)

Joe noticed that the 7 noise edges in the 22:22069826 example each have one more alt read than samples.
Survey of 1,507 dumped indel-stage regions (pieces 22, 24; joint pair-HMM, read favours an event by >= 0.2 log10):
- 62% of events with 2-10 alt reads have reads = samples + 1; the extra read is the mate of a counted read in only
  9.8% of those, otherwise another fragment of the same cell. 2,519 involve >= 2 samples (2,128 in 17+ haplotype regions).
  Single-cell 2-read events (1,452) look like low-depth somatic candidates and are left alone.
- Principle (Joe): carrier cells show ~50%/100% alt reads; 1 read per cell across cells is noise, not a clone.

Pileup predictor (BAM, MAPQ 60, BQ >= 10, no dups; total = samples + 1, >= 2 samples, no bulk read):
recall 73.7%, precision 73.1% against the pair-HMM label; flags 0 calls. Misses mostly SNVs with more pileup reads.

Graph pruning (experimental, SCANTK_SP1=1, SCANTK_SP1_EXEMPT=Bulk_NA12878): shadowed AbstractReadThreadingGraph and
MultiSampleEdge record per-sample read counts per edge; graphs/ScantkSamplesPlusOne drops non-reference chains with the
samples+1 profile right after GATK's chain pruning, before haplotypes are listed. Off: output identical (base2 run).
On, both pieces: indel stage 263 -> 234 s (-11%), collate CPU 559 -> 533 s (-5%); records per region at the 31-haplotype
cap 54.5% -> 38.3% (median 31 -> 17); 11,424 of 49,091 tracked chains pruned. Output: records 5418 -> 5360 (75 positions
lost, 17 gained, 83 allele changes; multiallelic 336 -> 304); cell candidate rows equal 95.50%, bulk GT 99.96%; one call
position changes only another cell's ref count. Some real-looking cell counts move (C6 22532477 CAAAAA 12 -> 2).
Over-pruning caveat applies (OPEN entry above).

## 2026-12-21: what still fills the haplotype cap after samples+1 pruning

Survey dumps rerun with SCANTK_SP1=1 (output identical to the sp1 collate run). Events per joint-stage region profiled by
per-sample reads favouring them (pair-HMM, >= 0.2 log10), best per-cell VAF (alt / (alt + ref-favouring reads)), and
reference repeat context (scripts: p8test/iap/multi/survey/evreads2.py, cap.R).
- Regions at the cap: 750 -> 492; their share of joint-stage time 79.4% -> 64.7%. Median events per cap region 8 -> 7.
- 3,706 events in the remaining cap regions: 72% have no bulk read and no cell with VAF >= 20%.
  Largest groups: non-repeat SNVs seen in one cell with 2 reads at < 10% VAF (684), and homopolymer (>= 6) indels with
  3+ reads in some cell at 10-35% VAF (460 of 651) - stutter-like. Long homopolymers dominate the repeat events.
- If those low-VAF, no-bulk events were absent, 446 of 492 cap regions would keep <= 4 events (rough: below the cap).
Open questions before any rule: per-cell VAF in the graph would need ref depth from the parallel reference chain;
PTA allelic imbalance can make true hets low-VAF in a cell (the AB model's job), so a VAF rule must be checked against
calls and the AB model. Over-pruning caveat applies.

## 2026-12-21: pruning single-cell 2-read branches (one2)

ScantkSamplesPlusOne gains SCANTK_SP1_RULES (comma list: sp1, one2; default sp1). one2 drops non-reference chains whose
reads come from exactly one non-exempt sample with exactly 2 reads. No call in the two test pieces has fewer than 3 alt
reads (scalt 3..). Same-batch runs (base3, one2, sp1one2 run together; base3 output identical to base):

| run | indel stage s | collate CPU s | at cap | median haps | cell candidates equal | records (multiallelic) |
|---|---|---|---|---|---|---|
| base3 | 290 | 590 | 54.5% | 31 | - | 5418 (336) |
| one2 | 271 (-6.5%) | 579 (-2%) | 43.5% | 19 | 98.13% | 5373 (328) |
| sp1 (earlier batch, vs base2 263/560) | 234 (-11%) | 533 (-5%) | 38.3% | 17 | 95.50% | 5360 (304) |
| sp1+one2 | 219 (-25%) | 526 (-11%) | 19.4% | 7 | 94.42% | 5311 (294) |

The two rules compound (haplotypes multiply over branches). Calls: no alt count changes; one2 moves ref counts of two
other cells at 22830035. Timing noise between identical runs is ~5%.

## 2026-12-21: why big haplotype drops give small time savings (sp1 survey diag, survey/captime.R)

Region time is concentrated: regions with 31+ assembled haplotypes are 777 of 2,444 but 78% of joint indel-stage time.
With sp1, 503 of them stay at 31+ (56% of all time) and their time is unchanged (-0.4%); the 274 that fall below 31
save 35%. Per-record and per-region medians move a lot because they are dominated by the many cheap regions.
Time also scales sublinearly with haplotypes: log-log fit time ~ haps^0.38 x read_bases^0.75. Indel stage is ~45%
of collate CPU (rescore, candidates, pileup, genotype unaffected).

## 2026-12-21: example region and 10 heavy regions under both pruning rules (sp1,one2)

Figures and scripts: p8test/iap/multi/regfig/ (dump.sh, prep.py, graph2.py, fig2.R; ex_base.png, ex_pruned.png,
heavy_<start>.png). Events now come from the scored haplotypes' CIGARs (exact); graph nodes are all placed by position.
- 22:22069826 example: 144 paths / 20 scored haplotypes -> 4 paths / 2 haplotypes (ref + the ATTT>A deletion).
- 10 slowest regions still at 31+ assembled haplotypes under sp1 (re-dumped with sp1,one2; all still 28-36 scored):
  114 events; 83 are noise (no bulk read, no cell >= 20% VAF): median 7 reads over 4 cells, best-cell VAF 3.4%,
  76% in >= 3 cells. A new profile, not caught by either rule: several reads in most cells at low VAF, none in bulk.
  The top ones are 1 bp homopolymer indels (A11, A12, T8, G7, T16; up to 70 reads over 10 cells) - PTA stutter-like -
  and SNVs next to short repeats. 22 of 32 homopolymer indels and 58 of 72 non-repeat SNVs are noise by this rule.
  22:24427207 has no real event at all (16 noise events, 13,006 paths).

## 2026-12-21: per-cell VAF branch pruning (vaf, <= 10%)

New rule in ScantkSamplesPlusOne (SCANTK_SP1_RULES=vaf, SCANTK_SP1_MAX_VAF default 0.10): prune a non-reference chain
with no exempt-sample (bulk) read when every sample's VAF <= 10%, VAF = chain reads / (chain reads + that sample's reads
on the competing edges at the branch point). Same-batch runs, both pieces (8 jobs at once, so absolute times run high):

| run | indel stage s | collate CPU s | at cap | median haps | cell candidates equal | candidates lost | calls changed | records (multi) |
|---|---|---|---|---|---|---|---|---|
| base4 | 334 | 632 | 54.5% | 31 | - | - | - | 5418 (336) |
| vaf <= 10% | 278 (-17%) | 553 (-12.5%) | 30.5% | 15 | 96.69% | 0 | 0 | 5427 (337) |
| sp1+one2 | 267 (-20%) | 547 (-13%) | | | | | | |
| sp1+one2+vaf | 230 (-31%) | 546 (-14%) | 10.3% | 5 | 93.79% | 19 | 2 (ref counts only) | 5313 (294) |

The VAF rule alone is the gentlest so far: no candidate rows lost, no call position changed, 1 record with QUAL >= 100
lost (24160856 T>G, 119.8). Collate CPU differences between the pruned runs are within the ~5% noise.

## 2026-12-21: pruning rules renamed; where collate time goes with them on

ScantkSamplesPlusOne -> ScantkBranchPrune. Switches: SCANTK_PRUNE=1 (on), SCANTK_PRUNE_RULES (default all three),
SCANTK_PRUNE_EXEMPT, SCANTK_PRUNE_MAX_VAF (0.10), SCANTK_PRUNE_MIN_SAMPLES (2). Rules: scatter (was sp1: one read per
sample plus one extra, >= 2 samples), lonepair (was one2: exactly 2 reads, one sample), lowvaf (was vaf: every sample
<= 10% VAF). Renamed build reproduces the sp1,one2,vaf run exactly (combine.vcf diff 0, both pieces).

Time with all three rules (2 jobs only, lightly loaded; both pieces, wall seconds): collate 285.5 s, CPU 401 s.
- combine indel stage 131.7 (46%), rescore 68.4 (24%: scoring calls 35.1, read queries 7.9, region stream 7.2,
  ~18 unlabelled), genotype 18.3 (6%), candidates 13.5 (5%), pileup 11.0 (4%), filter 4.3 (2%).
- outside combine stages: ~20 s JVM start/GVCF output inside reassembly, ~18 s collate's own C work.
- CPU exceeds wall by ~115 s (JVM GC/JIT threads): ~29% of CPU.
- Rescore's shared haplotypes dropped 7.1-7.6 -> 1.9-2.3 per region with pruning, but its scoring-call time barely
  moved (per-call overhead, not haplotype count).

## 2026-12-21: rescore profile (JFR) and overlap with the indel stage

Piece 24, all three pruning rules, JFR profile settings (p8test/iap/multi/rprof/m24, agg.py, agg2.py). Main-thread
samples: indel stage 50.5%, rescore 28.3%, genotype 7.4%, candidates 6.4%, pileup 6.1%.
Rescore: scoring calls 50% (pair-HMM 45% of it, read decode 28%: the separate MAPQ>=1 cursor, lowReads), shared
assembly from bulk + finders 22% (assembly 83%), cell read queries 14% (CRAM decode 79%), region stream 12.5% (CRAM
decode 75%, all 11 samples decoded though ~2.2 participate).
No duplicated assembly or pair-HMM: rescore positions exclude indel intervals. What is duplicated is read decoding:
32% of all collate main-thread time is CRAM/htsjdk decode (indel 11.2, rescore 11.2, pileup 4.8, genotype 2.3,
candidates 2.2 points). A cell's reads at a rescored position are decoded up to 4 times: pileup, region stream (all
samples), cell cursor (MAPQ 60) and low-MAPQ cursor (MAPQ 1). Candidate fixes, output unchanged: one cell cursor at
MAPQ 1 split by MAPQ (~11% of rescore); region stream from participants only, or no reads (~10% of rescore).

## 2026-12-21: decode once (rescore + indel stages over one shared read stream)

ScantkCombine.decodeOnce + ReadTape (default; SCANTK_DECODE_ONCE=0 restores the old per-stage reads). Per work
interval, one forward decode of every sample's reads (one contiguous query over everything the two region streams
need) feeds: the rescore region stream, the indel region stream (both as taps that see exactly what their old
multi-interval queries returned), each cell's scoring cursor and low-MAPQ cursor, and the indel low-MAPQ cursor.
The two region streams advance together in position order; each rescoring region's cells are scored right after
its assembly (per-cell engines stay open); reads are dropped once both streams have passed them. The pileup stage
still decodes on its own (folding it in needs an incremental allele filter; ~5% of combine).

Random draws: GATK's downsampler and QD jitter draw from one global generator. The old order drew rescoring, then
each cell, then the indel stage; interleaving cannot replay that. Each stream (rescore, each cell, indel) now keeps
its own generator state (ReadTape.RandomStream, on RandomState), all starting from the state at the stage's start.
- SCANTK_NO_DOWNSAMPLE=1 (both paths): output identical except INFO QD on 245 / 207 records, all GATK's random
  jitter for QD > 35 (genotype stage). Reads, AD, PL, GT, QUAL identical: the read handling is exact.
- Default: differences only where downsampling discards reads (1,335 / 3,025 reads): AD +-1 in 45 / 87 sample
  entries, GT in 2 / 6, piece 24 one site's allele set differs (2 records vs 1).
- Old path (SCANTK_DECODE_ONCE=0) after the refactor: identical to before.

Timing, pruning on, old and new run side by side (4 jobs):
| piece | old rescore+indel | new | old collate wall/CPU | new |
|---|---|---|---|---|
| 22 | 104.6 s | 92.6 (-11%) | 161.5 / 209.0 | 142.6 / 177.9 |
| 24 | 126.5 s | 112.3 (-11%) | 180.9 / 228.6 | 168.2 / 206.7 |
JFR, piece 24: combine main-thread samples -21%; read decoding in the merged stage ~6% of combine (was ~22% in
rescore + indel).

Scaling (piece 24, renamed copies of the 10 cells, p8test/iap/multi/scale: make_replicas.sh, run_scale.sh):
| cells | old wall / CPU / RSS | new wall / CPU / RSS | reads held at most |
|---|---|---|---|
| 10 | 180.9 / 228.6 / 2464 MB | 168.2 / 206.7 / 2256 MB | 41,134 |
| 20 | 371.7 / 430.7 / 3611 MB | 342.1 / 411.7 / 3141 MB | 86,296 |
| 40 | 735.1 / 1058.5 / 4445 MB | 671.8 / 759.1 / 4406 MB | 158,405 |
Held reads grow with samples (~3,900 per sample): the peak is the read window between the two region streams when
one jumps a gap (GATK's AssemblyRegionIterator loads its next region as soon as it returns one). Real cohorts fill
gaps with more indels; replicas do not, so this is pessimistic. Fix if needed: open the indel stream one interval
at a time (GATK finishes pending regions at interval gaps; needs an exactness check).
Note for large cohorts: GATK's positional downsampler caps reads per alignment start across ALL samples (50), as in
old SCAN2's joint HaplotypeCaller; with replicas, 55,580 (20 cells) and 360,699 (40 cells) reads were downsampled away.

## 2026-12-21: native Smith-Waterman (NEON), identical to GATK's Java aligner

scantk's copy of GATK's SmithWatermanJavaAligner (shadowed, like HaplotypeCallerGenotypingEngine) calls
java/hc/native/sw.c (in libscantkhc) wherever GATK runs the full alignment; the exact-substring shortcut stays in
Java. Only GATK's Java aligner is replaced (where GATK finds its Intel AVX aligner, that one is used). SCANTK_SW:
native (default), java, or check (both on every call; any difference is an error). SCANTK_SW_SCALAR=1: the scalar
C loop instead of NEON.
- C: the same integer recurrences, tie-breaks (diagonal, right, down), MATRIX_MIN_CUTOFF clamp, end-point scans
  and traceback. Score matrix kept as two rows plus its last column; buffers reused per thread; -fwrapv.
- NEON: anti-diagonals, four cells at once; each cell's scores and open-gap states are carried along the
  diagonals by row, so every cell does exactly the scalar operations. Backtrack stored by diagonal.
- Microbenchmark (300x300): Java-equivalent scalar C 1.7-1.8 ns/cell, NEON 0.57 ns/cell.
Exactness:
- unit test native-sw: 4,000 random and related sequence pairs x 4 GATK parameter sets x 4 overhang strategies,
  NEON and scalar: 128,000 alignments identical to Java.
- check mode on collate pieces 22 and 24: all 92,574 and 113,102 calls identical; combine VCF records identical to
  the Java run and to the previous output; e2e scantk runs in check mode: all calls identical.
Timing (pruning on, decode once; Java vs native run side by side):
| run | SW seconds | rescore+indel | collate wall / CPU |
|---|---|---|---|
| piece 22 | 12.2 -> 2.2 | 110.9 -> 100.2 | 170.2 / 194.1 -> 162.9 / 186.9 |
| piece 24 | 13.2 -> 2.5 | 134.1 -> 125.5 | 190.3 / 216.4 -> 182.4 / 217.1 |
| piece 24, 40 cells | 31.7 -> 5.6 | 426.9 -> 398.4 | 604.0 / 689.3 -> 581.9 / 653.8 |
(First scalar-only version: SW 10.4 -> 7.2 s on piece 22.) About 7-9% of the merged stage, 4-5% of collate.
Unrelated: tests/hc/hc_sites.sh fails ("the region file disagrees with the GVCFs") with SCANTK_SW=java too, and
already at 67ffd4c (before decode once); not investigated.

## 2026-12-21: s1 and branch pruning are the defaults

- `scantk collate region --reassembly` defaults to s1 (was all); the scwga-pipeline three_step rule's
  three_step_reassembly defaults to s1 (was all). `all` stays available as the maximum baseline.
- collate's s0/s1/s2 presets run combine with SCANTK_PRUNE=1 and SCANTK_PRUNE_EXEMPT = the bulks, unless the
  environment already sets them (SCANTK_PRUNE=0 turns pruning off).
- Check: pieces 22 and 24 with no --reassembly and no SCANTK_PRUNE give combine VCF records identical to the
  hand-set runs (s1 + SCANTK_PRUNE=1 + exempt bulk).
- Not wired into the pipeline: --indel-events-dir (the per-cell indel event files for combine's assembly screen,
  used in all p8test runs); the pipeline makes no such files yet.
- Open: over-pruning protection for very large cohorts (Feature requests).

## 2026-12-21: indel events files: with vs without (s1 + pruning, pieces 22 and 24)

p8test/iap/multi: withev, noev (no --indel-events-dir), allmode (--reassembly all, reference); evcmp.py.
- Speed: without events collate wall 168.8 -> 155.8 s and 183.6 -> 176.9 s (4-8%), mostly the events read and
  window build (filter stage 12.8/2.0 -> 0.3 s); indel regions 57.4 -> 56.2, 63.7 -> 58.5 s. `all` took 912 / 1119 s.
- Against `all` (piece 22 / 24): records only in `all` 223 / 199 with events, 241 / 214 without; indel GT
  differences 91 / 87 vs 96 / 98; cell indel entries with alt reads in `all` and none here 585 / 562 of 4855 / 4373
  with events, 622 / 616 without. Events move s1 closer to `all` on every measure; s1 itself is the larger gap.
- Conclusion: events are worth having in the pipeline (pack can write them into the CREV).

## 2026-12-21: indel events from the reads' CIGARs in combine's pileup pass

Combine now takes each cell's indel evidence windows from the CIGARs of the reads it already reads in the
pileup stage (same rules as indel_events.py: no unmapped/secondary/QC-fail/duplicate reads, MAPQ >= 60 when
--mmq >= 60, else >= 1; windows +- --window-padding). The pileup query widens by --indel-padding +
--window-padding + the longest union REF + 1 for the tally only; pileup counts still use reads on the piece.
--read-indel-events false gives the old GVCF-indels-only windows. --indel-events still wins when given.
- Test (p8test/iap/multi ev2 vs rd, 22:20-30 Mb, ten 1 Mb pieces, 11 samples, 9 jobs at a time):
  combine.vcf identical on all ten pieces; ev2 (events files, new build) also identical to the earlier withev
  runs on pieces 22 and 24. CPU 2228 -> 2128 s (-4.5%), wall 2613 -> 2456 s, max RSS 2570 -> 2342 MB; filter
  stage 3.7-21 s -> 0.2-0.6 s, pileup unchanged within noise.
- So the pipeline now gets the events screen with no events files and no change to pack or collate.
- SCHEDULED FOR REMOVAL (Joe, 2026-12-21): --indel-events, collate --indel-events-dir and indel_events.py,
  kept for now only for comparison.

## 2026-12-22: cell GVCFs deleted after pack (Joe: an option to delete the original GVCF after packing)

- scantk pack --remove-gvcfs: once the CREV is in place, checks each GVCF and .tbi against the CREV's copy
  byte for byte, then deletes the originals; nothing is deleted if pack fails or any copy differs.
  tests/hc/pack_remove_gvcfs.sh: OK on PTA_NA12878_C1 (failed pack keeps the GVCF; good pack deletes it).
- Pipeline (snakefile.three_step): the hc GVCF and .tbi are temp() outputs, so Snakemake deletes them once
  pack is done (pack deleting them itself would make Snakemake rerun hc). The .tbi files are now pack inputs:
  without that, the first test showed Snakemake deleting them right after hc, before pack read them.
  New config three_step_keep_gvcfs (scan2 config --three-step-keep-gvcfs) keeps them.
- Test p8test/pipe5 (22:22-24 Mb, 10 PTA cells, pipe4's bulk): 0 GVCFs left (hc/ 158 MB -> 200 kB); calls,
  gathered site tables and the CREVs' GVCF records identical to pipe4 (only the GVCF command-line header line
  differs); a second run: "Nothing to be done". Whole genome: saves ~24 GB per cell.
- Measured job costs for the same test (p8test/pipe4/shim.tsv, CPU s via /usr/bin/time): hc 713, bulk 656
  (whole chr22), collate region 270, pack 242, refine 47, refine-genome 25, crev make 16, gather 16; total
  1,984. Snakemake's benchmark cpu_time is unreliable on macOS (crev make: 0.36 vs 15.7 CPU s); its RSS is
  close after the benchmark.py patch (envs/scan2-pipe, original kept as benchmark.py.orig).

## I reads for the cross-sample panel (2026-12-24, O2)

Goal: an external indel panel for the three-step pipeline under plan (A): panel CREVs join the joint
reassembly, but only with their I reads (reads hc tied to an indel). I reads are written by `scantk hc
--i-reads-output` (XI flags: 1 hap indel, 2 informative, 4 CIGAR indel, 8 companion; XE events) and are
stored, never re-derived from W (rerunning hc for every panel cell on every use is too costly).

- Capture vs exact (Umbreit 83 cells, chr22 23-33 Mb), by the cell's own labels: 93.5% of (allele, cell)
  pairs, 85.4% of single-read pairs. 69% of misses are I reads labelled with another indel nearby
  (mostly repeat lengths): irrelevant under plan (A), where the joint assembler reassigns them.
- Size: I reads are 2.9% of reads, 6.4% of W bytes (median); about 0.27 GB per genome per cell.
- Companions (bit 8; informative reads on an indel haplotype that miss the indel): about 0.7% of saved
  reads; 94% of sites have none. Joe's concern: indel reads may not be assigned confidently in a joint
  assembly whose haplotypes carry other donors' SNVs. A positional companion rule is the fallback.
- Joint reassembly from I reads only, every cell thinned (worst case): 89.6% of single-read allele pairs
  (91.4% by position), 95.2% of all pairs; 10,808 CPU s vs 202,024 for the full exact run. But 191k
  pairs are added that the full run lacks, 68% at sites the full run never emitted: without reference
  reads, weak indels pass the emit threshold. The Lodato plan (A) arm (experiment cells as full CRAMs)
  measures how much of this reaches the panel test.
- Decisions taken while Joe was away: Lodato 1b per-cell runs have no --bulk; one shared all-sample joint
  run is the classic panel for each donor; queued an Umbreit scaling test (I-reads joint at 10/21/41
  cells) and Lodato 1b over the whole of chr22 after the 10 Mb run.

## 2026-12-27 (Joe away 8-10 h): one count per read pair, everywhere, off by default

Joe: fix the double counting of overlapping mates everywhere it affects counts, off by default (it moves us away
from classic, but is correct: alt=1 is likely noise, alt=2 much rarer). CIGAR counts too.
- One switch per tool, all off by default: `scantk hc --count-pairs-once` (needs --call-mmq), `scantk bulk
  --count-pairs-once` (passes to hc), `scantk pack --count-pairs-once`, `scantk combine --count-pairs-once`;
  collate `SCANTK_COLLATE_PAIR_ONCE=1` (targeted pass alleles and CIGAR counts + combine). Pipeline option: not yet.
- C (gvcf_pile.c pile_pair, shared by pack and targeted.c): read-name hash per site (Joe's suggestion): the mate's
  same contribution is not counted again; a different one keeps the higher base quality, neither on a tie.
  CIGAR counts: the first mate at a site counts, its mate does not.
- Java (ScantkPairs; hooks in the shadowed HaplotypeCallerGenotypingEngine and ScantkLowMq): no read trimming.
  Variant records: per-read best alleles grouped by name (same allele once; different: higher likelihood margin;
  tie: neither); the engine's AD/DP corrected by (every read - once per pair) computed from its own annotation
  likelihoods. Reference records: the reference model's pileup with each pair's bases made one. AD_MMQ1/DP_MMQ1:
  once per pair across both MAPQ sets. Self-check: every-read recomputation equals the engine's AD in 757/757 and
  663/663 variant records and ~499k/499k reference records (500 kb, bulk and one cell), 340/340 in combine.
- Default off is byte-identical (hc GVCF, I reads, collate region output vs the previous build).
- Decided while away: removed section 29's bulk ref-block swap in collate (with hc counting once, the GVCF counts
  are already right); combine --bulk-subthreshold-counts doc corrected (it changes output records).
- Running: chr22 test runs/exact250/pairs (all 39 samples' hc/bulk/pack with the switch, collate colIgPP);
  chr1 three-step pipeline for 4643 (runs/lodato_chr1/three_step_4643; pair rule off; no panel: the pipeline
  has none yet).

### 2026-12-27 midday (Joe away): chr1 classic done, pair test done
- chr22 pair test (runs/exact250/pairs, colIgPP) finished; results in ireads-experiments.md section 30.
- chr1 classic call_mutations finished for 1465 (16 cells), 4638 (10), 4643 (10): every scan2_object.rda written.
  Only `call_mutations_benchmarks` fails: collect_benchmarks.sh needs `shyaml`, and ~/.local/bin/shyaml points at
  /usr/bin/python, which lacks the module (no env has it). Not installed (download needs Joe's OK). CPU from sacct
  instead (all steps of every SLURM job in run+resume+resume2 logs, failed/OOM attempts included):
  1465 1,133,379 s; 4638 960,032 s; 4643 993,431 s.
- chr1 three-step 4643: scantk bulk chr1 done (8,966 CPU s); 10 hc jobs running.
- chr1 three-step 4643 done (ireads-experiments.md section 31). gather was OOM-killed at the 2000 MB rule default
  (Eagle whole chr1, peak 5.2 GB); resumed with tools/lodato_chr1_threestep_resume.sh (gather 24000 MB). To do:
  raise three_step_collate_gather mem_mb (8000?) after Joe agrees. Indels: no passes because csf.test is NA
  without a panel.
- Pipeline: `scan2 config --three-step-count-pairs-once` (config three_step_count_pairs_once, default false) adds
  --count-pairs-once to scantk bulk/hc/pack and SCANTK_COLLATE_PAIR_ONCE=1 to collate region. Dry runs (off/on,
  chr1 4643 config) show the flags only when on. Also raised three_step_collate_gather mem_mb 2000 → 8000 (Eagle
  whole chr1 peaked at 5.2 GB). Not yet run for real with the option on.

### 2026-12-28: scantk hc in canonical 10 Mb chunks (Joe)
- Joe: hc must not run as one whole-chromosome job; use 10 Mb pieces, the same pieces for every run (edge effects
  then match). Canonical list: scan2/tools/chunks/hs37d5.10mb.txt (CHROM:1-10000000, ... per chromosome).
- Pipeline: `scan2 config --three-step-hc-chunk-mb INT` (config three_step_hc_chunk_mb, DEFAULT 10; 0 = old
  whole-chromosome jobs). New rules three_step_hc_chunk (per cell and piece) and three_step_bulk_hc_chunk +
  three_step_bulk_hc_join (bulk pieces, joined, given to scantk bulk --gvcf); three_step_hc now concatenates
  the pieces. Test-region mode: one piece (the region). Dry runs on the chr1 4643 config: 25 bulk + 250 cell pieces.
- Runs: runs/lodato_chr1/three_step_4643_c10 (4643 rerun with pieces), runs/lodato_chr1/panel_4643 (I-read panel
  for 4643 from 1465/4638, pieces; its collate uses the c10 CREVs). Old whole-chromosome panel attempt stopped
  (kept in panel_4643/old_wholechr).
- refine-genome: --panel (csf.test as r-scan2) and --amp MDA --ref (mda.indel.artifact.test from bcftools
  +mutsigs ID83, alleles normalized first). Default output unchanged (checked byte-identical on 4643_neuron4).

## 2026-12-28: chr1 4643 c10 run and I-read panel results (ireads-experiments.md section 32)

- 10 Mb hc pieces: same 323 call sites as the whole-chromosome run. Pipeline fixes made on the way: the joined bulk
  GVCF index is now an input of `three_step_bulk` (it was a temp file deleted too early); pack needs 4000 MB for some
  chr1 cells (default is 2000; raised in the launcher only, pipeline default still to change).
- Panel collate in SLURM: `sbatch --wait` on a cancelled array returns 0, so Snakemake marked the rule done. The rule
  now checks that every region's .collate exists. Waiting on another run is done by a local watcher, not a held array.
- `scantk-refine-genome.R` gained `--panel`, `--amp MDA`, `--ref`, `--mutsigs-bcftools`; default output unchanged.
- I-read panel: indels 21 of classic's 23 found, 22 extra (classic panel: 22 found, 72 extra). Most extras sit next to
  germline variants that classic represents differently and have bulk alt 0.

### 2026-12-28: collate reassembly supersedes inside indel intervals (prototype, uncommitted)
- Found (ireads-experiments.md 33-34): collate was union-like inside combine's indel intervals, keeping GVCF and
  sharing-test alleles combine did not emit, so one germline repeat event could be counted twice (aligner placement and
  HaplotypeCaller's).
- Decided with Joe: inside the intervals, combine's output is the only source; no switch (incoherent otherwise).
  Sharing-test indel gains are forced in two rounds (round 1 around them only, survivors need >= 2 MAPQ 60 alt reads
  in a cell; round 2 the normal pass with survivors forced).
- Result on 1:206-207 Mb (section 35): non-classic catalog sites 1,119 -> 306, classic alleles 969 -> 950 of 976;
  12 of the 19 lost are ScantkBranchPrune losses (back with SCANTK_PRUNE=0, QUAL identical to classic). CPU +27%.

## 2026-12-29: combine carrier admission default >= 2 alt reads

A run cell (not `--panel-sample`) whose GVCF calls a union allele inside an indel interval with >= 2 alt reads joins
that interval's assembly. Joe chose 2 to match the 1-read locus filter; CPU was flat at 10-83 samples for 1, 3, 5
(ireads-experiments.md section 36). Combine's heap (~100-120 MB per sample per 1 Mb region) is the 1,000-cell problem.

## 2026-12-29: collate joint SNV QUAL gate (ireads-experiments.md section 39)

Outside combine's indel intervals, an SNV allele stays in collate's catalog only at joint QUAL >= 30, computed as
GenotypeGVCFs does from the run samples' GVCF PLs (`<NON_REF>` PLs for samples without the allele) with a port of GATK
4.7.0.0's AlleleFrequencyCalculator (qual.rs). No assembly, no switch. Panel samples are not scored. Joe accepted ~90%
recovery of classic SNV candidates (the rest are low-level shared noise, no classic calls). On 1:200-201 Mb it matches
GenotypeGVCFs' keep/drop exactly and removes 606 of 1,912 catalog SNVs. sites.tsv.gz gains a last column `snv_qual`.

## 2026-12-29: scantk bulk trimmed; scantk rough removed

Joe asked (during the by-hand walkthrough) why scantk bulk writes so many files. In the three-step pipeline only
three of its CREV members are read: hc/CHROM.g.vcf.gz (collate region), bulk/CHROM.genotyped.vcf.gz (collate gather's
germline classes and phasing; pack --bulk) and bulk/CHROM.forced.vcf.gz (hc --bulk). Its phasing filters + Eagle were
repeated identically by collate gather (libexec/scantk-phase), and its count-cigars at the hSNPs fed only scantk rough
(the interim per-cell scoring idea, which did not pan out; refine takes the bulk's CIGARs from collate's bulk block).
Removed: scantk bulk steps 3-4 and count-cigars, its --eagle-ref/--genetic-map/--min-dp/--qual-quantile/--min-gq options
(snakefile.three_step's bulk rule updated), libexec/scantk-rough and the dispatcher entry. tests/hc/hc_sites.sh now runs
scantk bulk --gvcf and checks its exact member list instead of testing rough. Old bulk CREVs still carry
bulk/CHROM.{phased,cigars}.tsv.gz members; nothing reads them.
Found while testing: tests/collate/check_region.sh still assumes the catalog is the union of the GVCFs' alleles, which
the 1-read locus filter and the SNV QUAL gate broke (16 + 7 sites dropped in the test region); the test fails there.

## 2026-12-29: scantk hc defaults to SCAN2's settings

Joe (walkthrough): users should not have to type SCAN2's hc settings each time. bin/scantk's hc_main now adds, when the
command line does not set them (long or short name; --arguments_file not inspected): --dont-use-soft-clipped-bases,
--minimum-mapping-quality 1, --min-base-quality-score 10, --emit-ref-confidence BP_RESOLUTION, and --call-mmq 60 (only
when none of --minimum-mapping-quality/--call-mmq/--mmq-output is given and ERC is BP_RESOLUTION or NONE, so GATK-style
exactness runs that set their own threshold get no --call-mmq). Prints "scantk hc: defaults added: ..." on stderr.
Checked on the hc_sites mini chromosome: hc --bulk with defaults == the explicit-argument GVCF (header aside).
A GATK-exact run that wants GATK's soft-clip default must now say --dont-use-soft-clipped-bases false (tests pass it
explicitly). Pipeline rules and scantk bulk still pass the settings explicitly (harmless).

## 2026-12-29: scantk preset (phase 1); check_region updated

Design: docs/notes/presets.md (Joe's decisions: name `preset`; per-shell activation like conda; no shared presets;
explicit options override; edits after activation warn and keep the frozen snapshot; changed files refuse; init asks
about ~/.bashrc and the prompt marker). Built: libexec/scantk-preset (add/list/show/rm/init/hook, activate/deactivate
through the hook, snapshots with file size+mtime and a .fai fingerprint), bin/scantk preset_opts for hc, bulk, pack,
crev make, count-cigars, collate region/gather, and --no-preset. Test: tests/preset/run.sh (in make test). Not yet:
phase 2, recording the reference fingerprint in outputs and refusing mixed fingerprints in pack -b/collate/refine.
A hs37d5 preset was saved in ~/.config/scantk/presets for the walkthrough (not activated; init left to Joe).
tests/collate/check_region.sh now allows collate's two site filters: GVCF-named catalog alleles must lie in the
GVCFs' union and exactly stages.snv_qual.dropped + stages.min_cell_alt_reads.dropped of the union may be missing
(mini test region: 16 + 7). tests/hc/hc_sites.sh passes end to end again; it now sets SCANTK itself and unsets presets.
2026-12-29 (later): scantk preset set NAME key=value..., unset NAME key..., edit NAME (validated on save); add no longer
needs --ref (and takes key=value too); the hook re-activates the shell's active preset after set/unset/edit.
tests/preset/run.sh covers them (all-or-nothing set, in-place rewrite, invalid edits rejected, re-activation).
2026-12-29 (later): --trace on any scantk command (SCANTK_TRACE, inherited by nested commands) prints each command a
wrapper runs as "scantk trace: CMD" on stderr, shell-quoted so it can be pasted: scantk bulk (hc, GenotypeGVCFs,
forced sites, crev add), hc --bulk (unzip/tabix/concat), every java launch, scantk-phase (filters, concat, eagle).
Rust collate (combine spawn, gather's phase/crev add, refine's hc-score) not yet: waits for the rebuild after task 146.
Preset setting trace=yes|no turns it on for every command while the preset is active; --no-trace overrides it.
2026-12-29 (open, discuss with Joe): panel_single task 146 (1:145000001-146000000) combine rescoring: cells 1-29 took
4-54 s each, the last ~9 cells 10-23+ min each (one new HC engine per cell; log shows the PairHMM setup per cell).
v2 took 93 min for the whole region. Joe: "it must be implemented in a very weird way" -- review the per-cell
rescoring design (which cells are slow, and why) before more panel runs.
2026-12-29 (later): scantk bulk -L CHROM:START-END names members by chromosome and records bulk/CHROM.interval.txt;
hc --bulk refuses a cell -L outside it. pack records per-chromosome GVCF coverage in the manifest, refuses gaps
(--partial allows them, tests only) and warns for part of a chromosome; collate region refuses a region a sample's
GVCF does not cover. Rebuilt after task 146 (C flags as on O2: no -Werror, -D_GNU_SOURCE); hc_sites and preset pass.
2026-12-30: scantk bulk has no -I (Joe): its hc reads the bulk from --crev (crev:BULK.crev!/reads.cram). -I is refused
with a message. Exact agreement with scantk hc on the BAM needs a CREV made with crev make --ghosts; tests/hc/hc_sites.sh
checks that (50,000 GVCF records identical on the mini data). snakefile.three_step's bulk rule no longer passes the
BAM; its chunked bulk hc (three_step_bulk_hc_chunk, joined into --gvcf) and crev make still read config bulk_bam.
2026-12-30: scantk crev info lists every file in the CREV after the manifest (scantk bulk's hc/ and bulk/, pack's
evidence and stats, depth/ summarized), sizes with indexes folded in (FRICTION 7). Makefile: build/scantk-tools is
built to .new and renamed. tests/crev/run.sh's ZIP check was stale (crev make has written depth/ members for a while):
it now allows them; crev and hc_sites tests pass.
2026-12-30: crev info shows at most 25 items of a manifest array (depth contigs), then "[ ... and N more ]"; --json unchanged.

## 2026-12-30: W CREVs as the long-term product; the run's own samples read from their CRAMs (Joe approved)

Joe: K CREVs have no long-term use; the pipeline should leave W CREVs for later runs' panels; W reads must never be
used for the run's own samples, and panel samples always use W CREVs. Before this, the pipeline made K CREVs
(bulk: crev make; cells: pack -s K) and collate read the run's reads from them; W was used only in experiments.
- scantk pack: default --scheme W (was K). Evidence, noise/germline tables and depth still come from the CRAM/BAM
  (pack sees each read before its qualities are binned), so they equal K's (tests/hc/hc_sites.sh).
- collate region: a bulk or (non-panel) cell whose reads come from a W or W0 CREV is refused; give its CRAM/BAM as
  the second column of --bulks-file/--cells-file. K CREVs are still accepted (tests). --panel-sample samples may use
  any CREV. The scheme is read from the CREV manifest (no field: K).
- collate region: a bulk's evidence table is not used (a packed bulk has one; crev make bulks had none), so packing
  the bulk changes no output. Test: W CREVs + BAMs give the same collate file as K CREVs (reassembly none).
- scantk bulk: the bulk's CREV normally comes from scantk pack; --gvcf is the GVCF pack stored, which is not stored
  again (byte-identical check); a different --gvcf for a chromosome pack stored is refused; without --gvcf, hc on
  the CREV's reads needs a K CREV (W refused).
- Pipeline (snakefile.three_step): no crev make. Bulk hc chunks on the CRAM (also in test-region mode) -> join ->
  three_step_bulk_pack -> scantk bulk --gvcf; cells' pack W; three_step_collate_lists writes collate/bulks.txt and
  collate/cells.txt (CREV<TAB>CRAM) for collate region.
- Not changed: the reassembly step's reads now come from the CRAMs (all reads, including duplicates and MAPQ 0,
  which HaplotypeCaller's filters drop) instead of K CREVs; previously measured differences between the two are the
  ghost-record effect (downsampler order). A chr1 rerun would show the size on real data.

## 2026-12-30: scantk bulk folded into scantk pack --is-bulk (Joe: option B)

scantk bulk took no information that hc and pack had not already: it genotyped the GVCF pack had stored and
appended bulk/ members to the CREV (crev add, a lock, a work directory). Option B, chosen for the no-temp-files and
built-in-parallelism goals: pack --is-bulk starts libexec/scantk-bulk-genotype (GenotypeGVCFs, -@ chromosomes at
once, own process group, stopped if pack fails) while it reads the CRAM, and writes bulk/CHROM.genotyped.vcf.gz,
bulk/CHROM.forced.vcf.gz (+ .tbi) and bulk/CHROM.interval.txt (the GVCF's coverage, as hc -L names it) in its single
archive write; manifest "bulk" section. --java-options for GenotypeGVCFs; -b refused with --is-bulk. GVCF parts of
one chromosome are concatenated before genotyping (genotypes equal the whole GVCF's: test). Its genotyping files are
still OUT.tmp.bulk.* next to the output like pack's other members (step (3), no temp files, is not done yet).
scantk bulk now only says it was removed. The hc-on-K-CREV mode of scantk bulk is gone (exactness of CREV reads vs
BAM stays covered by tests/e2e). Pipeline: three_step_bulk_pack runs pack --is-bulk; cells' hc depends only on the
bulk CREV. Tests: hc_sites (members, genotypes == direct GenotypeGVCFs, parts == whole, interval, refusals).
docs/walkthrough.md: the by-hand run, now in the repo (two 5 Mb regions, parallel hc/pack/collate/refine).

## 2026-12-30: pack joins GVCF parts into one member per chromosome (Joe)

Each -g file used to stay a separate hc/ member (hc/NAME.g.vcf.gz). With 10 Mb hc pieces that is ~300 members per
whole-genome CREV, each opened several times per region and sample by collate (name check, coverage, two passes,
reassembly slice), and member names came from file names. Now pack writes one hc/CHROM.g.vcf.gz (+ .tbi) per
chromosome: the first part's header, then each part's records of CHROM in position order, unchanged (scan_job's
one-sample/no-gap/no-overlap checks still apply; a second sample is refused by #CHROM line). No bcftools: a part
holding only CHROM is copied as raw BGZF blocks (only the block where its header ends is recompressed; the EOF block
is skipped); a part holding several chromosomes is read through its index. The joined file is indexed with
tbx_index_build3 (same .tbi as tabix: test). A joiner thread does this per chromosome while pack reads the reads;
with --is-bulk each chromosome's GenotypeGVCFs starts as soon as its joined GVCF is ready (-@ at once), so
libexec/scantk-bulk-genotype no longer concatenates. Manifest: "gvcfs": {CHROM: ["hc/CHROM.g.vcf.gz"]} and
"gvcf_sources": {CHROM: [part basenames]}. --remove-gvcfs now checks member == joined file byte for byte and the
joined file == the parts record for record (no extra records) before deleting the parts. The same file given twice
is refused. collate finds hc/ members generically, so it needs no change. The joined file is still written as
OUT.tmp.hc.CHROM.g.vcf.gz next to the output before going into the archive (step (3)).
Pipeline: the bcftools concat rules (three_step_bulk_hc_join, three_step_hc) are gone; pack takes the chunk GVCFs
directly (three_step_keep_gvcfs now keeps the chunks). Tests: hc_sites (one member; joined parts == whole GVCF's
records; .tbi == tabix's; two-chromosome file split; duplicate and two-sample refusals), pack_remove_gvcfs.

## 2026-12-30: donor IDs in CREVs; collate roles from them (Joe)

Problem: collate did not know which panel samples were bulks (classic make_panel.R counts unique.cells over cells
only and unique.bulks/sum.bulk over bulks; max.out/sum.out over every sample) or which donor any sample came from,
and roles came from three list/flag options. Joe: keep the metadata in the CREV, not in external files, so old data
can be reused without digging up metadata.
- meta/sample.json {"sample", "donor"} in every CREV from pack, outside manifest.json so that editing it leaves the
  manifest hash collate records unchanged. pack --donor ID; required with --is-bulk; with -b the cell takes the
  bulk's donor (a different --donor, or -b bulks of different donors, refused). The manifest's
  pack.background.bulk_samples records the -b bulks' sample names.
- scantk crev set FILE.crev donor=ID: appends a new meta/sample.json (crev_zip_append; lock as crev add).
  crev info shows sample, donor and kind.
- Kind: bulk if the CREV has bulk/ members (pack --is-bulk), else cell.
- collate region: --bulk NAME (the run's bulk; its donor is the run's donor) and --sample CREV[,READS] (repeatable)
  or --samples-file (CREV[<TAB>READS] lines). -b, --bulks-file, --cells-file, --panel-sample and bare CREV
  arguments are gone. Roles: the named bulk; the run donor's other samples are cells (a second bulk of the run's
  donor too, for now: it lends read support like a cell; warned); other donors' samples are panel. Errors: a
  sample without a donor; a run cell packed without -b or against another bulk (wrong donor ID?); --bulk not a
  sample or not a bulk. Warnings: a panel sample packed against the run's bulk; a donor ID tied to two bulks (two
  individuals sharing an ID, or one donor with two bulks). Order: bulk, cells by name, panel by name (output no
  longer depends on argument order). Manifest samples gain donor and kind.
- Pipeline: scan2 config --donor ID (default: the bulk sample's name) -> pack --is-bulk --donor; collate gets
  --bulk and collate/samples.txt.
- Tests (hc_sites): meta contents, inheritance, refusals, crev set (manifest unchanged), --sample order-free,
  CREV,READS, panel sample changes no cell rows or sites, role/donor/kind in the manifest.

## 2026-12-30: refine runs every chromosome of a cell in one process (Joe approved; step 1 of 3)

Joe: merge refine and refine-genome into one command, threaded for whole-genome runs, with results
written into the cell's CREV and progress bars. Order agreed: threading first, then the merge, then
the CREV. This entry is step 1.

Measured first (ireads-experiments.md section 46): chr1 refine is ~907 CPU s per cell (mutation
models 73%, AB fit 26%); hc-score's stages were already threaded with no CPU overhead (wall 913 /
470 / 147 / 97 s at 1 / 2 / 8 / 16 threads), but one chromosome stops scaling near 8 threads (the
AB fit's descent runs nbest = 5 starts in parallel). So the parallelism added is across chromosomes.

- hc-score's computation is now a function, hc_score_run() (c/rough/hc_score_core.c), with no
  global state (R's RNG and the sort key were globals), tables in memory, a progress callback and a
  live thread count. `scantk hc-score` is a thin wrapper that reads files (kept for
  tests/hc/identity_rscan2.R).
- `scantk refine --collate DIR -c CELL -o OUTDIR -@ N` scores every chromosome of the collate run in
  one process: ~4 threads per chromosome, largest first; once nothing is left to start, freed
  threads go to the chromosomes still running (read between the 200 slices of the mutation models).
  No temp directory: the site and CIGAR tables stay in memory (--keep-tables DIR writes them, for
  testing). hc-score's options are refine options (no `--`). Progress on stderr: a redrawn display
  on a terminal, else a line per chromosome and a status line a minute.
- Identity: chr1 (neuron1, -@ 16) and chr1 + chr22 together (-@ 8) give byte-identical score, fit,
  annot and depth tables to the old per-chromosome refine; CPU 912 s either way. Two chromosomes at
  -@ 8: 255 s wall with fixed shares, 179 s with growing shares.
- Pipeline: three_step_refine is one job per cell (threads 8, 6 GB).

## 2026-12-30: refine-genome merged into refine; results into the cell's CREV (Joe approved; steps 2-3 of 3)

- `scantk refine --collate DIR --crev CELL.crev --genome G [-@ N] [--amp MDA --ref FASTA] [--panel P]`: every
  chromosome, then the genome-wide step (libexec/scantk-refine-genome.R, r-scan2's functions: FDR priors and
  FDR, calls, burdens), run by refine through Rscript (SCANTK_RSCRIPT). `scantk refine-genome` is gone. The
  cell is the CREV's sample (meta/sample.json).
- Results: only in the CREV (Joe: nothing outside it), refine/ members: CHROM.score.tsv.gz (+ .tbi),
  CHROM.fit.tsv, CHROM.annot.tsv.gz, CHROM.depth.tsv.gz, calls.tsv, burden.tsv, summary.tsv, genome.tsv.gz
  (the genome step's columns for every row, keyed by chr/pos/refnt/altnt), genome.rds (FDR prior data,
  burden lists, resampling summaries, sfp, dptab) and manifest.json. The .rda is gone (Joe: duplicating the
  tables is wrong): chr1 171 MB .rda -> 13.6 MB (genome.tsv.gz + genome.rds).
- One writer: the CREV is locked (CREV.lock) for the whole run; all refine/ members are replaced in one commit
  (crev_zip_remove_prefix() drops an earlier refine's, including chromosomes no longer present); any
  failure cuts the file back. Intermediate files sit next to the CREV (CREV.refine.tmp.*), as pack's do,
  and are removed either way. I proposed pipes to R; files are used instead because hc-score's score table
  has to be a file for its tabix index anyway, and R reads files directly.
- `scantk crev inspect CREV [summary|burden|calls|fits|manifest|members]` and `scantk crev cat [-z] CREV MEMBER`.
- --amp MDA now runs r-scan2's MDA indel artifact test (needs --ref and bcftools +mutsigs: --mutsigs-bcftools,
  $MUTSIGS_BCFTOOLS_DIR, else bcftools on PATH). The pipeline's refine-genome did not pass --amp, so MDA
  indels had the test NA; calls are unchanged without a panel (indels are suppressed), and calls.tsv gains
  the mutsig column. The preset gives refine --ref.
- Identity (4643 chr1 neuron1, MDA): burden.tsv and summary.tsv byte-identical to the two-command pipeline;
  calls.tsv 19 rows identical in all 69 shared columns (+ mutsig). chr22 10 Mb (pipe_wtest5 cell): score, fit,
  annot, depth, burden, summary identical.
- Pipeline: three_step_refine writes the CREV and touches three_step/refine/CELL.done; rules that read CREVs
  take them as ancient() so a refined CREV does not rerun collate; three_step_refine_genome removed.

## 2026-12-31: threading scantk hc (plan; full record in hc-threading.md)

Joe: region-parallel hc is too inconvenient for users; hc should use N threads itself. Options compared
(docs/notes/hc-threading.md): 1 separate JVMs per 10 Mb piece, 2 pieces as threads in one JVM, 3 whole
chromosomes as threads, 4 GATK-strict-style threads within a chromosome, 5 I/O threads. Decisions (Joe):
- 2+5 first, built as the first half of 4; then 4. Not interested in 1 or 3.
- Do not mimic edge effects: threaded output must not reproduce piece-edge artifacts. Reference output is
  a single-threaded unsplit run over the same interval with GATK's non-random (read-name hash)
  downsampling; every thread count and piece size must be byte-identical to it (tests use small intervals). Pieces overlap and are stitched at active-region
  starts where both engines agree (checked at run time).
GATK 4.7.0.0, htsjdk 5.0.0, Picard 3.5.0 and htslib 1.25 sources downloaded to scan2/src/*-source (Joe).

## 2026-12-31: scantk pack keeps reads only near the GVCFs' coverage

Joe noticed the walkthrough's 10 Mb CREVs hold all of chr22's reads (1465_neuron12: 7.75 M reads, only 32%
in 22:20-30 Mb): pack read the whole input whatever the GVCFs covered, so a whole-genome CRAM with 10 Mb of
GVCF would have given a ~4 GB reads member and whole-genome depth tracks. Nothing uses reads outside the
coverage (collate refuses regions outside it; refine reads no reads). Fixed outright (no switch), padding
10 kb (Joe):
- pack finds each chromosome's coverage from the GVCF indexes before the reads (first record of the first
  part; last record of the last part, by index queries back from the contig end), reads the input through
  its index over coverage +/- 10 kb (READ_PAD, clamped to the chromosome; reads on other contigs are not
  read), and checks the coverage again against the records it scans. Depth tracks count only inside the
  same spans (exact there: every read covering a position is read) and are 0 outside. Manifest:
  pack.read_padding, pack.read_span {CHROM: "START-END"}.
- collate checks that each sample's reads (when from a CREV) and depth tracks cover the region +/- 2,000
  (READ_REACH; combine reads at most assembly padding 100, rescoring padding 100 + allele, indel margin
  76 + longest REF beyond the region); refuses the region otherwise. Old CREVs (no read_span) are not checked.
- Whole-chromosome GVCFs: every read of those chromosomes, as before (hc_sites.sh: pack reads == crev make);
  reads on contigs without GVCFs are no longer kept.
- Test (make e2e): tests/hc/pack_read_span.sh: read_span, reads == the input's kept reads over the span,
  depth == samtools depth inside and 0 outside.
- Check on real data (runs/pack_span): 4643 liver (bulk), neuron1 and 1465_neuron12 (panel, reads from its
  W CREV) packed by the old and new pack; collate region at 22:20.0-20.3, 25.0-25.3 and 29.7-30.0 Mb:
  sites, every sample block, near misses and depth profiles identical (only timings, CREV paths/checksums
  differ). Reads member: neuron12 50.4 -> 15.5 MB, neuron1 70.2 -> 20.0, liver 151.2 -> 40.1; depth tracks
  20.7 -> 2.9 MB; pack CPU s: neuron1 67 -> 18, neuron12 71 -> 19, liver 174 -> 97. The GVCF member (73-78 MB
  per 10 Mb, BP_RESOLUTION) is now the largest part of a CREV.

## 2026-12-31: --skip-identical-haplotypes removed (Joe)

combine's --skip-identical-haplotypes (collate's default preset) worked only inside scantk's NativePairHMM,
which is installed only where GATK picks its Java PairHMM (Apple silicon); on x86 GATK keeps its AVX-512
PairHMM, so every O2 run scored every read-haplotype pair while the log said the option was on. The Mac
saving was small and noisy (27-31% of pairs skipped, combine CPU -8 to -18%, 2026-12-18) and would be
smaller against the AVX PairHMM plus the cost of per-read haplotype subsets. Joe: drop it. Removed from
combine (option, presets, log), NativePairHMM (skip path, counters) and collate's presets. Linux output
is unchanged (pack_span collate region 22:25.0-25.3 Mb: every member identical but timings); on a Mac,
collate now scores every pair, as on Linux.

## 2026-12-31: hc threading steps 2 and 3 (units on one thread)

Step 2: every ThreadLocal moved to the per-engine ScantkEngineContext; log counters are LongAdders;
GATK's two lazily grown caches are filled before engines run. Output unchanged. Step 3: `--unit-size`
(test option) traverses a contig as independent work units that cut at inactive-to-active flips past
a settle distance and the reach of early reads; no overlap buffers needed. Identical to unsplit runs
on every set tried (forced downsampling, N gap, several intervals, 5 kb units). Details:
docs/notes/hc-threading.md 6.2 and 7.

## 2026-12-31: hc threading steps 4, 6, 7, 8 (`hc -@ N`)

- `scantk hc -@ N` (`--threads N`): units on N worker threads, written in order; every GVCF identical to the
  single-thread run (10 Mb sets, whole chr22, 1-32 threads). Speedup on chr22 without its leading N:
  11x at 16 threads, 16x at 32 (16 GB heap). Full record: hc-threading.md section 7.
- Fixes found on the way: workers now get the main thread's flush-to-zero state (GKL's PairHMM was ~7x
  slower on other threads); GKL's PairHMM always runs one OpenMP thread (GATK's default 4 used >1 core);
  GC threads = threads/4 and a GCLocker retry setting (OutOfMemoryError with free heap at 32 threads);
  unit output streams in 1 MB chunks (a unit across chr22's 16 Mb of N overflowed its buffer).
- Defaults (bin/scantk, hc): heap max(3 GB, 1 GB + 0.5 GB per thread) unless `-Xmx` is given; deep CRAMs
  may need more (stopgap until the Rust hc).
- Step 5 (I/O threads) deferred: the writer thread used 3 CPU s of a 21 s 32-thread run. A unit that
  starts in a long N stretch still runs on one worker (matters only for acrocentric chromosomes run alone).
- Walkthrough: one `hc -@ 4` per sample instead of 5 Mb pieces.

## 2026-12-31: Rust hc, P1 (embedded JVM)

- Branch rust-hc (from hc-threads). Rust starts the JVM through a C shim (JNI invocation API) and
  hands htslib-read records over as BAM bytes. Records equal htsjdk's on all of chr22; the handoff
  costs about 0.5 µs per record. Details in docs/notes/rust-hc.md.

## 2026-12-31: Rust hc piece D (inactive regions) checked

refconf.rs reproduces GATK's whole inactive-region path (finalizeRegion's clipping, sort and mate-overlap
quality fix; filterNonPassingReads; ReferenceConfidenceModel per position) plus AD_MMQ1/DP_MMQ1.
Shadow check in Java over 4 runs of 22:20-30 Mb: 34.2 M reference records equal, GVCFs identical.
Details in rust-hc.md. Decision (Joe away): the check hands Rust the region's reads from Java, so
region assembly (AssemblyRegionIterator's read cache) is a separate later step.

## 2026-12-31: Rust hc lean mode, memory (Joe away; decisions logged)

- Lean mode's read store is compacted as regions are made (identical GVCFs); Rust's own memory is now a
  few MB. With `-Xmx512m -XX:+UseSerialGC`, lean at one thread peaks at 0.83 GB RSS (target 1 GB) and
  uses 237 CPU s for 10 Mb of PTA C2 vs 300 for the Java hc. Details and the heap table: rust-hc.md.
- The 4-thread lean numbers reported earlier were wrong: the rust-hc worktree had no
  build/libscantkhc.so, so workers ran GKL without flush-to-zero. Built it (identical to hc-threads');
  ScantkHC now warns when it is missing at >1 thread. Thread scaling is being re-measured.
- The stage 1 CPU target (70% of Java) cannot be reached in stage 1: Rust is ~21 s of ~240 s; the rest is
  GATK's active-region work, which stages 2-3 move.

## 2026-12-31: Rust hc stage 2 (assembly) (Joe away; decisions logged)

- rust/hc/src/asm: GATK's local assembly (sequence-graph path) in Rust. Shadow check over 3 sets of
  22:20-30 Mb: 47,440 regions, all haplotype lists identical (bases, cigar, score bits, kmer, order).
  Use mode (Rust's haplotypes feed GATK's genotyping): GVCFs identical; CPU -8 to -14% vs lean.
- Decision: the assembler's Smith-Waterman calls GKL 0.9.1's own AVX-512 kernel (vendored in
  c/gkl_sw, MIT license, unmodified) instead of a scalar port: it is what GATK runs on x86, so cigars
  match by construction, and the scalar port cost 6x more. Built with g++ into libscantkhcrs.a.
- Whole-chr22 lean: identical at 1 and 32 threads; 74% of the Java hc's CPU at 1 thread. 32 threads
  needs a big Java heap (OOM at -Xmx3g, as for the Java hc); RSS target at 32 threads not met.
- Details: rust-hc.md, "Stage 2".

## 2026-12-31: lean hc heap at 32 threads (Joe away)

- Found and fixed: lean mode kept every forced bulk site from the unit to the contig's end as decoded
  VCF records in each worker (4 GB at 32 threads on chr22). Now shared int spans; identical output.
- Bug (rust-hc, error path): when a worker fails (e.g. Java OOM), another worker can call rs_reach on
  a closed source and segfault, hiding the real error. Fixed later the same day (commit 1af8c53): workers are awaited before readers close, and RustReads refuses calls on a closed handle; the 4 GB rerun completed with identical output.
- A 7.2 GB core from that crash is in runs/rusthc/junk/core.1739834 (with the older core.1477647);
  not deleted (ask Joe).

## 2026-12-31: annotations (Joe's question)

- Rank-sum annotations cost 7.8% of a use-mode run, almost all MQRankSum (exact MannWhitneyU test over
  every permutation). Shadowed MannWhitneyU now counts instead of enumerating: identical output, -6.4%
  CPU, -0.23 GB RSS. Remaining annotation cost ~1.4%: decided not to drop any annotation (output stays
  identical). Details: rust-hc.md, "Annotation cost".

## 2026-12-31: active-region reference confidence in Rust (Joe away)

- Decision (reordering, logged): ported GATK's active-region reference model to Rust before stage 3,
  since PairHMM is already native. Shadowed ReferenceConfidenceModel + ScantkRefConf + rs_refconf_given;
  -Dscantk.rustRefConf=check|use. 4.33 M reference records equal to GATK's on PTA/MDA/Lodato 10 Mb;
  GVCFs identical. CPU gain ~1% (within noise), so it stays off by default until stage 4 needs it.

## 2026-12-31: memory at 32 threads, round 2 (Joe away)

- Shared tabix index (shadowed htsjdk TabixReader; GATK's index wrapper defeated sharing) and worker-side
  BGZF compression (finished units waiting on a slow unit now hold compressed blocks; the writer only
  copies). Whole chr22 t32 identical; live heap peak 4-5 -> 0.84 GB; CPU 786 -> 572-600 s (t1: 506);
  RSS 4.0 GB at -Xmx2g with the WGS CRAM. The output's BGZF blocks differ (records identical, +0.15%
  size); -Dscantk.hc.workerBgzf=false for the old layout. Launcher heap default left unchanged.
- Found: chr22-extract test CRAMs make htslib load all of chr22 per worker (multi-reference slices);
  1.4-1.6 GB of their RSS at 32 threads. Test-data artifact; WGS CRAMs do not.

## 2026-12-31: stage 3 piece A, read likelihoods in Rust (Joe away)

- Vendored GKL 0.9.1's PairHMM (c/gkl_pairhmm) and ported modifyReadQualities to Rust (lik.rs);
  -Dscantk.rustLik=check|use. 14.4 M likelihoods bit-identical on PTA/MDA/Lodato 10 Mb, GVCFs identical,
  CPU -4%. Off by default, like rustAsm and rustRefConf (flip all three together once stage 3 is done).

## 2026-12-31: stage 3 piece B, finalizeRegion in Rust (Joe away)

- Active regions' finalizeRegion now in Rust in lean mode (-Dscantk.rustFinalize=check|use): reads
  BAM-encoded from the original records (all tags kept; BI/BD cut), region marked finalized. 3.36 M
  reads equal to GATK's on PTA/MDA/Lodato 10 Mb, GVCFs identical. GATK's unused hard-clipped pileup
  read list is not built. Clipping in Rust moves instead of cloning. CPU -3 to -4.5%.

## 2026-12-31: profiler and small exact fixes (Joe away)

- Added a dev-only native sampling profiler (SCANTK_RS_PROF + scripts/rs_prof.py), since O2 has no perf.
- Rust binary now built with LTO and one codegen unit; record accessors inlined. Shadowed GATK's
  AssemblyRegion for a removeAll that does not hash every read (same result). CPU -2 to -3%, GVCFs
  identical.
- Rust trim (-Dscantk.rustTrim): verified equal to GATK's, but no CPU gain while Java decodes reads; off,
  kept for stage 4.
- Corrected rust-hc.md piece B counts: MDA and Lodato had been swapped.

## 2026-12-31: feature lookahead, decode and message fixes (Joe away)

- Decision (minor, logged): feature-query lookahead now 50 kb by default (-Dscantk.featureLookahead;
  GATK uses 1 kb). JFR showed dbSNP cache misses re-decoding BGZF chunks; at 50 kb dbSNP hits rise
  84.5% -> 99.3% and rsID lookup halves in the Java samples. Output identical; RSS unchanged.
- RustReads loops no longer end on htsjdk's EOF exception; shadowed CalledHaplotypes builds its
  validation message only on failure; leanRecords caches its allele lists. GVCFs identical; CPU within
  noise (MDA alone varies ±7% run to run).

## 2026-12-31: stage 3 piece C, read realignment in Rust; Rust modes default in lean mode (Joe away)

- Read realignment to the best haplotype (createReadAlignedToRef) now in Rust (-Dscantk.rustRealign):
  1.52 M reads equal to GATK's on PTA/MDA/Lodato 10 Mb, GVCFs identical, ~1% CPU.
- Decision (minor, logged; per the plan "flip the Rust defaults together once stage 3 is done"): with
  SCANTK_RUST_LEAN=1 the launcher now turns on rustAsm, rustRefConf, rustLik, rustFinalize and
  rustRealign by default; --java-options can still set =check/=off. rustTrim stays off. Lean mode and
  SCANTK_RUST_READS themselves remain test switches; the Java hc's default path is unchanged.

## 2026-12-31: stage 4 started (Joe away)

- Profiled after stage 3: Java is ~1/3 of CPU, spread over the whole post-assembly flow, so stage 4
  ports that flow in GATK's order (plan in rust-hc.md, "Stage 4 plan"; order is my call). Panel, pairs
  and I-read modes stay Java-only for now: Joe to decide whether each is ported or retired.
- 4a done: haplotype event maps in Rust, 151 k haplotypes equal to GATK's on PTA/MDA/Lodato 10 Mb.

## 2027-01-01: stage 4b, region trimming in Rust

- Corrected the stage 4 plan: everything hc does gets ported (Joe asked; my earlier "Joe to decide
  whether to port or retire" wording was wrong). --count-pairs-once joins 4e, --i-reads-output comes
  after 4g, ScantkPanel is combine's (in hc only a pass-through around genotyping).
- 4b checked end to end: variation events + bulk forced alleles, the trimmer's spans with tandem-repeat
  padding, haplotype trimming and forced-allele haplotypes, 0 mismatches on PTA/MDA/Lodato 10 Mb.
- Found while porting: GATK's Event constructor normalizes alleles (upper case, shared suffix removed);
  4a now does the same. It had not mattered in any 4a run.
- New shadow: HaplotypeCallerEngine (verbatim plus marked check hooks), needed for the rest of stage 4.
- 4c (genotyping reads chosen in Rust, split by sample) and 4d (i) (merged alleles and allele maps per
  site) checked: 0 mismatches on PTA/MDA/Lodato 10 Mb. Joe asked me to keep working through the plan
  without pausing between steps.
- 4d (ii)-(iii) (per-site PLs, with GATK's JacobianLogTable made bit-identical by a small binary delta
  file) and 4d (iv) (calculateGenotypes) checked on PTA/MDA/Lodato 10 Mb: all PLs and every discrete
  call field equal to GATK's; QUAL bit-identical at 96.8% of 54,322 calls, the rest differ only in the
  last bits (libm vs HotSpot pow/log10). Not committed: auto mode blocked the commit that adds the
  binary file; waiting for Joe.
- 4d (v): reverse allele trimming and physical phasing in Rust, equal to GATK's on all 54,322 calls
  (7,579 phased).
- 4d (vi): the genotyping engine now runs on Rust's own reads and likelihoods (no Java data): reads,
  likelihoods, filtered reads, realignments, PLs, calls and phasing all equal GATK's on 1.46 M reads.
- 4e: the standard annotations (AD, DP, SB; INFO DP, RAW_MQandDP, the three rank-sum tests, ExcessHet)
  computed in Rust from Rust's own reads, equal to GATK's on all 54,322 calls. One fix on the way: read
  stubs (<10 bases after trimming) are not part of GATK's filtered-read list. DB (dbSNP) is left for the
  VCF-writing stage.
- 4f (i): AD_MMQ1/DP_MMQ1 on variant records computed in Rust from Rust's own lower-MAPQ reads; equal
  to GATK+scantk's on all 54,322 calls. --count-pairs-once is written for variant records but cannot
  be checked until the Rust reference model supports it (lean mode refuses the option).
- 4f (ii): Rust assembles an active region's full record list (calls, reference records in the window
  and flanks, the no-call fallback, lower-MAPQ additions); equal to GATK+scantk's on all 3.55 M records
  of 37,306 regions, first run.
- 4f (iii), 2027-01-01: --count-pairs-once in lean mode (Rust one-per-pair reference records). Removed
  two stage-3 Java gates that silently kept pairs runs on Java's finalize (so the Rust checks were
  skipped); fixed a -1 sentinel that collided with negative pair corrections (42 records of 3.55 M).
- 4e DB/ID, 2027-01-01: dbSNP rsIDs and the DB flag in Rust (htslib tabix, 50 kb windows), equal to
  GATK's on all 54,322 calls in default and pairs mode.
- 4g (i), 2027-01-01: Rust writes the VCF text of every record of the regions it genotypes, byte-equal to
  htsjdk's encoding on all 3.55 M records (default and pairs). One fix: htsjdk caps GQ at 99 on output.
- 4g (ii), 2027-01-01: Rust runs the whole active-region flow itself (given alleles, assembly, trimming,
  genotyping reads, no-variation exits, genotyping, records, text); equal to what GATK writes on every
  active region of 10 Mb x 3 sets x 2 modes (4.39 M lines). One GATK detail found: addGivenAlleles
  resets "variation present" after adding forced alleles.
- 4g (iii), 2027-01-01: inactive-region text from Rust (0 mismatches, 1 Mb). New `scantk-hc-rs hc`: the
  hc with no JVM, single-threaded, settings replayed from a file that a JVM run records
  (SCANTK_CONSTS_DUMP; temporary until Rust computes the tables). First run on 1 Mb of PTA: GVCF
  identical to the JVM's, 15.9 CPU s, 0.36 GB peak RSS.
- 4g (iii), 2027-01-01 (cont.): Rust now computes all the settings the JVM handed over (equal to all
  seven recordings; HotSpot's one-ulp log10/pow differences kept as a small generated source list), so
  `scantk-hc-rs hc` needs no JVM and no recorded file. 10 Mb, 3 sets x 2 modes: all GVCFs identical to
  the JVM's. It was 2.5-3x slower until I found the cause: the JVM runs with flush-to-zero on (GKL sets
  it), the Rust process did not, and the float PairHMM hit denormals; every Rust thread now sets FTZ.
  Threads ported from ScantkHC's units (same cuts and handover check).
- 4g (iii) results, 2027-01-01: with FTZ, the JVM-free hc uses 67-82% of the lean JVM hc's CPU on all six
  10 Mb runs, GVCFs identical; 8 threads give the same GVCF as one thread (128 units, handover checks
  all pass); one-thread peak RSS about 0.14 GB per 3 Mb once the text is streamed.
- 4g (iv), 2027-01-01: `--i-reads-output` ported to `scantk-hc-rs hc` (ireads.rs). On 10 Mb x 3 sets the
  I-read BAMs match the JVM hc's record for record, at no CPU cost. One surprise: the JVM's output order
  is not the order ScantkHC buffers reads in; htsjdk's writer re-sorts by coordinate (it is opened as
  not presorted), so Rust sorts the same way. I also deleted my own debug outputs jdbg.* (runs/rusthc/asm,
  made minutes before) and removed temporary debug prints from ScantkHC.java.
- 4g (iv), 2027-01-01 (cont.): -L now takes GATK's other forms (BED, interval_list, .list/.intervals,
  CHROM:POS, CHROM:START+, no -L = whole reference), each identical to the JVM on 100 kb. First
  whole-chromosome test (chr22 PTA with the w22 bulk, 8 threads): identical to the JVM, but 54% more CPU
  than one thread. Cause: Rust computed reference-confidence text for regions a unit traverses but never
  emits (units starting in chr22's N region traverse 16 Mb first); Java gates before that work. Rust now
  defers it to emitted regions: 8 threads cost +1.4% over one thread, and the Rust hc uses 91% of the JVM
  hc's CPU on whole chr22 at 8 threads (one thread: 76%).
- 4g (iv), 2027-01-01 (cont.): whole-chromosome checks, all identical to the lean JVM hc at 8 threads:
  chr22 PTA (also --count-pairs-once) and MDA with the w22 bulk, and chr1 Lodato 4643_neuron1 with the
  liver bulk (249 M lines byte-identical). Rust CPU 77-92% of the JVM's at 8 threads; peak RSS 0.6-1.3 GB
  vs 3.5-6.4 GB. Workers now compress their own BGZF blocks (peak RSS at 8 threads 1.71 -> 0.67 GB on
  chr22). 32 threads on chr22: +10.4% CPU over one thread, 2.2 GB. Open for Joe: make the Rust hc the
  default?; port or retire --mmq-output and multi-sample hc (the pipeline uses neither)?
- 4g (iv), 2027-01-01 (cont.): ported --mmq-output to the Rust hc as one traversal per output (Java tees
  one read stream; Rust rereads, which costs less code and still beats the JVM: 295.6 vs 319.9 CPU s on
  PTA 10 Mb, MAPQ 1 + 60). Both outputs identical to the JVM at 1 and 8 threads; single-output mode
  unchanged. I ported it rather than waiting for the port-or-retire answer, since "everything gets ported";
  retiring it later is a small deletion.
- 4g (iv), 2027-01-01 (cont.): ported --low-mmq-scoring-min and --unit-random-cuts (java.util.Random
  port, same unit lengths as the JVM), and --per-contig-random-state (true only: the Rust hc has no random
  state). All identical to the lean JVM hc on PTA 2 Mb; a chr1 + chr22 multi-contig run on the Lodato WGS
  CRAM is identical too. The Rust hc now covers every ScantkHC option except the E-series test options.
- 4g (iv), 2027-01-01 (cont.): scantk pack gives the same CREV from a Rust hc GVCF as from the JVM's (only file names and the command-line header differ); SCANTK_RUST_HC=1 is all the three-step pipeline needs to switch.
- 2027-01-01 (cont.): 32-thread wall time on whole chr22 50.7 -> 20.5 s (ideal about 17 s) with the same
  output: a byte-based in-flight window (the unit crossing chr22's N run no longer idles the other
  workers), the tabix index built while writing (byte-identical to tabix's; was 10 s serial after the
  run), and reference records formatted without allocation (one thread 548.7 -> 510.8 CPU s, 0.44 GB).
  Left as is for Joe: the BGZF compression level (libdeflate's default; now half of the N-run cost; a
  lower level trades file size for CPU).
- 2027-01-01 (cont.): system time was page-fault churn from glibc's heaps (trim, then re-fault). Fixed
  with malloc options set in hc_mode (mmap threshold 32 MB, top pad 16 MB, trim 256 MB; GLIBC_TUNABLES
  overrides) and one libdeflate compressor per thread (same BGZF bytes as htslib's per-block one). Whole
  chr22 one thread 548.7 -> 465.0 CPU s today; 8 threads 485.0 s, 63.9 s wall; 32 threads 516.3 s, 19.4 s
  wall, 3.1 GB. All outputs identical; .tbi identical to tabix's.
- 2027-01-01 (cont.): regression guard: the six 10 Mb JVM comparisons (3 sets x 2 modes, I reads) still identical after today's writer, index and malloc changes.
- 2027-01-01 (cont.): Joe approved the commits and a PR, and made the Rust hc the default: bin/scantk runs
  scantk-hc-rs whenever it is built (make all on Linux x86_64 with cargo); SCANTK_RUST_HC=0 keeps the Java
  hc for tests. shim.c builds with the Makefile's -Werror flags (_POSIX_C_SOURCE); CI installs
  libdeflate-dev. Regression through the plain launcher identical; BGZF level measured (rust-hc.md); the
  walkthrough now names the Rust hc (walkthrough_chr22_v5).
- 2027-01-01 (cont.): CI run locally on rust-hc (submodule cloned from the local main checkout; merged
  linux-build-fixes, which CI's Linux build needs). Pass: make all, scantk _test, crev, preset, hc_sites,
  pack_read_span; e2e's single-sample GVCF part identical to GATK with the Rust hc. Fail: libscantk-check
  (dbinom 6 of 25 bit-identical on O2 x86; 25 of 25 on CI's macOS: expected values from a Mac, pre-existing);
  e2e's joint VCF part (ERC NONE, several -I; CREV input needs --disable-sequence-dictionary-validation),
  units.sh and per_contig_random.sh (--max-reads-per-alignment-start): options the Rust hc refuses. The Rust
  hc also writes BGZF to a plain .vcf name. ~/scan2.sh now puts scantk-rusthc/bin first on PATH (was
  scantk-ireads, which is the main branch); the walkthrough uses plain `scantk hc`.
- 2027-01-01 (cont.): per Joe: joint calling not ported (e2e's joint passes on the Java hc); the Rust hc
  gained --max-reads-per-alignment-start, GATK's sequence dictionary check (and its off switch), crev:
  input, and plain-text output for names without .gz. Local CI passes except libscantk-check: on Linux its
  expected dbinom values differ because r-scan2 computes its Gauss-Hermite nodes at load time
  (fastGHQuad::gaussHermiteData(128), LAPACK eigen), and Linux's nodes differ from the Mac-made table in
  c/rough/gh128.h in the last bits; with Linux's nodes the check matches r-scan2 on Linux 25 of 25 (asked
  Joe how to resolve). The Java trace line is now printed only when the JVM runs.
- 2027-01-01 (cont.): libscantk-check: per-platform expected values (Joe). Joe keeps fixed Gauss-Hermite
  nodes (gh128.h) for scantk and does not want r-scan2 changed. The Linux x86_64 values are r-scan2's own
  compute_pvs_and_betas_r() on O2 with its ghd swapped for gh128.h's nodes in the R session (no package
  change): 25 of 25 equal to scantk's. Regenerate: in R, unlockBinding("ghd", ns <- asNamespace("scantk"));
  assign("ghd", list(x = <gh128_x>, w = <gh128_w>), envir = ns); then scantk:::compute_pvs_and_betas_r()
  on the check's five sites, printed with sprintf("%a"), column by column. Other platforms print their
  values and fail. Consequence: on Linux, scantk's mutation-model p-values can differ from r-scan2's (and
  classic SCAN2's) in the last bits, because those compute their nodes at load time.
- 2027-01-01 (cont.): progress display for the Rust hc (per-thread bars on a terminal; per-unit lines
  otherwise, units without an active region only counted; Joe's message was cut off after "blocks with no
  non-ref evidence", read as "are not listed"). bin/scantk's own messages are tagged and colored on a
  terminal: [scantk trace], [scantk preset: NAME], [scantk hc] (NO_COLOR turns color off). The Rust hc no
  longer needs the jar or GATK to be found (those checks moved to the JVM path). crev make / pack's
  summary line gives the kept percentage and what was dropped.

## 2027-01-02: CI fixes; preset hook follows PATH

- GitHub Linux e2e (gvcf_scantk, gvcf_crev): Illegal instruction in the Rust hc. GKL's PairWiseSW.h `inline`
  functions (smithWatermanBackTrack, getCIGAR) were weak symbols in both the AVX2 and AVX-512 kernel objects; the
  linker kept the AVX-512 copy, so the AVX2 kernel (runners without AVX-512) hit AVX-512 code. Now `static inline`.
  O2 has AVX-512, so it never showed here. objdump: zmm only in the *_avx512 functions now. make e2e identical.
- PR 14 (hc-threads) never had linux-build-fixes (grow8 -Werror), the bcftools CI install or the per-platform
  libscantk-check values: merged / cherry-picked into hc-threads, then hc-threads merged into rust-hc (tree unchanged).
- Joe's walkthrough hc failed with GATK's "-@ is not a recognized option": the ~/.bashrc preset hook pinned the
  scantk-ireads (main) launcher. Joe: "make scantk preset look up scantk at call time". The hook now runs
  `command scantk`; the init line falls back to the scantk on PATH. tests/preset covers both.
- Joe: defaults are expected, only preset overrides are printed; the `[scantk hc] defaults added` line is removed (--trace still shows the full command). `[scantk trace]` is bright magenta (dim was unreadable on black).
- Joe: "the forced.vcf.gz file seems like something that could be computed at pack time" (it is: bulk/CHROM.forced.vcf.gz);
  the per-cell temp file was only an extracted copy + bcftools concat (2-4 CPU s). The Rust hc now reads the
  members in place, --alleles repeatable with the union in Rust (docs/notes/rust-hc.md, "--bulk forced sites read in place").
- I reads become standard (docs/notes/ireads-plan.md, Joe's decisions): `scantk hcpileup` = Rust hc + pack's pass
  (scheme I: only the hc's I reads, with XI/XE) in one binary (stage A; pack.c linked into scantk-hc-rs, pack_main
  called in-process). collate: panel samples read their I reads; other panel reads only with an explicit READS; run
  samples' I reads refused (stage D). --bulk without -L now takes the chromosomes from the bulk's forced members
  (a bulk packed over part of a chromosome still needs -L).
- GKL is no longer copied into the tree (Joe: link to their repository, keep changes as diffs): git submodule
  third_party/gkl at tag 0.9.1 (e4b33e5, the version GATK 4.7.0.0 uses); the Makefile copies its pairhmm,
  smithwaterman and common sources to build/gkl and applies patches/gkl/*.patch (one: PairWiseSW.h static
  inline). c/gkl_pairhmm and c/gkl_sw keep only scantk's entry points. Every other copied file was byte-identical
  to 0.9.1. 10 Mb hc (4643_neuron1, --bulk): GVCF and I reads identical to the vendored build, 68.2 CPU s both.
  Checked first: GKL ships no C library (JNI-only exports, no package); fgkl (Fulcrum's Rust rewrite) is not
  GKL-exact in float mode, noted for the macOS work.

- hcpileup stage B (docs/notes/ireads-plan.md, "B as built"): pack's GVCF scan runs on the hc's lines as they
  are written (c/tools/pack_scan.c), and the hc writes one GVCF per contig that pack hard-links as the member
  (no rewrite, re-index or re-check). The planned single CRAM decode was dropped for now: the second decode is
  only ~3.5 of pack's ~16 CPU s per 10 Mb. 10 Mb: 83.8 -> 74.6 CPU s. Whole chr22 (-@ 4): 297.2 -> 280.5 CPU s,
  RSS 977 -> 992 MB; an allocator-arena guess for the extra RSS was wrong (MALLOC_ARENA_MAX=2: same RSS, +69 CPU s).
  Two contigs of the Lodato WGS CRAMs: cell and bulk CREVs equal hc + pack. The manifest says gvcfs_from instead
  of naming temporary files; hcpileup passes --java-options to the bulk's GenotypeGVCFs. tests/hc/hcpileup.sh
  covers two contigs with a bulk, SCANTK_PK_CHECK=1 and SCANTK_PK=0. Left for later: writing the GVCFs straight
  into the CREV (~0.5 CPU s per chr22 copy; needs a streaming zip member API).
- Feature requests added (Joe): GVCF writing through htslib once Java is gone; remove the Java-exactness bridges
  (jacobian_delta.bin and the like) when exactness is dropped.
- hcpileup writes a cell's GVCFs straight into the CREV (Joe: one file for users). Streamed zip members
  (crev_zip_begin/stream/end), an in-process "crevout:" htslib scheme for the hc's BGZF and index writers,
  pack appending to the same CREV (crev_build's append; GVCF members read in place through crev: URLs with
  ##idx##). If pack fails, OUT.crev.partial keeps the hc's GVCF members and I reads in one file; if the hc fails,
  nothing is left. --is-bulk keeps file GVCFs until GenotypeGVCFs leaves Java. Output identical to stage B.
- The second CRAM pass: the decode is threaded, the pass's main loop is not (about 1.5 s wall per 10 Mb at any
  -@, about 7.5 min per genome). Next: split the pass by region across threads (Joe agreed).
- CREV format 3 (Joe: reads and evidence per contig). Decisions made while Joe was away (2027-01-02):
  - every CREV that pack makes is format 3, whatever the scheme (not only hcpileup's): one layout for pack's
    output; `crev make` stays format 2 (single reads.cram), since it is a test tool for K/W CREVs.
  - a contig of the pass without reads still gets reads/CONTIG.cram (header only) and evidence/CONTIG.tsv.gz
    (header only), so readers can count on a member per contig.
  - `scantk crev url FILE.crev [CONTIG]`: CONTIG is required for format 3, ignored for format 2.
  - collate keeps reading format 2; tests/collate/check_targeted.sh now needs the sites on one contig.
  - format_version is still not checked by any reader (they look for the members).
- GenotypeGVCFs in Rust (stage C; docs/notes/genotype-gvcfs.md). `scantk-hc-rs genotype-gvcfs` ports GATK
  4.7.0.0 GenotypeGVCFs for one sample's HaplotypeCaller GVCF with default settings, reusing the hc's
  calculate_genotypes, ExcessHet and VCF formatting; new: the merger's single-record path, FS (commons-math
  hypergeometric via SaddlePointExpansion), SOR, QD with GATK's seeded java.util.Random jitter, MQ from
  RAW_MQandDP. Records identical to GATK on five bulk GVCFs (chr22 x3, chr1 x2; 793,955 records, with
  multiallelic, "*" and jittered-QD sites). Bulk_NA12878 chr22: GATK 233.5 CPU s / 1.1 GB, Rust 14.2 CPU s / 14 MB.
  Decisions made while Joe was away (2027-01-02):
  - exact port of the path scantk uses; anything else (several samples, other symbolic alleles, MIN_DP,
    multi-valued numeric INFO) is refused with an error instead of guessed.
  - hcpileup --is-bulk genotypes in-process between the hc and pack's pass (up to -@ contigs at once), reading
    the GVCF members in place, so a bulk now goes straight into the CREV like a cell: the file-GVCF special
    case is gone. Not overlapped with pack's pass (a whole genome is about 15 CPU min over -@ threads);
    revisit with the single pass.
  - scantk-tools pack --is-bulk (libexec/scantk-bulk-genotype) uses the Rust genotyper when
    build/scantk-hc-rs exists; SCANTK_BULK_GENOTYPER=gatk keeps GATK + bcftools for comparisons (a test switch;
    builds without the Rust hc, e.g. macOS, still use GATK).
  - the forced members keep GATK's number formatting (bcftools reprinted them, e.g. 0.5 for 0.500): same sites
    and alleles; only hc --bulk reads them, for the alleles.
  - the genotyped header: the GVCF's lines (less GVCFBlock) with GenotypeGVCFs' definitions and a
    scantkCommandLine line; not byte-identical to GATK's header (records are).
  - the manifest's bulk block names the genotyper.
  - hcpileup's --java-options is accepted and unused (nothing in hcpileup runs a JVM any more).
- Java left in the normal workflow after this: collate's reassembly (scantk combine, ScantkCombine.java, about
  3,200 lines, with the crev: file system provider it reads through). The Java hc stays as a dev tool. Porting
  combine is the next Java-removal step; it needs a plan with Joe first (it carries the s-preset assembly and
  pruning rules, where the over-pruning-at-scale question is still open).
- The bulk's genotyping moved into the hc's writer (Joe chose "option 2", 2027-01-02): workers set aside the
  non-reference lines, the writer genotypes them in order and writes bulk/CHROM.genotyped.vcf.gz and
  .forced.vcf.gz (with indexes) into the CREV when the contig's GVCF member closes. Replaces the in-process
  step between the hc and pack (and its temporary files) from earlier the same day. About 1.3 CPU s per chr22
  on the writer. Whole chr22 4643_liver: records identical to GATK's; indexes equal tabix's.
- Single pass for hcpileup (Joe, 2027-01-02: "start the work on the single pass"). Decisions made while Joe was away:
  - Read ownership is fixed in advance, not tied to the GVCF cuts: unit k counts (reads, drops, depth) the reads
    starting in [its core start, the next unit's core start); the contig's first unit from its query start. Each
    unit's query already returns all of them (the traversal passes the next core start before it cuts), and a
    drain after the traversal makes sure. Pileups are per position: a unit piles up the positions of its own GVCF
    lines from every read its query returned, keeping MAPQ-60 reads only until its output has passed them
    (pk_unit_floor lets go of reads before the first line).
  - Partial contigs (-L): the padded span (10 kb each side) reaches past the hc's query; the writer reads those
    two edges itself (counts and depth only). One -L interval per contig in hcpileup (as pack's gap rule).
  - I reads keep the input's order (pack wrote them in file order): each read carries its place among the reads
    at its start in the query it came from (exact when it starts inside that query); sorted by start, place.
  - The writer writes each contig's depth, evidence and I-read CRAM into the CREV when the contig's GVCF member is
    closed. Members opened while another is streamed (the depth track during the GVCF, the indexes) are held in
    memory by crevout and added after (the depth of chr1 compressed is tens of MB). Evidence rows are written as
    their positions become final (a later position adds rows only at its anchor - 1). Indexes (.tbi, .crai, .gzi)
    are built as the files are written.
  - pack_main still writes the manifest and the small members (crev_build's external-reads mode), so the manifest
    is the same code. SCANTK_HCPILEUP_TWO_PASS=1 (test switch) keeps the second pass for comparisons; SCANTK_PK=0
    implies it.
  - Test data: every member byte-identical to hc + pack (tests/hc/hcpileup.sh, single unit).


## 2027-01-02: stage E, pack retired as a user command

- `scantk pack` is gone from bin/scantk: it now stops with a message pointing to `scantk hcpileup`.
  `build/scantk-tools pack` stays as the test tool (tests/hc/*.sh call it directly).
- `scantk hc` stays, listed in `scantk help` as a development tool. `scantk hcpileup` is listed first.
- The manifest object `"pack"` is renamed `"pileup"`. collate reads `"pileup"`, else `"pack"`, so CREVs made
  before today still work. `"whole_chromosomes"` is renamed `"contigs"` (true: the GVCFs cover each contig whole).
  - The evidence entry now says `"members": "evidence/CONTIG.tsv.gz"`. The old `"member": "evidence.tsv.gz"`
    was stale: the tables are per contig in both modes.
- `made_by` is `scantk hcpileup`, or `scantk-tools pack` for the test tool. Messages from the pileup pass
  inside hcpileup start with `scantk hcpileup:`, not `scantk pack:`. This also fixes a doubled
  `scantk scantk hcpileup:` prefix in the pileup-scan errors.
- The progress line printed the per-contig output name with the contig left out (`crevout:hc/.g.vcf.gz`;
  reported by Joe). It now names the contig being written (`crevout:hc/22.g.vcf.gz`). Display only: the
  members were always named correctly.
