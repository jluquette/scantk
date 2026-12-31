# Threading `scantk hc`: options, decision and work plan

Started 2026-12-31. Status: **plan agreed, work not started.** Decisions are Joe's; everything else is
Claude's proposal or finding. GATK facts below were read from the GATK 4.7.0.0 source
(`scan2/src/gatk-4.7.0.0-source`, downloaded 2026-12-31) unless marked otherwise. Short entries go in
`hc-dev-log.md`; this document is the full record for this step.

## 1. Why

Running `scantk hc` over many regions in parallel works, but it is very inconvenient for users (Joe,
2026-12-31). Today the pipeline and the walkthrough split each cell into the canonical 10 Mb pieces
(`scan2/tools/chunks/hs37d5.10mb.txt`), run one single-threaded job per piece, then join the GVCFs and
deduplicate the I-read BAMs. The goal: one `scantk hc -@ N` command per cell that uses N cores itself.

Scale (hc-dev-log, 2026-12-19): a PTA cell at ~32x costs about 57 CPU-s per Mb, so ~4 CPU-h for chr1
and ~40-46 CPU-h for a whole genome. Peak RSS per hc process 0.65-1.4 GB; heap after GC 125-179 MB.

Where hc's CPU goes (JFR, B1 profiles, 2026-12-18, 2.5 Mb of chr22): assembly 38-46%; locus
iteration/pileups 10-15%; "callRegion: other" 11-15%; annotations 6-7%; activity 4-5%; read
realignment 2-4%; PairHMM 1.6-2.4% (native). In collate profiles, CRAM/htsjdk decoding was 32% of
main-thread time, so decoding matters too.

History: on 2026-12-19 Joe approved threads in hc following GATK Spark's strict mode (P4), then dropped
them the same day when hc was reduced to writing the GVCF (users could split the genome themselves). The
`--per-contig-random-state` option (default true) survives from that work.

## 2. The discussion (2026-12-31)

**Joe's goal.** Multi-threaded hc; explore methods and give pros and cons.

**Does collate depend on hc?** Yes, twice:
1. Inputs: collate reads each cell's GVCF and I-reads (stored in its CREV by `scantk pack`).
2. Code: collate's joint reassembly runs `scantk combine` (ScantkCombine), in the same jar as ScantkHC.
   It shares the native PairHMM and Smith-Waterman, RandomState, and scantk's shadowed GATK classes
   (HaplotypeCallerGenotypingEngine, ScantkIReads, ScantkLowMq, ScantkPairs, ScantkPanel, the assembler
   changes). combine already runs several GATK engines in one process, one after another, swapping
   GATK's global random state per engine.

So any change made to thread hc must leave combine's output identical (checked with the collate tests).
Threading hc's output itself changes collate's inputs only where hc's output changes (section 5).

**Which option fits combine/collate best?** Option 4. combine's work already comes as given regions
(indel intervals and rescoring sites, no activity pass in its default intervals mode), so threading
combine means a pool of region workers, per-worker engines, an ordered writer and order-independent
random draws: option 4's parts. Option 2's unique part (a pool over large pieces) has no counterpart in
combine. Both options need the same foundation (engines safe to run concurrently in one process).

**How likely is identical output?** Option 2+5: likely, because nothing in the computation changes; the
risks are unknown shared state and non-reentrant native code, which byte comparisons across thread
counts catch quickly. Option 4: identical to *today* is impossible where downsampling draws; identical
across thread counts and splits is achievable but needs care (exact region boundaries from chunked
activity; scantk changes that may carry state between regions). Strong test: with downsampling off,
option 4 must equal today's whole-chromosome output byte for byte.

**Does option 4 read the input twice?** In GATK's strict design, yes: (1) activity per position in
parallel chunks, (2) one ordered pass over the activity values per contig to set region boundaries
(cheap: numbers only, no reads), (3) reads fetched again per region. Joe's point: decoding is not cheap,
especially for 1000s of CRAMs or panel CREVs. For hc (one CRAM) it can be avoided by keeping each
chunk's decoded reads until its regions are processed. For combine, regions are given (no activity
pass), but parallel region workers would break combine's one-forward-stream-per-sample reading, so
threading combine needs per-input decoder threads feeding region workers (the main open question there).

**Decision (Joe, 2026-12-31): options 2+5 first, then option 4.** Build 2+5 as the first half of option 4,
not as a separate design (section 6).

**Decision (Joe, 2026-12-31): do not mimic edge effects.** Threaded output must not reproduce the
artifacts of independent pieces (region and reference-block breaks at piece edges, a solo piece's random
state). Joe understands this breaks exact agreement with today's chunked output.

## 3. The options

### Option 1: the wrapper runs the 10 Mb pieces as separate processes (not pursued)
`scantk hc -@ N` starts N JVMs on the canonical pieces and joins their outputs.
- Pros: about a day of work; GATK untouched; output identical to today's chunked runs.
- Cons: N JVMs (10-20 GB at 16 threads, against the 1-2 GB Sentieon target); JIT warm-up per process;
  temporary files or pipes for piece outputs (Joe dislikes temp dirs); keeps edge effects; a run of one
  10 Mb region gets one thread.

**Joe is not interested in option 1.**

### Option 2: the pieces as threads in one JVM (chosen, first)
One JVM runs N engines, each on one piece; one writer emits finished pieces in genome order.
- Pros: shared reference, JIT and heap (Claude's guess: 2-4 GB in total at 16 threads, unmeasured;
  well inside Joe's budget of 2-4 GB per thread, see 6.7); good balance over
  ~300 pieces genome-wide; 2-4 days; most parts reused by option 4.
- Cons: needs the concurrency audit (GATK and scantk global state, native code reentrancy); as first
  proposed it kept the 10 Mb edge effects. Section 6 removes them (overlapping pieces, stitched where
  the engines agree), which Joe's no-mimic decision requires.

### Option 3: whole chromosomes as threads (not pursued)
One engine per chromosome. Output identical to today's whole-chromosome runs, no edges.
- Pros: little work on top of option 2's machinery.
- Cons: the slowest chromosome bounds wall time (chr1 ~8% of the genome: ~4 h for PTA regardless of
  threads, at most ~12x); no help for one-chromosome runs.

**Joe is not interested in option 3.**

### Option 4: threads within a chromosome, GATK Spark "strict" style (chosen, second)
Activity per position in parallel chunks; one ordered pass per contig sets region boundaries; a pool of
workers processes regions; a reorder buffer writes in genome order.
- Pros: output independent of thread count and split, no edges; scales on one chromosome or a 10 Mb
  region; the parts carry over to threading combine.
- Cons: the most work (P4 was estimated at 10-14 h on 2026-12-19; hc has grown since: I-reads, MAPQ 1,
  assembly screen, branch pruning); own traversal loop instead of GATK's; every stateful writer fed in
  order; random draws must not depend on processing order; reads decoded twice unless cached.

GATK's own description (FindAssemblyRegionsSpark): strict mode "should be identical to the walker
version"; step 5 notes the second downsampling "will only be consistent with the downsampling done in
step 1 when https://github.com/broadinstitute/gatk/issues/5437 is in".

### Option 5: threads for input and output (chosen, with option 2)
Decoding, output compression and similar work on helper threads; calling unchanged.
- Pros: output bytes unchanged; hours of work; stacks on any option.
- Cons: modest alone (estimate 1.2-1.5x). With option 2 each engine already decodes its own piece, so
  the main value is parallel BGZF compression in the single writer (which could otherwise bottleneck at
  16-32 threads) and read-ahead decoding per engine.

### Ruled out
- Threads inside assembly (for example k-mer sizes in parallel): at most ~1.3x, invasive.
- GATK's HaplotypeCallerSpark: beta, output differs from HaplotypeCaller, none of scantk's changes,
  pulls in Spark.

## 4. GATK facts that shape the design (read from the 4.7.0.0 source, 2026-12-31)

**Random draws on hc's path.** GATK has two process-wide generators (`Utils.getRandomGenerator()`,
`Utils.getRandomDataGenerator()`). On hc's GVCF path only one use is reached:
- `ReservoirDownsampler.submit` (via `PositionalDownsampler`, applied to the read stream when
  `--max-reads-per-alignment-start` > 0, default 50 in AssemblyRegionArgumentCollection).
- Not reached: `QualByDepth`'s jitter (HaplotypeCallerEngine removes QualByDepth in reference-confidence
  mode); `LevelingDownsampler` (only through LocusIteratorByState downsampling, which
  AssemblyRegionIterator creates with `DownsamplingMethod.NONE`); allele-biased contamination
  downsampling (contamination fraction defaults to 0).
- combine also emits genotyped records, where QualByDepth may be active: check when threading combine.

**GATK's non-random downsampling mode.** `ReservoirDownsampler` has a non-random replacement mode: the
slot is `abs(read name hash) % readsSeen` instead of a random draw. `AssemblyRegionWalker` enables it
through `nonRandomDownsamplingMode()` (false by default; `RampedHaplotypeCaller` overrides it to true).
The choice then depends only on the reads at that alignment start, in input order: no dependence on
earlier draws, threads or splits. This replaces the position-seeded draws planned in 2026-12-19's P4.

**Activity and region boundaries** (`ActivityProfile`, `BandPassActivityProfile`, defaults from
AssemblyRegionArgumentCollection): band-pass filter of at most 50 bp each side (sigma 17), probability
propagation distance 50, active threshold 0.002, region size 50-300 bp, read padding 100 bp. Regions
alternate active and inactive; each is cut at 300 bp or where activity flips (an over-long active region
is cut at the lowest local minimum of activity). Consequences:
- Inactive stretches are chopped into 300 bp regions counted from where the previous region ended, so
  boundaries inside an inactive stretch depend on history.
- Every active region starts exactly at the first active position after an inactive one. Two engines
  that see the same activity values agree on every region from the first such start they share.
- Activity at a position depends on the pileup there and the filter's reach (about 50 bp each side);
  the region's reads come from 100 bp of padding.

## 5. What "correct" means from now on

Reference output: a **single-threaded, unsplit hc run over the same interval, with non-random
downsampling**. Every threaded run over that interval (option 2 now, option 4 later) must be
byte-identical to it for every thread count and every piece size: GVCF, I-reads, MAPQ 1 outputs,
tables, CREV members. Both runs share the interval's ends, so only internal cuts are tested.

Development and tests use small intervals (the standard 10 Mb test region, 1-2 Mb for quick checks,
small slices for unit tests), with pieces small enough to force several cuts (for example 100-500 kb
pieces in a 2 Mb interval). Whole chromosomes and genomes are only for timing and memory (step 6).
For users the same rule means: a threaded whole-chromosome or whole-genome run equals a
single-threaded run of the same chromosomes.

Changes against today's outputs (accepted, Joe 2026-12-31):
- Against today's 10 Mb chunked runs: no breaks at the old piece edges (regions, reference blocks,
  I-read duplicates across edges).
- Against today's whole-chromosome runs: reads chosen by the read-name hash where downsampling triggers
  (rare under SCAN2's settings; the `hg38_downsample` set forces it).
- `--per-contig-random-state` and RandomState swapping become unnecessary for hc's downsampling. Keep
  them only where tests need exact GATK comparisons (no user switch for incoherent behavior).

Downstream: re-run the collate/refine comparisons against classic SCAN2 once, after switching.

## 6. Plan for options 2+5, shaped for option 4

### 6.1 Engines safe to run concurrently
One explicit per-engine context object holds all mutable state, passed to each engine (no scattered
ThreadLocal patches). ScantkHC already groups each engine's state in an inner class (engine, writer,
read filter, random state, region iterator, activity evaluator, region log) because it runs a second
engine for MAPQ 1 reads: extend that.

Global mutable state found so far (2026-12-31, first look), to move into the context:
- ScantkLowMq: static counters (`regions, lowReads, scoredReads, scoredRegions, annotatedCalls, ...`).
- ScantkPairs: static `ON` flag and counters (`calls, callMismatch, refRecords, ...`).
- ScantkIReads: static event collector (`events()`, `finish()`).
- ScantkPanel: static `SAMPLES`.
- GATK's two global random generators (made moot for hc by non-random downsampling; see 4).

Still to audit: every static mutable field reachable from HaplotypeCallerEngine and scantk's shadowed
classes (GATK 4.7.0.0 source); the native PairHMM and Smith-Waterman (JNI) for reentrancy; caches.
Test: N engines in one process, sequential, then concurrent, byte-identical to one engine.

### 6.2 Work units, overlaps and stitching (removes edge effects)
The scheduler deals in numbered work units, not "10 Mb pieces": a unit is a piece now and an assembly
region (or activity chunk) in option 4.

Each piece runs on its interval plus an overlap into each neighbor (starting value 20 kb; measure).
Between pieces k and k+1 the writer cuts at the **start of the first active region** inside the overlap,
far enough (at least filter reach + padding + 300 bp) from both engines' range ends, at which both
engines report the same region boundaries and the same activity values. By section 4 both engines then
agree on everything after that point. Left of the cut comes from engine k, right of it from engine k+1.
- The engines report region boundaries and activity in the overlap, so the cut is found and **checked at
  run time**: if the engines disagree, or no qualifying active start exists in the overlap (long
  inactive or long active stretches), extend the overlap and continue; never cut where they disagree.
- Inactive stretches: cut only at active starts at first. Whether reference-confidence records in
  inactive regions depend on region boundaries is to be checked; if not, cuts inside long inactive
  stretches are also safe.
- Piece size is then free (not tied to 10 Mb): pick it for load balance (for example 1-5 Mb), since
  output does not depend on it. Overlap cost: <1% at 20 kb per edge on 2-10 Mb pieces.
- This is option 4's problem in small: option 4 must produce identical boundaries from chunked activity.
  The agreement check written here becomes option 4's test of its chunking.

### 6.3 One ordered writer, records not files
Engines return record batches (GVCF records before reference blocking, I-read records, MAPQ 1 output,
tables) tagged with unit and position. The writer trims each unit to its stitched window and feeds a
single GATK GVCF writer, so reference blocks are built across cuts exactly as in a whole-chromosome
run. No temporary files or directories. Bounded memory: units are handed out in genome order and the
writer applies back-pressure. I-reads from the two sides of a cut are taken by region, so no QNAME
de-duplication is needed. Option 4 reuses the writer unchanged with region-sized units.

### 6.4 Random draws
Turn on GATK's non-random downsampling mode in ScantkHC (override `nonRandomDownsamplingMode()`), and
pass the same mode to the PositionalDownsamplers ScantkCombine builds itself, so hc and combine agree.
Check that no other draw is reachable (section 4) with a run that fails on any use of the global
generators.

### 6.5 Input and output threads (option 5)
- Parallel BGZF compression in the writer, blocks emitted in order; bytes must stay identical (same
  deflater and level as today; verify, do not assume).
- A decoded-read source per input: a read-ahead decoder thread handing batches of reads downstream.
  Built as a component, because option 4 extends it (keep a chunk's reads between the activity and
  region stages: decode once) and combine reuses it (one decoder per input feeding region workers).
- `--native-pair-hmm-threads` is not useful (PairHMM is ~2% and native).

### 6.6 Command line
`scantk hc -@ N` with a whole chromosome, a list of them or the whole genome; one GVCF and one set of
outputs per cell (pack gathers as today). Sub-chromosome `-L` still works but is for tests. A progress
display like refine's (to decide).

### 6.7 Memory budget (Joe, 2026-12-31)
About **2-4 GB per thread is reasonable, closer to 2 GB most desirable** (so ~32-64 GB at 16 threads at
most, ideally ~32 GB). A ceiling, not a target: the engines stay lean (today one hc process peaks at
0.65-1.4 GB RSS with 125-179 MB of heap after GC). The headroom goes where it buys CPU: read-ahead
buffers (6.5), the writer's reorder queue, and in option 4 keeping each chunk's decoded reads to avoid a
second decode. Every timing run records peak RSS and heap; `-@ N` sets the JVM heap from N
(default about 2 GB per thread, user-overridable), and the reorder queue and read caches are sized from
the heap so a run cannot exceed it.

### 6.8 What not to build
No separate JVMs, no orchestration in the bash wrapper, no temp-file piece outputs, nothing that only
serves 10 Mb pieces or reproduces their edges.

## 7. Steps and checks

1. **Reference outputs.** Add the non-random downsampling mode; record single-threaded unsplit
   outputs on the standard sets: Gonzalez-Pena chr22 (PTA C2, MDA C1, bulk), `hg38_downsample` (forced
   downsampling), a Lodato cell. Compare against today's outputs to size the downsampling change.
2. **Audit and per-engine context** (6.1). N engines in one process, then concurrently, identical.
3. **Units, overlaps, stitching, ordered writer** (6.2, 6.3), still on one thread: any piece size
   (including random cut points) byte-identical to the reference; the run-time agreement check enforced.
4. **Thread pool.** 1, 2, 8, 16, 32 threads, repeated runs, identical; the forced-downsampling set.
5. **I/O threads** (6.5): identical bytes; CPU and wall at 1-32 threads.
6. **Whole genome, one Lodato WGS cell:** CPU seconds, wall, peak RSS, heap; against the 10 Mb chunked
   runs (differences only at old edges and downsampled stacks).
7. **combine/collate regression:** standard collate tests identical (shared code changed in step 2).
8. **Pipeline and docs:** pipeline and walkthrough use `hc -@ N` per cell (no 10 Mb hc chunks; collate
   keeps its region jobs); update FRICTION/walkthrough, dev log, memory notes (hc-10mb-chunks).

Measurements recorded for option 4: memory per engine, the serial share (activity, decoding), how
decoding cost grows with threads, overlap extension frequency.

## 8. Later: option 4 on this base
- Units become activity chunks and assembly regions inside a piece; the stitch check becomes the test
  that chunked activity reproduces whole-contig boundaries.
- Decode once: a chunk's reads stay in memory until its regions are processed.
- Threading combine: region workers over its given intervals, per-input decoder threads; QualByDepth
  jitter in combine's genotyped output must become order-independent.

## 9. Open questions and unverified assumptions
- Memory at 16-32 threads: the budget is ~2 GB per thread, at most 4 (6.7); the actual use is unmeasured.
- Native code reentrancy (NativePairHMM, NativeSW) not yet checked.
- Whether inactive-region reference-confidence records depend on region boundaries (6.2).
- Overlap size and how often it must be extended (N runs, centromeres and other long gaps).
- Speed-up of the writer and BGZF compression at 32 threads.
- Whether `hc`'s other outputs (activity sidecar, region log, debug options) stay supported threaded or
  become single-thread test tools.
