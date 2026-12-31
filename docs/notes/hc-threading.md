# Threading `scantk hc`: options, decision and work plan

Started 2026-12-31. Status: **steps 1-4 and 6-8 done (step 6 reduced to whole chr22; step 5 deferred: the writer is not a bottleneck). Results in 7.** Decisions are Joe's; everything else is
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

**Audit, step 2 (2026-12-31).** Non-final statics in scantk's Java (hc/src) and in the GATK packages hc's
engine reaches (haplotypecaller, genotyper, annotator, pairhmm, smithwaterman, downsampling, genotyper
utils, read, variant, activityprofile, locusiterator, engine), plus the JNI C code.

Affects output (must be per-engine):
- `NativePairHMM.haplotypeCount` and `haplotypeFingerprint`: set at each PairHMM call, read by
  ScantkHC (line ~804) into the record's `SCANTK_HC_NHAP` and into the region log. Shared between
  engines, one engine would write another's count.
- `NativePairHMM.skipIdentical`: gone with the option (ad825a2).

Already per-thread (`ThreadLocal`), correct only while one engine stays on one thread; convert to the
context so option 4's work units can move between threads:
- ScantkIReads `STATE`, `EVENTS`; ScantkLowMq `STATE`; ScantkPairs `HIGH`;
  ScantkAssemblyScreen `KEEP`, `DROP`; ScantkHaplotypeReuse `RECORD`, `REPLAY`, `OBSERVE`,
  `OBSERVE_EVENTS`, `MISSES`.

Run-wide settings, set once before engines start (safe; keep, but set them from the context's
construction, not from each engine): `ScantkPairs.ON`, `ScantkPanel.SAMPLES`, `ScantkBranchPrune.EXEMPT`
(static initializer), `NativeSW.mode`, `NativePairHMM.loaded`.

Statistics only (racy `long +=`, wrong totals in the log, no effect on records): ScantkLowMq and
ScantkPairs counters, `NativeSW.calls/checked`, `ActivitySidecar.maxWindow/maxRegionReads`; already
atomic: ScantkBranchPrune counters. Move to the context and
sum at the end.

Debug only (off by default; make per-engine or document as single-engine): NativePairHMM dump state
(`dumpCall`, `dumpLastFingerprint`; `dump` is synchronized), GATK `AbstractReadThreadingGraph.counter`
(graph .dot file names), `HaplotypeCallerGenotypingDebugger`.

GATK caches, lazily grown and shared (GATK runs several engines per JVM in Spark, but these are not
all safe):
- `ReferenceConfidenceModel.indelPLCache`: unsynchronized; same values from any thread (benign race on
  contents, but unsafe publication).
- `GenotypesCache.caches`: `ensureCapacity` adds to an ArrayList unsynchronized; `extendCache` is
  synchronized but readers are not. A real race.
- `GATKVariantContextUtils.NOCALL_LISTS`: pre-filled to ploidy 2; never grows for diploid calls.
Fix without shadowing GATK: warm them on the main thread before engines start (ploidy 2, GenotypesCache
to `MAX_CACHE_SIZE`); thread start orders the writes before every engine's reads.

Not a problem: GATK's PairHMM timing statics (`doProfiling`, `pairHMMComputeTime`; NativePairHMM
extends LoglessPairHMM, so it may add to them) are log statistics only; `ReadConstants`,
`VariantFilterLibrary` are never reassigned. Native C: `pairhmm.c` has no globals; `sw.c` has one
`_Thread_local` buffer (fine for one call per thread at a time).

Test: N engines in one process, sequential, then concurrent, byte-identical to one engine.

**Step 2 progress.**
- 02bea43: `ScantkEngineContext` (package ...haplotypecaller), attached by ScantkHC to every genotyping
  engine of each Branch's HaplotypeCallerEngine. First member: the region's haplotype count and
  fingerprint, recorded by the shadowed genotyping engine from the read likelihoods it receives. This
  also fixed a bug: the count was a NativePairHMM static, and NativePairHMM is installed only where GATK
  picks its Java PairHMM (Apple silicon); on x86 GATK keeps its AVX PairHMM, so `SCANTK_HC_NHAP` was 0 on
  every Linux run. Now the per-record values equal those scantk's PairHMM gives (checked on the e2e
  slice with GATK forced to LOGLESS_CACHING, old vs new build, and new build AVX vs Java PairHMM).
- Found on the way (Linux x86): GATK's AVX PairHMM is the OpenMP one, 4 threads per engine by default
  (`--native-pair-hmm-threads`). With N engines that is up to 4N threads: threaded hc must set it to 1
  per engine (and CPU-time comparisons must note it). And combine's `--skip-identical-haplotypes`
  (collate's default preset) works only inside NativePairHMM, so on Linux it is silently not applied:
  O2 collate runs score every pair (more exact, slower than intended). Joe: removed (ad825a2).
- Every ThreadLocal is gone (none left in hc/src). On the context now: assembly screen and haplotype
  reuse (d87b94b); I reads; ScantkLowMq's region state and ScantkPairs' per-record best alleles. The
  shadowed genotyping engine passes its `scantk` to the hooks; ScantkHC passes `b.ctx`, ScantkCombine
  `ctx(e)`. A null context means the hook is off.
- Statistics counters (ScantkLowMq, ScantkPairs, NativeSW) are `LongAdder`s, ActivitySidecar's maxima
  `LongAccumulator`s: one run-wide total, correct under threads, simpler than per-context sums.
- `ScantkEngineContext.attach` warms GATK's two caches (GenotypesCache for ploidy 1, 2 and the engine's
  ploidy, to MAX_CACHE_SIZE; the indel PL cache for the engine's ploidy) on the thread that builds the
  engine.
- Checks (runs/hc_threads/ireads, ctx3): e2e, per-contig-random, pack, collate, refine, hc-sites and
  pack_read_span pass; hc with `--i-reads-output` (4643_neuron1 with bulk, 22:24-26 Mb): I-read BAM and
  GVCF identical to main's build; hc `--count-pairs-once` (22:24-25 Mb): GVCF and the pair counts in
  the log identical; collate at the three pack_span regions with random downsampling: sites and every
  sample identical to main.
- The "N engines in one process, then concurrent" test is folded into step 4: it is the same check, run
  by the real scheduler, and a separate harness would be code built only for a test (6.8).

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

**As built (2026-12-31, `--unit-size`, test option for now).** Simpler than the plan above: the
units need no overlap zone, no buffering and no exchange of boundaries, because each unit can find
both of its cuts alone.
- A cut is an active region whose previous region is inactive and ends at the base before it (an
  inactive-to-active flip). With the boundary rules in 4, such starts depend only on activity values
  (no history), so any two traversals whose activity values agree there have the same flip starts and
  the same regions from them on.
- A traversal's activity values are exact from 151 bases past where it starts (band-pass reach 50,
  read padding 100), and past the reach of reads that start before its first padded base (their
  downsampling bucket may be incomplete; tracked per unit as the largest end of such reads).
- Unit k+1 (core start s) starts its traversal 1 kb before s. Its start cut is the first flip start
  at or after s that is 151 bases into its interval and past that reach; it skips (does not call)
  every region before. Unit k computes the same position from unit k+1's parameters (the reads
  involved are in both streams), stops calling there, and records the region boundaries for 2 kb more.
- The run checks every handover: unit k's end cut equals unit k+1's start cut, and the region
  boundaries in the 2 kb after it are the same; otherwise it stops with an error.
- No common start in a long inactive stretch (N gaps, zero coverage) costs nothing: unit k simply
  runs on to the next flip start; unit k+1 skips to the same place.
- Units of a contig run one after another for now; each is independent, so the thread pool can run
  them in any order and the writer only concatenates their regions in unit order.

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

**Step 1 result (2026-12-31, commit 4dca968).** Runs: `runs/hc_threads/ref` (`run_mode.sh MODE SET`),
22:20-30 Mb, every cell with `--bulk`, `-Xmx3g`, one GC thread. Sets: Gonzalez-Pena (bulk NA12878, PTA C2,
MDA C1) and Lodato 4643 chr22 CRAMs (liver bulk, neuron1, neuron2); `_ds3` = first cell with
`--max-reads-per-alignment-start 3` (forced downsampling).
- `random` mode equals the unchanged i-reads build (`old`) in every GVCF record, all 8 outputs; headers
  differ only in command lines. The test switch reproduces the old behavior.
- `nonrandom` vs `random`, GVCF lines differing / variant sites changed (alleles; alleles+GT):
  Gonzalez-Pena bulk, MDA C1, PTA C2: 0 (the cap of 50 never fires at this depth); PTA C2 ds3: 577,084 /
  497 of 20,491. Lodato bulk 59, neuron1 43, neuron2 37 lines, 0 variant sites, 0 GTs (the cap fires on
  a few deep stacks; only reference-block values move); neuron1 ds3: 84,497 lines, 27 sites, 53 with GT.
- Cost unchanged: CPU s within run-to-run noise (PTA C2 727 / 720 / 738 nonrandom / random / old; Lodato
  neuron1 577 / 571 / 593); peak RSS 1.3-1.5 GB in every hc run.
`hg38_downsample` was not run; the ds3 runs serve as the forced-downsampling set.

**Step 3 result, units and cuts on one thread (2026-12-31).** `--unit-size N` and the test option
`--unit-random-cuts SEED` (unit lengths 1 to 2N). Every run identical to the unsplit run in every
GVCF record (SCANTK_HC_NHAP aside where the step 1 references predate the NHAP fix) and, where written,
the I-read BAM; every handover check passed:
- runs/hc_threads/units, 4643_neuron1 with bulk, 22:24-26 Mb, with I reads: 500 kb units (4), random
  100 kb (19), 20 kb (99), 5 kb (391); across the 100 kb N gap at 22:20.51 Mb (20 kb, 100 kb units);
  three intervals 100 bp and 100 kb apart (45 units).
- Against the step 1 references, 22:20-30 Mb: PTA C2 random 200 kb (44 units), PTA C2 ds3 random
  100 kb (100), MDA C1 1 Mb (10), Lodato neuron1 ds3 random 50 kb (211), neuron2 random 300 kb (37).
- tests/hc/units.sh (in `make e2e`): the bundled PTA slice with `--max-reads-per-alignment-start 2`,
  units of 3 kb, 1-3 kb, 1-1000 bp, and two intervals.
- Cost on one thread (2 Mb, same node): 106 CPU s unsplit; 110 with 500 kb or 100 kb units, 114 with
  20 kb, 131 with 5 kb (each unit re-traverses 1 kb plus 2 kb of boundaries, and skipped regions are
  not called). Peak RSS unchanged (1.3 GB).

**Step 4, first measurements (2026-12-31, compute-p-17-180, PTA C2 22:20-30 Mb, -Xmx8g).** `--threads N`:
workers with their own engines and sources run units; workers encode their records to VCF text
(ScantkRawVcf writes the bytes and tabix entries as VCFWriter.add would); the calling thread writes
units in order. Default units: span / (16 N), 50 kb to 1 Mb; at most 4N units in flight. GVCF records
identical to the step 1 reference at 1, 4, 8 and 16 threads (and ds3 at 16 threads); tabix queries work.

| Run | Wall s | CPU s | Peak RSS |
|---|---|---|---|
| 1 thread, GKL AVX PairHMM with 4 OpenMP threads (default) | 220 | 487 | 2.2 GB |
| 1 thread, `--native-pair-hmm-threads 1` (true one-core baseline) | 264 | 297 | 2.2 GB |
| 4 threads (GKL AVX, OpenMP set to 1) | 159 | 653 | 4.3 GB |
| 8 threads | 88 | 656 | 7.1 GB |
| 16 threads | 55 | 707 | 9.2 GB |

**Fix (commit 8b5c501): flush-to-zero.** GKL's initNative turns FTZ on only on the thread that
builds the engine (the main thread); MXCSR is per thread, so workers (and GKL's own OpenMP threads)
computed denormals at full cost. `--threads` now copies the calling thread's FTZ state to each
worker. Same region, -Xmx8g, node load average about 40 (another user):

| Threads | Wall s | CPU s | Peak RSS | Output |
|---|---|---|---|---|
| 1 core (`--native-pair-hmm-threads 1`) | 264 | 297 | 2.2 GB | reference |
| 4 | 76 | 308 | 7.9 GB | identical |
| 8 | 53 | 330 | 9.0 GB | identical |
| 16 | 43 | 381 | 9.1 GB | identical |
| 16, ds3, random 50 kb units | 44 | 356 | 9.1 GB | identical (197 units) |

scantk hc now always runs GKL's PairHMM on one OpenMP thread (GATK's default of 4 used more than
one core for a one-thread run, and its OpenMP threads lack FTZ): the default one-thread run is now
298 CPU s / 260 s wall (was 487 / 220), identical output.

With -Xmx3g: 4 threads 316 CPU s / 82 s; 16 threads lost time to GC (75 s) and the ds3 run ran out
of heap. The analysis below of the slow case is kept for the record.

**GC at many threads.** With `-XX:ParallelGCThreads=1`, 16-32 threads spent much of the run in GC
pauses (MDA C1 at 32 threads: 23 s of pauses in a 42 s run), and 3 of 5 runs at 32 threads died:
GKL's native code (inflater, deflater, Smith-Waterman) holds JNI critical sections, so JDK 17's G1
put off collections ("Retried waiting for GCLocker too often") and threw OutOfMemoryError with free
heap. bin/scantk now defaults to one parallel GC thread per 4 worker threads and
`-XX:GCLockerRetryAllocationCount=1000` (`--java-options` still wins). PTA C2, -Xmx8g, 8 GC threads:

| Threads | Wall s | CPU s | Speedup |
|---|---|---|---|
| 1 | 248 | 296 | 1.0 |
| 2 | 130 | 311 | 1.9 |
| 4 | 69 | 315 | 3.6 |
| 8 | 39 | 335 | 6.3 |
| 16 | 24.5 | 375 | 10.1 |
| 32 | 21.6 | 475 | 11.5 |

16 / 32 threads on the other references (wall s; 1 thread): MDA C1 17.5 / 19.5 (134), neuron1
19.3 / 18.7 (175), neuron1 ds3 19.5 / 19.7 (170), neuron2 22.7 / 24.5 (188). All identical.

Why 32 threads gains little on 10 Mb: per-thread CPU (/proc, PTA at 32 threads) puts the main
(writer) thread at 3.2 CPU s, so output compression is not the limit; workers use 11-13 s each,
GC threads 3.8 s each plus 11 s for each concurrent marker, and JIT about 40 s. During the threaded
phase the 32 cores are full (workers + GC + JIT), with a ramp at the start and a tail at the end
(200 units of 50 kb, about 6 per worker). CPU per unit of work also rises with all cores busy
(296 -> 475 CPU s). jstack: no worker blocked or waiting on a lock in 384 samples.

**Whole chr22 (Lodato 4643_neuron1, --bulk 4643_liver; step 6 reduced, 2026-12-31).** Single thread
652 s wall. Wall s by heap: 4 threads 232 / 217 / 205 (2 / 4 / 8 GB); 8 threads OOM / 141 / 134;
16 threads OOM / OOM / 102 / 95 (16 GB); 32 threads OOM / OOM / 106 / 93. All finished runs identical
(51,304,566 records). The first 16.05 Mb of chr22 are N: no cut can be placed there, so one worker
takes the whole stretch (about 50 s) while the rest fill the in-flight limit. Without it
(22:16050001-51304566): 32 threads 37.8 s (16 GB) / 50.9 s (8 GB), 16 threads 51.8 s. The effect is
limited to runs whose first unit is a long N stretch (acrocentric chromosomes run alone).

Without the N stretch, single thread 590 s; all three threaded runs identical (35,254,566 records):
32 threads 15.6x (16 GB heap; 11.6x with 8 GB), 16 threads 11.4x.

Read-free bases cost about 3 us each (one thread, 10 Mb of N, `--bulk`: 31 s wall, 43 CPU s). JFR shares:
scantk's MAPQ 1 pass rebuilding every reference record to add AD_MMQ1/DP_MMQ1 (ScantkLowMq.addRef)
~20%; GATK activity ~17%; dbSNP tabix lookups ~15%; reference-confidence model and record building
~15-20%; interval iteration ~5%; scantk random-state snapshots ~4%; VCF encoding and BGZF <1%. On
chr22 that floor is ~105 s of 590 s; the scantk share is 2-3% of a real run. Left for the one-output
MMQ1 change and the Rust hc.

Default heap (bin/scantk, hc only, if --java-options gives no -Xmx): max(3 GB, 1 GB + 0.5 GB per
thread). Memory also grows with sequencing depth, so unusually deep CRAMs (some Lodato cells) may
need more; a stopgap until the Rust hc.

- First version held units as VariantContexts: 16 threads ran out of an 8 GB heap (wrong: partial GVCF).
- The speedup is poor because GKL's AVX PairHMM slows down when several Java threads call it in one
  JVM. PairHMM compute time ("Total compute time in PairHMM") is 60 s at one thread but about 405 s
  summed over 4 threads; the rest of hc scales. jstack: 55 of 80 worker samples were in
  IntelPairHmm.computeLikelihoodsNative. Ruled out: OpenMP (the non-OpenMP AVX_LOGLESS_CACHING
  gives 660 CPU s at 4 threads vs 294 at 1), malloc arenas (GLIBC_TUNABLES: no change), GC (~10 s).
- An earlier note here blamed node load, from a control of four one-thread processes; that control
  was wrong (each process still ran 4 OpenMP PairHMM threads). Withdrawn.
- scantk's own native PairHMM (`--pair-hmm-implementation LOGLESS_CACHING`, scalar C, no shared
  state) scales: 563 CPU s / 523 s wall at 1 thread, 578 CPU s / 142 s wall at 4, identical
  output between them (PairHMM 324 s vs 337 s summed). But it is about 5x slower than GKL AVX at one
  thread, and its numerics differ from the AVX reference (e.g. 22:21451910 QUAL 7.19 record).
- Peak RSS follows the heap limit (the JVM fills the heap before collecting); the memory per thread
  still needs a measurement with smaller heaps (step 6).

Measurements recorded for option 4: memory per engine, the serial share (activity, decoding), how
decoding cost grows with threads, overlap extension frequency.

**Step 7 (2026-12-31).** Test suites on the hc-threads build: `bin/scantk _test`, crev, preset, e2e
(pack, collate, refine), per-contig-random, hc-sites, pack_read_span, units: all PASS (`libscantk-check`
fails as always on Linux: x86 libm, <=4 ULP). Real data (`runs/hc_threads/step7`): 4643_neuron1 packed from
the 1-thread and the 32-thread whole-chr22 GVCFs (same bulk CREV), collate on 22:20.0-20.3, 25.0-25.3 and
29.7-30.0 Mb: sites and both samples identical (438, 693, 555 lines).

**Step 8 (2026-12-31).** `scantk hc -@ N` = `--threads N` (bin/scantk). The walkthrough runs one
`hc -@ 4` per sample (no 5 Mb hc pieces; collate keeps its two regions); README usage and the presets
note updated. Check: `hc -@ 4 --bulk` on 22:24-26 Mb identical to `-@ 1`. No scantk Snakemake pipeline
exists yet (to-do); it should run hc once per sample with `-@` and use the chunk list for collate.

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
