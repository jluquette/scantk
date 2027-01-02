# Rust scantk hc

Plan (agreed 2026-12-31; plan doc, Rust tab, "Scoped proposal"):

1. Stage 1: Rust driver and packed read store (htslib); read filters, downsampling and activity in
   Rust; the whole inactive-region path (pileups, reference confidence, MMQ1) in Rust. Active regions
   go to GATK's assembly, PairHMM and genotyping in a JVM embedded through the JNI invocation API.
2. Stage 2: assembly in Rust. Stage 3: read likelihoods. Stage 4: genotyping; the JVM is gone.

Stage 1 targets: CPU at most 70% of the Java hc at 1 thread; peak RSS at most 1 GB at 1 thread and
4 GB at 32; at most 15% extra CPU at 32 threads.

## P1: embedded-JVM prototype (2026-12-31)

`build/scantk-hc-rs` (rust/hc, c/hc/shim.c, RegionServer.java). Rust threads read units with htslib,
encode each record as BAM bytes, and pass a unit's records in one JNI call to `RegionServer.region`,
which decodes them with htsjdk's BAMRecordCodec. With `--compare`, Java also reads the unit with an
htsjdk SamReader on the same CRAM and compares every record's SAM text.

- The JVM starts in 0.15 s from Rust; several Rust threads call into it at once
  (AttachCurrentThreadAsDaemon) without trouble.
- Identity: all 6,317,388 records of 4643_neuron1 chr22 (514 units of 100 kb, 16 threads) equal
  htsjdk's, tags and order included. One fix was needed: htslib pads read names with NULs
  (`l_extranul`), which the encoder must drop.
- Cost, 10 Mb of 4643_neuron1 (22:20-30 Mb, 1,897,546 records, 1.0 GB of BAM bytes):

  | threads | wall s | CPU s | htslib read s | JNI + decode s | peak RSS MB |
  |---|---|---|---|---|---|
  | 1 | 6.0 | 6.5 | 5.1 | 0.9 | 660 |
  | 4 | 1.6 | 6.8 | 5.3 | 1.1 | 736 |
  | 16 | 0.6 | 8.8 | 5.7 | 2.8 | 1374 |
  | 32 | 0.4 | 10.8 | 6.5 | 4.9 | 1914 |

  The handoff costs about 0.5 µs per record at 1 thread. In stage 1 only active-region reads cross,
  so it is a small part of a run that takes about 300 CPU s for the same 10 Mb (PTA C2) in Java.
  The rise at 16-32 threads is JVM-side (GC of the decoded records, 1 GC thread per 4 workers).
  RSS at 1 thread is mostly the JVM's baseline; the 1 GB target at 1 thread leaves little room for
  the Java side, so the JVM's own share must be watched in stage 1.

## Stage 1 in pieces (decided 2026-12-31, Joe away; each piece must leave the GVCF identical)

- A. Java stays the driver; `scantk-hc-rs java ...` is a java launcher whose JVM has native reads.
  With SCANTK_RUST_READS=1 (bin/scantk; tests only) every hc worker reads through htslib
  (RustReads, a ReadsDataSource: GATK's shard sets the unit's padded intervals and iterates; htslib's
  multi-region iterator gives each read once, as htsjdk's query does).
- B. Rust runs HaplotypeCaller's standard read filters (bam.rs) and GATK's non-random positional
  downsampling (downsample.rs) for each branch (MAPQ >= call MMQ; MAPQ 1 to call MMQ - 1), on the
  same reads, alongside Java ("shadow mode"). Java checks each branch's stream after its own filters
  and downsampler against Rust's kept reads, in order, and stops at the first difference. Chosen over
  rewiring Java's per-branch pipelines, which would be thrown away in C/D.
- C. Activity in Rust, checked the same way against Java's activity profile.
- D. Inactive-region records (reference confidence, AD_MMQ1/DP_MMQ1, dbSNP IDs) in Rust, checked
  against Java's lines; then Java's copies of B-D are switched off and only active regions cross.

Results:
- A (2026-12-31), 22:20-30 Mb, all identical: PTA C2 1 and 16 threads; 4643_neuron1 ds3, 8 threads,
  50 kb random cuts; MDA C1, 1 Mb units. 1 thread: 308 vs 304 user CPU s (Java reading), peak RSS
  1.53 vs 1.69 GB (Java still builds every read).
- B (2026-12-31): 1,657,489 branch reads checked on 4643_neuron1 ds3 (8 threads, random cuts), all equal;
  PTA C2 1 thread, MDA C1 1 Mb units: identical GVCFs. 16 threads side by side: 698 (Rust reads) vs
  711 (Java reads) CPU s.
- C (2026-12-31): activity.rs. Details that GATK's isActive hides: the likelihoods pass through a
  Genotype's integer PLs before the posterior (GenotypeBuilder.PL(double[]), PL / -10 back);
  LocusIteratorByState drops bases inside the adaptor (ReadUtils.isBaseInsideAdaptor, fragments
  <= 100 bp); GATK's tables and priors come from the JVM. 4 runs, 22:20-30 Mb (PTA C2, MDA C1,
  4643_neuron1 ds3 with random cuts, 4643_neuron2): about 41.7 M positions compared, all equal bit for
  bit except 44 within 1e-12 (Java's Math.pow/log10 vs Rust's); GVCFs identical. Forced-allele
  positions (--bulk) are not compared: GATK returns 1 there before reading; Rust does not know the
  forced alleles yet.
- D (2026-12-31): refconf.rs. Rust takes an inactive region's reads (the query indices Java's region
  holds, so region assembly stays out of this check) and the lower-MAPQ reads, and redoes
  referenceModelForNoVariation: finalizeRegion (hard-clip soft clips, low-quality tails (<= min base
  quality - 1), adaptor, padded region; CigarBuilder's reordering and end-deletion removal;
  ReadCoordinateComparator sort; overlapping mates' qualities: equal bases min(q, 20), conflicting 0),
  filterNonPassingReads, then per position AD, DP, SNP GLs capped by hom-ref, indel-informative reads
  (GATK's per-read cache, filled at the first position a read is asked about, and the stop at 40 that
  leaves later reads' caches empty), worst-GQ choice, PL, GQ; the lower-MAPQ reads the same way at the
  scoring threshold for AD_MMQ1/DP_MMQ1. GATK's indel PL vectors and Nucleotide.intersect come from the
  JVM. Reference records carry no dbSNP IDs, so there is nothing to do for dbSNP. Java compares every
  reference record of every inactive region (AD, DP, GQ, PL, AD_MMQ1, DP_MMQ1) and stops at the first
  difference. Same 4 runs as C: 148,908 inactive regions, 34.2 M reference records, all equal on the
  first try; GVCFs identical.
- E1 (2026-12-31): regions.rs, Rust's own assembly regions: every position of the shard's intervals
  (covered or not), isActive from activity.rs (forced-allele spans from Java's feature query: 1.0),
  BandPassActivityProfile (kernel from the JVM; GATK spreads a HIGH_QUALITY_SOFT_CLIPS state to +-n
  copies but band-passes every copy around the original position, which Rust repeats),
  popReadyAssemblyRegions (forced conversion at interval breaks, best cut site), padding trimmed to
  the contig, and the region's reads = the branch's kept reads overlapping the padded span in branch
  order (what AssemblyRegionIterator's read cache yields, since a region is released only after the
  locus iterator passes its padded end). The reference comes from htslib's faidx (upper case, IUPAC
  to N, as CachingIndexedFastaSequenceFile). Java compares each GATK region with Rust's: same 4 runs,
  219,052 regions equal (span, activity, padded span, reads), GVCFs identical.
- Profile of the Java hc (1 Mb of PTA C2, 1 thread, JFR samples): active regions about 70% of sampled
  CPU (PairHMM 34%, assembly 27%, annotation 4%); what stage 1 moves to Rust about 27% (inactive
  reference model 13%, region pileups 5%, isActive 5%, MMQ1 reference records 3%, read decoding 2%).
  So stage 1 alone is near the "70% of Java's CPU" target at best; assembly and PairHMM (stages 2-3)
  are where most of the CPU is.
- E2 lean mode (2026-12-31; SCANTK_RUST_LEAN=1 with SCANTK_RUST_READS=1, tests only): Rust pulls the
  reads itself, runs the branches' filters and downsampling, builds the regions and computes every
  inactive region's records; Java's read pipelines, AssemblyRegionIterator, isActive and reference
  model are not used. Java (LeanRegions) gets each region from Rust: active regions with their reads
  and lower-MAPQ reads (BAM bytes, decoded as in piece A) for callRegion and ScantkLowMq; inactive
  regions as 10 ints per position, from which it builds the records as GATK and ScantkLowMq.addRef do.
  Unit cuts (--threads) need the reach of early reads (ScantkHC.Unit), which Rust tracks over the raw
  reads. Five runs of 22:20-30 Mb (the four above and PTA C2 at 1 thread): GVCFs identical.
  CPU and memory, PTA C2 22:20-30 Mb, 1 thread (run side by side): Java hc 307 user CPU s, 1.73 GB
  peak RSS; lean 254 s (83%), 2.01 GB. Not yet at the targets (70%, 1 GB): Rust keeps every read of
  the query in its store, and the Java heap is still sized for the Java hc.
  With threads (4 runs at once on the node), lean vs E1 (Java path with Rust checks): PTA t4 605 vs
  675, MDA t4 194 vs 241, 4643_neuron1 ds3 t8 253 vs 325, 4643_neuron2 t4 328 vs 399 CPU s.
- Store compaction (2026-12-31, lean mode only): the read store, its offsets and the branches' kept
  lists are indexed by absolute position (store.rs), and before each region Rust drops what no
  consumer can still need: the region makers' activity pileups and read windows (Java keeps its own
  copies of the reads it was given). Offsets are now 64-bit (the u32 offsets would have overflowed
  past 4 GB of reads in one query). PTA C2 22:20-30 Mb, 1 thread: identical GVCF; store peak 5 MB
  (was the whole query, about 1.8 GB); peak RSS 2.00 -> 1.41 GB at -Xmx3g.
- Rust stage timers (SCANTK_RS_TIMES=1 prints them at close), same run: pull (htslib + filters +
  downsampling) 2.4 s, regions (pileups + isActive + region cuts) 5.8 s, inactive reference model
  12.9 s (finalize 6.2, model 5.2, read loading the rest); handoff of active reads 0.05 s. Rust is
  about 21 of the run's 240-260 CPU s; the rest is Java's active-region work (JFR, lean, 1 Mb: 85% of
  Java samples in callRegion; HashMap/Kmer graph building, MannWhitneyU rank sums, tandem repeat
  search), so the stage 1 CPU target (70% of Java) is out of reach until stages 2-3, as predicted.
- Java heap in lean mode (same run, 1 thread, user CPU s / peak RSS; all GVCFs identical):

  | JVM options | CPU s | peak RSS |
  |---|---|---|
  | -Xmx3g (G1) | 262 | 1.41 GB |
  | -Xmx1g (G1) | 263 | 0.95 GB |
  | -Xmx768m (G1) | 261 | 1.13 GB |
  | -Xmx1g -XX:+UseSerialGC | 240 | 1.18 GB |
  | -Xmx768m -XX:+UseSerialGC | 238 | 1.12 GB |
  | -Xmx512m -XX:+UseSerialGC | 237 | 0.83 GB |
  | Java hc, -Xmx3g (G1) | 300 | 1.77 GB |
  | Java hc, -Xmx3g -XX:+UseSerialGC | 279 | 1.43 GB |

  At one thread the serial collector saves about 8% CPU (G1's concurrent work) in both modes. Lean
  with -Xmx512m and the serial collector meets the 1 GB target at one thread: 237 s is 79% of the
  Java hc as run by default (85% of the Java hc with the serial collector).
- Thread scaling, correction: the earlier lean runs at 4-8 threads (2.4x the CPU of one thread) ran
  without scantk's native library, which this worktree had not built (make build/libscantkhc.so; on
  O2 without -Werror). Without it the workers do not get flush-to-zero and GKL's PairHMM costs about
  7x (hc-threading.md, FTZ fix): PairHMM 410 s summed at 4 threads vs 54 s at 1. ScantkHC now warns
  when the library is missing at more than one thread. Rerun with the library: below.
- Thread scaling with the library (PTA C2 22:20-30 Mb; t4/t8 runs side by side, t32 alone; all
  identical to the reference GVCF; user CPU s, peak RSS, wall s):

  | run | CPU s | peak RSS | wall s |
  |---|---|---|---|
  | lean t1, -Xmx3g | 262 | 1.41 GB | 227 |
  | lean t4, -Xmx2g | 255 | 2.56 GB | 62 |
  | lean t8, -Xmx2g | 291 | 2.78 GB | 35 |
  | lean t32, -Xmx3g | 410 | 4.57 GB | 23 |
  | Java t1, -Xmx3g | 300 | 1.77 GB | 261 |
  | Java t4, -Xmx3g | 309 | 3.56 GB | 80 |
  | Java t32, -Xmx8g | 474 | 9.28 GB | 23 |

  Lean is 82-87% of Java's CPU at every thread count. Both rise about 1.6x from 1 to 32 threads; the
  node is a 96-core Xeon 8468 shared with other users (clock 0.8-3.8 GHz), so part of the rise is the
  clock dropping with all 32 of our cores busy, which CPU seconds cannot separate (no perf on O2).
  At 32 threads 10 Mb is only 200 units, about 6 per worker, so the tail also costs.
- Whole chr22 (Lodato 4643_neuron1 with --bulk 4643_liver.crev; lean; both identical to the Java hc's
  GVCF, 51,304,566 records): 1 thread -Xmx2g serial GC 506 CPU s, 1.81 GB peak RSS (Java hc: 686 s,
  1.93 GB; 74%); 32 threads -Xmx16g 815 CPU s, 20.4 GB, 79 s wall (Java hc at 32 threads, -Xmx16g:
  1539 s, 18 GB). A first try at 32 threads with -Xmx3g ran out of Java heap (the Java hc needs a
  large heap there too), so the 4 GB at 32 threads target is not met on a whole chromosome; the Java
  side holds each worker's active region (reads, haplotypes, likelihoods) and some regions near the
  centromere are large.

## Stage 2: assembly in Rust (2026-12-31, Joe away)

rust/hc/src/asm ports ReadThreadingAssembler.runLocalAssembly for HaplotypeCaller's default path
(sequence graphs, GATK 4.7.0.0): graph.rs (jgrapht's DirectedSpecifics semantics: insertion-ordered
vertices and edges, per-vertex edge lists, no multi-edges), rt.rs (ReadThreadingGraph: non-unique
k-mers, threading per sample with MultiSampleEdge's pruning counts, LowWeightChainPruner, dangling
head/tail recovery with its Smith-Waterman, seq graph conversion), seq.rs (SeqGraph.simplifyGraph:
zip linear chains, merge diamonds/tails, split/merge common suffixes, to a fixed point), kbest.rs
(GraphBasedKBestHaplotypeFinder: cycle removal, the Java PriorityQueue's exact sift order, scores from
the JVM's Math.log10 table), sw.rs (CigarUtils.calculateCigar and its left-alignment; the aligner is
GKL 0.9.1's AVX-512/AVX2 kernel (git submodule third_party/gkl, entry points in c/gkl_sw), which GATK's SmithWatermanIntelAligner calls;
a scalar port of SmithWatermanJavaAligner remains for machines without AVX2), mod.rs (kmer sizes,
the up-to-6 larger-k retries, findBestPaths' LinkedHashSet of haplotypes and its handling of the
reference haplotype). Not ported (Rust declines and Java assembles): adaptive pruning, more than one
pruning sample, junction trees (linked de Bruijn graphs), error correction of reads.

- Interface: RustReads.nAsmInit (settings, once) and nAsm (one region: reference haplotype; reads after
  hardClipSoftClippedBases as bases, qualities, lengths, sample ids). -Dscantk.rustAsm=check repeats
  every region's assembly in Rust and compares the haplotype lists (bases, reference flag, cigar, score
  bit for bit, kmer size, order); -Dscantk.rustAsm=use takes Rust's haplotypes (AssemblyResultSet as
  findBestPaths leaves it: replaceAllHaplotypes in Rust's order, the reference haplotype object where
  it was). Both need scantk-hc-rs; tests only for now.
- Check (22:20-30 Mb, 4 threads each): PTA C2 18,744 regions, MDA C2 13,920, 4643_neuron1 14,776, all
  identical (282,644 haplotypes), on the first run of the port.
- Cost: with a scalar Smith-Waterman the port was slower than GATK's assembly (SW 8.2 of 11.7 s per
  2 Mb: 1.7 G matrix cells). GKL's kernel, an FxHash-style hasher and reused k-mer sets bring it to 3.6 s
  (SW 0.9, graph building 1.3, seq graphs 0.5). Use mode, 22:20-30 Mb, 1 thread, -Xmx512m serial GC,
  six runs side by side, all GVCFs identical (PTA also to the Java hc's):

  | set | lean CPU s | lean + Rust assembly CPU s |
  |---|---|---|
  | PTA C2 | 238.2 | 204.4 (-14%) |
  | MDA C2 | 192.1 | 177.2 (-8%) |
  | 4643_neuron1 | 158.2 | 136.1 (-14%) |

  PTA C2 at 204 s is 68-73% of the Java hc (279-300 s), about the stage 1 CPU target.
- Profile of use mode (JFR, 2 Mb PTA C2, 1 thread): native samples: GKL PairHMM 45%, Rust assembly 28%,
  Rust region making 22%. Java samples: MannWhitneyU's exact permutation test (RankSum annotations)
  12%, active-region pileups for the reference model (LocusIteratorByState) 11%, the PCR indel error
  model's tandem repeat search 10%, PairHMM's Java side 9%.

## Java heap at 32 threads (2026-12-31)

- Class histograms (-Dscantk.histoEvery=SECONDS, from inside the JVM: jcmd cannot attach to the embedded
  JVM) of whole chr22 at 32 threads showed 4.8 GB of live heap from the start: 1.84 M VariantContexts =
  57,551 forced bulk sites x 32 workers. A unit's intervals run to the contig's end (units stop at the
  next unit's cut), so lean mode's forced-span query (rustShard) decoded every --alleles record from the
  unit to the end of chr22 and the worker's FeatureCache kept them through the unit, since every later
  region query fell inside the cached span. Fix: the passing records' (start, end) are read once into
  shared int arrays and rustShard takes the records overlapping each interval from them, in file order.
  Identical GVCF; live heap at start 0.75 GB (0.5 GB of it 32 copies of dbSNP's tabix index, 19 MB per
  worker); -Xmx6g suffices (no full GCs): 795 CPU s, 59 s wall (was 950 s with GC thrashing at -Xmx8g).
- What remains is the high-depth stretch near 22:17.3 Mb: in-flight active regions (read bytes and
  int arrays) need about 4-5 GB of heap at 32 threads. At -Xmx4g the run died there; the failure then
  showed as a segfault in rs_reach (a worker calling into a closed Rust source while the run was
  failing), which hid the Java error. Fixed (1af8c53): workers are awaited before sources close.
  (Superseded: see "Memory at 32 threads, round 2"; the live heap was dbSNP index copies and held output,
  not in-flight regions.)

## Annotation cost (2026-12-31; Joe asked whether unused annotations are now worth dropping)

Downstream use: classic SCAN2's table step (scwga-pipeline/scripts/totab.sh) keeps only ID, MQ and
MQRankSum from INFO (plus GT, AD), and r-scan2 reads neither mq nor mqrs; scantk collate reads none of
HaplotypeCaller's INFO annotations. Cost, PTA C2 22:20-30 Mb, use mode, 1 thread, side by side:
all annotations 204.3 CPU s; -AX BaseQualityRankSumTest -AX ReadPosRankSumTest 204.3; also
-AX MappingQualityRankSumTest 188.4 (-7.8%). Nearly all of it was MQRankSum: MAPQs tie at 60 and both
groups are under 10 reads, so GATK's MannWhitneyU runs its exact test, enumerating every permutation.
The shadowed MannWhitneyU counts the same permutations with a subset-sum table (same integers, same
p-value bits; -Dscantk.mwuCheck=true compares with GATK's enumeration on every call: no difference on
PTA C2 or 4643_neuron1 10 Mb): 191.3 CPU s (-6.4%) with every annotation kept, peak RSS 0.88 -> 0.65 GB
(GATK cached the permutation lists forever). What the rank sums still cost is about 1.4%, so dropping
annotations is not worth an output change now. The change is in the shared jar, so the Java hc and
combine paths get it too.
- PCR indel error model: the per-base tandem repeat search (ReadLikelihoodCalculationEngine.findTandemRepeatUnits,
  about 10% of Java samples) is shadowed with the same comparisons minus argument checks, prefix copies
  and per-call arrays (ScantkStr; -Dscantk.strCheck=true compares with GATK's code on every call: no
  difference on PTA C2 or MDA C2 10 Mb). PTA C2 use mode: 191.3 -> 187.3 CPU s; GVCFs identical. Then
  per read: runs of b[j] == b[j + L] for L = 1..8 give every repeat count in O(1) (same check passes;
  JFR share 10.8 -> 7.6% of Java samples; end-to-end CPU within run-to-run noise).

## Active-region reference confidence in Rust (2026-12-31; an early stage 4 piece)

Reordered ahead of stage 3: PairHMM is already native (GKL), and GATK's reference model inside active
regions (calculateRefConfidence: the variant window's realigned reads, the flanks' and no-variation
regions' finalized reads) looked like ~20% of Java samples (LocusIteratorByState pileups plus the
per-base model). The shadowed ReferenceConfidenceModel hands the reads it would pile up (its
readLikelihoods' reads, sorted with ReadCoordinateComparator as getPileupsOverReference does) to the
Rust model the lean inactive path already uses (refconf.rs ref_confidence; new FFI rs_refconf_given,
reads packed as 6 ints + cigar + bases + quals) and builds the records as makeReferenceConfidenceVariantContext
does, keeping the variant calls at their start positions. -Dscantk.rustRefConf=check|use (ScantkRefConf;
lean mode only, diploid, no priors).
- Check, 22:20-30 Mb, 1 thread: PTA C2 1,734,203 / MDA C2 1,363,409 / 4643_neuron1 1,235,322 reference
  records, all equal to GATK's; every GVCF identical.
- CPU, base vs use side by side (rustAsm=use both): PTA 188.4 -> 185.6, MDA 159.7 -> 160.0, Lodato
  128.4 -> 127.0 CPU s. Rust's side costs 2.3-3.3 s per 10 Mb. The gain is within noise: the JFR share
  overstated it (Java samples are a minority of CPU), and the flanks' trimming and ScantkLowMq's own
  lower-MAPQ pileups stay in Java. Kept (off by default) because stage 4 needs it anyway.
- Where PTA C2's 10 Mb use-mode CPU goes now (~188 s): PairHMM 54.6 s (GKL, 29%); Rust assembly 29.9 s
  (graph build 10.4 of it, haplotype cigars/SW 10.3); Rust lean path 21.6 s (reference model 13.1:
  finalize 6.2, model 5.3; regions 6.0; pull 2.5); the rest is Java (genotyping, read preparation for
  PairHMM, ScantkLowMq, dbSNP, GVCF writing) and ~20 s of JIT compiler threads (a fixed cost that whole-
  chromosome runs amortize). Against the stage 1 target (<= 70% of Java hc's 279 s): ~67%.

## Memory at 32 threads, round 2 (2026-12-31)

Whole chr22, lean + rustAsm=use, 32 threads, Lodato 4643_neuron1 + --bulk 4643_liver.crev; every GVCF
identical to the Java reference (51,304,566 records).
- Native memory tracking: the JVM's own non-heap memory is ~0.33 GB; the rest of RSS above the heap is
  native (Rust, htslib, GKL, glibc arenas). MALLOC_ARENA_MAX=2 saved only 0.4 GB and cost 2,900 s of
  system time: not an option.
- 1.4-1.6 GB of native memory was a test-data artifact: the chr22-extract CRAMs keep their few other-
  chromosome reads in multi-reference slices, and for those htslib loads the whole query chromosome
  (49 MB for chr22) in every worker (an LD_PRELOAD allocation logger traced the 32 49 MB mallocs to
  cram_decode_slice -> cram_get_ref). The WGS CRAM of the same cell does not do it (RSS 8.35 vs 9.72 GB
  at -Xmx6g). Workers that reach a chromosome's first or last container of a WGS CRAM may still load it.
- The 32 parsed copies of dbSNP's tabix index (173,770 chunk pairs each; 0.65 GB of objects) were real:
  GATK wraps each index channel (cloud prefetcher), so each worker's reader parsed it again. A shadowed
  htsjdk TabixReader now parses a local file's index once and shares it read-only. Live heap at start
  0.76 -> 0.11 GB.
- Finished units waiting for a slow unit ahead of them held their encoded output uncompressed (up to
  4 x threads units of ~9 MB; ~1 GB of byte[] in the 22:17.3 Mb stretch). Workers now compress each
  chunk into whole BGZF blocks themselves (htsjdk's BlockCompressedOutputStream with the writer's
  defaults; ScantkRawVcf.addBlocks writes the blocks and indexes each record at its virtual offset in the
  file), so waiting output is ~10x smaller and compression no longer runs on the single writer thread.
  Output is the same records in different BGZF blocks (blocks end at chunk ends: +0.15% file size); tabix
  queries return the same lines; -Dscantk.hc.workerBgzf=false restores writer-side compression.
- Peak live heap through the high-depth stretch is now ~0.84 GB (was 4-5 GB).

| run (32 threads) | -Xmx | CPU s | RSS GB | wall s |
|---|---|---|---|---|
| before (fix6g) | 6g | 786 | 9.69 | 58.6 |
| both changes | 4g | 572 | 6.49 | 49.8 |
| both changes | 2g | 587 | 5.37 | 52.5 |
| both changes | 1500m | 599 | 4.87 | 51.6 |
| both changes, WGS CRAM | 2g | 602 | 4.01 | 58.1 |

CPU at 32 threads is now 572-600 s against 506 s at 1 thread (+13-18%; target <= 15%), mostly from
less GC. RSS meets the <= 4 GB target with the WGS CRAM at -Xmx2g. The launcher's default heap for
--threads N (1 GB + 0.5 GB per thread) is unchanged: it also serves the Java path, and whole genomes
may have deeper stretches than chr22; -Xmx2g suffices for lean chr22 at 32 threads.

## Stage 3, piece A: read likelihoods in Rust (2026-12-31, Joe away)

Before stage 3, where PTA C2's 10 Mb use-mode CPU went (197 s with -XX:+CITime): JIT compilation 21.8 s
(a per-JVM cost), GC 0.6 s, PairHMM 60.4 s, Rust assembly 30.6 s, Rust lean path 21.4 s, so roughly
55 s of Java work (genotyping and annotations, read preparation, ScantkLowMq pileups, trimming, dbSNP).
PairHMM's own cost cannot shrink without changing its arithmetic (GKL's AVX-512 kernel defines the
numbers), so stage 3 removes the Java around it.
- c/gkl_pairhmm: sk_gkl_pairhmm.cc over GKL 0.9.1's PairHMM sources (git submodule third_party/gkl, unpatched), doing what
  IntelPairHmm.cc does (float first, double below MIN_ACCEPTED). Built with GKL's flags; the entry file
  (no AVX flags) links first, as IntelPairHmm.cc does in GKL's library, so the tables come from the
  same non-FMA code. The calling Java worker thread's MXCSR (FTZ) applies, as for GKL.
- rust/hc/src/lik.rs: modifyReadQualities (BI/BD or 45, the PCR indel model over ScantkStr's
  run-length repeat counts, MAPQ cap, minimum qualities), the constant GCP, GKL testcases read-major.
- Shadowed PairHMMLikelihoodCalculationEngine: -Dscantk.rustLik=check|use (ScantkRustLik). Rust fills
  the sample matrix and the HMM quality attributes; normalization and the poorly-modeled filter stay
  in Java.
- Check, 22:20-30 Mb: PTA C2 6,552,982, MDA C2 6,101,828, 4643_neuron1 1,768,567 likelihoods, all equal
  to GATK's bit for bit (and the HMM qualities); every GVCF identical.
- CPU side by side (rustAsm=use, rustRefConf=use in both): PTA 191.5 -> 182.8 (-4.5%), Lodato
  128.4 -> 123.7 (-3.6%).

## Stage 3, piece B: active-region finalizeRegion in Rust (2026-12-31, Joe away)

GATK's finalizeRegion (AssemblyBasedCallerUtils: hard-clip soft clips, low-quality ends, adaptor, the
padded region; sort; overlapping-mate quality fix) was 17% of Java samples, mostly ReadClipper. Rust
already did the same steps for inactive regions (refconf.rs finalize), so lean mode now does them for
active regions too:
- rs_lean_final (source.rs): finalize without the MAPQ/length filter (the engine's
  filterNonPassingReads runs later), then each read BAM-encoded from its original record with the new
  position, CIGAR, bases (the original's 4-bit codes from WRead.qoff, the left clip) and qualities;
  every tag kept as is except BI/BD, cut to the clipped bases as ClippingOp does. A record with only one
  of BI/BD returns -1 and Java finalizes (GATK would add the missing one); never seen.
- Java (ScantkRustFinalize, -Dscantk.rustFinalize=check|use): use clears the region's reads, adds
  Rust's and sets region.setFinalized(true), so GATK's finalizeRegion returns at once. Off with
  ScantkPairs (it copies the raw reads) and when Rust's list is empty but the raw list is not
  (callRegion's region.size() == 0 test would differ); javaFallback counts those (0 so far).
- Rust does not build GATK's second, "hard-clipped pileup" read list (trackHardclippedReads=true in
  assembleReads): only pileup detection reads it, and that is off. This halves the clipping work.
- Check, 22:20-30 Mb: every finalized read (name, flags, position, CIGAR, mate, bases, qualities, all
  tags) equal to GATK's: PTA C2 18,744 regions / 1,395,069 reads, MDA C2 13,920 / 1,056,275, 4643_neuron1
  14,776 / 912,112. Every GVCF identical.
- Also: the Rust clipping functions now move reads instead of cloning them at each step (up to four
  copies of name, CIGAR, bases and qualities per read). Rust finalize for inactive regions 6.06 -> 3.96 s
  (PTA), the active-region handoff 2.87 -> 2.07 s. Output identical.
- CPU (user+sys) with rustAsm, rustRefConf, rustLik all =use: PTA 186.2 -> 180.6 (-3.0%), Lodato
  126.4 -> 120.7 (-4.5%).
- Tried and dropped: a longer feature-query lookahead for dbSNP (the rsID lookup showed as ~7% of Java
  samples, mostly tabix queries on cache misses). 10 kb and 50 kb vs GATK's 1 kb, output identical, CPU
  unchanged within noise (PTA 180.7 / 186.5 / 181.8 s, Lodato 119.6 / 119.5 / 119.5 s). Not kept then;
  re-measured with JFR and kept at 50 kb (see the dbSNP item in the next section).

## After piece B: profiler, small exact fixes, trim in Rust (2026-12-31, Joe away)

- Native sampling profiler (no perf on O2): SCANTK_RS_PROF=FILE samples the IP of the running thread
  every ms of process CPU (SIGPROF, ITIMER_PROF; rust/hc/src/prof.rs, java mode only) plus a stack scan
  for return addresses into our binary; scripts/rs_prof.py FILE [N] [--callers REGEX] gives per-file
  and per-function counts (addr2line; LOAD segments map file offsets to addresses) and the first callers
  of e.g. malloc. Overhead not measurable. PTA C2 10 Mb (~165 k samples): GKL PairHMM float 28% + double
  3%, JIT-compiled Java 26%, libjvm (C2 compiler, GC) 8.5%, libc 8.5% (malloc/free ~6%, mostly graph
  building: add_edge, create_vertex, has_cycles, drops), GKL SW fill 4.7%, ref_confidence 3.6%, activity
  Pileup::at 2.8%, non-unique k-mers 2.1%.
- Rust release profile: codegen-units = 1, lto = "fat" (Rust never contracts or reorders float math, so
  results cannot change). Rust stages ~1.5 s less on PTA (build 10.15 -> 9.6 s, seq 3.28 -> 2.97 s);
  #[inline] on bam.rs's record accessors, which LTO still left as calls.
- Shadowed AssemblyRegion (GATK 4.7.0.0, engine package): removeAll returns at once for an empty
  collection, removes identical objects directly and asks the collection's contains() only for reads
  whose name matches a removed read (SAMRecord.equals compares names). Same result; GATK's
  ArrayList.removeAll(LinkedHashSet) hashed every region read in full (SAMRecord.hashCode: bases,
  qualities, CIGAR string, attributes), even for an empty set: ~5% of Java samples.
- Together, PTA/MDA/Lodato 10 Mb CPU 180.6 / 152.4 / 120.7 -> 175.4 / 148.8 / 118.3 s; GVCFs identical.
- AssemblyRegion.trim in Rust (-Dscantk.rustTrim=check|use, needs rustFinalize=use): Rust keeps the
  reads it finalized (and copies of their records) under a token; the shadowed trim asks a per-region
  hook, which falls back to GATK when the token is stale or the region's reads changed. Rust returns
  the output order as indices into the finalized list and BAM only for reads it clipped, so Java reuses
  its objects where GATK's hardClipToRegion returns the read itself. Check: PTA 39,987 trims / 2.67 M
  reads, MDA 35,164 / 2.25 M, Lodato 36,338 / 1.90 M equal to GATK's (0 fallbacks); GVCFs identical.
  CPU unchanged (Rust ~1.8 s vs ~2.3 s of Java trim, plus decoding the clipped reads): off by default,
  kept for stage 4, where Java no longer takes the reads.
- dbSNP: GATK's FeatureCache misses ~15% of rsID queries per Mb (354 of 2,290) with its 1 kb lookahead;
  each miss re-inflates a BGZF block and decodes every dbSNP line from the chunk start (~1 ms).
  -Dscantk.featureLookahead=N (default 50000) rebuilds the tool's FeatureManager with that lookahead
  (ScantkEngineAccess.setFeatureLookahead, first thing in onTraversalStart; worker FeatureManagers use it
  too). At 50 kb: dbSNP 99.3% hits (16 misses per Mb), forced-alleles VCF 98.8% (from 66%). JFR, PTA:
  Java samples 1,236 -> 1,072, annotateRsID 13.6% -> 7.5%, cache refills 164 -> 52; CPU 182.95 -> 180.7 s
  (within noise end to end, but the samples agree). Output identical on PTA (1 and 4 threads), MDA,
  Lodato. Peak RSS unchanged (PTA 1 thread 0.60 GB at 1 kb, 0.54 GB at 50 kb; 4 threads 1.0 GB).
- RustReads decoding: the record loops stopped at htsjdk's EOF exception (BinaryCodec builds a
  String.format message and an exception per batch: 6.2% of Java samples, self); they now stop on
  in.available() (decode(bytes, from) helper). The read iterator's INDEX transient attribute is set
  in the same loop.
- Shadowed CalledHaplotypes (GATK 4.7.0.0): the constructor's Utils.validateArg built its message
  (calls.toString() over every VariantContext and genotype) on every call: ~2.2% of Java samples. The
  message is now built only on failure.
- Together (MDA, Lodato 1 thread; PTA 4 threads): CPU 158.4 / 118.2 / 185.3 -> 147.2 / 115.7 / 184.3 s;
  GVCFs identical. The MDA step is larger than the fixes explain (node load varies ~3%).
- leanRecords (inactive-region reference records, ~10% of Java samples, mostly htsjdk validation and
  HashMaps): per-base allele lists cached per worker, genotypes attached without htsjdk's genotype
  re-validation (the alleles are the record's own). GVCFs identical; CPU PTA(4 threads) / Lodato / MDA
  184.3 / 115.7 / 147.2 -> 176.5 / 114.3 / 158.7 s: MDA's two runs differ by ±7% with nothing changed
  on its path, so treat this as within noise. Writing these lines as text from Rust was considered and
  left for stage 4: one record per position, ~1-3% of total CPU, and the encoder is shared with active
  regions.

## Stage 3, piece C: read realignment in Rust; Rust modes on by default in lean mode (2026-12-31, Joe away)

- AssemblyBasedCallerUtils (shadowed, GATK 4.7.0.0; only realignReadsToTheirBestHaplotype changed, and
  Guava's @VisibleForTesting removed) hands the per-read work of AlignmentUtils.createReadAlignedToRef
  to rust/hc/src/realign.rs (-Dscantk.rustRealign=check|use; ScantkRustRealign). Java keeps
  bestAllelesBreakingTies, the read copy and the HC tag (Haplotype.hashCode, cached per haplotype); one
  JNI call per region sends the haplotypes (bases, CIGAR, alignmentStartHapwrtRef), the reference
  haplotype and the reads. Rust: the bases between the soft clips, read -> haplotype Smith-Waterman
  (the same GKL kernel and exact-match shortcut, without the assembly timers), CigarBuilder on the SW
  CIGAR, the haplotype's consolidated padded CIGAR (+1000M), readStartOnReferenceHaplotype,
  trimCigarByBases, applyCigarToCigar, leftAlignIndels and the clip re-append, all sharing asm/sw.rs.
  applyCigarToCigar runs element runs instead of single bases (GATK's per-base loop allocates a
  CigarElement and scans EnumSets per base; CigarBuilder gives the same result for one element of
  length k as for k of length 1, including the deletion-before-insertion move and the end trimming).
- Each read comes back as realigned (start, CIGAR), original (SW offset -1) or "use GATK": clips next to
  an indel or in unusual layouts (ClippingOp clips such indels too), and every path where GATK throws,
  so GATK's own code produces the same result or exception.
- Check, 10 Mb: PTA 605,606 / MDA 519,092 / Lodato 392,554 reads equal to GATK's (start, CIGAR, HC tag),
  0 mismatches, 0 sent to GATK (--dont-use-soft-clipped-bases leaves no soft clips by then); GVCFs
  identical. PTA: Rust 1.59 s and Java wrapper 2.16 s in all, against ~3.9 s for GATK's path; ~1% of
  CPU, below the end-to-end noise (PTA 180.1, MDA 144.7, Lodato 115.8 s).
- Stage 3 (likelihoods, finalizeRegion, trim, realignment) is done, so bin/scantk now passes
  -Dscantk.rustAsm/rustRefConf/rustLik/rustFinalize/rustRealign=use whenever SCANTK_RUST_LEAN=1 (both
  switches are still for tests only). --java-options come after these, so =check or =off there wins.
  rustTrim stays off (no gain while Java decodes reads). Check with no Rust flags given: all five modes
  on, GVCFs identical on PTA/MDA/Lodato 10 Mb, 0 fallbacks; CPU 182.1 / 145.6 / 115.8 s, RSS 0.66-0.75 GB.

## Stage 4 plan (2026-12-31, Joe away; order is my call, logged)

Where Java's time goes after stage 3 (PTA C2 10 Mb, launcher defaults; native profile 158 s sampled):
JIT-compiled Java 24.4% and libjvm 8.0%, about a third of the CPU. Within Java (JFR, 1,043 samples):
genotyping 34.5% (annotations 16% of that), assembly glue around Rust 10%, decoding lean regions'
reads 9.5%, AssemblyRegion.trim 9.4%, leanRecords 7.2%, dbSNP rsID 6.6% (each FeatureCache refill
parses whole dbSNP VCF lines), ScantkLowMq.finish 6.2%, ScantkPanel.call 4.4%, reference model 4%.
No single piece dominates, so stage 4 moves the whole active-region flow after assembly, in GATK's
order, each piece checked against GATK in the running JVM before it is used:

- 4a. Haplotype event maps (EventMap.fromHaplotype: SNPs/MNPs, indels, compound events at one start).
- 4b. Region trimming: variation events + forced alleles (splitVariantContextToEvents), then
  AssemblyRegionTrimmer, AssemblyResultSet.trimTo and addGivenAlleles (haplotypes with injected alleles).
- 4c. Read selection for genotyping: read stubs, filterNonPassingReads; then Rust's trim, likelihoods and
  realignment run on Rust's own data instead of data marshalled from Java.
- 4d. Genotyping: per-start merged alleles and allele mapping, likelihood marginalization (with the
  overlap filter), genotype likelihoods, AlleleFrequencyCalculator, QUAL/GQ/PL/GT, MLEAC/MLEAF,
  <NON_REF>, physical phasing (PGT/PID/PS).
- 4e. Annotations: DP, AD, SB, RAW_MQandDP, the rank-sum tests (our exact MannWhitneyU), ExcessHet,
  DB (dbSNP through htslib's tabix, reading only position, ID and alleles), SCANTK_HC_NHAP.
- 4f. The lower-MAPQ branch (ScantkLowMq: AD_MMQ1/DP_MMQ1) and the active region's reference records.
- 4g. VCF text, BGZF and index from Rust (the leanRecords path joins here); then the JVM goes.
  Everything hc does gets ported; the JVM goes only when nothing is left. Order for the optional modes:
  --count-pairs-once (ScantkPairs) joins 4e, since it changes AD/DP and is to become the default;
  --i-reads-output comes after 4g (Rust will already know each read's best haplotype and its indels).
  ScantkPanel belongs to `scantk combine` (--panel-sample), not hc: in hc it is only a pass-through
  around calculateGenotypes (the 4.4% above is genotyping), so it moves with 4d and combine is outside
  this port. (Corrected 2027-01-01: an earlier version wrongly said these modes might stay Java-only.)

Check method throughout: Java computes GATK's value as now, Rust computes its own from the same inputs,
and any difference is printed and GATK's value used (check), or Rust's value is used (use).

### 4a: haplotype event maps (2026-12-31)

- rust/hc/src/geno.rs: EventMap.getEvents (insertions not at the contig start and resolved inside the
  haplotype, deletions with Arrays.copyOfRange's zero padding past the reference end, SNPs/MNPs within
  maxMnpDistance, BaseUtils.isRegularBase including '*'), addEvent and makeCompoundEvents, with GATK's
  errors. -Dscantk.rustEvents=check (ScantkRustGeno, hooked after buildEventMapsForHaplotypes in the
  shadowed HaplotypeCallerGenotypingEngine): PTA 70,987 haplotypes / 117,906 events, MDA 43,596 /
  56,454, Lodato 36,850 / 38,328 equal to GATK's (start, ref, alt), 0 mismatches; GVCFs identical.
  No use mode: the maps feed the later Rust pieces.
- Event construction now also does what GATK's Event constructor does: alleles upper-cased (htsjdk
  SimpleAllele) and Event.makeMinimalRepresentation (shared suffix removed). Only compound
  deletion+insertion events at one start can have a shared suffix; none of the 4a runs had one, and
  the 4b runs recheck 4a with it (0 mismatches).

### 4b: region trimming (2027-01-01)

- rust/hc/src/geno.rs:
  - variation_events: every haplotype's events plus the given (bulk forced) alleles, in a TreeSet
    ordered by HAPLOTYPE_EVENT_COMPARATOR, first event under a key kept. Pileup events (off by default)
    are not ported; the checks skip regions that have any.
  - trim_spans: AssemblyRegionTrimmer.trim (non-legacy), with TandemRepeat.getNumTandemRepeatUnits
    (findRepeatedSubstring, leading findNumberOfRepetitions, copyOf's zero padding for an empty allele).
  - trim_to: Haplotype.trim (getBasesCoveringRefInterval, trimCigarByReference, leading/trailing
    insertions dropped, CigarBuilder(false)) and AssemblyResultSet.trimTo's merging (equal bases merge;
    a reference original wins), SIZE_AND_BASE_ORDER.
  - add_given: addGivenAlleles (top 5 by reference then score, Double.compare order; an allele already
    assembled or symbolic is skipped; insertAllele; CigarUtils.calculateCigar with the INDEL overhang;
    set semantics of the haplotype set).
  - asm/sw.rs: trim_cigar_by_reference and Builder::keep (removeDeletionsAtEnds = false).
- Shadow of GATK 4.7.0.0 HaplotypeCallerEngine (verbatim, lines marked SCANTK): two check hooks in
  callRegion. Stages 4c-4g will use the same file.
- -Dscantk.rustTrim4b=check (ScantkRustGeno.checkTrim / checkHaps): after trimmer.trim, the event set and
  both spans; after addGivenAlleles, the final haplotypes (reference flag, alignment start, CIGAR, bases, in
  order) and their events. PTA/MDA/Lodato 10 Mb, 0 mismatches, GVCFs identical:

  | set | regions | events | forced alleles | no variation | tandem-repeat padding | haplotypes in / out | injected |
  |---|---|---|---|---|---|---|---|
  | PTA | 18,744 | 40,048 | 16,104 | 5,085 | 3,671 | 149,456 / 71,350 | 2,558 |
  | MDA | 13,920 | 27,218 | 15,736 | 1,343 | 3,383 | 76,501 / 46,049 | 5,790 |
  | Lodato | 14,776 | 22,938 | 17,926 | 2,308 | 3,016 | 44,871 / 37,367 | 5,388 |

  No use mode yet: 4b's output feeds 4c (read selection) and 4d, which will run on Rust's haplotypes.

### 4c: reads for genotyping (2027-01-01)

- rust/hc/src/source.rs rs_lean_geno: rs_lean_final's reads (by token) trimmed to the trimmed region's
  padded span (refconf::trim_reads, as rs_lean_trim), then callRegion's read stubs (unclipped length < 10)
  and filterNonPassingReads (unclipped length < 10, MAPQ < --mapping-quality-threshold-for-genotyping, mate
  on another contig; --keep-read-group not ported: the check skips it), split by sample through a
  read-group table (rs_set_samples, from the header and the engine's sample list). The kept reads stay in
  Source (geno) for the later pieces.
- ScantkRustFinalize.LEAN: the region this thread finalized in Rust, so engine hooks reach its reads.
- -Dscantk.rustGenoReads=check (hook after splitReadsBySample in the HaplotypeCallerEngine shadow): stubs,
  filtered reads and each sample's reads (name, raw flags, start, MAPQ, CIGAR, in order) against GATK's.
  0 mismatches, GVCFs identical: Lodato 421,880 kept / 33,912 stubs / 61 filtered, MDA 502,663 / 45,867 /
  1,527, PTA 624,283 / 47,205 / 1,965. (A first run showed 0x20 differences on mate-unmapped reads: the
  Java key used ReadUtils.getSAMFlagsForRead, which drops mate flags when the mate is unmapped; the check
  now compares raw flags.)

### 4d (i): merged alleles and allele -> haplotype maps (2027-01-01)

- geno.rs sites: every event start in the genotyping window, getVariantsFromActiveHaplotypes (spanning
  events included, EventMap.getOverlappingEvents' insertion rule), replaceSpanDels, simpleMerge (longest
  reference allele, other alleles extended to it, "*" unchanged, LinkedHashSet order, reference first) and
  createAlleleMapper (spanning deletions to "*", first overlapping event decides).
- -Dscantk.rustSites=check (hooks in the HaplotypeCallerGenotypingEngine shadow, compared per region):
  0 mismatches, GVCFs identical. Lodato 17,481 sites (284 with "*", 862 multiallelic), MDA 17,716 (242,
  1,044), PTA 23,755 (532, 2,232). removeAltAllelesIfTooManyGenotypes (over 44 alleles at ploidy 2) is
  not ported yet; no site reached it.

### 4d (ii)-(iii): marginal likelihoods, <NON_REF> and PLs (2027-01-01)

- geno.rs site_pls: per site and sample, marginalization (max over the allele's haplotypes, Math.max NaN
  rules), reads kept if their realigned span overlaps the site +/- --informative-read-overlap-margin
  (within the contig), <NON_REF> from AlleleLikelihoods.updateNonRefAlleleLikelihoods (commons-math3 Median,
  LEGACY estimation, of the likelihoods below the best), ploidy-2 GenotypeLikelihoodCalculator
  (approximateLog10SumLog10) and htsjdk's GLsToPLs rounding.
- GATK's JacobianLogTable comes from HotSpot's Math.pow/Math.log10 intrinsics; Rust's libm differs in
  22,906 of 80,001 entries (up to 26 ulp). rust/hc/src/jacobian_delta.bin (80 KB, i8 ulp deltas, generator
  in rust/hc/tools) makes Rust's table bit-identical. (A 1-ulp difference would almost never change a PL;
  exactness keeps the checks exact.)
- -Dscantk.rustGls=check: Java passes the realigned reads' spans and the read x haplotype likelihoods once
  per region; every site's per-sample kept-read count and PLs must equal GATK's. 0 mismatches, GVCFs
  identical: Lodato 17,481 sites, MDA 17,716, PTA 23,755 (one sample each: with --bulk the bulk reaches hc
  as forced alleles).
- Not committed yet: auto mode blocked the commit+push that adds the binary jacobian_delta.bin (asked Joe).

### 4d (iv): calculateGenotypes (2027-01-01)

- geno.rs calculate_genotypes: maxAlternateAlleles reduction (calculateMostLikelyAlleles), the
  AlleleFrequencyCalculator (pseudocounts from the heterozygosities, Dirichlet mean weights, effective
  allele counts until they change by at most 0.1, spanning-deletion handling, per-allele absence
  posteriors, MLE counts), forced alleles (allelesConsistentWithGivenAlleles), the output allele subset
  (HC's forceKeepAllele, lone <NON_REF>, spurious "*" via the upstream-deletion record, kept per thread),
  QUAL and LowQual, the null-call rules, subsetAlleles + makeGenotypeCall (USE_PLS_TO_ASSIGN: GT, GQ,
  PLs, <NON_REF> genotypes to 0/0 with zero PLs, GQ 0 hom-ref to no-call), MLEAC and MLEAF. Ploidy 2,
  no genotype posteriors in QUAL (GATK defaults; the check is skipped otherwise).
- The AF calculator's pow/log10 come from HotSpot's intrinsics in GATK and libm in Rust, so QUAL is not
  always bit-identical. Rule for the check: every discrete field must match exactly (output alleles,
  filters, GT, GQ, PLs, MLEAC, MLEAF, INFO keys); QUAL within 1e-9 relative or 1e-12 absolute in log10
  (QUAL 1e-11; the VCF prints 2 decimals).
- -Dscantk.rustCall=check (runs with the PL check): 54,322 calls on PTA/MDA/Lodato 10 Mb, 0 discrete
  mismatches, QUAL bit-identical at 52,588 (96.8%), the rest within the rule; GVCFs identical. (First run
  used only the relative rule: 10 sites with QUAL below 1e-8 were flagged, all equal at 2 decimals.)

### 4d (v): reverse allele trimming and physical phasing (2027-01-01)

- geno.rs reverse_trim (makeAnnotatedCall's reverseTrimAlleles when the call dropped alleles) and
  phase_calls (phaseCalls: haplotypes per call's single site-specific alternate among the called
  haplotypes, the phase-set mapping with its clear-everything bail-out, PID/PGT/PS and het GT reversal).
  Haplotype identity is GATK's (bases and isReference).
- Checked with -Dscantk.rustCall=check: each region's emitted calls (start, trimmed alleles, GT with phase
  flag, PID, PGT, PS per sample) equal GATK's after phaseCalls. 0 mismatches over 54,322 calls (7,579
  phased) on PTA/MDA/Lodato 10 Mb; GVCFs identical.

### 4d (vi): the genotyping engine on Rust's own reads (2027-01-01)

- source.rs rs_lean_region + geno.rs region_lik: from 4c's kept reads (held in Rust per lean token), per
  sample in order: PairHMM likelihoods (lik.rs, no Java marshalling), normalizeLikelihoods (symmetric,
  global mismapping cap), filterPoorlyModeledEvidence (non-dynamic: min(2, ceil(0.02 len)) x -4),
  bestAllelesBreakingTies with the alignment priorities and realignment (realign.rs), then the 4d sites,
  PLs, calls and phasing as before. Reads with BI/BD tags, or a read whose realignment would take GATK's
  own path, make the region fall back to GATK's data (counted as skipped; none so far).
- -Dscantk.rustRegion=check (with rustCall=check): every kept read's name, realigned start/end/CIGAR and
  likelihood row (bit for bit) and every filtered read equal GATK's; then PLs, calls and phasing from
  Rust's data equal GATK's. 0 mismatches, 0 skipped: Lodato 12,244 regions / 377,997 reads (43,883
  filtered), MDA 11,563 / 496,669 (5,994), PTA 13,499 / 582,319 (41,964); GVCFs identical.
- So from the region's trimmed haplotypes on, Rust can now produce the calls by itself. Next: the
  annotations (4e), then LowMq and the reference records (4f), then VCF writing (4g).

### 4e: annotations (2027-01-01)

- rust/hc/src/annot.rs: the annotation engine for each call, on Rust's own reads (4d (vi) mode):
  prepareReadAlleleLikelihoodsForAnnotation (the genotyping likelihoods; updateNonRefAlleleLikelihoods
  over the call's alleles when the call dropped alleles; then filterNonPassingReads' reads that overlap
  the site's window, added with likelihood 0), then FORMAT AD, DP (DepthPerSampleHC) and SB
  (StrandBiasBySample), and INFO DP (Coverage), RAW_MQandDP, BaseQRankSum, MQRankSum, ReadPosRankSum
  (MannWhitneyU, FIRST_DOMINATES: the normal approximation when either group has >= 10 reads, else the
  exact permutation test, counted here by subset sums instead of listing every permutation; z from
  commons-math's erfInv) and ExcessHet. Java's "%.3f"/"%.4f" formatting is emulated (shortest digits,
  rounded half up).
- Read stubs (fewer than 10 unclipped bases) are not filterNonPassingReads' reads: GATK drops them first
  and they never reach the annotations. Only 4c's class 1 reads are kept for this (first run counted
  stubs too: 6 INFO DP mismatches on PTA).
- Not done here: DB (dbSNP lookup; needs a Rust reader for the --dbsnp VCF, with the ID column in 4g),
  InbreedingCoeff (needs >= 10 samples; not reached by per-cell hc), SCANTK_HC_NHAP (Java context), and
  --count-pairs-once (ScantkPairs; next).
- Order notes: AD/DP marginalize through a Java HashMap (allele order by hash). Only a NaN likelihood
  could make that order matter, and NaN cannot occur here (every site has an alternate allele), so the
  Rust code uses the call's allele order.
- Checked with -Dscantk.rustRegion=check -Dscantk.rustCall=check (runs/rusthc/asm/an10.sh): the
  annotated call's INFO (less MLEAC/MLEAF/DB) and every sample's AD, DP and SB equal Rust's string. 0
  mismatches on all 54,322 calls (Lodato 17,003, MDA 16,463, PTA 20,856); GVCFs identical.

### 4e (cont.): --count-pairs-once on variant records; 4f (i): lower-MAPQ counts on variant records (2027-01-01)

- annot.rs: ScantkPairs' variant-record rule (reads grouped by name; a pair counts once, the more
  confident mate if they disagree, neither on a tie; DP less reads minus names) and ScantkLowMq's
  AD_MMQn/DP_MMQn for variant records: the region's lower-MAPQ reads (Rust already holds them in lean
  mode) finalized over the region's padded span, trimmed to the genotyping region's padded span (the
  reference haplotype's, intersected with the region's), stubs dropped, filtered with the
  lower-MAPQ scoring minimum (default 20), then the same PairHMM/normalize/filter/realign as the
  calling reads, the same site window, <NON_REF> and updateNonRef, informative counts over the call's
  alleles added to AD/DP (with --count-pairs-once: once per name across both read sets).
- Checked (runs/rusthc/asm/af10.sh): the check string now includes every sample's AD_MMQ1;DP_MMQ1
  after ScantkLowMq.annotateCall. 0 mismatches on all 54,322 calls; GVCFs identical.
- --count-pairs-once is not checked yet: lean mode refuses it, because the Rust reference model
  (inactive regions) has no one-per-pair pileup. That comes with the reference records (4f (ii)); the
  variant-record code is written and will be checked then.

### 4f (ii): an active region's records (2027-01-01)

- geno.rs region_records: after Rust's calls, the region's whole record list as callRegion and
  ScantkLowMq.finish produce it, one record per position of the region span: a call where one starts
  (getOverlappingVariantContext: the latest-starting overlapping call, so only at its start), otherwise a
  reference record from refconf::ref_confidence over
  - the realigned kept reads (sample 0, ReadCoordinateComparator order) in the genotyping window, with the
    genotyping region's padded span and reference;
  - the finalized region reads trimmed to each flank (AssemblyRegion.trim with the region padding,
    intersected with the region's padded span), through filterNonPassingReads, in the flanks;
  - the finalized region reads over the whole span when no call has a called genotype
    (referenceModelForNoVariation; the calls are then dropped).
  Lower-MAPQ AD (AD_MMQn/DP_MMQn on reference records): the realigned lower-MAPQ reads in the window when
  the region has a variant record, else the finalized, filtered lower-MAPQ reads (the inactive path's).
- Source keeps the active region's span and padded reference (rs_lean_next) and rs_lean_geno's MAPQ
  minimum; WRead::realigned keeps realigned reads (indel cache cleared).
- Checked (runs/rusthc/asm/rc10.sh, hook after ScantkLowMq.finish in ScantkHC): every record of every
  region Rust genotyped (calls by position; reference records' AD, DP, GQ, PL, AD_MMQ1, DP_MMQ1). 0
  mismatches: Lodato 12,244 regions / 1,162,074 records, MDA 11,563 / 1,059,665, PTA 13,499 / 1,332,468;
  GVCFs identical.
- Still Java-side in lean mode: regions that never reach genotyping (no variation after assembly or
  trimming, no reads left): their records come from ScantkRefConf (Rust numbers, Java assembly). Next:
  the one-per-pair reference records (ScantkPairs/addRefPairs, so lean mode can take --count-pairs-once),
  then 4g.

### 4f (iii): --count-pairs-once in lean mode; 4e (cont.): DB and ID (2027-01-01)

- Pairs: refconf.rs pair_ref/apply_pairs (ScantkLowMq.addRefPairs: a = refVsAny(high),
  b = refVsAny(oncePerPair(high)), dup = names seen twice, bu = refVsAny(oncePerPair(high + low));
  AD ref = max(0, AD - (a - b)), DP = max(0, DP - dup), MM = AD + (bu - b)) on inactive regions
  (rs_lean_next) and on an active region's records (region_records); the variant-record rule is 4e's.
  rs_set_rc_consts takes a 9th int (pairs). Lean mode accepts --count-pairs-once.
- Two Java gates had kept Rust's finalized reads out of pairs runs since stage 3 (ScantkHC before
  ScantkRustFinalize.apply, LeanRegions before leanFinal): ScantkPairs needs the raw region reads, but
  ScantkLowMq.begin copies them before Rust's reads replace them, so both gates are gone. With them, the
  first pairs run (pp10/pq10) skipped every Rust region check while the GVCFs were identical; the region
  checks now run.
- Fix: the records block marked "no lower-MAPQ data" with -1 -1, but with pairs bu - b can be -1, so
  Java dropped MM at those positions (42 of 3.55 M records in pr10). The sentinel is now i32::MIN.
- DB/ID: dbsnp.rs (GATK's VariantOverlapAnnotator.annotateRsID and annotateOverlaps): the dbSNP records
  starting at the call's start, unfiltered ("." or PASS); the call and each record split into biallelic
  events (a biallelic record untrimmed; a multiallelic one per ALT through trimAlleles: common suffix,
  then common prefix, one base restored if an allele empties); a record's ID once if any event equals
  one of the call's (start, REF, ALT). ID = the IDs joined by ';'; DB when there is one. The call's
  alleles are the untrimmed ones (annotation precedes reverse trimming), <NON_REF> included (its events
  never match). Reads the --dbsnp VCF with htslib's tabix (shim.c sk_tbx_*), one 50 kb window at a time
  per thread (the Java FeatureCache lookahead we chose), only POS/ID/REF/ALT/FILTER parsed. Java hands
  Rust the path (RustReads.setDbsnp, rs_set_dbsnp) with the reference-model constants.
- Checked (runs/rusthc/asm/pr10.sh, ANNOT check string now starts "ID=.. DB=0|1#"): 0 mismatches on all
  54,322 calls in both modes (default and pairs); GVCFs identical; pairs region/call/phase checks clean.
- Pairs rerun after the sentinel fix (ps10): 0 record mismatches (Lodato 1,162,074, MDA 1,059,665, PTA
  1,332,468), annotations and regions clean, GVCFs identical to the Java truth (pt10).
- SCANTK_HC_NHAP (max(0, haplotypes - 1), variant records only) is added when records are written: 4g.

### 4g (i): VCF text for the regions Rust genotypes (2027-01-01)

- rust/hc/src/vcf.rs: htsjdk 5.0.0 VCFEncoder for hc's records: QUAL String.format("%.2f") less ".00"
  (getPhredScaledQual = log10PError * -10 + 0.0); INFO in String order, the DB flag (Count=0) without
  "="; formatVCFDouble (%.2f / %.3f / %.3e / "0.00" below 1e-20; NaN as "NaN") through annot::jfmt's
  Java rounding (shortest round-trip digits, half up); FORMAT GT first then the keys sorted
  (calcVCFGenotypeKeys), per sample trailing missing values dropped; GQ capped at 99 when written
  (IntGenotypeFieldAccessors; the stored GQ is not capped, which the first 1 Mb run showed).
- geno.rs region_lines: after region_records, one line per record of the region: a call's line from the
  call block's numbers, its annotation string (ID/DB, INFO, per-sample AD/DP/SB/MM), MLEAC/MLEAF,
  SCANTK_HC_NHAP (max(0, haplotypes - 1), variant records only), phasing (PGT 0|1 or 1|0, PID
  "start_REF_ALT" of the group's first call, PS; every sample's GT phased); a reference record's from
  region_records' numbers (AD_MMQn = AD + lower-MAPQ AD, DP_MMQn = DP + their sum). The text follows the
  records block (length + bytes). rs_set_rc_consts takes a 10th int, the AD_MMQn key's n.
- Check: -Dscantk.rustCall=check with rustRegion=check, hook in ScantkHC after SCANTK_HC_NHAP is added,
  right before the sink: each record encoded by the writer's VCFEncoder (a check encoder from
  ScantkRawVcf without --threads) against Rust's line. runs/rusthc/asm/vl10.sh: 0 mismatches on all
  3,554,207 lines of 37,306 regions (Lodato 1,162,074, MDA 1,059,665, PTA 1,332,468), in default mode
  and with --count-pairs-once; GVCFs identical.
- Not yet text from Rust: inactive regions (rs_lean_next's numbers; the same ref_line and formula as
  the checked reference records above) and active regions that do not reach genotyping (Java still
  assembles and trims them). Both go with the Rust writer and the Rust-driven active-region flow.

### 4g (ii): Rust's own active-region flow (2027-01-01)

- source.rs flow() (rs_flow; settings from rs_set_flow, 38 ints from ScantkHC.flowInts plus the --alleles
  path): for the last active region (rs_lean_final's token) Rust runs callRegion itself: the given alleles
  (--alleles records overlapping the padded span, dbsnp.rs Forced), the lower-MAPQ reads, the
  no-reads exit, assembly (the reference with 500 bases of padding, reads with soft clips hard-clipped,
  samples in order of appearance), event maps, the trimmer, trimTo, addGivenAlleles, the genotyping
  reads, the no-variation exits, then genotyping, annotations and records as checked in 4d-4g (i),
  ending in the region's VCF text. Every exit that GATK takes to referenceModelForNoVariation gives
  geno.rs no_variation_lines over the region. The upstream-deletion state is saved and restored in check
  mode, since Java's own path runs too.
- GATK detail found on the way: trimTo sets variationPresent from the untrimmed haplotypes, but
  addGivenAlleles (given alleles only) ends with regenerateVariationEvents, which resets it from the
  haplotypes after the additions. A region whose only non-reference haplotype comes from a forced
  allele is genotyped (92 regions in the first 1 Mb of PTA were wrongly sent to the no-variation path).
- Check: -Dscantk.rustFlow=check; Java encodes the records it writes and compares them with Rust's text
  (hook before the sink, as the 4g (i) check). runs/rusthc/asm/fl10.sh, 22:20-30 Mb, default and
  --count-pairs-once: 0 mismatches on all active regions (PTA 18,744 regions / 1,754,793 lines, MDA
  13,920 / 1,251,434, Lodato 14,776 / 1,379,941) in both modes; GVCFs identical. One region per run
  is skipped: the first, which comes before Java's first assembly sends the assembler settings
  (rs_asm_init); a Rust-only run sets them at the start.

### 4g (iii): inactive-region text; `scantk-hc-rs hc` without a JVM (2027-01-01)

- Inactive regions: rs_lean_next also writes the region's text (vcf.rs ref_line, as leanRecords and
  ScantkLowMq build the records) when the flow settings are set; rs_flow with token -1 returns it. The
  same check covers it: 1 Mb of PTA, 5,249 regions (3,730 inactive), 999,906 lines (all but the skipped
  first region), 0 mismatches.
- rec.rs: with SCANTK_CONSTS_DUMP=FILE, every setting and table the JVM hands to Rust (rs_configure,
  rs_set_consts, rs_set_rc_consts, rs_set_region_args, rs_set_flow, rs_set_samples, rs_lik_init,
  rs_asm_init; also the first read query and shard, for comparison) is recorded once.
- hcmain.rs: `scantk-hc-rs hc --settings FILE -R REF -I READS -L CHROM:START-END -O OUT.g.vcf.gz
  [--dbsnp VCF] [--alleles VCF]`: no JVM. Replays the recorded settings, queries the reads over the
  interval padded by the region padding (MultiIntervalLocalReadShard), passes the --alleles spans to the
  region maker (ScantkHC.rustShard), then for each region: inactive, the text from rs_lean_next; active,
  finalizeRegion without BAM encoding, then flow(). Writes the header (ScantkHC's meta lines, contigs
  from the reference's .fai, one sample from the reads' @RG SM) and the records through htslib's BGZF,
  then a tabix index. One thread, one interval, one output branch (plus the lower-MAPQ branch); an active
  region the flow cannot handle is an error, not a fallback.
- First run, 1 Mb of PTA C2 (settings recorded from the JVM check run): GVCF identical to the JVM's, all
  1,000,000 records byte for byte, SCANTK_HC_NHAP included; 15.9 CPU s, 0.36 GB peak RSS.
- Temporary: the settings file must be recorded by a JVM run with the same options. Next: Rust computes
  each table itself, checked against the recorded one, so that --settings goes away.
- settings.rs (2027-01-01): Rust computes every setting itself from hc's options (--min-base-quality-score,
  --minimum-mapping-quality, --call-mmq, --count-pairs-once; everything else GATK 4.7.0.0's defaults as
  scantk hc runs them; other options are refused): the integer settings, the band-pass kernel (libm's exp
  gives the JVM's values exactly), the reference model's indel PLs (from the Jacobian table), the
  Nucleotide.intersect table, the isActive priors (three commons-math logGamma values, kept as constants),
  the PCR indel cache, and the two tables that come from HotSpot's Math.log10/Math.pow: log10(i) for
  i < 2^17 (libm differs at 2,676 entries) and qualToProbLog10 (53 entries). All differences are one ulp,
  so jvm_math.rs lists the entries to move up or down (source, 20 KB; generated by `scantk-hc-rs
  settings-check FILE --emit-corrections` from a recording). `scantk-hc-rs settings-check FILE [--pairs]`
  compares the computed settings with a recorded file: all equal for all seven recordings (three sets,
  both modes). --settings is now only a test option.
- 10 Mb, 3 sets x 2 modes, 1 thread (runs/rusthc/asm/rh10.sh for the JVM runs, rh10b.sh): every Rust GVCF
  identical to the lean JVM's and to the truth GVCFs (60 M records). But 2.5-3x the JVM's CPU (PTA 492 vs
  175 s), with the same PairHMM work (pairs and cells counted): the kernel ran several times slower. Cause: flush-to-zero. GKL's IntelPairHmm initNative
  sets FTZ on the JVM thread that calls it (MXCSR is per thread), so the whole JVM hc, Java and native
  code, runs with FTZ on; the Rust process never set it and the float kernel hit denormals. Now every
  Rust hc thread sets FTZ (shim.c sk_set_ftz), as the JVM did. 3 Mb of PTA: 113.8 -> 33.8 CPU s, same GVCF.
- Threads (hcmain.rs, source.rs drive_unit): ScantkHC's units ported (make_units: span / (16 x threads),
  50 kb to 1 Mb; a unit traverses from 1 kb before its core; unitGate's cuts at inactive -> active flips
  past UNIT_SETTLE and past the reach of early reads; the 2 kb handover check against the previous unit,
  a failure is an error). Each worker has its own reader and settings; units are written in order, at
  most 4 x threads ahead of the writer; BGZF compression on up to 8 htslib threads. The upstream-deletion
  state is reset at each unit's start.
- bin/scantk: SCANTK_RUST_HC=1 (tests only) runs `scantk-hc-rs hc` instead of the JVM.
- With FTZ, 10 Mb, one thread, six runs side by side (runs/rusthc/asm/rf10.sh); every GVCF identical to
  the lean JVM hc's and to the truth; user+sys CPU s and peak RSS:

  | set | lean JVM hc (rh10.sh) | scantk-hc-rs hc | ratio |
  |---|---|---|---|
  | Lodato 4643_neuron1 | 115.4 s, 0.75 GB | 77.4 s | 67% |
  | MDA C2 | 145.8 s, 0.71 GB | 117.5 s | 81% |
  | PTA C2 | 175.1 s, 0.78 GB | 142.3 s | 81% |
  | Lodato, --count-pairs-once | 164.9 s, 0.69 GB | 122.9 s | 75% |
  | MDA, --count-pairs-once | 211.6 s, 0.73 GB | 165.3 s | 78% |
  | PTA, --count-pairs-once | 238.9 s, 0.81 GB | 196.7 s | 82% |

  Peak RSS of these Rust runs was about 1 GB because one unit's text was held until the unit ended (the
  whole 10 Mb at one thread); with one thread the text now goes straight to the writer: 3 Mb of PTA
  0.38 -> 0.14 GB, same GVCF.
- 8 threads (-@ 8, 128 units), 10 Mb: PTA and Lodato GVCFs identical to the one-thread ones; PTA 148.1
  CPU s (+4%), 20.5 s wall, 0.78 GB; Lodato 83.5 s (+8%), 12.0 s wall, 0.81 GB (the lean JVM hc at 8
  threads: 2.78 GB).
- Intervals: -L may repeat, CHROM or CHROM:START-END; by contig in the reference's order, merged where
  they overlap or abut (GATK's default); interval files are refused. Two intervals on 22 (PTA, 1 Mb in
  all): GVCF identical to the lean JVM hc's at 1 and 4 threads; 10.5 CPU s vs 31.5 for the JVM.
- Through bin/scantk (SCANTK_RUST_HC=1, --bulk, -@ 4, 1 Mb PTA): identical; 9.4 CPU s, 0.25 GB.

### 4g (iv): `--i-reads-output` in `scantk-hc-rs hc` (2027-01-01)

- ireads.rs: ScantkIReads.record in Rust, called from gls_impl right after the haplotypes' event maps
  (where GATK's genotyping engine calls it): per read, the best haplotype by searchBestAllele with
  GATK's default reference-first tie-breaking (not the realignment priorities), its confidence
  (informative > 0.2), the haplotype's indel events (ref and alt lengths differ) against the realigned
  read's span; flags HAP_INDEL / INFORMATIVE / COMPANION and the "POS:REF:ALT" events by key (name "/"
  mate and supplementary bits). Recording is per thread and only on when the hc asks for it.
- drive_unit: every region the unit emits (active or not) adds its reads, the region's window as
  rs_lean_next built it, to the unit's buffer (ScantkHC.collectIReads: CIGAR_INDEL from the read's own
  I/D, the first flagged copy kept, flags and events merged). Units' buffers merge in order; each contig
  is written when it ends, as the original BAM record plus XE:Z and XI:i, through the same BGZF writer.
  The header is the reads' header with SO:coordinate; no index (as ScantkHC).
- Order: ScantkHC writes through an htsjdk BAM writer that is not presorted, so htsjdk sorts the whole
  output with SAMRecordCoordinateComparator (start, strand, name, flags, MAPQ, mate contig, mate start,
  insert size). Rust sorts each contig's buffer with the same comparator. (First try wrote insertion
  order: same records, a few same-start reads in another order.) htsjdk writes tags in its own order
  (sorted by tag code); runs/rusthc/asm/ircmp.sh compares records with tags sorted.
- The Java side's I-read path is unchanged; lean JVM mode still refuses it.
- 1 Mb PTA: 2,398 records identical to the JVM's at 1 and 4 threads. 10 Mb (runs/rusthc/asm/ri10.sh),
  JVM hc non-lean with Rust reads, --bulk: MDA 53,663, Lodato 43,654, PTA 65,547 I reads, all identical,
  GVCFs identical. CPU with I reads is the same as without (Lodato 77.3 s vs 77.4 s, MDA 117.8 vs 117.5,
  PTA 141.2 vs 142.3). PTA with --count-pairs-once at 8 threads: same BAM and GVCF as one thread; peak RSS
  1.0 GB (0.78 GB without I reads; the contig's I-read buffer is held until the contig ends).
- --count-pairs-once, 10 Mb x 3 sets: the non-lean JVM path with Rust reads stops at its piece D check
  (that check does not model pairs mode), so the JVM references for pairs mode ran with GATK's own reads
  (runs/rusthc/asm/ri10p.sh). I reads identical for all three (53,663 / 43,654 / 65,547), GVCFs
  identical.

### 4g (iv) cont.: -L forms; whole chr22 (2027-01-01)

- -L as GATK takes it: CHROM, CHROM:POS, CHROM:START-END, CHROM:START+ (commas allowed), or a file:
  .bed (0-based starts; track/browser/# lines skipped), .interval_list / .picard (Picard's, @ header),
  .list / .intervals (one interval per line). Other files are refused (GATK would also read VCFs as
  intervals). No -L: every contig of the reference. Checked against the lean JVM hc on 100 kb: .bed,
  .interval_list and .list identical to each other and to the JVM's; a single position (22:20000500)
  identical. (bin/scantk's --bulk still needs string intervals, on both paths.)
- Whole chr22, PTA C2, --bulk runs/w22_none/Bulk_NA12878.crev (the only whole-chromosome bulk CREV),
  8 threads through bin/scantk: 261,870 regions (72,203 active), 51,304,566 lines, identical to the lean
  JVM hc; no region took an unported path. The 2026-12-22 w22_none GVCF differs from both from
  22:48,501,568 (one read of AD): a JVM hc change since, not Rust.
- CPU on whole chr22 (user+sys s): one thread 548.7 (five 7 Mb chunks side by side: 552.4 against the
  lean JVM's 725.0, 76%); 8 threads 844.5, against 613.3 for the lean JVM hc at 8 threads. Same PairHMM
  work in both (23,343,334 pairs). So 8 threads cost +54% here, against +4% on 10 Mb (128 units of
  78 kb; whole chr22 gets 129 units of 400 kb).
- Cause: units that start inside chr22's first 16 Mb (all N) find no inactive -> active flip to cut at,
  so each traverses to past 16 Mb before it may emit (as in Java). Java's unitGate returns before any
  work on a region the unit does not emit; Rust's rs_lean_next built every inactive region's
  reference-confidence records and text as it went, emitted or not: about 2.3 CPU s per unit here (80 kb
  units: 642 units, 2,035 CPU s). Profiles did not show it directly (ITIMER_PROF undersamples with
  threads: one pending SIGPROF per process). Fix: in drive_unit, rs_lean_next keeps an inactive region's
  reads (pending_inactive) and inactive_region computes its records only when the unit emits it
  (inactive_pending). The JVM path is unchanged (it still gets them from rs_lean_next).
- After the fix, whole chr22 at 8 threads: 556.6 CPU s (+1.4% over one thread), 92.5 s wall, 1.71 GB peak
  RSS, identical GVCF; 80 kb units 593.4 s; 10 Mb at 8 threads 146.8 s (was 148.1), identical. Against the
  lean JVM hc at 8 threads (613.3 s): 91%.
- glibc heap trimming in the worker arenas costs about 25 s of system time at 8 threads (GLIBC_TUNABLES
  trim_threshold=1 GB, mmap_threshold=32 MB, top_pad=64 MB: 28.5 -> 1.5 s system) but raised peak RSS
  1.72 -> 2.47 GB; not applied.
- Peak RSS at 8 threads came from finished units' text waiting for the in-order writer (up to 4 x threads
  units of about 30 MB each). Workers now compress as they go (hcmain.rs Gz: htslib's bgzf_compress at the
  writer's default level, 0xff00-byte blocks, through drive_unit's emit callback) and the writer copies
  their blocks with bgzf_raw_write after flushing the header; no htslib compression threads. Whole chr22,
  8 threads: 557.8 CPU s (was 556.6), peak RSS 0.67 GB (was 1.71), 100.2 s wall (was 92.5: compression now
  shares the 8 workers); GVCF identical to the JVM's; 1.5 Mb at 4 threads byte-identical text to 1 thread,
  bgzip -t and tabix queries fine. One thread still streams through bgzf_write.
- Whole chr22, 8 threads, --bulk, against the lean JVM hc at 8 threads (runs/rusthc/asm/w22b.sh): MDA C1
  identical, 264.2 vs 342.2 CPU s (77%), peak RSS 0.58 vs 3.51 GB; PTA C2 --count-pairs-once identical,
  748.4 vs 817.8 s (91%), 0.81 vs 3.83 GB.
- Scaling, whole chr22 PTA, Rust alone (t32.sh): 16 threads 575.5 CPU s (+4.9% over one thread), 67.7 s
  wall, 1.15 GB; 32 threads 605.9 s (+10.4%; target <= 15%), 51.5 s wall, 2.22 GB (target <= 4 GB); GVCFs
  identical. Wall time scales worse than CPU (10.6x at 32 threads): not looked into yet.
- Whole chr1, Lodato 4643_neuron1 (WGS CRAM, -L 1), --bulk 4643_liver (the chr1 CREV of
  runs/lodato_chr1/three_step_4643_qual), 8 threads, side by side (runs/rusthc/asm/c1.sh): 1,230,975
  regions (322,343 active); all 249,250,621 record lines byte-identical to the lean JVM hc's (zcat | grep
  -v '^##' | cmp; headers differ only in the command line). CPU 3,588 vs 3,915 s (92%), peak RSS 1.33 vs
  6.38 GB, 523 vs 540 s wall. The Rust GVCF is 1.44 GB against 1.96 GB (libdeflate level 6 vs the JVM's
  writer). vcf_records_equal.py died on 249 M records (memory); use the streaming cmp at this size.

### 4g (iv) cont.: --mmq-output

- `scantk-hc-rs hc --mmq-output MMQ:PATH` (repeatable) writes one more GVCF per MAPQ cutoff, like the JVM
  hc's branches: each extra output is a plain run at MAPQ >= MMQ (no low-MAPQ fields, no pairs mode, no I
  reads; the I reads come from the main output only, as in Java's first branch). Same checks as Java:
  not with --call-mmq (so not with --count-pairs-once), MMQ >= --minimum-mapping-quality, no repeated
  paths; also not with --settings. The wrapper passes it through with SCANTK_RUST_HC=1.
- Unlike Java, which feeds one read stream to all branches, Rust runs one full traversal per output, one
  after another (reads are decoded once per output). Simpler, and still cheaper than the JVM here.
- Check (runs/rusthc/asm/mo10.sh, mo10b.sh; PTA C2 10 Mb, --bulk, --minimum-mapping-quality 1
  --mmq-output 60): both outputs identical to the lean JVM hc's at 1 and 8 threads (10,000,000 records
  each). CPU: Rust 295.6 s at one thread (272.7 user + 22.9 sys; 288 + 13 = 301.7 s at 8 threads) vs JVM
  319.9 s; peak RSS 0.29 GB (0.56 GB at 8 threads). Plain single-output regression after the refactor
  (ri10r_pta with I reads vs ji10_pta): GVCF and 65,547 I reads identical.

### 4g (iv) cont.: the remaining ScantkHC options

- `--low-mmq-scoring-min N` (Opts.low_min; default 20, GATK's --mapping-quality-threshold-for-genotyping)
  goes to both places the JVM records it (rc_consts and the flow settings). PTA C2 2 Mb, --bulk, --call-mmq
  60 (runs/rusthc/asm/lm.sh): N = 5, 30 and 30 with --count-pairs-once all identical to the lean JVM hc; N =
  5 changes the output, N = 30 does not here.
- `--unit-random-cuts SEED` (needs --unit-size): unit lengths drawn from 1 to twice --unit-size with a port
  of java.util.Random (source.rs JavaRandom), so a seed gives the same units as the JVM hc. One generator
  per output, as the JVM's branches share one set of units. PTA 2 Mb, --unit-size 100000, -@4 (rc.sh): seeds
  7 (with --mmq-output 60) and 12345 (--call-mmq 60) identical to the JVM, same unit counts (19, 22); one
  thread identical to four.
- `--per-contig-random-state`: the Rust hc keeps no random state (non-random downsampling only; GVCF
  records carry no QD), so each contig already starts as if run alone. `true` (the default) is accepted;
  `false` is refused.
- Multi-contig check (mc.sh): Lodato 4643_neuron1 WGS CRAM, -L 1:20000001-21000000 -L 22:20000001-21000000,
  the liver bulk's forced sites (chr1 CREV + forced/lod.vcf.gz joined as --bulk does): identical to the lean
  JVM hc at one thread (the JVM's per-contig random reset path) and at 4 threads. CPU 11.1 vs 35.2 s; peak
  RSS 0.14 vs 1.2 GB.
- With this, every ScantkHC option runs in scantk-hc-rs hc except the E-series test options (assembly
  screen, activity dump/replay/verify, region log, debug region), which stay on the JVM path as decided.
- Pipeline fit: the three-step pipeline's hc arguments (TS_HC_ARGS, --count-pairs-once, -L chunk, --bulk,
  --java-options, which the wrapper drops) all run in the Rust hc, so SCANTK_RUST_HC=1 alone switches it.
  scantk pack (hc-threads build) on a Rust hc GVCF vs the lean JVM's (PTA 2 Mb, runs/rusthc/asm/pk.sh):
  evidence, noise, germline, depth, sample and the CRAM's reads identical byte for byte; the only
  differences are the GVCF file name in manifest.json, the hc command-line header line in hc/22.g.vcf.gz
  (and so its .tbi), and one byte of reads.cram (htslib's file ID, from the output name pk_j/pk_r).

### Stage targets, checked at the end of stage 4 (2027-01-01)

Against the all-Java hc (PTA C2 10 Mb, one thread, 279 CPU s; stage 1 baseline above):
- CPU <= 70% of Java at one thread: scantk-hc-rs hc 139.6 s with I reads (ri10r_pta), about 50%. Met.
- Peak RSS <= 1 GB at one thread: 0.20 GB on 10 Mb, 0.57 GB on whole chr22. Met.
- Peak RSS <= 4 GB at 32 threads: 2.22 GB on whole chr22. Met.
- <= 15% extra CPU at 32 threads: +10.4% on whole chr22. Met.

### Wall time at 32 threads; index while writing; reference lines without allocation (2027-01-01)

Whole chr22 PTA at 32 threads took 50.7 s wall for 592 CPU s (ideal about 18 s). Per-unit times
(SCANTK_HC_UNIT_TIMES=FILE, test-only: worker, window wait, start and end of each unit) showed two causes:
- Unit 0 starts at position 1 and cannot cut before the first active region after chr22's 16 Mb N run,
  so one worker wrote 16 M no-read records (22 s) while the other 31 finished the 128 units the window
  allowed ahead of the writer (4 x threads, almost all empty N-run units) and waited: one busy worker
  from about 1 to 22 s.
- After the last unit, the tabix index was built by re-reading the whole GVCF on one thread: about 10 s
  (parsing about 8 s; decompression 1.7 s; tabix -@ does not help).
Changes, none of which changes the GVCF:
- In-flight window by bytes: a worker may also start a unit up to 64 x threads ahead while the finished
  units waiting for the writer hold under 256 MB (hcmain.rs WINDOW_BYTES, unit_bytes).
- Tabix index while writing (hcmain.rs Ix): workers parse their own lines (parse_line: tbx_parse1's VCF
  rule, since libhts does not export tbx_parse1; lines carrying SVLEN, or FORMAT LEN with <NON_REF>, are
  refused, as the hc never writes them) and keep varint begin/end/length per line; the writer turns line
  ends into the virtual offsets a reader sees (a line that ends a block starts the next one) and calls
  hts_idx_push for every record, then saves with tbx_index_build's meta (c/hc/shim.c sk_tbx_idx_*). The
  one-thread path streams each line through bgzf_write and uses bgzf_tell; the last line of a streamed
  contig is pushed after the contig's flush (a first version pushed it before and the next contig's
  first record started at the wrong offset: caught on two-contig runs). Every .tbi checked is byte-
  identical to tabix -p vcf's on the same file: 2 Mb at 1 and 4 threads and with units at one thread;
  chr1 + chr22 at 1 and 4 threads and mixed (a one-unit streamed contig, then a contig in units); whole
  chr22 at 1 and 32 threads (runs/rusthc/asm/ix.sh, ws2.sh).
- Reference records without allocation (vcf.rs ref_line_into; the old ref_line, through line(), stays as
  the unit test's reference), and parse_line without allocation. 4 Mb of the N run: 5.95 -> 2.85 CPU s
  (libdeflate compression is now half of it); identical records.
Whole chr22 PTA --bulk, identical records throughout:

| run | CPU s (user+sys) | wall s | peak RSS |
|---|---|---|---|
| 1 thread, before | 548.7 | 546.8 | 0.57 GB |
| 1 thread, after | 510.8 | 509.0 | 0.44 GB |
| 32 threads, before | 591.1 | 50.7 | 2.17 GB |
| 32 threads, byte window + index | 593.2 | 34.8 | 2.30 GB |
| 32 threads, + ref_line_into | 547.5 | 20.5 | 2.36 GB |

At 32 threads the last unit now ends at 19.7 s against 17.4 s of work per worker; 32 threads cost 7.2%
more CPU than one. System time is 38.7 s at one thread on whole chr22 (about 1 s per 10 Mb in the small
runs; see the next section).

### Page-fault churn: malloc options, one compressor per thread (2027-01-01)

System time varied from 1 to 17 s per 10 Mb across runs (38.7 s on whole chr22 at one thread, 27.6 s at
32 threads); the fault counts (about 5.6 M per 10 Mb) show what it is: glibc's heaps shrinking and growing
again (trim, then page faults on reuse), whose cost in time depends on the node's other load.
- htslib's bgzf_compress allocates and frees a libdeflate compressor per 64 kB block. c/hc/shim.c
  sk_bgzf_compress makes the same bytes (level -1 -> 6 -> libdeflate 7, same header and footer) with one
  compressor per thread (pthread key, freed at thread exit); Gz uses it, and the one-thread path now
  also goes through Gz, writing raw blocks about 1 MB at a time (Ix became a streaming decoder: a line is
  pushed once the block holding its end is written). Whole chr22 at 1 and 32 threads: every BGZF data
  block byte-identical to the htslib-compressed files (only the header block differs: the date in the
  command line). Alone it changed little (10 Mb: 7.0 -> 5.6 M faults).
- malloc options (GLIBC_TUNABLES trials, runs/rusthc/asm/gt*.sh, whole chr22 at 32 threads): setting any of
  them turns off glibc's dynamic mmap threshold, so the mmap threshold must be set too (top_pad alone: 336
  s of system time). trim 1 GB + mmap 32 MB + top_pad 64 MB: 2 s but 4.5-5 GB RSS; mmap 32 MB + top_pad 16
  MB + trim 256 MB: 3.4 s, 1.0 M faults, 3.2 GB; top_pad 8 MB: 6.4 s; 4 MB: 19.5 s; arena_max 8: much worse
  (contention). hc_mode now sets mmap 32 MB, top_pad 16 MB, trim 256 MB with mallopt, unless
  GLIBC_TUNABLES is set.
Whole chr22 PTA --bulk with both, identical records:

| threads | CPU s (user+sys) | wall s | peak RSS | minor faults |
|---|---|---|---|---|
| 1 | 465.0 (548.7 this morning; 510.8 after ref_line_into) | 462.7 | 0.51 GB | 42 k |
| 8 | 485.0 (557.8 before) | 63.9 (100.2) | 1.09 GB | 0.5 M |
| 32 | 516.3 (547.5) | 19.4 | 3.11 GB | 1.0 M |

Against the lean JVM hc at 8 threads (613.3 CPU s): 79%. 32 threads cost 11% more CPU than one (target
<= 15%), RSS 3.1 GB (target <= 4 GB).
- Regression guard after all of the above (runs/rusthc/asm/rg.sh): the six 10 Mb runs of ri10.sh (MDA,
  Lodato, PTA x default and --count-pairs-once, with I reads) at 4 threads: GVCFs and I-read BAMs identical
  to the JVM hc's ji10_* outputs. CPU (user+sys): Lodato 68.9, MDA 108.9, PTA 131.8 s (one thread before
  today: 79.6, 119.7, 143.8).

### The Rust hc is the default (2027-01-01, Joe)

- bin/scantk runs `scantk-hc-rs hc` for `scantk hc` whenever build/scantk-hc-rs exists; `make` (all) builds
  it on Linux x86_64 when cargo is found (it needs htslib's libdeflate and the JDK's libjvm to link).
  Elsewhere the Java hc runs (same output). SCANTK_RUST_HC=0 runs the Java hc (tests only: the E-series
  options, SCANTK_RUST_READS=1 implies it); SCANTK_RUST_HC=1 requires the Rust one. CI installs
  libdeflate-dev.
- c/hc/shim.c defines _POSIX_C_SOURCE (strdup under -std=c11), so the Makefile's own C_CFLAGS (-Werror)
  build it; earlier builds passed -D_GNU_SOURCE by hand.
- Checks: the six 10 Mb JVM comparisons through the plain launcher (runs/rusthc/asm/rd.sh, no environment
  variables): GVCFs and I reads identical. The walkthrough's hc and pack steps (runs/rusthc/wt/wt.sh; 10
  Mb, -@ 4, cells with --bulk, pack with scantk-ireads): all six GVCFs identical to the Java hc's
  (SCANTK_RUST_HC=0, the default non-lean JVM path); pack ran on each. CPU s (user+sys) Rust vs Java:
  4643_liver 145.7 vs 357.7, 1465_heart 71.5 vs 225.9, 4643_neuron1 69.1 vs 218.7, neuron2 82.5 vs 239.7,
  neuron3 98.6 vs 273.0, 1465_neuron12 69.6 vs 215.5; peak RSS 0.35-0.51 vs 3.4-3.7 GB.
- BGZF level (bgzip -@1 on the whole-chr22 PTA GVCF text, 4.71 GB; bgzip uses the same htslib + libdeflate
  compressor as scantk-hc-rs; CPU s user+sys, size):

| htslib level (libdeflate) | CPU s | size MB | vs default |
|---|---|---|---|
| 6 = default (7) | 34.2 | 257.5 | |
| 5 (6) | 20.8 | 278.5 | -13.5 s, +8% |
| 4 (5) | 15.0 | 293.5 | -19.3 s, +14% |
| 3 (3) | 13.7 | 311.9 | -20.6 s, +21% |
| 1 (1) | 9.1 | 323.7 | -25.1 s, +26% |
| 0 (none) | 2.5 | 4,707.6 | |

  The Rust hc spends 465 CPU s on whole chr22 at one thread, so level 5 would save about 3%, level 1
  about 5%. Left at the default (Joe to decide).
- GKL: htslib does not use Intel's GKL. GKL's compression (IntelDeflater, ISA-L/zlib-based) is a Java/JNI
  library for htsjdk; the Rust hc compresses with libdeflate through htslib's settings.

### Options the CI tests need; GATK's output-name rule (2027-01-01, Joe)

- Joe: no joint calling in the Rust hc (several -I, --emit-ref-confidence NONE): scantk's pipeline never
  runs it (the goal is the parts scantk's single-cell analysis uses, not GATK in Rust). tests/e2e's joint
  passes run on the Java hc (SCANTK_RUST_HC=0); its per-cell GVCF passes use the default (Rust) hc, now also
  from the cell's CREV.
- --max-reads-per-alignment-start N (GATK's default 50; 0: no downsampling): the positional downsampler's
  target (settings "configure"). tests/hc/units.sh runs with the Rust hc at 2. per_contig_random.sh: its
  non-random solo/both runs use the Rust hc; random downsampling (-Dscantk.downsampling=random) and
  --per-contig-random-state false exist only in the Java hc, so those runs use it. bin/scantk refuses
  -Dscantk.* in --java-options with the Rust hc (they select Java test modes and would be ignored).
- Sequence dictionary check (GATK's SequenceDictionaryUtils as HaplotypeCaller runs it): contigs named by
  both the reads and the reference have equal lengths and the same relative order, at least one is shared,
  and for CRAM the reference holds every contig of the reads' header (htsjdk's CRAM rule). The tests'
  chr22-only reference fails that last rule for CRAM/CREV input, as in GATK:
  --disable-sequence-dictionary-validation [true] skips the check.
- crev: input: bin/scantk puts build/ on HTS_PATH (the hfile_crev plugin) for the Rust hc, and shim.c
  names the index (URL + ".crai") since htslib looks for a crev: URL's index as a local file.
- Output by name, as htsjdk's writer: .gz/.bgz BGZF with a .tbi; anything else plain text without an index
  (GATK adds a Tribble .idx, which nothing in scantk reads); .bcf refused.
- Local CI on rust-hc after these: make all, _test, crev, preset, e2e (8 comparisons identical),
  per_contig_random, hc_sites, pack_read_span, units pass; libscantk-check pending (dev log). The
  walkthrough's 4643_neuron1 10 Mb hc (CRAM, --bulk) through the dictionary check: identical to before.

### Progress display (2027-01-01, Joe)

- Not GATK's progress meter (Joe). rust/hc/src/progress.rs, stderr only. On a terminal: a block redrawn
  every 0.25 s: an overall line (bar, %, units done, elapsed, time left, threads, CPU s, regions at the
  haplotype cap) and one line per worker thread (its unit's span, bar, %, time on the unit, active
  regions, regions at the haplotype cap), so a unit that stalls stands out. Otherwise: one line per
  finished unit that had an active region (thread, span, seconds, regions, active, at the cap); units
  without non-reference evidence are only counted, in a status line each minute.
- "At the haplotype cap": an active region where kbest returned --max-num-haplotypes-in-population paths
  for some graph (counted once per region).
- Workers keep their slot in a thread-local (no shared lock per region). PTA 10 Mb at -@4: records and I
  reads identical to the JVM's; CPU 131.3 s (130.0 before).

## --bulk forced sites read in place (2027-01-02)

`scantk hc --bulk B.crev` with the Rust hc passes one `--alleles crev:/abs/B.crev!/bulk/CHROM.forced.vcf.gz` per
bulk and -L chromosome; no temp directory, unzip, tabix or bcftools. The members are stored (not deflated) in the
zip, so htslib reads them through the crev: plugin; sk_tbx_open loads the stored `.tbi` member by name (without
HTS_IDX_SAVE_REMOTE, which looked for a local copy). `--alleles` is repeatable in scantk-hc-rs: the union of the
files, sorted by position; at one position the files' records in the order given (each file's in its own
order); a record with the same POS, REF and ALT list as one already kept is dropped. (bcftools concat -a -D, the
old path, orders and keeps duplicates in a way that depends on the file order and htslib's synced reader; not
mimicked.) A single file is read as is. The launcher still checks each member and its .tbi exist and that the
bulk's interval.txt covers -L. The Java hc keeps the extract + concat path (one --alleles file).

Check (runs/rusthc/wt/inplace.sh, 10 Mb, -@ 4): 4643_neuron1-3 (+4643_liver) and 1465_neuron12 (+1465_heart)
GVCFs identical to the temp-file path; 4643_neuron1 with both bulks identical to the concat -a -D file as one
--alleles (and different from one bulk). The per-cell extract/index/concat cost was 2-4 CPU s (bcftools concat).
