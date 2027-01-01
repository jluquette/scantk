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
GKL 0.9.1's AVX-512/AVX2 kernel, vendored in c/gkl_sw, which GATK's SmithWatermanIntelAligner calls;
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
- c/gkl_pairhmm: GKL 0.9.1's PairHMM sources, unmodified, plus sk_gkl_pairhmm.cc doing what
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
- Next (4d ii-iv): likelihoods on Rust's own 4c reads (normalization, poorly-modeled filter), realignment,
  marginalization with the overlap filter and <NON_REF>, genotype likelihoods and calls, then phasing.
