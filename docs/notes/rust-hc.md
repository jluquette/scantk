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
