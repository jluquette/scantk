# scantk combine in Rust (collate's joint reassembly)

Started 2027-01-02. `scantk combine` (java/hc/src/io/github/jluquette/scantk/hc/ScantkCombine.java,
GATK's HaplotypeCaller and GenotypeGVCFs engines) is the last Java in the pipeline. collate region
runs it as a separate, single-threaded process for its joint reassembly (C4, rust/collate/src/reassembly.rs).
Whole chr22 with 2 samples: stages 1-3 about 100 s, rescoring + indel stage about 400 s (indel
regions 231 s), genotyping several minutes more, all on one thread.

## Decisions (Joe, 2027-01-02)

- **Exact.** The Rust port must give the same per-allele results as Java combine. Where a difference
  comes from math libraries (JVM vs libm), use lookup tables as for the hc (jvm_math.rs); they can be
  removed later.
- **Order: least development risk first**, not the biggest speedup first. Each step is checked
  against Java before the next starts; Java stays the production path until the port is complete.
- **Scope**: see "What is ported" below.

## What combine does (collate's default, --reassembly s1)

Inputs from collate (OUT.collate.reassembly.d/): per sample a GVCF slice (region +- 1 kb, copied out
of the CREV), its reads (CRAM, or the CREV's reads), the reference, dbSNP, and extra_alleles.vcf
(the sharing test's indel gains, forced in two rounds). Outputs read back by collate: combine.vcf
(per-sample AD, AD_MMQ1, DP, DP_MMQ1, GT, SCR per allele), indel_intervals.tsv, locus_metrics.tsv
(the bulk's counts after rescoring), combine.log.

1. candidates: every alt allele in any GVCF, normalized (the union)
2. pileup: per sample, reads showing each candidate; indel evidence windows from read CIGARs
3. filter: kept alleles (finder PL, reads in another cell, --min-cell-alt-reads 2 with the bulk
   exempt); each sample's lacking positions; indel intervals and which cells assemble in each
4. shared rescoring: one assembly per region (bulk + top --rescore-finders finders, --max-haplotypes
   32, branch pruning SCANTK_PRUNE=1 with the bulk exempt); each lacking sample scored against it;
   its records replace the sample's GVCF records there
5. indel stage: one multi-sample HaplotypeCaller pass over the indel intervals (screened assembly,
   every sample genotyped, a MAPQ >= 1 scoring for AD_MMQ1)
6. genotyping: CombineGVCFs merge + multi-sample GenotypeGVCFs of the patched records, stage 5's
   calls added

Stages 4 and 5 share one pass over the reads ("decode once").

## What is ported

Only what collate's default path runs. s0, s1 and s2 differ only in --rescore-finders (0, 1, 2
finder cells added to the bulk's reads for each shared assembly); the port takes that number as a
parameter, so all three come along. The other collate modes (all, maxc, default, h2, e1-e3) and the
combine options only they or old experiments use (--indel-events, activity sidecars, pooled
rescoring, --screen-ref-gq, --exclude-positions, diagnostics, decode-once off, per-region queries)
are not ported: they stay runnable through Java combine until Java is removed.

## Steps

0. Reference outputs and a checker. Java combine runs kept (SCANTK_COLLATE_KEEP=1) on the walkthrough's
   two 5 Mb regions (6 samples, CRAM and I-read CREV read sources) and the e2e NA12878 slice; a PTA
   region later. The checker compares what collate uses: per allele and sample the six counts and GT,
   the indel intervals, the bulk's post-rescoring counts. Java dumps of stages 1-3 (union, lacking
   positions, intervals, screens) and of stage 4's patched records, for the steps below.
1. Stages 1-3 in Rust, checked against the Java dump.
2. Stage 6 on the Java stage 1-5 results (dumped), checked against combine.vcf.
3. Stage 4, checked against the dumped patched records. Sub-steps (2027-01-02):
   3a. Java dump stage5.haps.tsv: each shared region's recorded pooled haplotypes (span, padded span,
       reference span, start, cigar, score, kmer, bases).
   3b. Rescoring regions (lacked positions outside indel intervals, +-25, merged; every position active, so
       GATK's band-pass profile cuts them at 300 bp) and the pooled assembly: every sample's reads at
       MAPQ >= 60 (HC filters, one positional downsampler), finalized as HC does, assembled from the
       participants' reads only (bulks, and --rescore-finders finders), with per-sample edge counts and
       ScantkBranchPrune (SCANTK_PRUNE=1, bulks exempt), at most --max-haplotypes per graph. Checked
       against 3a's haplotypes.
   3c. Each lacking cell scored against the recorded haplotypes: its own reads (HC filters, its own
       positional downsampler and random stream from the stage-4 start state), the region forced to the
       recorded span, HaplotypeCaller's callRegion with assembly replaced by the haplotypes (source.rs
       flow), with the MAPQ >= 1 pass; records at the cell's lacked loci become its patches. Checked
       against stage5.override.*; then stage 6 on Rust patches, against combine.vcf.
4. Stage 5, checked against the indel-interval calls in combine.vcf. Sub-steps (2027-01-02): stage 5 is
   one joint HaplotypeCaller (VCF mode, every sample) over the indel intervals, assembly screened to each
   interval's assembling cells and the bulks.
   4a. Java dumps stage5.indelregions.tsv (each region's spans, reads, assemblers, raw call count, haplotype
       count) and stage5.indelhaps.tsv (its haplotypes).
   4b. The regions: isActive over every sample's pileup (per-sample ref-vs-any likelihoods in GATK's
       sample order, a Java HashMap's; one sample: the single-sample posterior, else calculateGenotypes at
       confidence 4), the band-pass profile over the intervals, read fill. Checked against 4a's spans.
   4c. The assembly (screen, ScantkBranchPrune, --max-haplotypes): checked against 4a's haplotypes.
   4d. Joint genotyping in VCF mode with every sample's reads, the MAPQ >= 1 pass, VCF-mode annotations
       (AC/AF/AN, DP, QD with GATK's random jitter from the stage-4 start state, FS, SOR, MQ, rank sums,
       ExcessHet, InbreedingCoeff, dbSNP), QUAL >= --indel-min-qual inside an interval, SCANTK_NHAP/HAPCAP.
       Checked against stage5.indelcalls.vcf, then combine.vcf with everything from Rust.
5. In collate, in process: CREV members and reads read in place, one pass over each sample's reads,
   no temporary files; windows cut where no indel interval or rescoring region crosses, run in
   parallel with -@; output independent of -@. Java combine kept behind a test switch until Joe signs off.
6. Java removal (needs Joe): scantk combine, scantk gatk, the Java hc path, the GATK jar and the
   GATK/htsjdk copies.

## Log

- 2027-01-02: step 0 started: runs/combine_rs/ref (walkthrough regions, Java combine files kept).
  Java combine got SCANTK_COMBINE_DUMP=DIR (test only): stage3.* after the filter, stage5.* after rescoring
  and the indel stage (union with kept/dropped, intervals with assembling cells, shared regions, per-sample
  candidates/pileups/lacking/windows, rescored records and indel calls as VCF). With it on, both regions'
  .collate files equal the walkthrough check's member for member (locus metrics: only the timing columns).
  Java: part1 456 CPU s, 2.4 GB; part2 556 CPU s, 3.1 GB (whole collate region, -@ 2).
- 2027-01-02: step 0 done: tools/combine_cmp.py (scan2/tools) compares a Java and a Rust run directory;
  runs/combine_rs/ref/java{1,2} hold the reference (dumps + combine.vcf, indel_intervals.tsv,
  locus_metrics.tsv), runs/combine_rs/rs.sh N runs the Rust combine on the same inputs.
- 2027-01-02: step 1 done: rust/hc/src/combine.rs, `scantk-hc-rs combine` (the arguments collate gives
  Java combine; s0-s2 only, other options refused). Stages 1-3 equal Java's on both regions: union with
  kept/dropped (13,055 and 17,641 rows), indel intervals with their assembling cells (2,359 and 3,083), per
  sample candidates, pileups, lacking positions and windows (158,159 and 233,838 rows). CPU: Rust 33.5 and
  41.7 s (one thread, including reading); Java's stages 1-3 took 57 s of wall time on region 1.
- 2027-01-02: step 2 done: rust/hc/src/combine6.rs, stage 6 (the GVCF merge and GenotypeGVCFs' regenotypeVC
  and annotations, then the AD_MMQ1/DP_MMQ1 pass). Test mode: SCANTK_COMBINE_FROM=DIR (a Java
  SCANTK_COMBINE_DUMP) takes Java's stage 1-5 results (kept/dropped positions, indel intervals, rescored
  records, indel calls) and GATK's java.util.Random state at stage 6 (Java dump stage5.random.tsv, new:
  QualByDepth's jitter draws from it after stage 5's draws). combine.vcf record text equals Java's on both
  regions (9,327 and 11,384 records; every field, QUAL, ID, INFO). Found on the way: Java builds the merger
  with callGTAlleles, so informative GVCF genotypes keep their call through the merge (best match to the
  original alleles) and a GQ-0 hom-ref without depth is left bare. GVCFs are read through tabix 100 kb at a
  time (the slices are per base: 5 M records per sample per 5 Mb); 1.5 GB peak. CPU: stage 6 about 45-50 s
  per region (Java reports 41-43 s): not faster yet; per-base GVCF parsing is the likely cost (step 5).
  Not exact yet: the header (step 5). InbreedingCoeff (10+ samples) is ported but untested (6 samples).
  geno::calculate_genotypes_opt (samples without likelihoods) and annot::genotype_counts (shared by
  ExcessHet and the new InbreedingCoeff); make test and make e2e pass. To do with step 4: stage 5 and
  stage 6 need separate GenotypingEngine deletion memory (geno::upstream_save/restore).
- 2027-01-02: step 3 done: rust/hc/src/combine4.rs, stage 4 (shared rescoring) as decodeOnce runs it. 3a: Java
  dumps stage5.haps.tsv (each shared region's recorded pooled haplotypes) and stage4.random.tsv. 3b: the
  rescoring regions (band-pass profile, every position active), the pooled read stream (every sample's
  reads merged in htsjdk's coordinate order, HC filters at --mmq, one positional downsampler), finalizeRegion,
  the participants screen, and the assembly with per-sample edge counts and ScantkBranchPrune (asm/rt.rs
  branch_prune; settings from SCANTK_PRUNE*) at --max-haplotypes per graph: every recorded region equals
  Java's (2,232 and 2,207 regions; bases, cigar, score bits, kmer). 3c: each lacking cell through the Rust hc
  flow (source.rs score_region: callRegion with the recorded haplotypes replayed, the union as given
  alleles, dbSNP, the MAPQ >= 1 pass; BP_RESOLUTION as Java's rescoring engine), each cell with its own
  upstream-deletion state: every override record's text equals Java's (2,912 and 3,112). Stage 6 on the Rust
  overrides (and Java's stage 5): combine.vcf equals Java's on both regions (checker: SAME, 0 other
  differences). Found: combine downsamples in scantk's non-random mode (read-name hash), so GATK's random
  state does not matter in stage 4; hc's SCANTK_HC_NHAP INFO key is off in combine (geno::set_nhap).
  Known, not modelled: ReadTape's catch-up drops a cell's not-yet-read reads ending below the tape floor
  before its downsampler sees them; that could change downsampling only where reads of one start span more
  than ~2 kb. CPU (one thread, wall = CPU): assembly 7.5 / 8.8 s (Java 12.0 / 13.4), scoring 14.2 / 24.6 s
  (Java 7.2 / 9.0): the Rust scoring decodes each cell's reads again and sets up an engine per cell; step 5
  decodes once. make test and make e2e pass.
- 2027-01-02: step 4 done: rust/hc/src/combine5.rs, stage 5 (the joint indel stage) as decodeOnce runs it with
  --indel-regions activity. 4a: Java dumps stage5.indelregions.tsv and stage5.indelhaps.tsv. 4b: the regions
  from HaplotypeCallerEngine.isActive's multi-sample path (activity.rs at_ms: per-sample ref-vs-any
  likelihoods as integer PLs, samples in splitContextBySampleName's HashMap order, calculateGenotypes on
  (N, <FAKE_ALT>) at confidence 4 with its own deletion memory) over the pooled stream: every region's
  spans, read count and screen equal Java's (4,520 and 6,034). 4c: the screened assemblies: every region's
  haplotypes equal Java's (2,361 and 3,086 assembled). 4d: the assembly replayed through the hc flow in VCF
  mode over a Source holding every cell's read groups (samples in name order), the MAPQ 1-59 reads of all
  cells for AD_MMQ1/DP_MMQ1, records built from annotate_call (MQ from RAW_MQandDP, QD with GATK's jitter,
  FS/SOR, AC/AF/AN, MLEAC/MLEAF, InbreedingCoeff), QUAL >= 30 inside an interval, SCANTK_NHAP/HAPCAP: every
  kept call's text equals Java's (2,119 and 2,982). Then combine.vcf with stages 4 and 5 from Rust (stage 6
  still reads Java's stage 1-3 bookkeeping): checker SAME on both regions (0 other differences).
  Found on the way: (1) --panel-sample: ScantkPanel (the run samples alone decide the call; panel samples
  genotyped at its alleles) is now geno::calculate_genotypes_panel. (2) dbSNP matching lacked Event's
  minimal representation (common suffix) for biallelic pieces; hc's GVCF calls are never biallelic
  (<NON_REF>) so only dbSNP records were affected there: a latent hc difference from Java for biallelic
  dbSNP records such as CTT/CT, now fixed (dbsnp.rs minimal). (3) In VCF mode FisherStrand/SOR take every
  sample's strand table, called or not (no SB genotype field): annot::set_sb_uncalled. (4) GQ written
  capped at 99. (5) combine did not set flush-to-zero before PairHMM (hc does, as GKL does for GATK): the
  float kernel ran on denormals, 6x slower in the indel stage (262 -> 44 s genotyping on region 1) and
  also the cause of stage 4 scoring's slowness (14.2 -> 10.9 s); output unchanged. The GATK generator's
  stage-4 state is its initial seed (47382911): nothing draws before stage 4.
  CPU, whole Rust combine (one thread): 179 / 259 s, peak 2.9 / 3.4 GB (Java 359 / 489 s, 2.4 / 3.3 GB).
  Stage 5: 58 / 111 s (Java: 40 s wall with 4 PairHMM threads on region 1). Memory is higher than it needs
  to be: the indel stage keeps every pooled read of a work interval (no store compaction yet; step 5).
  make test and make e2e pass.
- 2027-01-02: step 5a: combine runs stages 1-6 from Rust's own state (no SCANTK_COMBINE_FROM, no Java files):
  stage 6 takes kept/dropped and the indel intervals from the works (Java leaves them unchanged after stage 3),
  GATK's generator at its initial seed; the header as ScantkCombine writes it (SCANTK_NHAP/HAPCAP, ##source);
  indel_intervals.tsv and locus_metrics.tsv are written. combine_cmp: all three files SAME on both regions
  (metrics without their timing columns). The one header difference: Java's ##scantkCommandLine lists every
  GATK argument and a date; Rust gives its own command line. CPU 184 / 264 s, peak 3.1 / 3.5 GB
  (Java 359 / 489 s). Next: in collate, in process, threaded; store compaction.
- 2027-01-02: step 5b: collate runs the Rust combine (build/scantk-hc-rs combine, same arguments, still a
  subprocess) for the s presets; the other presets keep Java; SCANTK_COLLATE_COMBINE=java|rust picks one
  (testing). Whole collate region on both walkthrough regions (runs/combine_rs/cr.sh) against the Java
  reference (ref/partN.collate), tools/collate_zipcmp.py: every member SAME (sites, samples, depth, nearmiss,
  locus metrics less timings); only the manifest's reassembly command/seconds and combine.log differ.
  Whole region CPU (user+sys): 254 / 343 s vs Java 456 / 556 s; peak 2.8 / 3.6 GB vs 2.4 / 3.1 GB.
  Next: in process and threaded (-@), store compaction (memory), then the GVCF slices (no temporary files).
- 2027-01-02: step 5c: stage 5 store compaction (combine5::compact, as source.rs's lean mode: reads neither
  the isActive pileup nor the region window can need are dropped; the kept list's last entry stays).
  Output SAME (all three files, both regions); combine peak RSS 3.06 / 3.52 GB -> 2.44 / 2.57 GB
  (Java 2.4 / 3.3 GB). CPU unchanged (189 / 274 s).
- 2027-01-02: step 5d: stage 6 parses GVCF records lazily (combine6::Lite: start, END, real ALT; the full
  parse only for records active at a genotyped position). Stage 6 53 -> 14.5 s; output SAME; combine CPU
  152 / 236 s (Java 359 / 489), peak 2.5 / 2.8 GB.
- 2027-01-02: step 5e: stage 1 reads each GVCF in 100 kb tabix windows (combine::tbx_each; the region's
  text is never held whole) and splits only lines with a real ALT. Candidates 18.5 -> 9.3 s; output SAME;
  combine CPU 139 / 218 s (Java 359 / 489). Stage times now (part 1): stages 1-3 18 s, stage 4 20 s,
  stage 5 59 s (likelihoods 41 s), stage 6 15 s.
- 2027-01-02: step 5f: combine --threads N (collate passes its -@): region_lik runs samples on scoped threads
  (geno::set_lik_threads; hc stays at 1), gathered in sample order. Nothing that draws from GATK's generator
  or carries state between regions runs in parallel, so output is independent of N. --threads 4: SAME;
  wall 108 -> 88 s / 168 -> 120 s, CPU 130 / 201 s. Limited by the bulk (most reads) being one sample.
- 2027-01-02: step 5g: stage 4 scoring runs cells in parallel (combine4::score_cell; own engine and
  upstream-deletion state per cell, thread-local geno settings, gathered in cell order). SAME at --threads
  1 and 4. --threads 4: stage 4 20 -> 14 s; wall 81 / 110 s, CPU 129 / 200 s; peak 3.1 / 2.8 GB (several
  cells' engines live at once).
- 2027-01-02: step 5h: stages 1-2 per sample in parallel (combine::par_map): each GVCF's candidates and
  each reads file's pileup into its own tables, merged in sample order (pileup merges are sums and set
  unions). SAME at --threads 1 and 4. --threads 4: stages 1-3 18 -> 8 s; wall 73 / 97 s (Java 359 / 489 CPU
  s, single-threaded), CPU 131 / 202 s.
- 2027-01-02: whole collate rerun at d301acc (cr.sh, -@ 2): every member SAME as the Java reference;
  CPU 198 / 276 s (Java 456 / 556), wall 107 / 147 s, peak 3.0 / 2.9 GB; reassembly 92 s of part 1's wall.
  Tried and reverted: stage 6 fetching every sample's next GVCF window in parallel (14.5 -> 13.8 s; the
  per-position sweep, not the reading, is stage 6's cost).
