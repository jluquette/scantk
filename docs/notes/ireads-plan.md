# Plan: `scantk hcpileup` (hc + pack in one binary) and I reads as the standard CREV reads (2027-01-02)

Status: plan; nothing implemented yet.

## Decisions (Joe, 2027-01-02)

1. One command, `scantk hcpileup`, replaces `scantk hc` followed by `scantk pack`, and runs as one binary (not a
   chain of commands). It reads the sample's CRAM and writes its CREV: the GVCF, the I reads, and pack's members.
   Name: "hc" says it assembles haplotypes (not samtools mpileup); "pileup" says it counts ref/alt support in one
   sample. Bulks use the same command (`--is-bulk`); a cell run is one cell plus one or more bulks (`--bulk`).
2. I reads are written on every run, with no option. They are a proper subset of the W reads, so a CREV holds one
   read set: the new **I scheme** (the default and, for hcpileup, the only one). W CREVs are no longer made.
3. I reads are stored as CRAM (the BAM of `--i-reads-output` was a prototype artifact). No I-read file on disk.
4. The XI/XE tags stay (about 5% of the I-read CRAM; below). Later, maybe more: PairHMM likelihoods as integer
   -10 log10 values (open item).
5. `collate` reads a panel sample's I reads by default and refuses a panel CREV without them; giving the reads
   explicitly (`--sample CREV,crev:CREV!/reads.cram`) overrides the refusal on purpose.
6. `crev make -s W` / `-s W0` stay as test tools (tests/crev, exactness ladder).

Standard approach: the run's own samples (bulk, cells) are read from their CRAMs in collate; other donors' samples
(the panel) from their CREVs' I reads. Every panel result in ireads-experiments.md (section 20 arms b/c, 23, 32, 37,
41) ran this way, with the I reads given by hand.

## Why W has no place

Nothing reads W once panel samples read I reads: collate reads the run's samples from CRAMs (run samples: W
refused), gather and refine read no reads. This replaces two earlier notes: I reads stored alongside W (2026-12-24),
and W CREVs as a pipeline side product for later panels (2026-12-30).

I reads are a subset of W by read: W drops unmapped, secondary, QC-fail, duplicate and MAPQ-0 reads; the hc's read
filters drop the same kinds, and I reads are chosen among the reads the hc kept after downsampling. Stored like W
(qualities in W's two levels), an I-scheme CREV holds exactly the W records of the I reads, plus XI/XE. Section 20:
binning the I reads moves the panel at 49 sites (arm c vs b).

## What hcpileup runs

```
scantk hcpileup --is-bulk [--donor D] -I BULK.cram -O bulk/BULK.crev      [-L ...] [-@ N]
scantk hcpileup -I CELL.cram --bulk bulk/BULK.crev [--bulk ...] -O crev/CELL.crev
```

- The hc part: today's Rust hc (SCAN2's defaults, `--bulk` forced sites read in place from the bulk CREVs, `-@ N`
  threads, progress display). Writes the GVCF members `hc/CHROM.g.vcf.gz(.tbi)` straight into the CREV.
- The I reads: collected as now (XI bits 1, 2, 4, 8 and XE), written as `reads.cram(.crai)` with W's binning, the RG
  tag, XI and XE. Sorted and deduplicated per contig.
- The pack part: evidence table, noise and germline background tables, depth tracks, manifest (pack.coverage,
  read_span), as pack writes them today, from the same CRAM.
- `--is-bulk`: also the bulk members (genotyped, forced, interval).
- Several pieces of one sample (per-chromosome runs): `scantk crev merge` joins piece CREVs into one (the checks
  pack -g makes today for GVCF parts). At about 2 to 2.5 h wall for a whole genome at 8 threads (estimate below),
  one run per sample is the normal case; pieces are for spreading one sample over cluster nodes.

Estimated whole-genome time at 8 threads, from measured Rust hc runs (docs/notes/rust-hc.md): Lodato MDA neuron
about 45,000 CPU s, 1.8 h wall (from whole chr1: 3,588 CPU s, 523 s wall); PTA cell about 62,000 CPU s, 2.5 h wall
(from whole chr22: 748 CPU s). pack added about 480 CPU s per sample on chr1 (about 13% of hc), mostly a second CRAM
decode that stage B removes.

## Stages

Status (2027-01-02): A built as below with one deviation, D done, B built in another form (below), then the single pass (below); C done; E next.
- A as built: the hc runs, then pack's pass (linked in, `pack -s I --i-reads`) finishes the CREV. Since the
  direct-to-CREV change (below) a cell's GVCFs go straight into the CREV; the I reads go to
  OUT.crev.tmp.ireads.bam (pack's pass reads them back), removed at the end. The
  GVCF header records the hcpileup command line; since B the manifest says `pack.gvcfs_from: "scantk hcpileup"`
  instead of naming the temporary GVCFs (gvcf_sources). tests/hc/hcpileup.sh (make e2e): members equal hc +
  `scantk-tools pack -s I` (CRAM up to its file id), reads = the hc's I reads with XI, scheme I + count.
  10 Mb (4643_neuron1, --bulk 4643_liver): 84.0 CPU s, 0.62 GB; --is-bulk (4643_liver): 235.8 CPU s, 2.3 GB.
- D: collate refuses a panel CREV whose reads are not scheme I unless READS is given (W, W0, K), and a run
  sample's I reads; tests in tests/hc/hc_sites.sh.
- B as built (not the planned single CRAM decode): profiling showed the second CRAM decode is only about 3.5 of
  pack's ~16 CPU s per 10 Mb; the rest was pack reading the GVCF text back, re-joining and re-indexing it, and
  re-checking it before deleting it. So instead:
  - pack's GVCF scan (the noise/germline tables and the positions to pile up) runs on the hc's lines as the hc
    writes them (c/tools/pack_scan.c; one counting table per hc thread, summed at the end). The positions are kept
    in a compact per-contig encoding, about 1.2 MB for whole chr22; pack takes them instead of reading the GVCF.
  - the hc writes one GVCF per contig (`--per-contig-output true`, with its own index); pack hard-links each one
    as the contig's member instead of rewriting and re-indexing it, and skips the delete check on a linked file.
  - measured: 10 Mb 83.8 -> 74.6 CPU s; whole chr22 (4643_neuron1, 4643_liver bulk, -@ 4) 297.2 -> 280.5 CPU s,
    peak RSS 977 -> 992 MB (the scan's memory does not grow with the region). Two contigs (21, 22, 2 Mb each,
    Lodato WGS CRAMs): cell and --is-bulk CREVs equal hc + pack member by member.
  - SCANTK_PK=0 turns the scan off (pack reads the GVCFs back; tests); SCANTK_PK_CHECK=1 checks the scan's fast
    reference-block parser against pack's general one on every line.
  - The single CRAM decode (the original B) is not planned. The decode itself is threaded (htslib pool: 3.5 CPU
    s, 0.9 s wall per 10 Mb at 4 threads); the pass's main loop is not, so the pass takes about 1.5 s wall per
    10 Mb at any -@ (about 7.5 min per genome). Joe then chose the single pass (below) over threading the pass.
- Direct to the CREV (Joe, 2027-01-02: one file for users, not efficiency). A cell's hcpileup writes its GVCF
  members (hc/CHROM.g.vcf.gz and .tbi) straight into OUT.crev.tmp as the hc produces them: an in-process htslib
  URL scheme "crevout:NAME" (c/crev/hfile_crevout.c) streams member NAME (crev_zip_begin/stream/end in
  c/crev/zipwrite.c: ZIP64 local sizes reserved, size and CRC patched at the end). After the hc the file is
  closed; pack reads the GVCF members in place (crev:OUT.crev.tmp!/hc/CHROM.g.vcf.gz##idx##...), adds its own
  members to the same file (crev_build's append) and renames it OUT.crev. Failures: the hc fails, nothing is
  left; pack fails, the hc's output is kept as one file, OUT.crev.partial (the GVCF members and
  hc/ireads.bam). --is-bulk keeps the per-contig GVCF files next to the output until the bulk's GenotypeGVCFs
  leaves Java (stage C): GATK reads them as files. Output identical to stage B (10 Mb; two contigs of the
  Lodato WGS CRAMs: equal to hc + pack); 10 Mb 74.7-75.0 CPU s, RSS 0.65-0.70 GB. Tests: tests/hc/hcpileup.sh
  (ZIP64 forced, both failures).
- Per-contig members, CREV format 3 (Joe, 2027-01-02: "split the reads.cram file per contig"; the evidence table
  too, "just for design consistency"). Every CREV pack makes (hcpileup, and scantk-tools pack with any scheme)
  holds reads/CONTIG.cram(.crai) and evidence/CONTIG.tsv.gz(.tbi), one per contig of the pass (a contig without
  reads gets a CRAM with only the header); the manifest's "reads" block lists the members and format_version is 3.
  `crev make` (a test tool) still writes one reads.cram (format 2). collate reads either layout (per region, the
  region's contig's members); `scantk crev url FILE.crev CONTIG` names a contig's reads. This is the layout the
  single-pass hcpileup will flush contig by contig. Records identical to format 2 (tests/hc/hcpileup.sh,
  hc_sites.sh, make test, make e2e).
- Single pass: done 2027-01-02 (Joe chose it over threading the second pass). The reads' reader (c/hc/shim.c)
  gives every record a worker decodes to the unit's pileup pass (c/tools/pack_scan.c, pk_unit_read): the reads
  starting in the unit's core (to the next unit's core) are counted (input, drops, depth changes), and the unit
  piles up its own GVCF lines' positions from every read of its query, keeping MAPQ-60 reads only until its output
  has passed them. The writer commits units in order (counts, depth, evidence rows as their positions become final)
  and, after each contig's GVCF member, writes the contig's depth/, evidence/ and reads/ members straight into the
  CREV (pk_contig_close; indexes built while writing; members opened while another streams wait in memory,
  c/crev/hfile_crevout.c). Partial contigs: the writer reads the padded span's edges beyond the hc's queries. The
  I reads keep the input's order (each read's place among the reads at its start). pack_main then reads no reads
  and writes the manifest and the small members (crev_build's external reads). No temporary files; one -L
  interval per contig. SCANTK_HCPILEUP_TWO_PASS=1 (tests) keeps the second pass.
  Identical CREVs (every member; CRAM up to its file id) to the two passes: tests/hc/hcpileup.sh (single unit);
  whole chr22 at -@ 6, 4643_liver --is-bulk 595 vs 632.5 CPU s (1.5 GB RSS) and 4643_neuron1 --bulk 277.6 vs
  288.1 CPU s (1.35 vs 1.27 GB); 22:25-35 Mb (edges) 87.2 vs 90.7 CPU s.

**A. One binary, two passes (exact against hc + pack).** scantk-hc-rs gains the hcpileup mode: the hc writes the
GVCF members and the I reads into a new CREV (zip writer from c/crev, linked in), then pack's C code, linked into the
same binary and called as a function, makes its pass over the CRAM and adds its members (reading the GVCF members it
needs from the open CREV). No temp files. Check: every member except reads.cram byte-identical (as data) to
`scantk hc` + `scantk pack` on the same inputs; reads.cram = the I reads (same records as `crev make -s W` on the
hc's I-read BAM, plus XI/XE).

**B. One CRAM decode (as planned; built differently, see Status).** pack's pileup, background and depth counting take reads from the hc's read stream (before
the hc's downsampling and MAPQ filter: pack counts every MAPQ-60 read, the hc keeps at most 50 per start). The
second pass goes away. Check: CREV identical to stage A; CPU and RSS measured.

**C. Bulk genotyping.** Done 2027-01-02: docs/notes/genotype-gvcfs.md (GenotypeGVCFs ported to Rust, identical
records; hcpileup --is-bulk genotypes in-process and writes straight into the CREV). The original plan: `pack --is-bulk` runs GATK GenotypeGVCFs on the bulk's GVCF (libexec/scantk-bulk-genotype,
through `scantk gatk`, a JVM). Until this stage, hcpileup --is-bulk starts that as a child process, so a bulk run is
not yet one binary. Stage C ports the single-sample GenotypeGVCFs SCAN2 needs (genotype + QUAL from the GVCF, the
non-reference sites) to Rust, exact against GATK (question 2).

**D. collate.** Panel samples: reads.cram of a scheme-I CREV by default; scheme W, W0 or K without an override
refused ("make this sample's CREV with scantk hcpileup, or give its reads with --sample CREV,READS"). Run samples:
unchanged (CRAM/BAM through --sample CREV,READS, or K; I refused like W).

**E. Docs and the old commands.** walkthrough.md rewritten around hcpileup (resent after the change); rust-hc.md,
hc-dev-log.md, presets notes; ireads-experiments.md gets a closing note. `scantk hc` and `scantk pack` kept or
removed (question 1).

## Tests

1. Unit (tests/, NA12878 slice): hcpileup CREV members vs hc + pack (stage A), identical after stage B; I reads
   written with no option, XI/XE present, CRAM; `crev merge` of two pieces = one run; collate takes a scheme-I panel
   sample, refuses a W one without an override, accepts it with one, refuses an I run sample.
2. Reproduce an experiment: one chr1 1 Mb region of section 41 (panel_single: 4643 + 28 panel samples). hcpileup the
   28 panel samples on the 10 Mb piece containing it (Rust, about 70 CPU s each), collate with the new defaults, and
   again with the current collate and the experiment's `S.K.crev<TAB>crev:S.I.crev!/reads.cram` lines. Expected:
   identical region files. Compared with scan2_rawcmp.py after collate_to_vcf.
3. Local CI (make test, make e2e) and the walkthrough (10 Mb).
4. One whole-genome hcpileup at 8 threads (Lodato neuron), to replace the estimate with a measurement.

## Existing files

Old W CREVs (walkthrough, Lodato runs) stay on disk; nothing is deleted. As panel samples they are refused without
an override; the experiments' override lines keep working.

## The XI/XE tags

- XI (bit flags, why the read was kept): 1 = its most likely haplotype carries an indel the read overlaps; 2 = that
  assignment is informative (best haplotype beats the second by 0.2 log10); 4 = the read's own CIGAR has an I or D;
  8 = companion (the best haplotype carries an indel the read does not overlap; the read is informative).
  1465_neuron12 chr1, first 2,000 reads: 4 46%, 7 (1+2+4) 35%, 5 (1+4) 10%, 3 4%, 1 4%, 8 and 12 under 1%.
- XE: the indel events behind bit 1, POS:REF:ALT.
- Cost (1465_neuron12, chr1, 2.47 M I reads, CRAM with full qualities): 220.4 MB with, 218.7 MB without, 1.67 MB;
  about 5% of that sample's binned I-read member (32.0 MB).
- Open item (Joe): PairHMM likelihoods as integers, e.g. 10 log10 of (best haplotype / next best) and of (best /
  reference haplotype), per read.

## Answered (Joe, 2027-01-02)

1. `scantk pack` is removed once hcpileup passes stage A. `scantk hc` stays, clearly marked as a development tool
   everywhere: web docs (reference, READMEs, walkthrough) and in-tool help (the usage printed by `scantk` and
   `scantk hc` with no arguments).
2. Stage C (Rust bulk genotyping) comes after stages A, B and D; the JVM child process meanwhile.
