# GenotypeGVCFs in Rust (stage C of docs/notes/ireads-plan.md)

`scantk-hc-rs genotype-gvcfs` (rust/hc/src/ggvcf.rs) replaces GATK GenotypeGVCFs for the one use scantk makes
of it: genotyping a donor's bulk from its own HaplotypeCaller GVCF, one contig at a time, with GATK's default
settings. Started 2027-01-02 while Joe was away ("please do as much work as you can toward the goal of
removing java, including beginning work on reimplementing GenotypeGVCFs").

## What it does

    scantk-hc-rs genotype-gvcfs -V SAMPLE.g.vcf.gz -O OUT.vcf.gz [--forced FORCED.vcf.gz] [-L CONTIG]

The input may be a file or a `crev:` URL (a CREV member). OUT gets the genotyped records, FORCED the
non-reference sites without genotypes (what `bcftools view --include 'GT="alt"' | bcftools view
--drop-genotypes` made from GATK's output); both get tabix indexes.

GenotypeGVCFs without `--include-non-variant-sites` walks the GVCF record by record. The port follows GATK
4.7.0.0's code path for a single-sample HaplotypeCaller GVCF:

1. ReferenceConfidenceVariantContextMerger.merge of one record: `<NON_REF>` leaves the alleles, PL and AD; the
   INFO values are re-read as numbers by their header type (flags and strings are dropped, so DB goes); AC,
   AF, AN, MLEAC, MLEAF and END are dropped. The ID is lost (calculateGenotypes builds a new record).
2. Records without INFO DP, without PLs, or with a GQ-0, DP-0 hom-ref genotype give nothing.
   GenotypingEngine.calculateGenotypes is the hc's own port (geno::calculate_genotypes), with GenotypeGVCFs'
   settings: heterozygosity 0.001, indel 1.25e-4, stdev 0.01, QUAL 30 to emit, at most 6 alternates,
   PREFER_PLS (equal to USE_PLS_TO_ASSIGN whenever the PLs are informative). Sites without a kept alternate
   allele, or with only `*`, give nothing (isProperlyPolymorphic, isSpanningDeletionOnly).
3. finalizeAnnotations: RAW_MQandDP becomes MQ. reverseTrimAlleles. Number=R/A FORMAT fields (AD_MMQ1) follow
   the kept alleles; Number=1 fields (DP_MMQ1, PGT, PID, PS) stay; SB is used, then dropped; PGT of a hom-var
   genotype becomes 1|1. A phased GT stays phased.
4. annotateContext: AC/AF/AN, FS (FisherExactTest with commons-math3's hypergeometric log-probabilities
   through SaddlePointExpansion), SOR, QD, ExcessHet. QD at or above 35 is replaced by 30 + 3 N(0,1), drawn
   from java.util.Random seeded 47382911 (GATK's Utils.getRandomGenerator), one draw per such site in file
   order: reproduced exactly, since each GenotypeGVCFs run is one contig (scantk-bulk-genotype runs one per
   contig). Rank sums, DP and the hc's own INFO (SCANTK_HC_NHAP) carry over as numbers.

Formatting is htsjdk's VCFEncoder (vcf.rs: formatVCFDouble, QUAL "%.2f" less ".00", INFO keys sorted,
FORMAT GT then sorted keys).

Not ported (refused with an error rather than guessed): more than one sample, symbolic alleles other than
`<NON_REF>`, a `<NON_REF>` that is not the last allele, multi-valued numeric INFO fields (the merger's
median), MIN_DP, and the Stirling error of non-integers (never needed for 2x2 tables).

## Checks

Records compared with GATK 4.7.0.0 GenotypeGVCFs output (tests/hc/genotype_gvcfs_cmp.sh on bulk CREVs, whose
bulk/CHROM.genotyped.vcf.gz came from GATK):

| bulk GVCF | records | multiallelic | with `*` | QD jittered | result |
|---|---|---|---|---|---|
| 4643_liver chr22 (hc_threads) | 57,551 | not counted | not counted | 16,692 | identical |
| 4643_liver chr22 (walkthrough v5) | 15,664 | 239 | 54 | 4,644 | identical |
| Bulk_NA12878 chr22 | 55,744 | 776 | 121 | 11,760 | identical |
| 1465 bulk chr1 | 322,584 | 3,687 | 692 | 120,372 | identical |
| 4638 bulk chr1 | 342,412 | 5,127 | 961 | 94,584 | identical |

The forced files name the same sites and alleles as the bcftools ones; their INFO text is GATK's formatting
(bcftools reprints the numbers, e.g. 0.500 as 0.5, QUAL 704.60 as 704.6). Only hc --bulk reads them, for the
alleles.

Cost, Bulk_NA12878 chr22 (51.3 M GVCF records): GATK 233.5 CPU s, 1.1 GB peak RSS; scantk 14.2 CPU s, 14 MB.
chr1: about 70 CPU s.

tests/hc/hcpileup.sh: `hcpileup --is-bulk` (in-process) equals `pack --is-bulk` with the Rust genotyper
member by member, and its records equal `pack --is-bulk` with `SCANTK_BULK_GENOTYPER=gatk` (GATK + bcftools).

## Where it runs

- `scantk hcpileup --is-bulk`: in the hc's writer, as the GVCF is written (Joe, 2027-01-02, "option 2"). The
  workers set aside the lines with an ALT other than `<NON_REF>` alone (ggvcf::wanted, about 0.1% of lines);
  the writer, which takes units in output order, genotypes them (ggvcf::Stream) and, when it closes a
  contig's GVCF member, writes bulk/CHROM.genotyped.vcf.gz and bulk/CHROM.forced.vcf.gz with their indexes
  straight into the CREV (crevout:). Per contig, QD's random draws restart, as in one GenotypeGVCFs run per
  contig. No temporary files, no second read of the GVCF. Cost on the writer: about 1.3 CPU s per chr22
  (67,692 lines genotyped, outputs compressed), about 20 s per genome. pack adds only bulk/CHROM.interval.txt.
  Whole chr22 (4643_liver, -@ 8, 129 units): records identical to GATK's bulk/22.genotyped.vcf.gz of the
  Dec 31 bulk CREV and to genotype-gvcfs on the written GVCF; both indexes equal tabix's.
- `scantk-tools pack --is-bulk`: libexec/scantk-bulk-genotype runs `scantk-hc-rs genotype-gvcfs` when
  build/scantk-hc-rs exists (Linux x86-64), else GATK + bcftools; `SCANTK_BULK_GENOTYPER=gatk` forces GATK
  (tests).
- The manifest's bulk block names the genotyper.

## Left

- `scantk gatk GenotypeGVCFs` stays available (bin/scantk) for comparisons.
