# NA12878 test slice

A 25 kb window of chr22 (b37: 22:25,300,001-25,325,000) from three NA12878
samples, for the quick end-to-end test (`tests/e2e/run.sh`) run in CI. About
1.3 MB in all. GATK calls 68 records here at MAPQ 60 and 73 at MAPQ 1,
including 25 indels, and gives identical calls on these slices as on the full
chr22 files.

| File | Sample | SRA run | Amplification |
|---|---|---|---|
| `Bulk_NA12878.bam` | bulk | SRR8438299 | none |
| `PTA_NA12878_C1.bam` | single cell C1 | SRR8438254 | PTA |
| `SCMDA_NA12878_C1.bam` | single cell C1 | SRR8438275 | MDA |

Data: Gonzalez-Pena et al., "Accurate genomic variant detection in single
cells with primary template-directed amplification", PNAS 2021
(BioProject PRJNA514916). NA12878 is a publicly available reference sample,
consented for open release.

- Reads: chr22 dumped from SRA (GRCh37 coordinates), given the 86-contig
  `human_g1k_v37_decoy` header, one read group per sample, and MD/NM tags
  from `samtools calmd`; then reads overlapping 22:25,299,001-25,326,000.
- `ref22.fa.gz`: contig 22 of `human_g1k_v37_decoy.fasta`, with every base
  outside 22:25,290,001-25,335,000 replaced by N (bgzip, `.fai`, `.gzi`,
  `.dict`).
- `dbsnp.vcf.gz`: dbSNP b147 common variants
  (`common_all_20180423.vcf`, b37) in the same window.

`make.sh` rebuilds all of it from the full files.
