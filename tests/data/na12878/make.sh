#!/usr/bin/env bash
# Rebuilds the NA12878 test slice in this directory.
#
#   make.sh BAM_DIR B37_REF DBSNP_VCF
#
# BAM_DIR holds Bulk_NA12878.chr22.bam, PTA_NA12878_C1.chr22.bam and
# SCMDA_NA12878_C1.chr22.bam: chr22 of SRA runs SRR8438299, SRR8438254 and
# SRR8438275 (sam-dump --aligned-region 22, GRCh37 coordinates), given the
# 86-contig human_g1k_v37_decoy header, one read group per cell, and MD/NM tags
# from samtools calmd against B37_REF. Needs samtools, bgzip, tabix, python3
# and gatk on PATH.
set -euo pipefail
[ $# -eq 3 ] || { sed -n '2,12p' "$0"; exit 2; }
bams=$1 ref=$2 dbsnp=$3
cd "$(dirname "$0")"

LO=25290000 HI=25335000        # unmasked reference window (0-based, half-open)
READS=22:25299001-25326000     # reads kept: the test interval plus 1 kb each side

for b in Bulk_NA12878 PTA_NA12878_C1 SCMDA_NA12878_C1; do
    samtools view -b -o $b.bam "$bams/$b.chr22.bam" $READS
    samtools index $b.bam
done

# Contig 22 only, N outside the window: GATK sees the same sequence wherever
# the test reads, and bgzip shrinks the N runs to almost nothing.
samtools faidx "$ref" 22 | python3 -c "
import sys
lines = sys.stdin.read().split('\n', 1)
seq = lines[1].replace('\n', '')
s = 'N' * $LO + seq[$LO:$HI] + 'N' * (len(seq) - $HI)
out = ['>22'] + [s[i:i + 60] for i in range(0, len(s), 60)]
sys.stdout.write('\n'.join(out) + '\n')" > ref22.fa
rm -f ref22.fa.gz ref22.dict
bgzip ref22.fa
samtools faidx ref22.fa.gz
gatk CreateSequenceDictionary -R ref22.fa.gz -O ref22.dict
python3 -c "
import re; p = 'ref22.dict'; s = open(p).read()
open(p, 'w').write(re.sub(r'UR:[^\t\n]*', 'UR:ref22.fa.gz', s))"

awk -F'\t' -v lo=$LO -v hi=$HI '/^#/ || ($1 == "22" && $2 >= lo && $2 <= hi)' "$dbsnp" | bgzip > dbsnp.vcf.gz
tabix -f -p vcf dbsnp.vcf.gz
