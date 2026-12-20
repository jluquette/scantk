#!/usr/bin/env bash
# scantk hc-sites refuses GVCFs that do not cover a whole chromosome:
#
#   tests/hc/hc_sites.sh [OUTDIR]
#
# Makes a 50 kb chromosome "mini" from the bundled slice (22:25290001-25340000, reads shifted onto
# it), runs scantk hc over all of it for the bulk and one cell, then:
#   - hc-sites -r mini on the whole GVCFs works;
#   - a cell GVCF missing the chromosome's end is refused, naming the first missing position;
#   - --partial accepts it;
#   - -r mini:1-20000 warns that the region is part of a chromosome.
# Needs samtools, bgzip and tabix on PATH, and `make` run first. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/hc-sites}
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"
fail() { echo "hc-sites: FAIL: $*"; exit 1; }

S=25290000; LEN=50000
(echo ">mini"; samtools faidx "$DATA/ref22.fa.gz" "22:$((S + 1))-$((S + LEN))" | tail -n +2) > ref.fa
samtools faidx ref.fa
samtools dict ref.fa > ref.dict 2> /dev/null
shift_reads() {  # BAM -> BAM on "mini": reads wholly inside the window, positions shifted
    (samtools view -H "$1" | grep -v '^@SQ'; printf '@SQ\tSN:mini\tLN:%s\n' $LEN
     samtools view "$1" "22:$((S + 1))-$((S + LEN))" | awk -F'\t' -v s=$S -v len=$LEN 'BEGIN { OFS = "\t" }
         { p = $4 - s; if (p < 1 || p + 300 > len) next
           $3 = "mini"; $4 = p
           if ($7 == "=" || $7 == "22") { $7 = "="; $8 = $8 - s; if ($8 < 1 || $8 > len) { $8 = 0; $7 = "*" } }
           print }') | samtools sort -o "$2" - 2> /dev/null
    samtools index "$2"
}
shift_reads "$DATA/Bulk_NA12878.bam" bulk.bam
shift_reads "$DATA/PTA_NA12878_C1.bam" cell.bam

hc() {  # hc NAME BAM [ARGS]
    local o=$1 b=$2; shift 2
    "$ROOT/bin/scantk" hc --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R ref.fa -I "$b" \
        --dont-use-soft-clipped-bases --minimum-mapping-quality 1 --call-mmq 60 --min-base-quality-score 10 \
        --emit-ref-confidence BP_RESOLUTION "$@" -O "$o.g.vcf.gz" > "$o.log" 2>&1 \
        || { tail -20 "$o.log" >&2; fail "scantk hc ($o)"; }
}
hc bulk bulk.bam &
hc cell cell.bam &
hc cellpart cell.bam -L mini:1-40000 &
wait

# A phased table with the bulk's het SNVs (the phase itself does not matter here).
(printf '#chr\tpos\trefnt\taltnt\tphasedgt\n'
 gzip -dc bulk.g.vcf.gz | awk -F'\t' '!/^#/ && length($4) == 1 && $5 ~ /^[ACGT],<NON_REF>$/ && $10 ~ /^0\/1:/ {
     split($5, a, ","); print $1 "\t" $2 "\t" $4 "\t" a[1] "\t" (n++ % 2 ? "0|1" : "1|0") }') | bgzip -c > phased.tsv.gz
tabix -s 1 -b 2 -e 2 -S 1 phased.tsv.gz

T=$ROOT/build/scantk-tools
$T hc-sites -c cell.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini -o whole.tsv.gz 2> whole.err \
    || { cat whole.err; fail "whole-chromosome GVCFs refused"; }
n=$(($(gzip -dc whole.tsv.gz | wc -l) - 1))
[ "$n" -gt 0 ] || fail "no rows from whole-chromosome GVCFs"
if $T hc-sites -c cellpart.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini -o part.tsv.gz 2> part.err; then
    fail "a cell GVCF missing mini:40001-$LEN was accepted"
fi
grep -q "no record at mini:40001" part.err || { cat part.err; fail "the refusal does not name mini:40001"; }
$T hc-sites -c cellpart.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini --partial -o partok.tsv.gz 2> partok.err \
    || { cat partok.err; fail "--partial refused"; }
$T hc-sites -c cell.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini:1-20000 -o sub.tsv.gz 2> sub.err \
    || { cat sub.err; fail "sub-chromosome region refused"; }
grep -q "WARNING: mini:1-20000 is part of a chromosome" sub.err || fail "no warning for a sub-chromosome region"
echo "hc-sites: PASS ($n rows on the whole chromosome; partial GVCF refused; --partial and sub-chromosome warning ok)"
