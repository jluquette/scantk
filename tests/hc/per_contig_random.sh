#!/usr/bin/env bash
# A contig's scantk hc output must not depend on which other contigs the run covers
# (--per-contig-random-state, the default):
#
#   tests/hc/per_contig_random.sh [OUTDIR]
#
# GATK's downsampler draws from one process-wide random generator whose state carries from
# contig to contig. On the bundled slice copied to a second contig (22b, before 22 in the
# dictionary), with --max-reads-per-alignment-start 2 so the downsampler draws often:
#   - contig 22 from a 22b+22 run must equal a 22-only run (per-contig state);
#   - with --per-contig-random-state false it must differ (the test can see the problem).
# Needs samtools on PATH, and `make` run first. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/per-contig-random}
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"

# Reference with 22b (a copy of 22) first, then 22.
(gzip -dc "$DATA/ref22.fa.gz" | sed -e 's/^>22$/>22b/' -e 's/^>22[[:space:]].*/>22b/'; gzip -dc "$DATA/ref22.fa.gz") > ref.fa
samtools faidx ref.fa
samtools dict ref.fa > ref.dict 2> /dev/null

# The MDA cell's reads on both contigs.
B=$DATA/SCMDA_NA12878_C1.bam
(samtools view -H "$B" | grep -v '^@SQ'
 printf '@SQ\tSN:22b\tLN:%s\n@SQ\tSN:22\tLN:%s\n' "$(cut -f2 ref.fa.fai | head -1)" "$(cut -f2 ref.fa.fai | tail -1)"
 samtools view "$B" | awk -F'\t' 'BEGIN { OFS = "\t" } { print; $3 = "22b"; $1 = "b_" $1; print }') \
    | samtools sort -o two.bam - 2> /dev/null
samtools index two.bam

L=(-L 22b:25300001-25325000 -L 22:25300001-25325000)
run() {
    local o=$1; shift
    "$ROOT/bin/scantk" hc --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R ref.fa -I two.bam \
        --dont-use-soft-clipped-bases --minimum-mapping-quality 1 --call-mmq 60 --min-base-quality-score 10 \
        --emit-ref-confidence BP_RESOLUTION --max-reads-per-alignment-start 2 "$@" -O "$o.g.vcf.gz" > "$o.log" 2>&1 \
        || { tail -20 "$o.log" >&2; echo "per-contig-random: scantk hc failed ($o)" >&2; exit 1; }
}
run solo -L 22:25300001-25325000 &
run both "${L[@]}" &
run carry "${L[@]}" --per-contig-random-state false &
wait
for o in solo both carry; do gzip -dc "$o.g.vcf.gz" | awk -F'\t' '$1 == "22"' | cut -f1-2,4,5,8,10 > "$o.22.txt"; done
[ -s solo.22.txt ] || { echo "per-contig-random: FAIL (no output)"; exit 1; }
if ! cmp -s solo.22.txt both.22.txt; then
    echo "per-contig-random: FAIL: contig 22 differs between a 22-only run and a 22b+22 run"
    diff solo.22.txt both.22.txt | head -5
    exit 1
fi
if cmp -s solo.22.txt carry.22.txt; then
    echo "per-contig-random: FAIL: with the random state carried, contig 22 did not change (test not sensitive)"
    exit 1
fi
echo "per-contig-random: PASS ($(wc -l < solo.22.txt | tr -d ' ') records identical; $(diff solo.22.txt carry.22.txt | grep -c '^<') differ when the state is carried)"
