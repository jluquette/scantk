#!/usr/bin/env bash
# scantk hc --unit-size (threading step 3, docs/notes/hc-threading.md 6.2): a contig traversed as work
# units, each cut where it and its neighbour provably agree, gives output identical to one traversal:
#
#   tests/hc/units.sh [OUTDIR]
#
# On the bundled PTA cell with --max-reads-per-alignment-start 2 (the downsampler works hard) and
# --i-reads-output: fixed units of 3 kb, random units of 1-3 kb and 1-1000 bp, 4 threads (random 1-2 kb
# units), and two intervals.
# GVCF records and I reads must equal the run without units; the run itself fails if a handover check
# fails. Needs samtools on PATH, and `make` run first. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/units}
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"

run() {
    local o=$1; shift
    "$ROOT/bin/scantk" hc --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R "$DATA/ref22.fa.gz" --dbsnp "$DATA/dbsnp.vcf.gz" \
        -I "$DATA/PTA_NA12878_C1.bam" --dont-use-soft-clipped-bases --minimum-mapping-quality 1 --call-mmq 60 \
        --min-base-quality-score 10 --emit-ref-confidence BP_RESOLUTION --max-reads-per-alignment-start 2 \
        --i-reads-output "$o.ireads.bam" -O "$o.g.vcf.gz" "$@" > "$o.log" 2>&1 \
        || { tail -20 "$o.log" >&2; echo "units: scantk hc failed ($o)" >&2; exit 1; }
    gzip -dc "$o.g.vcf.gz" | grep -v '^#' > "$o.txt"
    samtools view --no-PG "$o.ireads.bam" > "$o.ireads.sam"
}
L=(-L 22:25300001-25325000)
L2=(-L 22:25300001-25311000 -L 22:25311101-25325000)
run ref "${L[@]}" &
run fixed "${L[@]}" --unit-size 3000 &
run rand "${L[@]}" --unit-size 1500 --unit-random-cuts 1 &
run tiny "${L[@]}" --unit-size 500 --unit-random-cuts 2 &
run thr "${L[@]}" --threads 4 --unit-size 1000 --unit-random-cuts 4 &
run ref2 "${L2[@]}" &
run two "${L2[@]}" --unit-size 1500 --unit-random-cuts 3 &
wait
fail() { echo "units: FAIL: $*"; exit 1; }
[ -s ref.txt ] || fail "no output"
for o in fixed rand tiny thr; do
    cmp -s ref.txt $o.txt || { diff ref.txt $o.txt | head -5; fail "GVCF differs with units ($o)"; }
    cmp -s ref.ireads.sam $o.ireads.sam || fail "I reads differ with units ($o)"
done
cmp -s ref2.txt two.txt || { diff ref2.txt two.txt | head -5; fail "GVCF differs with units over two intervals"; }
cmp -s ref2.ireads.sam two.ireads.sam || fail "I reads differ with units over two intervals"
units() { grep -o 'in [0-9]* units' "$1.log" | awk '{print $2}'; }
echo "units: PASS ($(wc -l < ref.txt) records, $(wc -l < ref.ireads.sam) I reads identical with $(units fixed), $(units rand), $(units tiny) units, 4 threads; two intervals with $(units two))"
