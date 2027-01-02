#!/usr/bin/env bash
# A contig's scantk hc output must not depend on which other contigs the run covers:
#
#   tests/hc/per_contig_random.sh [OUTDIR]
#
# On the bundled slice copied to a second contig (22b, before 22 in the dictionary), with
# --max-reads-per-alignment-start 2 so the downsampler works hard:
#   - default (GATK's non-random, read-name-hash downsampling; docs/notes/hc-threading.md): contig 22
#     is the same from a 22-only run, a 22b+22 run and a 22b+22 run with the random state carried
#     (no random draws left to carry);
#   - -Dscantk.downsampling=random (GATK's random draws; only for comparisons with stock GATK): the
#     22-only and 22b+22 runs agree (--per-contig-random-state), and carrying the state changes
#     contig 22 (the test can see the problem);
#   - the two modes give different contig 22 (the downsampler really drops reads here).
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
# The default hc (Rust where built) runs the non-random solo and both runs. Random downsampling
# (-Dscantk.downsampling=random) and --per-contig-random-state false exist only in the Java hc, so those
# runs use it (SCANTK_RUST_HC=0).
run() {
    local o=$1 mode=$2 jo="-Xmx1g -XX:ParallelGCThreads=1" java=; shift 2
    [ "$mode" = random ] && jo="$jo -Dscantk.downsampling=random" && java=1
    case " $* " in *" --per-contig-random-state false "*) java=1 ;; esac
    SCANTK_RUST_HC=${java:+0} "$ROOT/bin/scantk" hc --java-options "$jo" -R ref.fa -I two.bam \
        --dont-use-soft-clipped-bases --minimum-mapping-quality 1 --call-mmq 60 --min-base-quality-score 10 \
        --emit-ref-confidence BP_RESOLUTION --max-reads-per-alignment-start 2 "$@" -O "$o.g.vcf.gz" > "$o.log" 2>&1 \
        || { tail -20 "$o.log" >&2; echo "per-contig-random: scantk hc failed ($o)" >&2; exit 1; }
}
for mode in nonrandom random; do
    run solo.$mode $mode -L 22:25300001-25325000 &
    run both.$mode $mode "${L[@]}" &
    run carry.$mode $mode "${L[@]}" --per-contig-random-state false &
done
wait
for o in solo both carry; do for mode in nonrandom random; do
    gzip -dc "$o.$mode.g.vcf.gz" | awk -F'\t' '$1 == "22"' | cut -f1-2,4,5,8,10 > "$o.$mode.22.txt"
done; done
fail() { echo "per-contig-random: FAIL: $*"; exit 1; }
[ -s solo.nonrandom.22.txt ] && [ -s solo.random.22.txt ] || fail "no output"
for o in both carry; do
    cmp -s solo.nonrandom.22.txt $o.nonrandom.22.txt \
        || { diff solo.nonrandom.22.txt $o.nonrandom.22.txt | head -5; fail "non-random mode: contig 22 differs between the 22-only run and '$o'"; }
done
cmp -s solo.random.22.txt both.random.22.txt \
    || { diff solo.random.22.txt both.random.22.txt | head -5; fail "random mode: contig 22 differs between a 22-only run and a 22b+22 run"; }
cmp -s solo.random.22.txt carry.random.22.txt && fail "random mode: with the random state carried, contig 22 did not change (test not sensitive)"
cmp -s solo.nonrandom.22.txt solo.random.22.txt && fail "the two downsampling modes gave the same contig 22 (downsampling not exercised)"
n=$(wc -l < solo.nonrandom.22.txt | tr -d ' ')
echo "per-contig-random: PASS (non-random: $n records identical in all three runs; random: identical per contig," \
     "$(diff solo.random.22.txt carry.random.22.txt | grep -c '^<') differ when the state is carried;" \
     "$(diff solo.nonrandom.22.txt solo.random.22.txt | grep -c '^<') differ between the modes)"
