#!/usr/bin/env bash
# Quick end-to-end exactness check (about a minute), run in CI:
#
#   tests/e2e/run.sh [OUTDIR]
#
# On the bundled NA12878 slice (tests/data/na12878), runs gatk HaplotypeCaller
# at MAPQ 60 and at MAPQ 1, and one `scantk hc` pass writing both thresholds,
# all three at once; then requires each scantk output to be record-for-record
# identical to GATK's on this machine. Needs gatk 4.7.0.0 and python3 on PATH,
# and `make` run first. Exits 1 on any difference.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/e2e}
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"

JAVA_OPTS="-Xmx1g -XX:ParallelGCThreads=1 -XX:ConcGCThreads=1"
ARGS=(-R "$DATA/ref22.fa.gz" --dbsnp "$DATA/dbsnp.vcf.gz" -L 22:25300001-25325000
      -I "$DATA/Bulk_NA12878.bam" -I "$DATA/PTA_NA12878_C1.bam" -I "$DATA/SCMDA_NA12878_C1.bam"
      --dont-use-soft-clipped-bases --min-base-quality-score 10 --emit-ref-confidence NONE)

timed() {  # timed NAME command...: runs it, logs to NAME.log, records seconds in NAME.secs
    local name=$1; shift
    local start=$SECONDS
    if "$@" > "$name.log" 2>&1; then
        echo $((SECONDS - start)) > "$name.secs"
    else
        echo "FAILED" > "$name.secs"
    fi
}

start=$SECONDS
timed gatk60 gatk --java-options "$JAVA_OPTS" HaplotypeCaller "${ARGS[@]}" --minimum-mapping-quality 60 -O gatk.mmq60.vcf &
timed gatk1 gatk --java-options "$JAVA_OPTS" HaplotypeCaller "${ARGS[@]}" --minimum-mapping-quality 1 -O gatk.mmq1.vcf &
timed scantk "$ROOT/bin/scantk" hc --java-options "$JAVA_OPTS" "${ARGS[@]}" \
    --minimum-mapping-quality 1 -O scantk.mmq1.vcf --mmq-output 60:scantk.mmq60.vcf &
wait
total=$((SECONDS - start))

status=0
for r in gatk60 gatk1 scantk; do
    if [ "$(cat $r.secs)" = FAILED ]; then
        echo "$r failed; last lines of $OUT/$r.log:"
        tail -20 "$r.log"
        status=1
    fi
done
[ $status -eq 0 ] || exit 1

printf '%-8s %8s  %s\n' mmq "time (s)" result
for m in 60 1; do
    res=$(python3 "$ROOT/tests/exact/vcf_records_equal.py" gatk.mmq$m.vcf scantk.mmq$m.vcf | head -1 || true)
    case $res in identical:*) ;; *) status=1 ;; esac
    printf '%-8s %8s  %s\n' $m "$(cat gatk$m.secs)/$(cat scantk.secs)" "$res"
done
echo "gatk/scantk seconds per run; all three ran at once, ${total} s in all"
echo "GATK's PairHMM:"
grep -h "PairHMM implementation\|Falling back\|Using.*PairHMM" gatk60.log | head -2 | sed 's/^[0-9:. ]*[A-Z]* *[A-Za-z]* - /  /' || true
echo "scantk's PairHMM:"
grep -h "scantk hc: .*PairHMM\|keeping it" scantk.log | sort -u | sed 's/^[0-9:. ]*[A-Z]* *[A-Za-z]* - scantk hc: /  /' || true
if [ $status -eq 0 ]; then echo "e2e: PASS"; else echo "e2e: FAIL"; fi
exit $status
