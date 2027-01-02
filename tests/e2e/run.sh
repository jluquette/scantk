#!/usr/bin/env bash
# Quick end-to-end exactness check (about a minute), run in CI:
#
#   tests/e2e/run.sh [OUTDIR]
#
# On the bundled NA12878 slice (tests/data/na12878), runs gatk HaplotypeCaller
# at MAPQ 60 and at MAPQ 1, and two `scantk hc` passes writing both thresholds,
# one reading the BAMs and one reading CREV files made from them (one with
# ZIP64 records forced); and, for one cell, per-cell GVCFs (BP_RESOLUTION, as
# the two-phase joint step reads them) from gatk at each threshold and from one
# scantk hc pass, and the same from the cell's CREV file; all at once. The joint passes (several -I,
# --emit-ref-confidence NONE) run on the Java hc (SCANTK_RUST_HC=0): the Rust hc takes one sample, as
# scantk's per-cell hc needs; the per-cell GVCFs use the default hc (Rust where built). Then requires
# each scantk output to be
# record-for-record identical to GATK's on this machine. Needs gatk 4.7.0.0
# and python3 on PATH, and `make` run first. Exits 1 on any difference.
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

# CREV files of the three BAMs; the last with ZIP64 records, as real ones have.
CREV_ARGS=(); i=0
for s in Bulk_NA12878 PTA_NA12878_C1 SCMDA_NA12878_C1; do
    i=$((i + 1))
    if [ $i -eq 3 ]; then export SCANTK_CREV_FORCE_ZIP64=1; fi
    "$ROOT/bin/scantk" crev make --ghosts -T "$DATA/ref22.fa.gz" -o $s.crev "$DATA/$s.bam" 2> $s.crev.log
    unset SCANTK_CREV_FORCE_ZIP64
    CREV_ARGS+=(-I "crev:$OUT/$s.crev!/reads.cram")
done
CREV_HC_ARGS=()
skip=0
for a in "${ARGS[@]}"; do   # ARGS with the BAM inputs replaced by the CREVs
    if [ $skip -eq 1 ]; then skip=0; continue; fi
    if [ "$a" = -I ]; then skip=1; continue; fi
    CREV_HC_ARGS+=("$a")
done
CREV_HC_ARGS+=("${CREV_ARGS[@]}")
# For CRAM input GATK requires the reference to hold every contig of the reads'
# header; the slice's reference has only chromosome 22. This only skips that check.
CREV_HC_ARGS+=(--disable-sequence-dictionary-validation true)

# Per-cell GVCF of one cell (the first phase of two-phase calling)
GVCF_ARGS=(-R "$DATA/ref22.fa.gz" --dbsnp "$DATA/dbsnp.vcf.gz" -L 22:25300001-25325000
           -I "$DATA/PTA_NA12878_C1.bam" --dont-use-soft-clipped-bases --min-base-quality-score 10
           --emit-ref-confidence BP_RESOLUTION)
# the same from the cell's CREV (the slice's reference holds only 22: for CRAM input GATK's dictionary
# check wants every contig of the reads' header, so it is turned off as above)
GVCF_CREV_ARGS=()
for a in "${GVCF_ARGS[@]}"; do
    [ "$a" = "$DATA/PTA_NA12878_C1.bam" ] && a="crev:$OUT/PTA_NA12878_C1.crev!/reads.cram"
    GVCF_CREV_ARGS+=("$a")
done
GVCF_CREV_ARGS+=(--disable-sequence-dictionary-validation true)

start=$SECONDS
timed gvcf_gatk60 gatk --java-options "$JAVA_OPTS" HaplotypeCaller "${GVCF_ARGS[@]}" --minimum-mapping-quality 60 -O gatk.mmq60.g.vcf &
timed gvcf_gatk1 gatk --java-options "$JAVA_OPTS" HaplotypeCaller "${GVCF_ARGS[@]}" --minimum-mapping-quality 1 -O gatk.mmq1.g.vcf &
timed gvcf_scantk "$ROOT/bin/scantk" hc --java-options "$JAVA_OPTS" "${GVCF_ARGS[@]}" \
    --minimum-mapping-quality 1 -O scantk.mmq1.g.vcf --mmq-output 60:scantk.mmq60.g.vcf &
timed gvcf_crev "$ROOT/bin/scantk" hc --java-options "$JAVA_OPTS" "${GVCF_CREV_ARGS[@]}" \
    --minimum-mapping-quality 1 -O crev.mmq1.g.vcf --mmq-output 60:crev.mmq60.g.vcf &
timed gatk60 gatk --java-options "$JAVA_OPTS" HaplotypeCaller "${ARGS[@]}" --minimum-mapping-quality 60 -O gatk.mmq60.vcf &
timed gatk1 gatk --java-options "$JAVA_OPTS" HaplotypeCaller "${ARGS[@]}" --minimum-mapping-quality 1 -O gatk.mmq1.vcf &
timed scantk env SCANTK_RUST_HC=0 "$ROOT/bin/scantk" hc --java-options "$JAVA_OPTS" "${ARGS[@]}" \
    --minimum-mapping-quality 1 -O scantk.mmq1.vcf --mmq-output 60:scantk.mmq60.vcf &
timed crev env SCANTK_RUST_HC=0 "$ROOT/bin/scantk" hc --java-options "$JAVA_OPTS" "${CREV_HC_ARGS[@]}" \
    --minimum-mapping-quality 1 -O crev.mmq1.vcf --mmq-output 60:crev.mmq60.vcf &
wait
total=$((SECONDS - start))

status=0
for r in gatk60 gatk1 scantk crev gvcf_gatk60 gvcf_gatk1 gvcf_scantk gvcf_crev; do
    if [ "$(cat $r.secs)" = FAILED ]; then
        echo "$r failed; last lines of $OUT/$r.log:"
        tail -20 "$r.log"
        status=1
    fi
done
[ $status -eq 0 ] || exit 1

printf '%-8s %-12s %8s  %s\n' mmq input "time (s)" result
for m in 60 1; do
    for r in scantk crev; do
        res=$(python3 "$ROOT/tests/exact/vcf_records_equal.py" --drop-info SCANTK_HC_NHAP gatk.mmq$m.vcf $r.mmq$m.vcf | head -1 || true)
        case $res in identical:*) ;; *) status=1 ;; esac
        input=BAMs; [ $r = crev ] && input="CREV files"
        printf '%-8s %-12s %8s  %s\n' $m "$input" "$(cat gatk$m.secs)/$(cat $r.secs)" "$res"
    done
    for r in scantk crev; do
        res=$(python3 "$ROOT/tests/exact/vcf_records_equal.py" --drop-info SCANTK_HC_NHAP gatk.mmq$m.g.vcf $r.mmq$m.g.vcf | head -1 || true)
        case $res in identical:*) ;; *) status=1 ;; esac
        input="GVCF, BAM"; [ $r = crev ] && input="GVCF, CREV"
        printf '%-8s %-12s %8s  %s\n' $m "$input" "$(cat gvcf_gatk$m.secs)/$(cat gvcf_$r.secs)" "$res"
    done
done
echo "gatk/scantk seconds per run; all eight ran at once, ${total} s in all"
echo "GATK's PairHMM:"
grep -h "PairHMM implementation\|Falling back\|Using.*PairHMM" gatk60.log | head -2 | sed 's/^[0-9:. ]*[A-Z]* *[A-Za-z]* - /  /' || true
echo "scantk's PairHMM:"
grep -h "scantk hc: .*PairHMM\|keeping it" scantk.log | sort -u | sed 's/^[0-9:. ]*[A-Z]* *[A-Za-z]* - scantk hc: /  /' || true
if [ $status -eq 0 ]; then echo "e2e: PASS"; else echo "e2e: FAIL"; fi
exit $status
