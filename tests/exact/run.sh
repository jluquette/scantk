#!/usr/bin/env bash
# Exactness harness: scantk hc vs GATK 4.7.0.0 HaplotypeCaller.
#
#   tests/exact/run.sh [options] SET.conf OUTDIR
#
#   -s quick|full   which region list of the set to use (default quick)
#   -m "60 1"       mapping-quality thresholds (default "60 1", as call_mutations)
#   -j N            parallel jobs (default 10)
#   -B              run only the GATK baselines
#   -1              one pass: a single scantk hc run per region calls at every
#                   threshold (--minimum-mapping-quality <lowest>, --mmq-output
#                   for the others); each output is compared with its own
#                   GATK baseline
#
# Both programs get exactly the arguments the SCAN2 pipeline's gatk_scatter rule
# passes to `gatk HaplotypeCaller` (snakemake/snakefile.gatk4_joint), one region
# and one threshold per run. GATK baselines are cached in OUTDIR/baseline and
# reused. A run passes when vcf_records_equal.py finds identical records.
#
# SET.conf is a bash file defining NAME, REF, DBSNP, MIN_BQ, BAMS (array, in the
# pipeline's order), REGIONS_QUICK and REGIONS_FULL (arrays of -L strings), and
# optionally EXTRA_ARGS (array, appended to both programs' arguments). See
# tests/exact/sets/*.conf.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
SCANTK=$(cd "$HERE/../.." && pwd -P)/bin/scantk
SIZE=quick; MMQS="60 1"; JOBS=10; BASELINE_ONLY=0; ONEPASS=0
while getopts "s:m:j:B1" o; do
    case $o in s) SIZE=$OPTARG ;; m) MMQS=$OPTARG ;; j) JOBS=$OPTARG ;; B) BASELINE_ONLY=1 ;; 1) ONEPASS=1 ;; *) exit 2 ;; esac
done
shift $((OPTIND - 1))
[ $# -eq 2 ] || { sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
CONF=$1; OUT=$2
# shellcheck disable=SC1090
EXTRA_ARGS=()
source "$CONF"
EXTRA=${EXTRA_ARGS[*]+"${EXTRA_ARGS[*]}"}
case $SIZE in quick) REGIONS=("${REGIONS_QUICK[@]}") ;; full) REGIONS=("${REGIONS_FULL[@]}") ;; *) echo "bad -s" >&2; exit 2 ;; esac

gv=$(gatk --version 2>/dev/null | grep -o 'v4[0-9.]*' | head -1 || true)
[ "$gv" = v4.7.0.0 ] || { echo "run.sh: gatk on PATH is '$gv'; GATK 4.7.0.0 is required for baselines" >&2; exit 2; }

mkdir -p "$OUT/baseline" "$OUT/scantk"
ARGS=$OUT/arg_file_bams.list
for b in "${BAMS[@]}"; do echo "-I $b"; done > "$ARGS"

JAVA_OPTS="-Xmx4g -XX:ParallelGCThreads=1 -XX:ConcGCThreads=1 -XX:CICompilerCount=2"
LOWEST=$(printf '%s\n' $MMQS | sort -n | head -1)
export REF DBSNP MIN_BQ ARGS OUT SCANTK JAVA_OPTS MMQS LOWEST EXTRA

one() {  # one <baseline|scantk> <mmq> <region>
    local who=$1 mmq=$2 reg=$3
    local rtag; rtag=$(echo "$reg" | tr ':-' '__')
    local tag=mmq$mmq.$rtag
    local vcf=$OUT/$who/$tag.vcf
    if [ "$who" = baseline ] && [ -s "$vcf.done" ]; then return 0; fi
    local cmd=(gatk HaplotypeCaller) extra=()
    [ "$who" = scantk ] && cmd=("$SCANTK" hc)
    if [ "$who" = onepass ]; then   # mmq is the lowest threshold; the others go to --mmq-output
        cmd=("$SCANTK" hc); who=scantk; vcf=$OUT/scantk/$tag.vcf
        local m; for m in $MMQS; do
            [ "$m" = "$mmq" ] || extra+=(--mmq-output "$m:$OUT/scantk/mmq$m.$rtag.vcf")
        done
    fi
    local t0=$SECONDS
    "${cmd[@]}" --java-options "$JAVA_OPTS" \
        --arguments_file "$ARGS" \
        --dont-use-soft-clipped-bases \
        --dbsnp "$DBSNP" \
        --minimum-mapping-quality "$mmq" \
        --min-base-quality-score "$MIN_BQ" \
        --emit-ref-confidence NONE \
        -L "$reg" \
        -R "$REF" \
        -O "$vcf" ${extra[@]+"${extra[@]}"} $EXTRA > "$OUT/$who/$tag.log" 2>&1 \
        || { echo "FAIL $who $tag (see $OUT/$who/$tag.log)"; return 0; }
    local secs=$((SECONDS - t0)) x
    echo "$secs" > "$vcf.done"
    for x in ${extra[@]+"${extra[@]}"}; do   # one-pass outputs: record the shared time
        case $x in *:*.vcf) echo "$secs (1 pass)" > "${x#*:}.done" ;; esac
    done
}
export -f one

jobs=()
for m in $MMQS; do for r in "${REGIONS[@]}"; do
    jobs+=("baseline $m $r")
    [ $BASELINE_ONLY = 1 ] || [ $ONEPASS = 1 ] || jobs+=("scantk $m $r")
done; done
if [ $ONEPASS = 1 ] && [ $BASELINE_ONLY = 0 ]; then
    for r in "${REGIONS[@]}"; do jobs+=("onepass $LOWEST $r"); done
fi
printf '%s\n' "${jobs[@]}" | xargs -P "$JOBS" -L 1 bash -c 'one "$@"' _

[ $BASELINE_ONLY = 1 ] && { echo "$NAME: baselines in $OUT/baseline"; exit 0; }

fail=0
printf '%-8s %-6s %-28s %8s %8s  %s\n' set mmq region gatk_s scantk_s result
for m in $MMQS; do for r in "${REGIONS[@]}"; do
    tag=mmq$m.$(echo "$r" | tr ':-' '__')
    a=$OUT/baseline/$tag.vcf; b=$OUT/scantk/$tag.vcf
    if [ -s "$a.done" ] && [ -s "$b.done" ]; then
        res=$(python3 "$HERE/vcf_records_equal.py" "$a" "$b" | head -1 || true)
    else
        res="MISSING OUTPUT"
    fi
    case $res in identical*) ;; *) fail=1 ;; esac
    printf '%-8s %-6s %-28s %8s %8s  %s\n' "$NAME" "$m" "$r" "$(cat "$a.done" 2>/dev/null || echo -)" "$(cat "$b.done" 2>/dev/null || echo -)" "$res"
done; done
[ $fail = 0 ] && echo "$NAME: PASS" || { echo "$NAME: FAIL"; exit 1; }
