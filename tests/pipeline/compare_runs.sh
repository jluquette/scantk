#!/usr/bin/env bash
# Compare two runs of the SCAN2 pipeline (scwga-pipeline) output by output.
#
#   tests/pipeline/compare_runs.sh RUN_A RUN_B
#
# Every result file in RUN_A is compared with the same path in RUN_B:
#   .rda          object by object, slot by slot (compare_rda.R); the run's
#                 identity, when and from where it ran, and the settings that
#                 choose the code path (@config: analysis_uuid, create_time,
#                 create_date, scripts, resources, gatk, crev, hc_input,
#                 crev_scheme)
#                 are reported but do not count as differences
#   .vcf.gz       records (decompressed, lines not starting with ##)
#   .gz           decompressed contents
#   .bcf          records (bcftools view -H)
#   .vcf          records (lines not starting with ##)
#   other         bytes
# Logs, benchmarks, Snakemake's state, scan.yaml, index files (.tbi, .csi,
# .idx) and argument lists are skipped, as are the crev/ files only a --crev
# run has. Files present in only one run are listed. Exits 1 on any difference.
# Needs Rscript with the scan2 package, bcftools and samtools' bgzip on PATH.
set -uo pipefail

A=$(cd "$1" && pwd); B=$(cd "$2" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
status=0

list() {
    (cd "$1" && find . -type f \
        -not -path './.snakemake/*' -not -path './cluster-logs/*' -not -path './crev/*' \
        -not -name '*.log' -not -name '*benchmark*' -not -name 'scan.yaml' \
        -not -name '*.tbi' -not -name '*.csi' -not -name '*.idx' -not -name '*.list' \
        -not -name '*arg_file*' -not -name 'run.log' | sort)
}
only=$(comm -3 <(list "$A") <(list "$B"))
if [ -n "$only" ]; then
    echo "files in only one run (left: $A, right: $B):"
    echo "$only" | sed 's/^/  /'
    status=1
fi

n=0; same=0
while read -r f; do
    [ -f "$B/$f" ] || continue
    n=$((n + 1))
    case $f in
        *.rda) res=$(Rscript "$HERE/compare_rda.R" "$A/$f" "$B/$f" \
                     '$analysis_uuid' '$create_time' '$create_date' '$scripts' '$resources' \
                     '$gatk' '$crev' '$hc_input' '$crev_scheme' 2>&1) ;;
        *.vcf.gz) res=$(cmp <(bgzip -dc "$A/$f" | grep -v '^##') <(bgzip -dc "$B/$f" | grep -v '^##') 2>&1 && echo identical) ;;
        *.gz)  res=$(cmp <(bgzip -dc "$A/$f") <(bgzip -dc "$B/$f") 2>&1 && echo identical) ;;
        *.bcf) res=$(cmp <(bcftools view -H "$A/$f") <(bcftools view -H "$B/$f") 2>&1 && echo identical) ;;
        *.vcf) res=$(cmp <(grep -v '^##' "$A/$f") <(grep -v '^##' "$B/$f") 2>&1 && echo identical) ;;
        *)     res=$(cmp "$A/$f" "$B/$f" 2>&1 && echo identical) ;;
    esac
    if [ "$(echo "$res" | tail -1)" = identical ]; then
        same=$((same + 1))
    else
        echo "DIFFERENT: $f"
        echo "$res" | sed 's/^/  /' | head -20
        status=1
    fi
done < <(list "$A")
echo "$same of $n files identical"
exit $status
