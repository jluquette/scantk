#!/bin/bash
# Independent checks of collate's targeted pass (C3) on one region file.
#   1. Every sample's CIGAR columns equal scantk count-cigars at the catalog's sites.
#   2. With SCANTK_COLLATE_ALL_TARGETED=1 (every count from the targeted pass), each cell's counts
#      at the sites its evidence table gave (src 2 in the normal file) equal the evidence table:
#      the two use the same pileup rules.
# Usage: check_targeted.sh NORMAL.collate ALL_TARGETED.collate REF.fa NAME=CREV ...
# SCANTK: the scantk command (default: scantk on PATH). COUNT_CIGARS_ARGS: extra count-cigars options
# (--count-pairs-once for a SCANTK_COLLATE_PAIR_ONCE=1 file).
set -euo pipefail
SCANTK=${SCANTK:-$(cd "$(dirname "$0")/../.." && pwd)/bin/scantk}
[ $# -ge 4 ] || { echo "usage: check_targeted.sh NORMAL.collate ALL_TARGETED.collate REF.fa NAME=CREV ..." >&2; exit 2; }
cf=$1 af=$2 ref=$3; shift 3
W=$(mktemp -d); trap 'rm -rf "${W:?}"' EXIT
"$SCANTK" collate view "$cf" | awk -F'\t' '!/^#/ {print $1 "\t" $2}' | uniq > "$W/sites.tab"
bgzip -c "$W/sites.tab" > "$W/sites.tab.gz" && tabix -s1 -b2 -e2 "$W/sites.tab.gz"
cig=0 ev=0
# CREVs from scantk hcpileup keep their reads per contig (reads/CONTIG.cram): the sites must be on one contig
ctg=$(cut -f1 "$W/sites.tab" | uniq)
[ "$(printf '%s\n' "$ctg" | wc -l)" -eq 1 ] || { echo "check_targeted: the sites are on several contigs"; exit 2; }
for spec in "$@"; do
    name=${spec%%=*} crev=${spec#*=}
    "$SCANTK" count-cigars ${COUNT_CIGARS_ARGS:-} -T "$ref" "$("$SCANTK" crev url "$crev" "$ctg")" "$W/sites.tab.gz" "$W/cc.$name" >/dev/null
    # collate's block: one row per site (several alleles may share a position; their CIGAR counts are equal)
    "$SCANTK" collate view --sample "$name" "$cf" | awk -F'\t' '!/^#/ {print $1 "\t" $2 "\t" $12 "\t" $13 "\t" $14 "\t" $15 "\t" $16}' | uniq > "$W/cg.$name"
    [ "$(cut -f1,2 "$W/cg.$name" | uniq -d | wc -l)" -eq 0 ] || { echo "check_targeted: $name: alleles at one position have different CIGAR counts"; exit 1; }
    cmp -s <(grep -v '^#' "$W/cc.$name") "$W/cg.$name" || { echo "check_targeted: $name's CIGAR counts differ from count-cigars"; diff <(grep -v '^#' "$W/cc.$name") "$W/cg.$name" | head -5; exit 1; }
    cig=$((cig + $(wc -l < "$W/cg.$name")))
    # evidence rows: src 2 in the normal file
    "$SCANTK" collate view --sample "$name" "$cf" | awk -F'\t' '!/^#/ && $11 == 2 {print $2 "\t" $3 "\t" $4 "\t" $7 "\t" $8}' > "$W/ev.$name"
    if [ -s "$W/ev.$name" ]; then
        bad=$(awk -F'\t' 'NR == FNR { want[$1 "\t" $2 "\t" $3] = $4 "\t" $5; next }
                          !/^#/ { k = $2 "\t" $3 "\t" $4; if (k in want) { n++; if (want[k] != $7 "\t" $8) { b++; if (b <= 5) print "check_targeted: " k ": evidence " want[k] ", targeted " $7 "\t" $8 > "/dev/stderr" } } }
                          END { print b + 0 }' "$W/ev.$name" <("$SCANTK" collate view --sample "$name" "$af"))
        [ "$bad" -eq 0 ] || { echo "check_targeted: $name: $bad evidence rows differ from the targeted counts"; exit 1; }
        ev=$((ev + $(wc -l < "$W/ev.$name")))
    fi
done
echo "check_targeted: OK ($cig site rows' CIGAR counts equal count-cigars; $ev evidence rows equal the targeted counts)"
