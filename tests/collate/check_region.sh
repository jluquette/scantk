#!/bin/bash
# Checks a collate region file against its samples' GVCFs, independently of scantk collate:
#   - the GVCF-named part of the site catalog is the union of the non-reference alleles the GVCFs call in
#     the region (alleles normalized: common suffix, then common prefix, trimmed), less exactly as many
#     alleles as collate's manifest says its two site filters dropped (stages.snv_qual.dropped, the joint
#     SNV QUAL gate, and stages.min_cell_alt_reads.dropped, the 1-read locus filter): no allele outside the
#     union, and the number missing equals the two counts' sum;
#   - every count a sample's GVCF names (DP, DP_MMQ1, AD and AD_MMQ1 of ref and allele) is in the
#     sample's block, unchanged, with src 1.
# usage: check_region.sh REGION.collate CHROM START END NAME=GVCF [NAME=GVCF ...]
# Needs bcftools. Prints one line; exits 1 on a difference.
set -euo pipefail
cf=$1 chrom=$2 start=$3 end=$4; shift 4
SCANTK=${SCANTK:-$(cd "$(dirname "$0")/../.." && pwd)/bin/scantk}
W=$(mktemp -d); trap 'rm -r "$W"' EXIT
NORM='function norm(pos, r, a,   s) {
    while (length(r) > 1 && length(a) > 1 && toupper(substr(r, length(r))) == toupper(substr(a, length(a)))) {
        r = substr(r, 1, length(r) - 1); a = substr(a, 1, length(a) - 1) }
    s = 0
    while (length(r) - s > 1 && length(a) - s > 1 && toupper(substr(r, s + 1, 1)) == toupper(substr(a, s + 1, 1))) s++
    return (pos + s) "\t" toupper(substr(r, s + 1)) "\t" toupper(substr(a, s + 1)) }
function g(v, j,   x, n) { n = split(v, x, ","); return (j <= n && x[j] != ".") ? x[j] : "NA" }'
"$SCANTK" collate view "$cf" | awk -F'\t' '!/^#/ {print $2 "\t" $3 "\t" $4}' > "$W/sites"
# rows a GVCF named (source gvcf or bulk), not only gained by the sharing test
"$SCANTK" collate view "$cf" | awk -F'\t' '!/^#/ && $6 != "shared" {print $2 "\t" $3 "\t" $4}' > "$W/called"
: > "$W/union"
checked=0
for spec in "$@"; do
    name=${spec%%=*} gv=${spec#*=}
    bcftools query -r "$chrom:$((start > 1000 ? start - 1000 : 1))-$((end + 1000))" -i 'ALT!="<NON_REF>"' \
        -f '%POS\t%REF\t%ALT\t[%AD]\t[%AD_MMQ1]\t[%DP]\t[%DP_MMQ1]\n' "$gv" |
    awk -F'\t' -v lo="$start" -v hi="$end" "$NORM"'
        { n = split($3, al, ",")
          for (i = 1; i <= n; i++) {
              if (al[i] == "<NON_REF>" || al[i] == "*") continue
              k = norm($1 + 0, $2, al[i])
              split(k, kk, "\t"); if (kk[1] < lo || kk[1] > hi || (k in seen)) continue
              seen[k] = 1
              print k "\t" g($6, 1) "\t" g($7, 1) "\t" g($4, 1) "\t" g($4, i + 1) "\t" g($5, 1) "\t" g($5, i + 1) "\t1" } }' > "$W/named.$name"
    cut -f1-3 "$W/named.$name" >> "$W/union"
    "$SCANTK" collate view --sample "$name" "$cf" | awk '!/^#/' > "$W/block.$name"
    [ "$(wc -l < "$W/block.$name")" -eq "$(wc -l < "$W/sites")" ] || { echo "check_region: $name's block has the wrong row count"; exit 1; }
    bad=$(awk -F'\t' 'NR == FNR { want[$1 "\t" $2 "\t" $3] = $0; next }
                      { k = $2 "\t" $3 "\t" $4; if (!(k in want)) next; n++
                        got = k; for (i = 5; i <= 11; i++) got = got "\t" $i
                        if (got != want[k]) { bad++; if (bad <= 5) print "check_region: " got " != " want[k] > "/dev/stderr" } }
                      END { print bad + 0 }' "$W/named.$name" "$W/block.$name")
    [ "$bad" -eq 0 ] || { echo "check_region: $bad of $name's GVCF-named counts differ from its GVCF"; exit 1; }
    checked=$((checked + $(wc -l < "$W/named.$name")))
done
sort -u "$W/union" > "$W/union.s"; sort -u "$W/called" > "$W/called.s"
extra=$(comm -13 "$W/union.s" "$W/called.s" | wc -l)
[ "$extra" -eq 0 ] || { echo "check_region: $extra GVCF-named catalog alleles are not in the GVCFs' union"; comm -13 "$W/union.s" "$W/called.s" | head -5; exit 1; }
missing=$(comm -23 "$W/union.s" "$W/called.s" | wc -l)
man=$(unzip -p "$cf" manifest.json)
dropped() { printf '%s' "$man" | tr -d '\n' | grep -o "\"$1\": *{[^}]*}" | grep -o '"dropped": *[0-9]*' | grep -o '[0-9]*$' || echo 0; }
dq=$(dropped snv_qual); d1=$(dropped min_cell_alt_reads)
[ "$missing" -eq $((dq + d1)) ] \
    || { echo "check_region: $missing GVCF alleles are not in the catalog, but collate reports dropping $dq (SNV QUAL) + $d1 (1-read filter)"; exit 1; }
echo "check_region: OK ($(wc -l < "$W/called.s") of $(wc -l < "$W/sites") sites from GVCFs = union of the GVCFs' alleles less $missing dropped ($dq SNV QUAL, $d1 1-read filter); $checked GVCF-named counts equal)"
