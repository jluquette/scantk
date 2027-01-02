#!/bin/bash
# Checks scantk-tools pack --remove-gvcfs: after a good pack the GVCF and its index are gone and the CREV's
# per-chromosome GVCFs hold its text exactly; after a failed pack both are still there.
# usage: pack_remove_gvcfs.sh CELL.bam CELL.g.vcf.gz REF.fa [--partial]   (scantk on PATH; its build/scantk-tools runs pack)
set -euo pipefail
pack() { "$(dirname "$(readlink -f "$(command -v scantk)")")/../build/scantk-tools" pack "$@"; }
bam=$1 gvcf=$2 ref=$3 partial=${4:-}
W=$(mktemp -d); trap 'rm -r "$W"' EXIT
g=$W/$(basename "$gvcf")
/bin/cp "$gvcf" "$g"; /bin/cp "$gvcf.tbi" "$g.tbi"
/bin/cp "$gvcf" "$W/orig.g.vcf.gz"; /bin/cp "$gvcf.tbi" "$W/orig.tbi"
# 1. a failed pack (the output directory does not exist) leaves the GVCF alone
if pack $partial --remove-gvcfs -T "$ref" -g "$g" -o "$W/missing/x.crev" "$bam" 2> "$W/fail.log"; then
    echo "pack_remove_gvcfs: pack into a missing directory did not fail"; exit 1; fi
[ -f "$g" ] && [ -f "$g.tbi" ] || { echo "pack_remove_gvcfs: a failed pack deleted the GVCF"; exit 1; }
# 2. a good pack deletes it, and the CREV holds the same text
pack $partial --remove-gvcfs -T "$ref" -g "$g" -o "$W/cell.crev" "$bam" 2> "$W/ok.log" \
    || { tail -5 "$W/ok.log"; echo "pack_remove_gvcfs: pack failed"; exit 1; }
[ ! -e "$g" ] && [ ! -e "$g.tbi" ] || { echo "pack_remove_gvcfs: the GVCF or its index is still there"; exit 1; }
/bin/cp "$W/orig.tbi" "$W/orig.g.vcf.gz.tbi"
for c in $(tabix -l "$W/orig.g.vcf.gz"); do
    cmp -s <(unzip -p "$W/cell.crev" "hc/$c.g.vcf.gz" | gzip -dc | grep -v '^#') <(tabix "$W/orig.g.vcf.gz" "$c") \
        || { echo "pack_remove_gvcfs: the CREV's hc/$c.g.vcf.gz differs from the deleted GVCF's $c records"; exit 1; }
done
grep -q "deleted the originals" "$W/ok.log" || { echo "pack_remove_gvcfs: no deletion message"; exit 1; }
echo "pack_remove_gvcfs: OK (failed pack kept the GVCF; good pack deleted it, CREV holds the same records)"
