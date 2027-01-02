#!/bin/bash
# Compare scantk-hc-rs genotype-gvcfs with the GATK GenotypeGVCFs output stored in bulk CREVs (made by
# scantk-tools pack --is-bulk / hcpileup --is-bulk, libexec/scantk-bulk-genotype): for every contig C with both
# hc/C.g.vcf.gz and bulk/C.genotyped.vcf.gz, the records must be identical, and bulk/C.forced.vcf.gz must
# name the same sites and alleles. Not part of make test (it needs real bulk CREVs).
#   genotype_gvcfs_cmp.sh WORKDIR BULK.crev ...
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
W=$1; shift
mkdir -p "$W"
st=0
for crev in "$@"; do
    name=$(basename "$crev" .crev)
    for g in $(unzip -Z1 "$crev" | sed -n 's|^bulk/\(.*\)\.genotyped\.vcf\.gz$|\1|p'); do
        unzip -Z1 "$crev" | grep -qxF "hc/$g.g.vcf.gz" || continue
        d=$W/$name.$g
        mkdir -p "$d"
        unzip -o -q -d "$d" "$crev" "hc/$g.g.vcf.gz" "hc/$g.g.vcf.gz.tbi" "bulk/$g.genotyped.vcf.gz" "bulk/$g.forced.vcf.gz"
        t0=$(date +%s.%N)
        /usr/bin/time -f "%U %S %M" -o "$d/time" "$ROOT/build/scantk-hc-rs" genotype-gvcfs -V "$d/hc/$g.g.vcf.gz" \
            -O "$d/out.vcf.gz" --forced "$d/forced.vcf.gz" -L "$g" 2> "$d/log" || { cat "$d/log"; st=1; continue; }
        n=$(zcat "$d/bulk/$g.genotyped.vcf.gz" | grep -vc '^#' || true)
        if cmp -s <(zcat "$d/out.vcf.gz" | grep -v '^#') <(zcat "$d/bulk/$g.genotyped.vcf.gz" | grep -v '^#') \
           && cmp -s <(zcat "$d/forced.vcf.gz" | grep -v '^#' | cut -f1,2,4,5) <(zcat "$d/bulk/$g.forced.vcf.gz" | grep -v '^#' | cut -f1,2,4,5); then
            echo "$name $g: identical ($n records; $(awk '{printf "%.1f CPU s, %d MB", $1 + $2, $3 / 1024}' "$d/time"))"
        else
            echo "$name $g: DIFFERS ($n GATK records, $(zcat "$d/out.vcf.gz" | grep -vc '^#') ours)"
            diff <(zcat "$d/out.vcf.gz" | grep -v '^#') <(zcat "$d/bulk/$g.genotyped.vcf.gz" | grep -v '^#') | head -6
            st=1
        fi
    done
done
exit $st
