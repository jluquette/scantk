#!/bin/bash
# Independent check of a region file's depth profile for one cell: positions by (cell depth, bulk
# depth), each clamped at 500, bulks' depths summed. Each input is a BAM/CRAM, recounted with SCAN2's
# rules (samtools depth -a --min-MQ 60 --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY: what
# collate uses when the CREVs have depth tracks), or a GVCF, whose DP is used (a position without a
# record, or without DP, counting as 0: what collate uses for CREVs without depth tracks).
# Usage: check_depth.sh FILE.collate CHROM START END CELL=CELL.{bam,g.vcf.gz} BULK.{bam,g.vcf.gz} ...
set -euo pipefail
[ $# -ge 6 ] || { echo "usage: check_depth.sh FILE.collate CHROM START END CELL=CELL.{bam,g.vcf.gz} BULK.{bam,g.vcf.gz} ..." >&2; exit 2; }
cf=$1 chrom=$2 start=$3 end=$4 spec=$5; shift 5
name=${spec%%=*} cg=${spec#*=}
W=$(mktemp -d); trap 'rm -rf "${W:?}"' EXIT
q() {
    case "$1" in
    *.bam|*.cram) samtools depth -a -r "$chrom:$start-$end" --min-MQ 60 --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY "$1" | cut -f2,3 ;;
    *) bcftools query -r "$chrom:$start-$end" -f '%POS\t[%DP]\n' "$1" ;;
    esac | awk -F'\t' -v lo="$start" -v hi="$end" '$1 >= lo && $1 <= hi && $2 != "."'
}
for b in "$@"; do q "$b"; done | awk -F'\t' '{ d[$1] += $2 } END { for (p in d) print p "\t" d[p] }' > "$W/bulk"
q "$cg" > "$W/cell"
awk -F'\t' -v lo="$start" -v hi="$end" 'FILENAME == ARGV[1] { b[$1] = $2; next } { c[$1] = $2 }
    END { for (p = lo; p <= hi; p++) { x = (p in c) ? c[p] : 0; y = (p in b) ? b[p] : 0
                                        if (x > 500) x = 500; if (y > 500) y = 500; n[x "\t" y]++ }
          for (k in n) print k "\t" n[k] }' "$W/bulk" "$W/cell" | sort -k1,1n -k2,2n > "$W/want"
unzip -p "$cf" "depth/$name.tsv.gz" | gzip -dc | grep -v '^#' | sort -k1,1n -k2,2n > "$W/got"
cmp -s "$W/want" "$W/got" || { echo "check_depth: $name's depth profile differs from a recount"; diff "$W/want" "$W/got" | head -5; exit 1; }
echo "check_depth: OK ($name: $(wc -l < "$W/got") (cell depth, bulk depth) rows over $((end - start + 1)) positions equal a recount)"
