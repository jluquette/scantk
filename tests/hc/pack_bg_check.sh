#!/bin/bash
# Recounts scantk-tools pack's background tables from the GVCF, the reference and the bulk's genotyped
# VCF with awk, independently of pack, and compares them with the CREV's.
# usage: pack_bg_check.sh CELL.crev CELL.g.vcf.gz REF.fa BULK.geno.vcf.gz   (one contig; small inputs)
set -euo pipefail
crev=$1 gvcf=$2 ref=$3 geno=$4
W=$(mktemp -d); trap 'rm -r "$W"' EXIT
awk '!/^>/ {printf "%s", toupper($0)} END {print ""}' "$ref" > "$W/seq"
# the bulk's variant alleles: pos, end, ref, alt, het (one line per alt allele in GT)
gzip -dc "$geno" | awk -F'\t' '!/^#/ { split($10, s, ":"); g = s[1]; gsub(/\|/, "/", g); split(g, a, "/")
    if (a[1] == "." ) next; n = split($5, al, ","); a1 = a[1] + 0; a2 = (a[2] == "." || a[2] == "") ? -1 : a[2] + 0
    if (a1 <= 0 && a2 <= 0) next
    for (q = 1; q <= 2; q++) { x = q == 1 ? a1 : a2; if (x <= 0 || x > n || (q == 2 && x == a1)) continue
        if (al[x] ~ /^[*<]/) continue
        print $2 "\t" $2 + length($4) - 1 "\t" $4 "\t" al[x] "\t" (a1 != a2) } }' | sort -u > "$W/bulk"
COMMON='function dl(d,   b) { if (d < 250) return d; if (d < 300) return "250-299"; b = int((d - 300) / 100); if (b >= 97) return "10000+"; return (300 + b * 100) "-" (399 + b * 100) }
function comp(b) { return b == "A" ? "T" : b == "C" ? "G" : b == "G" ? "C" : b == "T" ? "A" : "N" }
function trim(r, a) { while (length(r) > 1 && length(a) > 1 && substr(r, length(r)) == substr(a, length(a))) { r = substr(r, 1, length(r) - 1); a = substr(a, 1, length(a) - 1) } return r ">" a }'
gzip -dc "$gvcf" | awk -F'\t' -v SEQF="$W/seq" -v BULK="$W/bulk" -v OUTN="$W/noise" -v OUTG="$W/germ" "$COMMON"'
BEGIN { getline seq < SEQF; L = length(seq)
        while ((getline l < BULK) > 0) { split(l, b, "\t"); for (p = b[1] - 10; p <= b[2] + 10; p++) ex[p] = 1
            nb[b[1]]++; br[b[1], nb[b[1]]] = b[3]; ba[b[1], nb[b[1]]] = b[4]; bh[b[1], nb[b[1]]] = b[5] } }
/^#/ { next }
{ pos = $2 + 0; n = split($9, k, ":"); split($10, v, ":"); dp = -1; dp1 = -1; ad = ""; ad1 = ""
  for (i = 1; i <= n; i++) { if (k[i] == "DP" && v[i] != ".") dp = v[i] + 0; if (k[i] == "DP_MMQ1" && v[i] != ".") dp1 = v[i] + 0
      if (k[i] == "AD") ad = v[i]; if (k[i] == "AD_MMQ1") ad1 = v[i] }
  na = split($5, alts, ","); nad = split(ad, A, ","); nad1 = split(ad1, A1, ",")
  nr = 0; for (i = 1; i <= na; i++) if (alts[i] == "<NON_REF>") nr = i
  for (j = 1; j <= nb[pos]; j++) {
      want = trim(br[pos, j], ba[pos, j]); alt = -1
      for (i = 1; i <= na; i++) if (i != nr && trim($4, alts[i]) == want) { alt = (i + 1 <= nad && A[i + 1] != ".") ? A[i + 1] + 0 : -1; break }
      if (alt < 0 && nr && nr + 1 <= nad && A[nr + 1] == "0") alt = 0
      if (alt < 0 || dp < 0) { unres++; continue }
      split(want, w, ">"); mt = (length(w[1]) == 1 && length(w[2]) == 1) ? "snv" : "indel"
      G[mt "\t" (bh[pos, j] ? "het" : "homalt") "\t" dl(dp) "\t" (alt >= 250 ? "250+" : alt)]++ }
  if (!(na == 1 && nr == 1)) next
  if (pos in ex) next
  a = pos > 1 ? substr(seq, pos - 1, 1) : "N"; m = substr(seq, pos, 1); c = pos < L ? substr(seq, pos + 1, 1) : "N"
  if (a c m !~ /^[ACGT]+$/) next
  if (m == "A" || m == "G") { t = comp(c); c = comp(a); a = t; m = comp(m) }
  ctx = a m c
  if (dp >= 0 && nad >= 2) N[ctx "\t60\t" dl(dp) "\t" (A[2] >= 20 ? "20+" : A[2])]++
  if (dp1 >= 0 && nad1 >= 2) N[ctx "\t1\t" dl(dp1) "\t" (A1[2] >= 20 ? "20+" : A1[2])]++ }
END { for (x in N) print x "\t" N[x] > OUTN; for (x in G) print x "\t" G[x] > OUTG }'
touch "$W/noise" "$W/germ"
cmp -s <(sort "$W/noise") <(unzip -p "$crev" stats/noise.tsv.gz | gzip -dc | tail -n +2 | sort) \
    || { echo "pack_bg_check: the noise table differs from a recount"; diff <(sort "$W/noise") <(unzip -p "$crev" stats/noise.tsv.gz | gzip -dc | tail -n +2 | sort) | head; exit 1; }
cmp -s <(sort "$W/germ") <(unzip -p "$crev" stats/germline.tsv.gz | gzip -dc | tail -n +2 | sort) \
    || { echo "pack_bg_check: the germline table differs from a recount"; diff <(sort "$W/germ") <(unzip -p "$crev" stats/germline.tsv.gz | gzip -dc | tail -n +2 | sort) | head; exit 1; }
echo "pack_bg_check: OK ($(wc -l < "$W/noise" | tr -d ' ') noise rows, $(wc -l < "$W/germ" | tr -d ' ') germline rows equal a recount)"
