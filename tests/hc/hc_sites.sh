#!/usr/bin/env bash
# scantk hc-sites refuses GVCFs that do not cover a whole chromosome:
#
#   tests/hc/hc_sites.sh [OUTDIR]
#
# Makes a 50 kb chromosome "mini" from the bundled slice (22:25290001-25340000, reads shifted onto
# it), runs scantk hc over all of it for the bulk and one cell, then:
#   - hc-sites -r mini on the whole GVCFs works;
#   - a cell GVCF missing the chromosome's end is refused, naming the first missing position;
#   - --partial accepts it;
#   - -r mini:1-20000 warns that the region is part of a chromosome;
#   - scantk-tools pack --is-bulk: exactly its members (GVCF, genotyped and forced sites, interval), the
#     genotypes equal GenotypeGVCFs run directly, GVCF parts == whole; scantk hc --bulk;
#     then scantk-tools pack and scantk collate on that bulk CREV.
# Needs samtools, bgzip and tabix on PATH, and `make` run first. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
export SCANTK=$ROOT/bin/scantk   # the tests/collate helpers run this (a shell may set SCANTK to something else)
unset SCANTK_PRESET SCANTK_PRESET_SHA   # run exactly what the tests say
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/hc-sites}
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"
fail() { echo "hc-sites: FAIL: $*"; exit 1; }

S=25290000; LEN=50000
(echo ">mini"; samtools faidx "$DATA/ref22.fa.gz" "22:$((S + 1))-$((S + LEN))" | tail -n +2) > ref.fa
samtools faidx ref.fa
samtools dict ref.fa > ref.dict 2> /dev/null
shift_reads() {  # BAM -> BAM on "mini": reads wholly inside the window, positions shifted
    (samtools view -H "$1" | grep -v '^@SQ'; printf '@SQ\tSN:mini\tLN:%s\n' $LEN
     samtools view "$1" "22:$((S + 1))-$((S + LEN))" | awk -F'\t' -v s=$S -v len=$LEN 'BEGIN { OFS = "\t" }
         { p = $4 - s; if (p < 1 || p + 300 > len) next
           $3 = "mini"; $4 = p
           if ($7 == "=" || $7 == "22") { $7 = "="; $8 = $8 - s; if ($8 < 1 || $8 > len) { $8 = 0; $7 = "*" } }
           print }') | samtools sort -o "$2" - 2> /dev/null
    samtools index "$2"
}
shift_reads "$DATA/Bulk_NA12878.bam" bulk.bam
shift_reads "$DATA/PTA_NA12878_C1.bam" cell.bam

hc() {  # hc NAME BAM [ARGS]
    local o=$1 b=$2; shift 2
    "$ROOT/bin/scantk" hc --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R ref.fa -I "$b" \
        --dont-use-soft-clipped-bases --minimum-mapping-quality 1 --call-mmq 60 --min-base-quality-score 10 \
        --emit-ref-confidence BP_RESOLUTION "$@" -O "$o.g.vcf.gz" > "$o.log" 2>&1 \
        || { tail -20 "$o.log" >&2; fail "scantk hc ($o)"; }
}
hc bulk bulk.bam &
hc cell cell.bam &
hc cellpart cell.bam -L mini:1-40000 &
hc cellpart2 cell.bam -L mini:40001-$LEN &
wait

# A phased table with the bulk's het SNVs (the phase itself does not matter here).
(printf '#chr\tpos\trefnt\taltnt\tphasedgt\n'
 gzip -dc bulk.g.vcf.gz | awk -F'\t' '!/^#/ && length($4) == 1 && $5 ~ /^[ACGT],<NON_REF>$/ && $10 ~ /^0\/1:/ {
     split($5, a, ","); print $1 "\t" $2 "\t" $4 "\t" a[1] "\t" (n++ % 2 ? "0|1" : "1|0") }') | bgzip -c > phased.tsv.gz
tabix -s 1 -b 2 -e 2 -S 1 phased.tsv.gz

T=$ROOT/build/scantk-tools
$T hc-sites -c cell.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini -o whole.tsv.gz 2> whole.err \
    || { cat whole.err; fail "whole-chromosome GVCFs refused"; }
n=$(($(gzip -dc whole.tsv.gz | wc -l) - 1))
[ "$n" -gt 0 ] || fail "no rows from whole-chromosome GVCFs"
if $T hc-sites -c cellpart.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini -o part.tsv.gz 2> part.err; then
    fail "a cell GVCF missing mini:40001-$LEN was accepted"
fi
grep -q "no record at mini:40001" part.err || { cat part.err; fail "the refusal does not name mini:40001"; }
$T hc-sites -c cellpart.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini --partial -o partok.tsv.gz 2> partok.err \
    || { cat partok.err; fail "--partial refused"; }
$T hc-sites -c cell.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini:1-20000 -o sub.tsv.gz 2> sub.err \
    || { cat sub.err; fail "sub-chromosome region refused"; }
grep -q "WARNING: mini:1-20000 is part of a chromosome" sub.err || fail "no warning for a sub-chromosome region"

# the bulk's CREV: scantk-tools pack --is-bulk. K here, because collate reads the run's bulk from it below
# (the pipeline packs W and gives collate the CRAM); cell.crev (crev make) is for pack's reads check.
"$ROOT/bin/scantk" crev make -T ref.fa -o cell.crev cell.bam > crev_cell.log 2>&1 || fail "crev make cell"
bpack() { "$ROOT/build/scantk-tools" pack --is-bulk --donor lodato:mini --java-options "-Xmx1g" -T ref.fa "$@"; }
bpack -s K -g bulk.g.vcf.gz -o bulk.crev bulk.bam > bulk.log 2>&1 || { tail -20 bulk.log >&2; fail "pack --is-bulk"; }
bm=$(unzip -l bulk.crev | awk '$4 ~ /^(hc|bulk)\// {print $4}' | sort | tr '\n' ' ')
[ "$bm" = "bulk/mini.forced.vcf.gz bulk/mini.forced.vcf.gz.tbi bulk/mini.genotyped.vcf.gz bulk/mini.genotyped.vcf.gz.tbi bulk/mini.interval.txt hc/mini.g.vcf.gz hc/mini.g.vcf.gz.tbi " ] \
    || fail "pack --is-bulk's members: $bm"
gtext() { unzip -p "$1" hc/mini.g.vcf.gz | gzip -dc; }   # a CREV's joined GVCF, as text
cmp -s <(gtext bulk.crev) <(gzip -dc bulk.g.vcf.gz) || fail "pack --is-bulk changed the GVCF"
ls bulk.crev.tmp* > /dev/null 2>&1 && fail "pack --is-bulk left work files: $(ls bulk.crev.tmp*)"
"$ROOT/bin/scantk" crev info bulk.crev > bulk.info.txt || fail "crev info on the bulk's CREV"
for m in hc/mini.g.vcf.gz bulk/mini.genotyped.vcf.gz bulk/mini.forced.vcf.gz bulk/mini.interval.txt; do
    grep -q "^  $m " bulk.info.txt || { cat bulk.info.txt; fail "crev info does not list $m"; }; done
unzip -p bulk.crev bulk/mini.genotyped.vcf.gz > bulk.geno.vcf.gz && tabix -p vcf bulk.geno.vcf.gz
unzip -p bulk.crev bulk/mini.forced.vcf.gz > forced.vcf.gz && tabix -p vcf forced.vcf.gz
"$ROOT/bin/scantk" gatk GenotypeGVCFs --java-options "-Xmx1g" -R ref.fa -V bulk.g.vcf.gz -L mini -O direct.geno.vcf.gz > direct.log 2>&1 \
    || { tail -20 direct.log >&2; fail "GenotypeGVCFs (direct)"; }
cmp -s <(gzip -dc bulk.geno.vcf.gz | grep -v '^#') <(gzip -dc direct.geno.vcf.gz | grep -v '^#') \
    || fail "pack --is-bulk: genotypes differ from GenotypeGVCFs run directly"
[ "$(bcftools view -H forced.vcf.gz | wc -l)" -gt 0 ] || fail "pack --is-bulk: no forced sites"
[ "$(bcftools view -H forced.vcf.gz | wc -l)" -eq "$(bcftools view -H --include 'GT="alt"' bulk.geno.vcf.gz | wc -l)" ] \
    || fail "pack --is-bulk: forced sites are not the genotyped non-reference sites"
[ "$(unzip -p bulk.crev bulk/mini.interval.txt)" = "mini" ] || fail "pack --is-bulk: interval mini not recorded"
# two GVCF parts (W, the default): the same genotypes as the whole GVCF
gpart() { (gzip -dc bulk.g.vcf.gz | grep '^#'; gzip -dc bulk.g.vcf.gz | grep -v '^#' | awk -F'\t' -v a=$1 -v b=$2 '$2 >= a && $2 <= b') \
          | bgzip > $3 && tabix -p vcf $3; }
gpart 1 25000 bulkp1.g.vcf.gz; gpart 25001 $LEN bulkp2.g.vcf.gz; gpart 1 30000 bulkpart.g.vcf.gz
bpack -@ 2 -g bulkp1.g.vcf.gz -g bulkp2.g.vcf.gz -o bulkw.crev bulk.bam > bulkw.log 2>&1 || { tail -20 bulkw.log >&2; fail "pack --is-bulk on two parts"; }
unzip -p bulkw.crev manifest.json | tr -d ' \n' | grep -q '"scheme":"W"' || fail "pack --is-bulk: default scheme is not W"
for m in forced genotyped; do
    cmp -s <(unzip -p bulkw.crev bulk/mini.$m.vcf.gz | gzip -dc | grep -v '^#') <(unzip -p bulk.crev bulk/mini.$m.vcf.gz | gzip -dc | grep -v '^#') \
        || fail "pack --is-bulk on two GVCF parts: bulk/mini.$m.vcf.gz differs from the whole GVCF's"
done
# the two parts are joined into one member, the whole GVCF's text; the manifest names the parts
cmp -s <(gtext bulkw.crev) <(gzip -dc bulk.g.vcf.gz) || fail "pack --is-bulk: the joined parts differ from the whole GVCF"
unzip -p bulkw.crev manifest.json | tr -d ' \n' | grep -q '"gvcfs":{"mini":\["hc/mini.g.vcf.gz"\]},"gvcf_sources":{"mini":\["bulkp1.g.vcf.gz","bulkp2.g.vcf.gz"\]}' \
    || { unzip -p bulkw.crev manifest.json; fail "pack: gvcfs/gvcf_sources not in the manifest"; }
# part of the chromosome: members still named by chromosome, the interval recorded; scantk hc --bulk
# refuses a -L outside it
bpack -g bulkpart.g.vcf.gz -o bulkpart.crev bulk.bam > bulkpart.log 2>&1 || { tail -20 bulkpart.log >&2; fail "pack --is-bulk on mini:1-30000"; }
[ "$(unzip -p bulkpart.crev bulk/mini.interval.txt)" = "mini:1-30000" ] || fail "pack --is-bulk: interval mini:1-30000 not recorded"
unzip -l bulkpart.crev | grep -q " bulk/mini.forced.vcf.gz$" || fail "pack --is-bulk on part: members not named by chromosome"
if "$ROOT/bin/scantk" hc -R ref.fa -I cell.bam -L mini:20001-40000 --bulk bulkpart.crev -O out.g.vcf.gz > hcout.log 2>&1; then
    fail "hc --bulk accepted -L outside the bulk's interval"; fi
grep -q "covers only mini:1-30000" hcout.log || { cat hcout.log; fail "hc --bulk outside the interval: wrong message"; }
# refusals: --is-bulk with -b; scantk bulk (removed)
if bpack -b bulk.crev -g bulk.g.vcf.gz -o bad.crev bulk.bam > isb.log 2>&1; then fail "pack accepted --is-bulk with -b"; fi
if "$ROOT/build/scantk-tools" pack --is-bulk -T ref.fa -g bulk.g.vcf.gz -o bad.crev bulk.bam > isd.log 2>&1; then fail "pack --is-bulk accepted no --donor"; fi
grep -q "\-\-is-bulk needs --donor" isd.log || { cat isd.log; fail "pack --is-bulk without --donor: wrong message"; }
bname=$(tabix -H bulk.g.vcf.gz | awk '/^#CHROM/ {print $10}')
cname=$(tabix -H cell.g.vcf.gz | awk '/^#CHROM/ {print $10}')
[ "$(unzip -p bulk.crev meta/sample.json)" = "{\"sample\": \"$bname\", \"donor\": \"lodato:mini\"}" ] || fail "pack --is-bulk: meta/sample.json is $(unzip -p bulk.crev meta/sample.json)"
grep -q "not packed against another bulk" isb.log || { cat isb.log; fail "pack --is-bulk -b: wrong message"; }
if "$ROOT/bin/scantk" bulk --crev bulk.crev -L mini > bulkrm.log 2>&1; then fail "scantk bulk still runs"; fi
grep -q "scantk bulk was removed" bulkrm.log || { cat bulkrm.log; fail "scantk bulk: wrong message"; }
# scantk hc --bulk: the bulk's non-reference sites forced into the cell
hc forced_bulk cell.bam -L mini --bulk bulk.crev &
hc forced_two cell.bam -L mini --bulk bulk.crev --bulk bulk.crev &
hc forced_manual cell.bam -L mini --alleles forced.vcf.gz &
wait
for fv in forced_bulk forced_two; do
    cmp -s <(gzip -dc $fv.g.vcf.gz | grep -v '^##') <(gzip -dc forced_manual.g.vcf.gz | grep -v '^##') \
        || fail "scantk hc $fv differs from --alleles with the same sites"
done
cmp -s <(gzip -dc forced_bulk.g.vcf.gz | grep -v '^#') <(gzip -dc cell.g.vcf.gz | grep -v '^#') \
    && fail "forcing the bulk's sites changed nothing (expected new alleles)"
# without -L the chromosomes are the bulk's; this bulk covers part of one (its hc ran with -L), which is refused
if "$ROOT/bin/scantk" hc -R ref.fa -I cell.bam --bulk bulk.crev -O x.g.vcf.gz > nol.log 2>&1; then fail "--bulk (partial bulk) without -L accepted"; fi
grep -q "covers only .* give -L inside" nol.log || { cat nol.log; fail "--bulk (partial bulk) without -L: wrong message"; }
# hc-sites with the pileup rows (compared with pack's evidence below)
$T hc-sites -c cell.g.vcf.gz -b bulk.g.vcf.gz -p phased.tsv.gz -r mini -o pile.tsv.gz --reads cell.bam -T ref.fa 2> pile.err \
    || { cat pile.err; fail "hc-sites with --reads"; }
np=$(($(gzip -dc pile.tsv.gz | wc -l) - 1))
[ "$np" -gt "$n" ] || fail "the pileup added no rows ($np vs $n)"
# scantk-tools pack: the cell's CREV (reads, GVCFs, evidence table) in one pass over the BAM
pack() { "$ROOT/build/scantk-tools" pack -T ref.fa "$@"; }
# K: the reads are compared with crev make's below, and collate reads the run's samples from K CREVs here
pack -@ 2 -s K -b bulk.crev -g cell.g.vcf.gz -o pack.crev cell.bam > pack.log 2>&1 || { cat pack.log; fail "scantk-tools pack"; }
pack -s K -b bulk.crev -g cellpart.g.vcf.gz -g cellpart2.g.vcf.gz -o pack2.crev cell.bam > pack2.log 2>&1 || { cat pack2.log; fail "scantk-tools pack on two parts"; }
for m in manifest.json reads/mini.cram reads/mini.cram.crai evidence/mini.tsv.gz evidence/mini.tsv.gz.tbi hc/mini.g.vcf.gz hc/mini.g.vcf.gz.tbi; do
    unzip -l pack.crev | awk '{print $4}' | grep -qx "$m" || fail "pack.crev has no $m"
done
cmp -s <(samtools view -T ref.fa <(unzip -p pack.crev reads/mini.cram)) <(samtools view -T ref.fa <(unzip -p cell.crev reads.cram)) \
    || fail "pack's reads differ from crev make's"
ne=$(($(unzip -p pack.crev evidence/mini.tsv.gz | gzip -dc | wc -l) - 1))
[ "$ne" -gt 0 ] || fail "pack's evidence table is empty"
cmp -s <(unzip -p pack.crev evidence/mini.tsv.gz | gzip -dc) <(unzip -p pack2.crev evidence/mini.tsv.gz | gzip -dc) \
    || fail "pack on two GVCF parts differs from pack on the whole GVCF"
# the hc pieces are joined into one member with the whole GVCF's records (headers differ only in hc's
# command line) and the index tabix would build
cmp -s <(gtext pack2.crev | grep -v '^#') <(gzip -dc cell.g.vcf.gz | grep -v '^#') || fail "pack: the joined hc pieces' records differ from the whole GVCF's"
unzip -p pack2.crev hc/mini.g.vcf.gz > j2.g.vcf.gz && tabix -p vcf j2.g.vcf.gz
cmp -s <(unzip -p pack2.crev hc/mini.g.vcf.gz.tbi | gzip -dc) <(gzip -dc j2.g.vcf.gz.tbi) || fail "pack: the joined GVCF's index differs from tabix's"
if pack -g cell.g.vcf.gz -g cell.g.vcf.gz -o packdup.crev cell.bam > packdup.log 2>&1; then fail "pack accepted the same GVCF twice"; fi
grep -q "is given twice" packdup.log || { cat packdup.log; fail "pack's duplicate refusal does not say why"; }
if pack -g cellpart.g.vcf.gz -g bulkp2.g.vcf.gz --partial -o packmix.crev cell.bam > packmix.log 2>&1; then fail "pack joined GVCFs of two samples"; fi
grep -q "have different samples" packmix.log || { cat packmix.log; fail "pack's two-sample refusal does not say why"; }
# a GVCF holding two chromosomes (mini and a copy, mini2) is split into one member per chromosome, each with
# that chromosome's records and the file's header (read through the index, not copied as blocks)
(cat ref.fa; echo ">mini2"; tail -n +2 ref.fa) > ref2.fa && samtools faidx ref2.fa && samtools dict ref2.fa > ref2.dict 2> /dev/null
samtools view -H cell.bam | awk -v l=$LEN '{print} /^@SQ.*SN:mini\t/ {print "@SQ\tSN:mini2\tLN:" l}' > two.h.sam
samtools reheader two.h.sam cell.bam > cell2.bam && samtools index cell2.bam
(gzip -dc cell.g.vcf.gz | grep '^##'; echo "##contig=<ID=mini2,length=$LEN>"; gzip -dc cell.g.vcf.gz | grep '^#CHROM'
 gzip -dc cell.g.vcf.gz | grep -v '^#'; gzip -dc cell.g.vcf.gz | grep -v '^#' | sed 's/^mini\t/mini2\t/') | bgzip > two.g.vcf.gz && tabix -p vcf two.g.vcf.gz
"$ROOT/build/scantk-tools" pack -T ref2.fa -g two.g.vcf.gz -o two.crev cell2.bam > two.log 2>&1 || { cat two.log; fail "pack on a two-chromosome GVCF"; }
for c in mini mini2; do
    cmp -s <(unzip -p two.crev hc/$c.g.vcf.gz | gzip -dc) <(tabix -h two.g.vcf.gz $c) || fail "pack: hc/$c.g.vcf.gz is not two.g.vcf.gz's $c"; done
# every evidence row is a pileup row of hc-sites --reads, with the same counts, unless the GVCF names it
# (hc-sites does not match padded GVCF alleles) or it is at or next to an hSNP (hc-sites piles up elsewhere)
gzip -dc pile.tsv.gz | awk -F'\t' 'NR > 1 && $10 == 2 {print $2"\t"$4"\t"$5"\t"$8"\t"$9}' | sort > hs_pile.txt
unzip -p pack.crev evidence/mini.tsv.gz | gzip -dc | awk -F'\t' 'NR > 1 {print $2"\t"$3"\t"$4"\t"$6"\t"$7}' | sort > pk.txt
gzip -dc phased.tsv.gz | awk 'NR > 1 {print $2}' > hpos.txt
extra=$(comm -13 hs_pile.txt pk.txt | awk -F'\t' 'NR == FNR {h[$1] = 1; next} !(($1 in h) || (($1 + 1) in h))' hpos.txt - | wc -l)
[ "$extra" -eq 0 ] || fail "pack has $extra evidence rows hc-sites --reads does not explain"
pack -s K -b bulk.crev -g cellpart.g.vcf.gz -o pack3.crev cell.bam > pack3.log 2>&1 || { cat pack3.log; fail "pack refused a GVCF covering part of mini"; }
grep -q "WARNING: the GVCFs cover only mini:1-40000 of mini" pack3.log || { cat pack3.log; fail "pack: no warning for a partial GVCF"; }
unzip -p pack3.crev manifest.json | tr -d ' \n' | grep -q '"whole_contigs":false,"coverage":{"mini":"1-40000"}' \
    || fail "pack: coverage not recorded in the manifest"
unzip -p pack.crev manifest.json | tr -d ' \n' | grep -q '"whole_contigs":true,"coverage":{"mini":"1-50000"}' \
    || fail "pack: whole coverage not recorded in the manifest"
bcftools view -r mini:1-20000 -Oz -o gapA.g.vcf.gz cell.g.vcf.gz && tabix -p vcf gapA.g.vcf.gz
bcftools view -r mini:30001-$LEN -Oz -o gapB.g.vcf.gz cell.g.vcf.gz && tabix -p vcf gapB.g.vcf.gz
if pack -g gapA.g.vcf.gz -g gapB.g.vcf.gz -o pack5.crev cell.bam > pack5.log 2>&1; then fail "pack accepted GVCFs with a gap"; fi
grep -q "have a gap: no record at mini:20001" pack5.log || { cat pack5.log; fail "pack's gap refusal does not name mini:20001"; }
[ ! -e pack5.crev ] || fail "pack left a CREV behind after refusing"
pack --partial -g gapA.g.vcf.gz -g gapB.g.vcf.gz -o pack4.crev cell.bam > pack4.log 2>&1 || { cat pack4.log; fail "pack --partial (gaps)"; }
# background tables: noise always, germline with --bulk; both equal an independent recount
unzip -l pack.crev | awk '{print $4}' | grep -qx stats/noise.tsv.gz || fail "pack.crev has no stats/noise.tsv.gz"
pack -s K -g cell.g.vcf.gz -o packnob.crev cell.bam > packnob.log 2>&1 || { cat packnob.log; fail "scantk-tools pack without -b"; }
! unzip -l packnob.crev | awk '{print $4}' | grep -qx stats/germline.tsv.gz || fail "pack without --bulk wrote a germline table"
# meta/sample.json: the cell's donor comes from its -b bulk; none without -b or --donor; a --donor unlike the bulk's is refused
[ "$(unzip -p pack.crev meta/sample.json)" = "{\"sample\": \"$cname\", \"donor\": \"lodato:mini\"}" ] || fail "pack -b: meta/sample.json is $(unzip -p pack.crev meta/sample.json)"
[ "$(unzip -p packnob.crev meta/sample.json)" = "{\"sample\": \"$cname\", \"donor\": null}" ] || fail "pack: meta/sample.json is $(unzip -p packnob.crev meta/sample.json)"
unzip -p pack.crev manifest.json | tr -d ' \n' | grep -q "\"bulk_samples\":\[\"$bname\"\]" || fail "pack -b: bulk_samples not in the manifest"
if pack -b bulk.crev --donor other -g cell.g.vcf.gz -o packod.crev cell.bam > packod.log 2>&1; then fail "pack -b accepted a --donor unlike the bulk's"; fi
grep -q "is from donor lodato:mini" packod.log || { cat packod.log; fail "pack's --donor refusal does not say why"; }
# scantk crev set: a new donor, appended; the manifest is unchanged
cp pack.crev setd.crev
"$ROOT/bin/scantk" crev set setd.crev donor=lodato:other 2> setd.log || { cat setd.log; fail "crev set"; }
[ "$(unzip -p setd.crev meta/sample.json)" = "{\"sample\": \"$cname\", \"donor\": \"lodato:other\"}" ] || fail "crev set: meta/sample.json is $(unzip -p setd.crev meta/sample.json)"
cmp -s <(unzip -p setd.crev manifest.json) <(unzip -p pack.crev manifest.json) || fail "crev set changed the manifest"
"$ROOT/bin/scantk" crev info setd.crev | grep -q "donor lodato:other, cell" || fail "crev info does not show the new donor"
"$ROOT/bin/scantk" crev info bulk.crev | grep -q "donor lodato:mini, bulk" || fail "crev info does not show the bulk's kind"
if "$ROOT/bin/scantk" crev set setd.crev donor='a b' 2> /dev/null; then fail "crev set accepted a donor with a space"; fi
pack -b bulk.crev -g forced_bulk.g.vcf.gz -o packbg.crev cell.bam > packbg.log 2>&1 || { cat packbg.log; fail "scantk-tools pack --bulk"; }
"$ROOT/tests/hc/pack_bg_check.sh" packbg.crev forced_bulk.g.vcf.gz ref.fa bulk.geno.vcf.gz > bgcheck.log || { cat bgcheck.log; fail "pack's background tables"; }
bgm=$(unzip -p packbg.crev manifest.json)
num() { echo "$bgm" | grep -o "\"$1\": [0-9]*" | awk '{print $2}'; }
[ "$(num germline_sites)" -gt 0 ] && [ $(( $(num germline_sites) + $(num germline_unresolved) )) -eq "$(num bulk_sites)" ] \
    || fail "pack: germline sites + unresolved != bulk sites"
nb60=$(unzip -p packbg.crev stats/noise.tsv.gz | gzip -dc | awk -F'\t' '$2 == 60 {s += $5} END {print s + 0}')
[ "$nb60" -eq $(( $(num reference_block_positions) - $(num excluded_near_bulk_sites) - $(num no_context) )) ] \
    || fail "pack: noise positions != reference blocks - excluded - no context"
if pack -b pack.crev -g cell.g.vcf.gz -o packbad.crev cell.bam > packbad.log 2>&1; then fail "pack accepted a --bulk CREV without genotyped sites"; fi
grep -q "has no bulk/mini.genotyped.vcf.gz" packbad.log || { cat packbad.log; fail "pack's --bulk refusal does not say why"; }
# the default scheme, W: everything but the reads comes from the BAM, so it equals the K CREV's
pack -b bulk.crev -g cell.g.vcf.gz -o packw.crev cell.bam > packw.log 2>&1 || { cat packw.log; fail "scantk-tools pack (W)"; }
unzip -p packw.crev manifest.json | tr -d ' \n' | grep -q '"scheme":"W"' || fail "pack: the default scheme is not W"
for m in evidence/mini.tsv.gz stats/noise.tsv.gz hc/mini.g.vcf.gz hc/mini.g.vcf.gz.tbi; do
    cmp -s <(unzip -p packw.crev $m) <(unzip -p pack.crev $m) || fail "pack W: $m differs from pack K"; done
echo "pack: PASS ($ne evidence rows; reads as crev make; two parts == whole; truncated GVCF refused; --partial ok;"
echo "      background tables: $(cut -d'(' -f2 bgcheck.log | tr -d ')'); totals consistent; bulk without genotyped sites refused)"

# scantk collate region / view (built when cargo was on PATH at make time)
if [ -x "$ROOT/build/scantk-collate" ]; then
    clt() { "$ROOT/bin/scantk" collate "$@"; }
    B="--bulk $bname --sample bulk.crev"
    clt region --reassembly none -T ref.fa -r mini -o whole.collate $B -@ 2 --sample pack.crev 2> clt.log || { cat clt.log; fail "collate region"; }
    clt region --reassembly none -T ref.fa -r mini:1-30000 -o p1.collate $B --sample pack.crev 2>> clt.log || { cat clt.log; fail "collate region (part 1)"; }
    clt region --reassembly none -T ref.fa -r mini:30001-$LEN -o p2.collate $B --sample pack.crev 2>> clt.log || { cat clt.log; fail "collate region (part 2)"; }
    clt view --check whole.collate > /dev/null || fail "collate view --check on a fresh region file"
    if clt region --reassembly none -T ref.fa -r mini -o cov.collate $B --sample pack3.crev > cov.log 2>&1; then
        fail "collate accepted a cell whose GVCF does not cover the region"; fi
    grep -q "has no record at mini:50000, so it does not cover the region mini:1-50000" cov.log || { cat cov.log; fail "collate's coverage refusal: wrong message"; }
    clt region --reassembly none -T ref.fa -r mini:1-30000 -o cov2.collate $B --sample pack3.crev 2> cov2.log \
        || { cat cov2.log; fail "collate refused a region inside the cell's coverage"; }
    ns=$(($(clt view whole.collate | wc -l) - 1))
    [ "$ns" -gt 0 ] || fail "collate: empty site catalog"
    cname=$(tabix -H cell.g.vcf.gz | awk '/^#CHROM/ {print $10}')
    bname=$(tabix -H bulk.g.vcf.gz | awk '/^#CHROM/ {print $10}')
    for v in "" "--sample $cname" "--sample $bname"; do
        # shellcheck disable=SC2086
        cmp -s <(clt view $v whole.collate) <(clt view $v p1.collate; clt view $v p2.collate | tail -n +2) \
            || fail "collate: two regions differ from the whole (view $v)"
    done
    "$ROOT/tests/collate/check_region.sh" whole.collate mini 1 $LEN "$cname=cell.g.vcf.gz" "$bname=bulk.g.vcf.gz" > cltcheck.log \
        || { cat cltcheck.log; fail "collate: the region file disagrees with the GVCFs"; }
    SCANTK_COLLATE_ALL_TARGETED=1 clt region --reassembly none -T ref.fa -r mini -o allt.collate $B --sample pack.crev 2>> clt.log \
        || { cat clt.log; fail "collate region (all targeted)"; }
    "$ROOT/tests/collate/check_targeted.sh" whole.collate allt.collate ref.fa "$cname=pack.crev" "$bname=bulk.crev" > clttgt.log \
        || { cat clttgt.log; fail "collate: targeted or CIGAR counts disagree with count-cigars or the evidence"; }
    "$ROOT/tests/collate/check_depth.sh" whole.collate mini 1 $LEN "$cname=cell.bam" bulk.bam > cltdp.log \
        || { cat cltdp.log; fail "collate: the depth profile disagrees with a recount"; }
    clt gather -o mini.json whole.collate 2> gather.log || { cat gather.log; fail "collate gather"; }
    clt view --check whole.collate > /dev/null || fail "collate view --check after gather"
    ng=$(unzip -p whole.collate gathered/sites.tsv.gz | gzip -dc | grep -vc '^#' || true)
    [ "$ng" -eq "$ns" ] || fail "collate gather: $ng gathered rows for $ns sites"
    cp p1.collate bad.collate
    unzip -p p2.collate "samples/$cname.bin" > other.bin
    "$ROOT/bin/scantk" crev add bad.collate "samples/$cname.bin=other.bin"
    if clt view --check bad.collate > bad.log 2>&1; then fail "collate view accepted another region's sample block"; fi
    grep -q "written for another site block" bad.log || { cat bad.log; fail "collate's refusal does not say why"; }
    # the run's own samples must be read losslessly: a W CREV's reads are refused, its CRAM/BAM accepted
    if clt region --reassembly none -T ref.fa -r mini -o w.collate $B --sample packw.crev > w.log 2>&1; then
        fail "collate read a run cell from W reads"; fi
    grep -q "which only panel samples" w.log || { cat w.log; fail "collate's W refusal: wrong message"; }
    printf 'packw.crev\tcell.bam\nbulkw.crev\tbulk.bam\n' > wsamples.txt
    clt region --reassembly none -T ref.fa -r mini -o w.collate --bulk $bname --samples-file wsamples.txt 2> w.log \
        || { cat w.log; fail "collate with W CREVs and their BAMs"; }
    for v in "" "--sample $cname" "--sample $bname"; do
        # shellcheck disable=SC2086
        cmp -s <(clt view $v w.collate) <(clt view $v whole.collate) || fail "collate: W CREVs + BAMs differ from K CREVs (view $v)"
    done
    if clt region --reassembly none -T ref.fa -r mini -o dup.collate $B --sample pack.crev --sample pack2.crev > dup.log 2>&1; then fail "collate accepted two samples with one name"; fi
    grep -q "two samples are named" dup.log || { cat dup.log; fail "collate's duplicate-name refusal does not say why"; }
    [ ! -e dup.collate ] || fail "collate left a region file behind after refusing"
    # roles from the CREVs: --sample order does not matter; W reads with ,READS; the run's donor's cell packed without -b,
    # or against another bulk, is refused; another donor's cell is a panel sample (no effect on the cells' sites);
    # a panel sample packed against the run's bulk is warned about
    clt region --reassembly none -T ref.fa -r mini -o rev.collate --sample pack.crev --bulk $bname --sample bulk.crev 2> rev.log \
        || { cat rev.log; fail "collate region (samples in another order)"; }
    cmp -s <(clt view rev.collate) <(clt view whole.collate) || fail "collate: --sample order changed the output"
    clt region --reassembly none -T ref.fa -r mini -o wc.collate $B --sample packw.crev,cell.bam 2> wc.log || { cat wc.log; fail "collate --sample CREV,READS"; }
    cmp -s <(clt view wc.collate) <(clt view whole.collate) || fail "collate: --sample CREV,READS differs from the K CREV"
    if clt region --reassembly none -T ref.fa -r mini -o nob.collate $B --sample packnob.crev > nob.log 2>&1; then fail "collate accepted a cell without a donor"; fi
    grep -q "records no donor" nob.log || { cat nob.log; fail "collate's no-donor refusal: wrong message"; }
    cp packnob.crev nobd.crev; "$ROOT/bin/scantk" crev set nobd.crev donor=lodato:mini 2> /dev/null
    if clt region --reassembly none -T ref.fa -r mini -o nob.collate $B --sample nobd.crev > nob.log 2>&1; then fail "collate accepted a run cell packed without -b"; fi
    grep -q "packed without -b" nob.log || { cat nob.log; fail "collate's no -b refusal: wrong message"; }
    if clt region --reassembly none -T ref.fa -r mini -o nob.collate --sample bulk.crev --sample pack.crev --bulk nosuch > nob.log 2>&1; then
        fail "collate accepted a --bulk no sample has"; fi
    grep -q "no --sample CREV records that sample" nob.log || { cat nob.log; fail "collate's unknown --bulk refusal: wrong message"; }
    if clt region --reassembly none -T ref.fa -r mini -o nob.collate --bulk $cname --sample bulk.crev --sample pack.crev > nob.log 2>&1; then
        fail "collate accepted a cell as the bulk"; fi
    grep -q "has no bulk/ members" nob.log || { cat nob.log; fail "collate's --bulk refusal: wrong message"; }
    # a panel sample: the cell's GVCF under another name, packed against the run's bulk, then given another donor
    (gzip -dc cell.g.vcf.gz | sed "/^#CHROM/s/\t$cname\$/\tpanelcell/") | bgzip > pcell.g.vcf.gz && tabix -p vcf pcell.g.vcf.gz
    pack -b bulk.crev -g pcell.g.vcf.gz -o pcell.crev cell.bam > pcell.log 2>&1 || { cat pcell.log; fail "pack (panel cell)"; }
    "$ROOT/bin/scantk" crev set pcell.crev donor=lodato:other 2> /dev/null
    clt region --reassembly none -T ref.fa -r mini -o pan.collate $B --sample pcell.crev,cell.bam --sample pack.crev 2> pan.log || { cat pan.log; fail "collate with a panel sample"; }
    grep -q "WARNING: panelcell .*packed against the run's bulk $bname" pan.log || { cat pan.log; fail "collate: no warning for a panel sample packed against the run's bulk"; }
    grep -q "WARNING: donor lodato:other: its samples are tied to" pan.log && fail "collate: a donor-collision warning for one bulk"
    roles=$(clt view --manifest pan.collate | tr -d ' \n' | grep -o '"name":"[^"]*","role":"[^"]*","donor":"[^"]*","kind":"[^"]*"' | tr '\n' ' ')
    [ "$roles" = "\"name\":\"$bname\",\"role\":\"bulk\",\"donor\":\"lodato:mini\",\"kind\":\"bulk\" \"name\":\"$cname\",\"role\":\"cell\",\"donor\":\"lodato:mini\",\"kind\":\"cell\" \"name\":\"panelcell\",\"role\":\"panel\",\"donor\":\"lodato:other\",\"kind\":\"cell\" " ] \
        || fail "collate: roles in the manifest: $roles"
    cmp -s <(clt view --sample $cname pan.collate) <(clt view --sample $cname whole.collate) || fail "collate: a panel sample changed the cell's rows"
    cmp -s <(clt view pan.collate) <(clt view whole.collate) || fail "collate: a panel sample changed the sites"
    # panel reads (docs/notes/ireads-plan.md, stage D): a panel sample is read from its CREV's I reads (scantk
    # hcpileup); a panel CREV with other reads is refused unless its reads are given; a run cell's I reads are refused
    if clt region --reassembly none -T ref.fa -r mini -o panw.collate $B --sample pcell.crev --sample pack.crev > panw.log 2>&1; then
        fail "collate read a panel sample from W reads without READS"; fi
    grep -q "make its CREV with scantk hcpileup" panw.log || { cat panw.log; fail "collate's panel W refusal: wrong message"; }
    clt region --reassembly none -T ref.fa -r mini -o panw.collate $B --sample 'pcell.crev,crev:pcell.crev!/reads/mini.cram' --sample pack.crev 2> panw.log \
        || { cat panw.log; fail "collate with a panel sample's W reads given explicitly"; }
    cmp -s <(clt view panw.collate) <(clt view whole.collate) || fail "collate: a panel sample (W reads) changed the sites"
    if [ -x "$ROOT/build/scantk-hc-rs" ]; then
        samtools view -H cell.bam | sed "/^@RG/s/\tSM:[^\t]*/\tSM:panelcell/" > pcell.hdr
        samtools reheader pcell.hdr cell.bam > pcell.bam && samtools index pcell.bam
        hcp() {  # hcp OUT.crev BAM
            "$ROOT/bin/scantk" hcpileup -R ref.fa -I "$2" --bulk bulk.crev -L mini --dont-use-soft-clipped-bases \
                --minimum-mapping-quality 1 --call-mmq 60 --min-base-quality-score 10 --emit-ref-confidence BP_RESOLUTION \
                -O "$1" > "$1.log" 2>&1 || { tail -20 "$1.log"; fail "scantk hcpileup ($1)"; }
        }
        hcp pcelli.crev pcell.bam
        hcp celli.crev cell.bam
        "$ROOT/bin/scantk" crev set pcelli.crev donor=lodato:other 2> /dev/null
        "$ROOT/bin/scantk" crev set celli.crev donor=lodato:mini 2> /dev/null
        unzip -p pcelli.crev manifest.json | tr -d ' \n' | grep -q '"scheme":"I"' || fail "hcpileup: the CREV's scheme is not I"
        clt region --reassembly none -T ref.fa -r mini -o pani.collate $B --sample pcelli.crev --sample pack.crev 2> pani.log \
            || { cat pani.log; fail "collate with a panel sample's I reads"; }
        cmp -s <(clt view --sample $cname pani.collate) <(clt view --sample $cname whole.collate) || fail "collate: a panel sample (I reads) changed the cell's rows"
        cmp -s <(clt view pani.collate) <(clt view whole.collate) || fail "collate: a panel sample (I reads) changed the sites"
        if clt region --reassembly none -T ref.fa -r mini -o celli.collate $B --sample celli.crev > celli.log 2>&1; then
            fail "collate read a run cell from its I reads"; fi
        grep -q "are its I reads" celli.log || { cat celli.log; fail "collate's run-cell I refusal: wrong message"; }
        clt region --reassembly none -T ref.fa -r mini -o celli.collate $B --sample celli.crev,cell.bam 2> celli.log \
            || { cat celli.log; fail "collate with a run cell's I CREV and its BAM"; }
        pi="; panel I reads read, run-cell I reads refused"
    else pi="; hcpileup checks skipped (no Rust hc)"; fi
    echo "collate: PASS ($ns sites; two regions == whole; $(cut -d'(' -f2 cltcheck.log | tr -d ')'); targeted, CIGAR and depth checks; gather; swapped block and duplicate names refused; W reads refused, W CREVs + BAMs == K;"
    echo "         roles from CREV donors: order-free, panel sample changes no cell rows, donor/-b/--bulk refusals and warnings;"
    echo "         panel W reads refused unless given$pi)"
    # scantk refine: every chromosome (here one) into the cell's CREV, then the genome-wide step. The mini data has
    # no training sites, on which r-scan2's FDR step stops, so a stand-in Rscript writes the genome step's files
    # (the real step is checked by the pipeline tests). A rerun replaces the refine/ members; a failure leaves the
    # CREV as it was.
    {
        echo '#!/bin/sh'
        echo '# stand-in for Rscript scantk-refine-genome.R: writes PREFIX.{calls,burden,summary}.tsv, .table.tsv.gz, .objects.rds'
        echo 'shift; while [ $# -gt 0 ]; do case $1 in --out) out=$2; shift 2 ;; *) shift ;; esac; done'
        echo 'for x in calls burden summary; do echo "stand-in $x" > "$out.$x.tsv"; done'
        echo 'echo stand-in | gzip -c > "$out.table.tsv.gz"; echo stand-in > "$out.objects.rds"; echo "genome-wide step (stand-in)" >&2'
    } > fake_rscript && chmod +x fake_rscript
    if true; then
        export SCANTK_RSCRIPT=$PWD/fake_rscript
        mkdir -p rcollate && ln -sf ../mini.json rcollate/mini.json
        cp pack.crev rf.crev
        rf() { "$ROOT/bin/scantk" refine --collate rcollate --crev rf.crev --genome hs37d5 -@ 2 "$@"; }
        rf > rf.log 2>&1 || { cat rf.log; fail "scantk refine"; }
        for m in mini.score.tsv.gz mini.score.tsv.gz.tbi mini.fit.tsv mini.annot.tsv.gz mini.depth.tsv.gz calls.tsv burden.tsv summary.tsv genome.tsv.gz genome.rds manifest.json; do
            unzip -l rf.crev | awk '{print $4}' | grep -qx "refine/$m" || fail "refine: rf.crev has no refine/$m"
        done
        for m in $(unzip -l pack.crev | awk 'NR > 3 && $4 != "" {print $4}' | grep -v '^-'); do
            cmp -s <(unzip -p rf.crev "$m") <(unzip -p pack.crev "$m") || fail "refine changed the CREV's member $m"
        done
        ls rf.crev.refine.tmp.* > /dev/null 2>&1 && fail "refine left its intermediate files"
        [ ! -e rf.crev.lock ] || fail "refine left the CREV locked"
        "$ROOT/bin/scantk" crev inspect rf.crev > inspect.log || fail "crev inspect"
        grep -q "scantk refine of $cname" inspect.log || { cat inspect.log; fail "crev inspect: no overview"; }
        cmp -s <("$ROOT/bin/scantk" crev cat -z rf.crev refine/mini.score.tsv.gz) <(unzip -p rf.crev refine/mini.score.tsv.gz | gzip -dc) \
            || fail "crev cat -z"
        # the score table is hc-score's on the tables refine builds
        rf --keep-tables rtab > /dev/null 2> rf2.log || { cat rf2.log; fail "scantk refine (rerun)"; }
        grep -q "replacing the 11 refine/ members" rf2.log || { cat rf2.log; fail "refine rerun: earlier members not replaced"; }
        [ "$(unzip -l rf.crev | grep -c ' refine/')" -eq 11 ] || fail "refine rerun: the CREV lists $(unzip -l rf.crev | grep -c ' refine/') refine/ members"
        "$ROOT/bin/scantk" hc-score -s rtab/mini.sites.tsv -r mini --cell-cigars rtab/mini.cell.cigars.tsv --bulk-cigars rtab/mini.bulk.cigars.tsv \
            -o hcs.tsv.gz --fit-out hcs.fit.tsv 2> hcs.log || { cat hcs.log; fail "hc-score on refine's tables"; }
        cmp -s <(gzip -dc hcs.tsv.gz) <("$ROOT/bin/scantk" crev cat -z rf.crev refine/mini.score.tsv.gz) || fail "refine's score table differs from hc-score's"
        cmp -s hcs.fit.tsv <("$ROOT/bin/scantk" crev cat rf.crev refine/mini.fit.tsv) || fail "refine's fit differs from hc-score's"
        # failures leave the CREV as it was
        m0=$(md5sum < rf.crev)
        if SCANTK_RSCRIPT=false rf > rf3.log 2>&1; then fail "refine succeeded without its R step"; fi
        [ "$(md5sum < rf.crev)" = "$m0" ] || fail "a failed refine changed the CREV"
        [ ! -e rf.crev.lock ] || fail "a failed refine left the CREV locked"
        ls rf.crev.refine.tmp.* > /dev/null 2>&1 && fail "a failed refine left its intermediate files"
        echo "99999 0" > rf.crev.lock
        if rf > rf4.log 2>&1; then fail "refine wrote a locked CREV"; fi
        grep -q "another process is writing it" rf4.log || { cat rf4.log; fail "refine's lock refusal does not say why"; }
        rm rf.crev.lock
        if rf --amp MDA > rf5.log 2>&1; then fail "refine --amp MDA without --ref"; fi
        unset SCANTK_RSCRIPT
        echo "refine: PASS (results in the CREV, other members untouched; == hc-score on its tables; rerun replaces; R failure and lock leave the CREV as it was)"
    fi
else
    echo "collate, refine: SKIPPED (build/scantk-collate not built: cargo was not on PATH)"
fi
echo "hc-sites: PASS ($n rows on the whole chromosome, $np with pileup rows; partial GVCF refused; --partial and sub-chromosome warning ok)"
