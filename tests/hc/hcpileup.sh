#!/usr/bin/env bash
# scantk hcpileup (docs/notes/ireads-plan.md) is the Rust hc and pack's scheme-I pass in one process, one pass over the
# reads (the hc's workers do pack's pass on the reads they decode; SCANTK_HCPILEUP_TWO_PASS=1 keeps the second pass):
#
#   tests/hc/hcpileup.sh [OUTDIR]
#
# On the bundled PTA slice, over a 2 kb piece (22:25,310,001-25,312,000):
#   - hcpileup's CREV equals scantk hc --i-reads-output then scantk-tools pack -s I --i-reads, member by member
#     (every member, the indexes too, byte for byte)
#     (the GVCF up to its command-line header line; the manifest up to the command lines and file names);
#   - its reads are exactly the hc's I reads (name, flag, position), each with an XI tag, and the manifest says
#     scheme I and counts them;
#   - no temporary file is left next to the output;
#   - an output not named .crev and --i-reads-output are refused;
#   - the GVCF members are streamed into the CREV (checked with ZIP64 records forced); if pack fails after the
#     hc, the hc's output is kept as one file, OUT.crev.partial (GVCF members + hc/ireads.bam); if the hc
#     fails, nothing is left;
#   - on two contigs (the slice copied to contig 21 as well; one GVCF per contig, linked into the CREV),
#     with a bulk: hcpileup --is-bulk equals scantk hc then pack --is-bulk, and a cell's hcpileup --bulk equals
#     scantk hc --bulk then pack -b, with the GVCF scan checked against pack's parser (SCANTK_PK_CHECK=1),
#     and equals itself with the scan off (SCANTK_PK=0: two passes, pack reads the GVCFs back);
#   - failures: pack failing after the hc leaves OUT.crev.partial (the members written so far), with either pass.
# Needs samtools, bgzip and tabix on PATH, java for the bulk's GenotypeGVCFs, and `make all` run first; skipped without the Rust hc. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/hcpileup-test}
[ -x "$ROOT/build/scantk-hc-rs" ] || { echo "hcpileup: SKIP (no build/scantk-hc-rs: the Rust hc builds on Linux x86-64 with cargo)"; exit 0; }
rm -rf "$OUT" && mkdir -p "$OUT/two" "$OUT/one" "$OUT/multi"
cd "$OUT"
S=$ROOT/bin/scantk
B=$DATA/PTA_NA12878_C1.bam
gzip -dc "$DATA/ref22.fa.gz" > ref.fa
samtools faidx ref.fa
/bin/cp "$DATA/ref22.dict" ref.dict
fail() { echo "hcpileup: $*" >&2; exit 1; }
HC=(-R ref.fa -I "$B" -L 22:25310001-25312000 --dont-use-soft-clipped-bases --minimum-mapping-quality 1
    --call-mmq 60 --min-base-quality-score 10 --emit-ref-confidence BP_RESOLUTION)

# two steps
"$S" hc "${HC[@]}" -O two/cell.g.vcf.gz --i-reads-output two/ireads.bam > two/hc.log 2>&1 \
    || { tail -20 two/hc.log >&2; fail "scantk hc failed"; }
"$ROOT/build/scantk-tools" pack -T ref.fa -g two/cell.g.vcf.gz -o two/cell.crev -s I --i-reads two/ireads.bam "$B" \
    2> two/pack.log || { tail -5 two/pack.log >&2; fail "pack -s I failed"; }
# one
"$S" hcpileup "${HC[@]}" -O one/cell.crev > one/hcpileup.log 2>&1 \
    || { tail -20 one/hcpileup.log >&2; fail "scantk hcpileup failed"; }
left=$(ls one | grep -v -e '^cell\.crev$' -e '^hcpileup\.log$' || true)
[ -z "$left" ] || fail "temporary files left next to the output: $left"

for d in one two; do (cd $d && mkdir m && cd m && unzip -q ../cell.crev); done
m1=$(cd one/m && find . -type f | sort)
m2=$(cd two/m && find . -type f | sort)
[ "$m1" = "$m2" ] || fail "the two CREVs hold different members"
for f in $m1; do
    case $f in
    ./manifest.json|./hc/*.g.vcf.gz.tbi) ;;
    ./hc/*.g.vcf.gz)
        cmp -s <(zcat one/m/$f | grep -v '^##scantkCommandLine=') <(zcat two/m/$f | grep -v '^##scantkCommandLine=') \
            || fail "$f differs beyond the command line"
        zcat one/m/$f | grep '^##scantkCommandLine=.*CommandLine="scantk-hc-rs hcpileup ' > /dev/null \
            || fail "$f does not record the hcpileup command line" ;;
    ./reads/*.cram)   # bytes 7-26 are the CRAM file id (from the output path)
        cmp -s <(tail -c +27 one/m/$f) <(tail -c +27 two/m/$f) || fail "$f differs beyond its file id" ;;
    *) cmp -s one/m/$f two/m/$f || fail "$f differs" ;;
    esac
done
python3 - one/m/manifest.json two/m/manifest.json <<'EOF' || fail "the manifests differ beyond command lines and file names"
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:3])
def strip(o):
    if isinstance(o, dict): return {k: strip(v) for k, v in o.items() if k not in ("command", "command_line", "argv", "gvcfs", "gvcf_sources", "gvcfs_from", "input", "created", "version", "made_by")}
    if isinstance(o, list): return [strip(v) for v in o]
    return o
if strip(a) != strip(b):
    ka, kb = strip(a), strip(b)
    for k in sorted(set(ka) | set(kb)):
        if ka.get(k) != kb.get(k): print(k, ka.get(k), kb.get(k), file=sys.stderr)
    sys.exit(1)
EOF

# the reads: the hc's I reads, each with XI; the manifest's scheme and count
key() { awk -F'\t' '{ print $1 "\t" $2 "\t" $3 "\t" $4 }' | sort; }
samtools view two/ireads.bam | key > want.reads
for c in one/m/reads/*.cram; do samtools view -T ref.fa $c; done | key > got.reads
[ -s want.reads ] || fail "the hc kept no I reads: the test cannot see them"
cmp -s want.reads got.reads || { diff want.reads got.reads | head -5 >&2; fail "the CREV's reads are not the hc's I reads"; }
noxi=$(for c in one/m/reads/*.cram; do samtools view -T ref.fa $c; done | grep -vc $'\tXI:i:' || true)
[ "$noxi" = 0 ] || fail "$noxi reads without an XI tag"
python3 - one/m/manifest.json "$(wc -l < want.reads)" <<'EOF' || fail "the manifest's scheme or I-read count is wrong"
import json, sys
m = json.load(open(sys.argv[1])); n = int(sys.argv[2])
def find(o, k):
    if isinstance(o, dict):
        if k in o: return o[k]
        for v in o.values():
            r = find(v, k)
            if r is not None: return r
    return None
s, i = find(m, "scheme"), find(m, "i_reads")
if s != "I" or not i or i.get("hc") != n:
    print(f"scheme {s}, i_reads {i}, want I and {n}", file=sys.stderr); sys.exit(1)
EOF

# the manifest names the command that wrote the GVCFs, not hcpileup's temporary files
grep -q '"gvcfs_from": "scantk hcpileup"' one/m/manifest.json || fail "hcpileup's manifest has no gvcfs_from"
grep -q '"made_by": "scantk hcpileup"' one/m/manifest.json || fail "hcpileup's manifest: made_by is not scantk hcpileup"
grep -q '"made_by": "scantk-tools pack"' two/m/manifest.json || fail "pack's manifest: made_by is not scantk-tools pack"
grep -q '"gvcf_sources"' one/m/manifest.json && fail "hcpileup's manifest names its temporary GVCFs"

# Two contigs: the slice again as contig 21 (the reads' header has it; 21 is shorter than 22, the window fits)
cd multi
L21=$(samtools view -H "$B" | awk -F'\t' '$1 == "@SQ" && $2 == "SN:21" { sub("LN:", "", $3); print $3 }')
{ echo ">21"; samtools faidx ../ref.fa "22:1-$L21" | tail -n +2; cat ../ref.fa; } > ref.fa
samtools faidx ref.fa && samtools dict ref.fa > ref.dict 2> /dev/null
twice() {   # BAM $1 -> $2: its reads, and a copy of each on contig 21
    { samtools view -H "$1"
      samtools view "$1" | awk -F'\t' 'BEGIN { OFS = "\t" } { print; $3 = "21"; if ($7 == "22") $7 = "21"; print }'
    } | samtools sort -o "$2" - 2> /dev/null && samtools index "$2"
}
twice "$B" cell.bam
twice "$DATA/Bulk_NA12878.bam" bulk.bam
{ zcat "$DATA/dbsnp.vcf.gz" | grep '^#'
  zcat "$DATA/dbsnp.vcf.gz" | grep -v '^#' | awk -F'\t' 'BEGIN { OFS = "\t" } { $1 = "21"; print }'
  zcat "$DATA/dbsnp.vcf.gz" | grep -v '^#'; } | bgzip > dbsnp.vcf.gz && tabix -p vcf dbsnp.vcf.gz
MC=(-R ref.fa --dbsnp dbsnp.vcf.gz -L 21:25300001-25325000 -L 22:25300001-25325000)
J=(--java-options "-Xmx1g")
# the bulk: hcpileup --is-bulk, and hc + pack --is-bulk
"$S" hcpileup "${MC[@]}" -I bulk.bam --is-bulk --donor na12878 "${J[@]}" -O bulk.crev > bulk.log 2>&1 \
    || { tail -20 bulk.log >&2; fail "hcpileup --is-bulk on two contigs failed"; }
"$S" hc "${MC[@]}" -I bulk.bam -O bulk2.g.vcf.gz --i-reads-output bulk2.ireads.bam > bulk2.log 2>&1 \
    || { tail -20 bulk2.log >&2; fail "scantk hc on the bulk failed"; }
# pack --is-bulk genotypes with scantk-hc-rs genotype-gvcfs (bulk2), or with GATK GenotypeGVCFs + bcftools (bulk3):
# the same records (GenotypeGVCFs ported to Rust; docs/notes/genotype-gvcfs.md)
"$ROOT/build/scantk-tools" pack -T ref.fa --is-bulk --donor na12878 "${J[@]}" -g bulk2.g.vcf.gz -o bulk2.crev -s I \
    --i-reads bulk2.ireads.bam bulk.bam > bulk2p.log 2>&1 || { tail -20 bulk2p.log >&2; fail "pack --is-bulk failed"; }
SCANTK_BULK_GENOTYPER=gatk "$ROOT/build/scantk-tools" pack -T ref.fa --is-bulk --donor na12878 "${J[@]}" -g bulk2.g.vcf.gz \
    -o bulk3.crev -s I --i-reads bulk2.ireads.bam bulk.bam > bulk3p.log 2>&1 || { tail -20 bulk3p.log >&2; fail "pack --is-bulk (GATK) failed"; }
# a CREV's members, equal up to the command-line header lines (the hc's and GenotypeGVCFs'), the manifest's
# command lines and file names, and the CRAM's file id; an index is checked as rebuilt (it holds compressed
# offsets, so a header of another length moves it)
same() {
    local x=$1 y=$2 m
    [ "$(unzip -Z1 $x | sort)" = "$(unzip -Z1 $y | sort)" ] || fail "$x and $y hold different members"
    for m in $(unzip -Z1 $x); do
        case $m in
        manifest.json)
            python3 - <(unzip -p $x $m) <(unzip -p $y $m) <<'EOF' || fail "$x, $y: the manifests differ"
import json, sys
def strip(o):
    if isinstance(o, dict): return {k: strip(v) for k, v in o.items() if k not in ("command", "gvcf_sources", "gvcfs_from", "created", "source", "genotyper", "made_by")}
    if isinstance(o, list): return [strip(v) for v in o]
    return o
a, b = (strip(json.load(open(p))) for p in sys.argv[1:3])
if a != b:
    print({k: (a.get(k), b.get(k)) for k in set(a) | set(b) if a.get(k) != b.get(k)}, file=sys.stderr); sys.exit(1)
EOF
            ;;
        bulk/*.vcf.gz)   # GATK's genotyped header differs from scantk's (same definitions, other lines); bcftools
                         # writes the forced sites' INFO numbers its own way: the records, and the forced sites
            if [ -n "${GATK_BULK:-}" ]; then
                cmp -s <(unzip -p $x $m | zcat | grep -v '^#' | cut -f $([[ $m == *forced* ]] && echo 1-5 || echo 1-)) \
                       <(unzip -p $y $m | zcat | grep -v '^#' | cut -f $([[ $m == *forced* ]] && echo 1-5 || echo 1-)) \
                    || fail "$x, $y: $m: scantk's genotyping differs from GATK's"
            else
                cmp -s <(unzip -p $x $m | zcat | grep -v -e '^##[A-Za-z_]*Command[A-Za-z]*=') \
                       <(unzip -p $y $m | zcat | grep -v -e '^##[A-Za-z_]*Command[A-Za-z]*=') \
                    || fail "$x, $y: $m differs beyond the command lines"
            fi ;;
        *.vcf.gz)
            cmp -s <(unzip -p $x $m | zcat | grep -v -e '^##[A-Za-z_]*Command[A-Za-z]*=') \
                   <(unzip -p $y $m | zcat | grep -v -e '^##[A-Za-z_]*Command[A-Za-z]*=') \
                || fail "$x, $y: $m differs beyond the command lines" ;;
        *.vcf.gz.tbi)
            unzip -p $x ${m%.tbi} > t.vcf.gz && unzip -p $x $m > t.vcf.gz.tbi.got && tabix -f -p vcf t.vcf.gz \
                && cmp -s t.vcf.gz.tbi t.vcf.gz.tbi.got || fail "$x: $m is not the index tabix builds" ;;
        reads/*.cram) cmp -s <(unzip -p $x $m | tail -c +27) <(unzip -p $y $m | tail -c +27) || fail "$x, $y: $m differs" ;;
        *) cmp -s <(unzip -p $x $m) <(unzip -p $y $m) || fail "$x, $y: $m differs" ;;
        esac
    done
}
[ "$(unzip -Z1 bulk.crev | grep -c '^hc/2[12]\.g\.vcf\.gz$')" = 2 ] || fail "the bulk's CREV lacks a GVCF per contig"
same bulk.crev bulk2.crev
GATK_BULK=1 same bulk.crev bulk3.crev
[ "$(unzip -p bulk.crev bulk/22.genotyped.vcf.gz | zcat | grep -vc '^#')" -gt 0 ] || fail "the bulk has no genotyped sites on 22"
# a cell with the bulk: hcpileup (scan checked against pack's parser), with the scan off, and hc + pack
SCANTK_PK_CHECK=1 "$S" hcpileup "${MC[@]}" -I cell.bam --bulk bulk.crev -O cell.crev > cell.log 2>&1 \
    || { tail -20 cell.log >&2; fail "hcpileup --bulk on two contigs failed"; }
SCANTK_PK=0 "$S" hcpileup "${MC[@]}" -I cell.bam --bulk bulk.crev -O cell0.crev > cell0.log 2>&1 \
    || { tail -20 cell0.log >&2; fail "hcpileup with SCANTK_PK=0 failed"; }
"$S" hc "${MC[@]}" -I cell.bam --bulk bulk.crev -O cell2.g.vcf.gz --i-reads-output cell2.ireads.bam > cell2.log 2>&1 \
    || { tail -20 cell2.log >&2; fail "scantk hc --bulk on the cell failed"; }
"$ROOT/build/scantk-tools" pack -T ref.fa -g cell2.g.vcf.gz -o cell2.crev -s I --i-reads cell2.ireads.bam -b bulk.crev \
    cell.bam > cell2p.log 2>&1 || { tail -20 cell2p.log >&2; fail "pack -b failed"; }
[ "$(unzip -Z1 cell.crev | grep -c '^hc/2[12]\.g\.vcf\.gz$')" = 2 ] || fail "the cell's CREV lacks a GVCF per contig"
[ "$(unzip -Z1 cell.crev | grep -c -e '^evidence/2[12]\.tsv\.gz$' -e '^reads/2[12]\.cram$')" = 4 ] \
    || fail "the cell's CREV lacks reads and an evidence table per contig"
for c in 21 22; do
    [ "$(unzip -p cell.crev evidence/$c.tsv.gz | zcat | grep -v '^#' | cut -f1 | sort -u)" = $c ] \
        || fail "evidence/$c.tsv.gz is empty or holds other contigs"
done
same cell.crev cell2.crev
same cell.crev cell0.crev
left=$(ls | grep '\.tmp' || true)
[ -z "$left" ] || fail "temporary files left: $left"
cd ..

# refusals
"$S" hcpileup "${HC[@]}" -O one/x.vcf.gz > r1.log 2>&1 && fail "an output not named .crev was accepted"
grep -q 'CREV file' r1.log || { cat r1.log >&2; fail "the .crev refusal says something else"; }
"$S" hcpileup "${HC[@]}" -O one/y.crev --i-reads-output y.bam > r2.log 2>&1 && fail "--i-reads-output was accepted"
grep -q 'no --i-reads-output' r2.log || { cat r2.log >&2; fail "the --i-reads-output refusal says something else"; }

# one file, whatever happens. The GVCF members are written straight into the CREV: with ZIP64 records forced
# (streamed members reserve them), the CREV reads the same.
mkdir -p z64 fails
SCANTK_CREV_FORCE_ZIP64=1 "$S" hcpileup "${HC[@]}" -O z64/cell.crev > z64/log 2>&1 || { tail -5 z64/log >&2; fail "hcpileup with ZIP64 records failed"; }
unzip -tq z64/cell.crev > /dev/null || fail "unzip -t: the ZIP64 CREV is not valid"
cmp -s <(unzip -p z64/cell.crev hc/22.g.vcf.gz | zcat | grep -v '^##scantkCommandLine=') \
       <(unzip -p one/cell.crev hc/22.g.vcf.gz | zcat | grep -v '^##scantkCommandLine=') || fail "the ZIP64 CREV's GVCF differs"
cmp -s <(unzip -p z64/cell.crev evidence/22.tsv.gz | zcat) <(unzip -p one/cell.crev evidence/22.tsv.gz | zcat) || fail "the ZIP64 CREV's evidence differs"
# pack fails after the hc (it refuses a --donor with '"'): one file, OUT.crev.partial, holds the hc's output, with
# the single pass's members written so far (each contig's depth, evidence and reads)
"$S" hcpileup "${HC[@]}" --donor 'a"b' -O fails/a.crev > fails/a.log 2>&1 && fail "--donor 'a\"b' was accepted"
grep -q 'kept in fails/a.crev.partial' fails/a.log || { tail -5 fails/a.log >&2; fail "a failed pack does not say where the hc's output is"; }
[ "$(ls fails | grep -v '\.log$')" = a.crev.partial ] || fail "a failed pack left other files: $(ls fails)"
[ "$(unzip -Z1 fails/a.crev.partial | sort | tr '\n' ' ')" = "depth/22.u16.gz depth/22.u16.gz.gzi evidence/22.tsv.gz evidence/22.tsv.gz.tbi hc/22.g.vcf.gz hc/22.g.vcf.gz.tbi reads/22.cram reads/22.cram.crai " ] \
    || fail "the partial CREV holds $(unzip -Z1 fails/a.crev.partial | tr '\n' ' ')"
cmp -s <(unzip -p fails/a.crev.partial hc/22.g.vcf.gz | zcat | grep -v '^##scantkCommandLine=') \
       <(unzip -p one/cell.crev hc/22.g.vcf.gz | zcat | grep -v '^##scantkCommandLine=') || fail "the partial CREV's GVCF differs"
cmp -s <(unzip -p fails/a.crev.partial reads/22.cram | samtools view -T ref.fa - | key) want.reads || fail "the partial CREV's I reads differ"
# the same with the two passes (SCANTK_HCPILEUP_TWO_PASS=1): the partial CREV holds the GVCF and the hc's I-read BAM
SCANTK_HCPILEUP_TWO_PASS=1 "$S" hcpileup "${HC[@]}" --pileup-min-alt 0 -O fails/c.crev > fails/c.log 2>&1 && fail "--pileup-min-alt 0 was accepted"
grep -q 'kept in fails/c.crev.partial' fails/c.log || { tail -5 fails/c.log >&2; fail "a failed pack (two passes) does not say where the hc's output is"; }
[ "$(unzip -Z1 fails/c.crev.partial | sort | tr '\n' ' ')" = "hc/22.g.vcf.gz hc/22.g.vcf.gz.tbi hc/ireads.bam " ] \
    || fail "the partial CREV (two passes) holds $(unzip -Z1 fails/c.crev.partial | tr '\n' ' ')"
cmp -s <(unzip -p fails/c.crev.partial hc/ireads.bam | samtools view | key) want.reads || fail "the partial CREV's I reads differ (two passes)"
# --pileup-min-alt 0 is refused before the hc (the single pass piles up as it reads): nothing is left
"$S" hcpileup "${HC[@]}" --pileup-min-alt 0 -O fails/d.crev > fails/d.log 2>&1 && fail "--pileup-min-alt 0 was accepted"
[ -z "$(ls fails | grep '^d\.' | grep -v '^d\.log$')" ] || fail "a refused --pileup-min-alt left files: $(ls fails)"
# the hc fails (a contig the reads do not have): nothing is left
"$S" hcpileup -R ref.fa -I "$B" -L nosuch:1-100 -O fails/b.crev > fails/b.log 2>&1 && fail "-L on a missing contig was accepted"
[ -z "$(ls fails | grep '^b\.' | grep -v '^b\.log$')" ] || fail "a failed hc left files: $(ls fails)"

echo "hcpileup: OK ($(wc -l < got.reads) I reads; two contigs with a bulk; ZIP64; failures leave one file or none)"
