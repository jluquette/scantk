#!/usr/bin/env bash
# scantk hcpileup (docs/notes/ireads-plan.md, stage A) is the Rust hc and pack's scheme-I pass in one process:
#
#   tests/hc/hcpileup.sh [OUTDIR]
#
# On the bundled PTA slice, over a 2 kb piece (22:25,310,001-25,312,000):
#   - hcpileup's CREV equals scantk hc --i-reads-output then scantk-tools pack -s I --i-reads, member by member
#     (the GVCF up to its command-line header line; the manifest up to the command lines and file names);
#   - its reads are exactly the hc's I reads (name, flag, position), each with an XI tag, and the manifest says
#     scheme I and counts them;
#   - no temporary file is left next to the output;
#   - an output not named .crev and --i-reads-output are refused.
# Needs samtools on PATH, and `make all` run first; skipped without the Rust hc. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/hcpileup-test}
[ -x "$ROOT/build/scantk-hc-rs" ] || { echo "hcpileup: SKIP (no build/scantk-hc-rs: the Rust hc builds on Linux x86-64 with cargo)"; exit 0; }
rm -rf "$OUT" && mkdir -p "$OUT/two" "$OUT/one"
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
    ./reads.cram)   # bytes 7-26 are the CRAM file id (from the output path)
        cmp -s <(tail -c +27 one/m/$f) <(tail -c +27 two/m/$f) || fail "$f differs beyond its file id" ;;
    *) cmp -s one/m/$f two/m/$f || fail "$f differs" ;;
    esac
done
python3 - one/m/manifest.json two/m/manifest.json <<'EOF' || fail "the manifests differ beyond command lines and file names"
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:3])
def strip(o):
    if isinstance(o, dict): return {k: strip(v) for k, v in o.items() if k not in ("command", "command_line", "argv", "gvcfs", "gvcf_sources", "input", "created", "version")}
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
samtools view -T ref.fa one/m/reads.cram | key > got.reads
[ -s want.reads ] || fail "the hc kept no I reads: the test cannot see them"
cmp -s want.reads got.reads || { diff want.reads got.reads | head -5 >&2; fail "the CREV's reads are not the hc's I reads"; }
noxi=$(samtools view -T ref.fa one/m/reads.cram | grep -vc $'\tXI:i:' || true)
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

# refusals
"$S" hcpileup "${HC[@]}" -O one/x.vcf.gz > r1.log 2>&1 && fail "an output not named .crev was accepted"
grep -q 'CREV file' r1.log || { cat r1.log >&2; fail "the .crev refusal says something else"; }
"$S" hcpileup "${HC[@]}" -O one/y.crev --i-reads-output y.bam > r2.log 2>&1 && fail "--i-reads-output was accepted"
grep -q 'no --i-reads-output' r2.log || { cat r2.log >&2; fail "the --i-reads-output refusal says something else"; }
echo "hcpileup: OK ($(wc -l < got.reads) I reads)"
