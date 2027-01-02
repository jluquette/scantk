#!/usr/bin/env bash
# scantk-tools pack keeps only the reads within READ_PAD (10 kb) of the GVCFs' coverage, and counts its depth
# tracks only there:
#
#   tests/hc/pack_read_span.sh [OUTDIR]
#
# On the bundled PTA slice (reads over 22:25,299,001-25,326,000), hc over a 2 kb piece
# (22:25,310,001-25,312,000), then pack. Checks:
#   - the manifest's pack.read_span is the coverage padded by 10 kb (22:25,300,001-25,322,000);
#   - the CREV's reads are exactly the input's reads that pack keeps (crev make's filters) and
#     overlap that span (by name, flag and position), so the slice's reads beyond it are left out;
#   - the depth track equals samtools depth (SCAN2's rules) inside the span and is 0 outside it.
# Needs samtools on PATH, and `make` run first. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/pack-read-span}
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"
S=$ROOT/bin/scantk
B=$DATA/PTA_NA12878_C1.bam
gzip -dc "$DATA/ref22.fa.gz" > ref.fa
samtools faidx ref.fa
/bin/cp "$DATA/ref22.dict" ref.dict

"$S" hc --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R ref.fa -I "$B" -L 22:25310001-25312000 \
    --dont-use-soft-clipped-bases --minimum-mapping-quality 1 --call-mmq 60 --min-base-quality-score 10 \
    --emit-ref-confidence BP_RESOLUTION -O cell.g.vcf.gz > hc.log 2>&1 \
    || { tail -20 hc.log >&2; echo "pack_read_span: scantk hc failed" >&2; exit 1; }
"$ROOT/build/scantk-tools" pack -T ref.fa -g cell.g.vcf.gz -o cell.crev "$B" 2> pack.log \
    || { tail -5 pack.log >&2; echo "pack_read_span: scantk-tools pack failed" >&2; exit 1; }

fail() { echo "pack_read_span: $*" >&2; exit 1; }
span=$(unzip -p cell.crev manifest.json | python3 -c 'import json,sys; print(json.load(sys.stdin)["pileup"]["read_span"]["22"])')
[ "$span" = 25300001-25322000 ] || fail "read_span is $span, not 25300001-25322000"

# reads: crev make's filters (no unmapped, secondary, QC-fail, duplicate or MAPQ 0 reads), overlapping the span
key() { awk -F'\t' '{ print $1 "\t" $2 "\t" $3 "\t" $4 }' | sort; }
samtools view -F 0x704 -q 1 "$B" 22:$span | key > want.reads
unzip -o -q cell.crev reads/22.cram reads/22.cram.crai
samtools view -T ref.fa reads/22.cram | key > got.reads
cmp -s want.reads got.reads || { diff want.reads got.reads | head -5 >&2; fail "the CREV's reads differ from the input's reads over the span"; }
all=$(samtools view -c -F 0x704 -q 1 "$B")
n=$(wc -l < got.reads)
[ "$n" -lt "$all" ] || fail "the slice has no kept reads outside the span ($n of $all): the test cannot see the change"

# depth track: samtools depth inside the span, 0 outside
unzip -p cell.crev depth/22.u16.gz | gzip -dc > depth.u16
samtools depth -a -r 22:$span --min-MQ 60 --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY "$B" | cut -f2,3 > want.depth
python3 - depth.u16 want.depth ${span%-*} ${span#*-} <<'EOF' || fail "the depth track differs from samtools depth"
import sys, array
d = array.array("H"); d.frombytes(open(sys.argv[1], "rb").read())
if sys.byteorder != "little": d.byteswap()
lo, hi = int(sys.argv[3]), int(sys.argv[4])
want = {int(p): int(v) for p, v in (l.split("\t") for l in open(sys.argv[2]))}
bad = [p for p in range(lo, hi + 1) if d[p - 1] != want.get(p, 0)]
outside = (lo - 1) - d[:lo - 1].count(0) + (len(d) - hi) - d[hi:].count(0)
if bad or outside:
    print(f"inside: {len(bad)} positions differ (first {bad[:3]}); outside: {outside} nonzero", file=sys.stderr); sys.exit(1)
EOF
echo "pack_read_span: OK (read_span $span; $n of $all kept reads, exactly those over the span; depth exact inside, 0 outside)"
