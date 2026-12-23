#!/usr/bin/env bash
# CREV checks (a few seconds), run by `make test` and in CI:
#
#   tests/crev/run.sh [OUTDIR]
#
# On the bundled NA12878 slice (tests/data/na12878):
#   1. scantk crev make --ghosts for each BAM, once as usual and once with ZIP64 records
#      forced (real CREVs pass 4 GB), and once without --ghosts (the default, no
#      ghost records); Python's zipfile reads both and finds
#      every member stored, and the forced ones carry ZIP64 records.
#   2. The reads the scheme keeps from the BAM come back from each CREV with
#      every field equal through htsjdk (scantk gatk PrintReads), and through
#      samtools with scantk's crev: plugin except htslib's TLEN tie (below);
#      the reads it drops come back as ghosts (SEQ and QUAL *, RG only), in
#      place, if they have a position. Reading all the BAMs at once and all the
#      CREVs at once (htsjdk's multi-input merge) gives the same reads in the
#      same order.
#      The samtools checks (2, 3) are skipped, with a message, when samtools'
#      htslib has no plugin support.
#   3. samtools depth and the binned-counts read selection give identical
#      output from the BAMs and from the CREVs (the SCAN2 pipeline's commands).
#   4. scantk crev info names the scheme; with --json it prints the manifest as stored.
#   5. scantk count-cigars gives output identical to SCAN2's count_cigars.py,
#      from the BAMs and from the CREVs (skipped if python3 lacks pysam).
# Checks 2-4 also run on W0 and W CREVs: their reads must equal the K reads
# with qualities rewritten as expect_quals.py computes them (written apart
# from the C code), and depth, binned counts and CIGAR counts, which do not
# look at base qualities, must still equal the BAMs'.
# Needs samtools and python3 on PATH, and `make` run first. Exits 1 on failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=$ROOT/tests/data/na12878
OUT=${1:-$ROOT/build/crev-test}
SCANTK=$ROOT/bin/scantk
REF=$DATA/ref22.fa.gz
REGION=22:25300001-25325000
rm -rf "$OUT" && mkdir -p "$OUT"
cd "$OUT"
export HTS_PATH; HTS_PATH=$("$SCANTK" crev htspath)

status=0
check() {  # check NAME A B: A and B (files) must be identical
    if cmp -s "$2" "$3"; then
        printf '  %-44s identical (%s lines)\n' "$1" "$(wc -l < "$2" | tr -d ' ')"
    else
        printf '  %-44s DIFFERENT: %s %s\n' "$1" "$2" "$3"
        status=1
    fi
}

samples=(Bulk_NA12878 PTA_NA12878_C1 SCMDA_NA12878_C1)
echo "crev make"
for s in "${samples[@]}"; do
    "$SCANTK" crev make --ghosts -T "$REF" -o $s.crev "$DATA/$s.bam" 2> $s.make.log
    SCANTK_CREV_FORCE_ZIP64=1 "$SCANTK" crev make --ghosts -T "$REF" -o $s.z64.crev "$DATA/$s.bam" 2> $s.z64.make.log
    for sc in W0 W; do
        "$SCANTK" crev make --ghosts --scheme $sc -T "$REF" -o $s.$sc.crev "$DATA/$s.bam" 2> $s.$sc.make.log
    done
    echo "  $(tail -1 $s.make.log); sizes K/W0/W: $(wc -c < $s.crev | tr -d ' ')/$(wc -c < $s.W0.crev | tr -d ' ')/$(wc -c < $s.W.crev | tr -d ' ') bytes"
done

echo "crev make without --ghosts (the default) keeps no ghosts"
s=${samples[1]}
"$SCANTK" crev make -T "$REF" -o $s.noghost.crev "$DATA/$s.bam" 2> $s.noghost.make.log
"$SCANTK" crev info --json $s.noghost.crev | python3 -c '
import json, sys
r = json.load(sys.stdin)["reads"]
ok = r["ghosts"] == 0 and r["ghosts_kept"] is False and r["kept"] > 0
print("  %s: ghosts %d, ghosts_kept %s, kept %d: %s" % (sys.argv[1], r["ghosts"], r["ghosts_kept"], r["kept"], "ok" if ok else "WRONG"))
sys.exit(0 if ok else 1)' $s.noghost.crev

echo "ZIP structure (Python zipfile)"
python3 - "${samples[@]}" <<'EOF' || status=1
import json, struct, sys, zipfile
ok = True
for s in sys.argv[1:]:
    for f, want64, scheme in ((s + '.crev', False, 'K'), (s + '.z64.crev', True, 'K'),
                              (s + '.W0.crev', False, 'W0'), (s + '.W.crev', False, 'W')):
        with zipfile.ZipFile(f) as z:
            names = z.namelist()
            # manifest first, reads last; between them a depth track and its index per contig (depth/CHR.u16.gz, .gzi)
            depth = names[1:-2]
            if (names[:1] != ['manifest.json'] or names[-2:] != ['reads.cram.crai', 'reads.cram'] or len(depth) % 2
                    or any(not (a.startswith('depth/') and a.endswith('.u16.gz') and b == a + '.gzi')
                           for a, b in zip(depth[::2], depth[1::2]))):
                print('  %s: members %s' % (f, names)); ok = False
            for i in z.infolist():
                if i.compress_type != zipfile.ZIP_STORED:
                    print('  %s: %s is compressed' % (f, i.filename)); ok = False
                has64 = False
                x = i.extra
                while len(x) >= 4:
                    hid, ln = struct.unpack('<HH', x[:4])
                    has64 |= hid == 1
                    x = x[4 + ln:]
                if has64 != want64:
                    print('  %s: %s ZIP64 record %s' % (f, i.filename, has64)); ok = False
            if z.testzip() is not None:
                print('  %s: CRC error' % f); ok = False
            m = json.loads(z.read('manifest.json'))
            if m['format'] != 'crev' or m['scheme'] != scheme:
                print('  %s: bad manifest' % f); ok = False
print('  %d files: members stored, CRCs good, ZIP64 records where forced, schemes recorded' % (4 * len(sys.argv[1:])) if ok else '  FAILED')
sys.exit(0 if ok else 1)
EOF

echo "crev add and crev recover"
s=${samples[0]}
head -c 300000 /dev/urandom > add_a.bin; printf 'second\n' > add_b.txt; printf 'replaced\n' > add_c.txt
for v in "" z64; do
    src=$s.crev; [ -n "$v" ] && src=$s.z64.crev
    cp $src add$v.crev
    ( [ -n "$v" ] && export SCANTK_CREV_FORCE_ZIP64=1
      "$SCANTK" crev add add$v.crev extra/a.bin=add_a.bin extra/b.txt=add_b.txt &&
      "$SCANTK" crev add add$v.crev extra/b.txt=add_c.txt ) || { echo "  crev add failed"; status=1; }
    python3 - $src add$v.crev <<'EOF' || status=1
import sys, zipfile
old, new = sys.argv[1:]
with zipfile.ZipFile(old) as a, zipfile.ZipFile(new) as b:
    want = a.namelist() + ['extra/a.bin', 'extra/b.txt']
    ok = b.namelist() == want and b.testzip() is None
    ok &= all(a.read(n) == b.read(n) for n in a.namelist())
    ok &= b.read('extra/a.bin') == open('add_a.bin', 'rb').read() and b.read('extra/b.txt') == b'replaced\n'
    ok &= all(i.compress_type == zipfile.ZIP_STORED for i in b.infolist())
print('  %s: members added and replaced, old members unchanged, CRCs good: %s' % (new, 'ok' if ok else 'WRONG'))
sys.exit(0 if ok else 1)
EOF
done
"$SCANTK" crev info add.crev > /dev/null || { echo "  crev info fails after add"; status=1; }
samtools view -c "$("$SCANTK" crev url add.crev)" > add.count 2>/dev/null && \
    samtools view -c "$("$SCANTK" crev url $s.crev)" > orig.count 2>/dev/null && \
    { cmp -s add.count orig.count && echo "  reads after add: same count through samtools" || { echo "  reads after add: count differs"; status=1; }; }
cp add.crev locked.crev; touch locked.crev.lock
if "$SCANTK" crev add locked.crev extra/x=add_b.txt 2> locked.log; then echo "  add ignored the lock"; status=1
elif cmp -s add.crev locked.crev; then echo "  lock held: add refused, file unchanged"; else echo "  lock held: file changed"; status=1; fi
rm -f locked.crev.lock
cp add.crev killed.crev; head -c 12345 /dev/urandom >> killed.crev
echo "999999 $(wc -c < add.crev | tr -d ' ')" > killed.crev.lock
if "$SCANTK" crev recover killed.crev 2> killed.log && cmp -s add.crev killed.crev && [ ! -e killed.crev.lock ]; then
    echo "  recover after a killed add: file restored, lock removed"
else echo "  recover failed: $(cat killed.log)"; status=1; fi

# The BAM's records as a K CREV holds them: reads SCAN2 never uses (unmapped,
# secondary, QC fail, duplicate, MAPQ 0) become ghosts, or go if unplaced.
ghosts() {
    awk -F'\t' -v OFS='\t' '
        function bit(x, b) { return int(x / b) % 2 }
        /^@/ { print; next }
        $3 == "*" { next }
        bit($2, 4) || bit($2, 256) || bit($2, 512) || bit($2, 1024) || $5 == 0 { $10 = "*"; $11 = "*" }
        { print }'
}
printreads() {  # printreads OUT INPUT...: htsjdk's reading, every record kept
    local out=$1; shift
    local args=(); for i in "$@"; do args+=(-I "$i"); done
    "$SCANTK" gatk PrintReads --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R "$REF" -L 22 \
        --disable-sequence-dictionary-validation true --disable-tool-default-read-filters true \
        "${args[@]}" -O $out > $out.log 2>&1
}

echo "scantk crev info"
for s in "${samples[@]}"; do
    for c in $s.crev $s.W0.crev; do
        "$SCANTK" crev info --json $c > $c.info.json && "$SCANTK" crev info $c > $c.info.txt \
            && grep -q "^scheme: $( [ $c = $s.crev ] && echo K || echo W0 )$" $c.info.txt && python3 - $c $c.info.json <<'PY' || status=1
import json, sys, zipfile
c, info = sys.argv[1:]
want = zipfile.ZipFile(c).read('manifest.json')
got = open(info, 'rb').read()
ok = got == want and json.loads(got)['scheme'] == ('W0' if c.endswith('.W0.crev') else 'K')
print('  %-44s %s' % (c, 'text names the scheme; --json prints the manifest as stored' if ok else 'DIFFERENT'))
sys.exit(0 if ok else 1)
PY
    done
done

echo "reads through htsjdk (scantk gatk PrintReads) vs samtools' filter of the BAM"
for s in "${samples[@]}"; do
    samtools view --keep-tag RG "$DATA/$s.bam" | ghosts > $s.bam.sam
    for sc in W0 W; do
        python3 "$ROOT/tests/crev/expect_quals.py" $sc 37 "$REF" 22 < $s.bam.sam > $s.$sc.expected.sam
    done
    for c in $s.crev $s.z64.crev $s.W0.crev $s.W.crev; do
        case $c in *.W0.crev) want=$s.W0.expected.sam ;; *.W.crev) want=$s.W.expected.sam ;; *) want=$s.bam.sam ;; esac
        printreads $c.htsjdk.sam "crev:$PWD/$c!/reads.cram" \
            || { echo "  $c: PrintReads failed; see $OUT/$c.htsjdk.sam.log"; status=1; continue; }
        samtools view $c.htsjdk.sam > $c.htsjdk.body
        check "$c" $want $c.htsjdk.body
    done
done

echo "all samples at once through htsjdk (the merge scantk hc and GATK read)"
crevurls=(); for s in "${samples[@]}"; do crevurls+=("crev:$PWD/$s.crev!/reads.cram"); done
bamin=(); for s in "${samples[@]}"; do bamin+=("$DATA/$s.bam"); done
if printreads merged.bam.sam "${bamin[@]}" && printreads merged.crev.sam "${crevurls[@]}"; then
    samtools view --keep-tag RG merged.bam.sam | ghosts > merged.bam.body
    samtools view merged.crev.sam > merged.crev.body
    check "merged order, K" merged.bam.body merged.crev.body
else
    echo "  PrintReads failed; see $OUT/merged.*.log"; status=1
fi

# Inputs as the SCAN2 pipeline names them: BAM paths, and CREV URLs.
schemes=(K W0 W)
cfile() { if [ "$2" = K ]; then echo "$1.crev"; else echo "$1.$2.crev"; fi; }   # cfile SAMPLE SCHEME
bams=()
for s in "${samples[@]}"; do bams+=("$DATA/$s.bam"); done
printf '%s\n' "${bams[@]}" > bams.txt
for sc in "${schemes[@]}"; do
    for s in "${samples[@]}"; do "$SCANTK" crev url "$(cfile $s $sc)"; done > crevs.$sc.txt
done

# samtools reads CREVs through scantk's plugin only if its htslib was built
# with plugin support (plugins=yes in samtools --version); Homebrew's is not.
if samtools --version | grep -q 'plugins=yes'; then

# htslib's CRAM decoder breaks one TLEN tie differently from its encoder (and
# from htsjdk): when both mates start at the same position but end apart, the
# sign can come back flipped. Nothing the pipeline runs through htslib uses
# TLEN (depth, binned counts, CIGAR counts), so the check allows exactly that.
echo "reads through htslib (samtools with the crev: plugin) vs samtools' filter of the BAM"
for s in "${samples[@]}"; do
    for c in $s.crev $s.z64.crev; do
        samtools view -T "$REF" --input-fmt-option decode_md=0 "$("$SCANTK" crev url $c)" > $c.sam
        res=$(paste $s.bam.sam $c.sam | awk -F'\t' '
            { n = NF / 2
              if (n != int(n)) { other++; next }
              for (i = 1; i <= n; i++) if ($i != $(i + n)) {
                  if (i == 9 && $i == -$(i + n) && $7 == "=" && $8 == $4) tlen++; else other++ } }
            END { printf "%d %d", tlen, other }')
        if [ "$(wc -l < $s.bam.sam)" != "$(wc -l < $c.sam)" ] || [ "${res#* }" != 0 ]; then
            printf '  %-44s DIFFERENT (%s fields)\n' "$c" "${res#* }"; status=1
        else
            printf '  %-44s identical except TLEN sign of %s same-start mates\n' "$c" "${res% *}"
        fi
    done
done

# The SCAN2 pipeline's read selections (snakefile.depth_profile).
echo "samtools depth"
for f in bams crevs.K crevs.W0 crevs.W; do
    samtools depth -a -f $f.txt --reference "$REF" -r $REGION --min-MQ 60 \
        --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY > $f.depth
done
for sc in "${schemes[@]}"; do check "depth, all samples, $sc" bams.depth crevs.$sc.depth; done
echo "binned counts read selection"
for i in "${!samples[@]}"; do
    samtools view -f 2 -F 3856 --min-MQ 60 "${bams[$i]}" 22 | awk '{print $3, $4}' > ${samples[$i]}.bam.starts
    for sc in "${schemes[@]}"; do
        samtools view -f 2 -F 3856 --min-MQ 60 --reference "$REF" "$("$SCANTK" crev url "$(cfile ${samples[$i]} $sc)")" 22 \
            | awk '{print $3, $4}' > ${samples[$i]}.$sc.starts
        check "${samples[$i]}, $sc" ${samples[$i]}.bam.starts ${samples[$i]}.$sc.starts
    done
done

else
    echo "samtools through the crev: plugin: SKIPPED (this samtools' htslib has no plugin support)"
fi

echo "count-cigars (sites: the slice's dbSNP records)"
if python3 -c 'import pysam' 2> /dev/null; then
    for i in "${!samples[@]}"; do
        s=${samples[$i]}
        python3 "$ROOT/scwga-pipeline/scripts/count_cigars.py" "${bams[$i]}" "$DATA/dbsnp.vcf.gz" $s.py.cigars --chrom 22
        "$SCANTK" count-cigars "${bams[$i]}" "$DATA/dbsnp.vcf.gz" $s.bam.cigars --chrom 22
        check "$s: script vs C on BAM" $s.py.cigars $s.bam.cigars
        for sc in "${schemes[@]}"; do
            "$SCANTK" count-cigars -T "$REF" "$("$SCANTK" crev url "$(cfile $s $sc)")" "$DATA/dbsnp.vcf.gz" $s.$sc.cigars --chrom 22
            check "$s: script vs C on CREV $sc" $s.py.cigars $s.$sc.cigars
        done
    done
else
    echo "  skipped: python3 has no pysam"
fi

if [ $status -eq 0 ]; then echo "crev: PASS"; else echo "crev: FAIL"; fi
exit $status
