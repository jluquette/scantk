#!/usr/bin/env bash
# CREV checks (a few seconds), run by `make test` and in CI:
#
#   tests/crev/run.sh [OUTDIR]
#
# On the bundled NA12878 slice (tests/data/na12878):
#   1. scantk crev make for each BAM, once as usual and once with ZIP64 records
#      forced (real CREVs pass 4 GB); Python's zipfile reads both and finds
#      every member stored, and the forced ones carry ZIP64 records.
#   2. The reads the scheme keeps from the BAM come back from each CREV with
#      every field equal through htsjdk (scantk gatk PrintReads), and through
#      samtools with scantk's crev: plugin except htslib's TLEN tie (below).
#      The samtools checks (2, 3) are skipped, with a message, when samtools'
#      htslib has no plugin support.
#   3. samtools depth and the binned-counts read selection give identical
#      output from the BAMs and from the CREVs (the SCAN2 pipeline's commands).
#   4. scantk count-cigars gives output identical to SCAN2's count_cigars.py,
#      from the BAMs and from the CREVs (skipped if python3 lacks pysam).
# Checks 2-4 also run on W0 and W CREVs: their reads must equal the K reads
# with qualities rewritten as expect_quals.py computes them (written apart
# from the C code), and depth, binned counts and CIGAR counts, which do not
# look at base qualities, must still equal the BAMs'.
#   5. --bqsr-table: the PTA slice is recalibrated here (BaseRecalibrator,
#      then ApplyBQSR --emit-original-quals); a K CREV of it made with the
#      table holds the table, and ApplyBQSR with that stored table on the
#      CREV gives back the recalibrated BAM's qualities exactly. crev make
#      refuses a BAM without OQ tags or without an ApplyBQSR @PG line.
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
    "$SCANTK" crev make -T "$REF" -o $s.crev "$DATA/$s.bam" 2> $s.make.log
    SCANTK_CREV_FORCE_ZIP64=1 "$SCANTK" crev make -T "$REF" -o $s.z64.crev "$DATA/$s.bam" 2> $s.z64.make.log
    for sc in W0 W; do
        "$SCANTK" crev make --scheme $sc -T "$REF" -o $s.$sc.crev "$DATA/$s.bam" 2> $s.$sc.make.log
    done
    echo "  $(tail -1 $s.make.log); sizes K/W0/W: $(wc -c < $s.crev | tr -d ' ')/$(wc -c < $s.W0.crev | tr -d ' ')/$(wc -c < $s.W.crev | tr -d ' ') bytes"
done

echo "ZIP structure (Python zipfile)"
python3 - "${samples[@]}" <<'EOF' || status=1
import json, struct, sys, zipfile
ok = True
for s in sys.argv[1:]:
    for f, want64, scheme in ((s + '.crev', False, 'K'), (s + '.z64.crev', True, 'K'),
                              (s + '.W0.crev', False, 'W0'), (s + '.W.crev', False, 'W')):
        with zipfile.ZipFile(f) as z:
            names = z.namelist()
            if names != ['manifest.json', 'reads.cram.crai', 'reads.cram']:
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

echo "reads through htsjdk (scantk gatk PrintReads) vs samtools' filter of the BAM"
for s in "${samples[@]}"; do
    samtools view -F 0x704 -q 1 --keep-tag RG "$DATA/$s.bam" > $s.bam.sam
    for sc in W0 W; do
        python3 "$ROOT/tests/crev/expect_quals.py" $sc 37 "$REF" 22 < $s.bam.sam > $s.$sc.expected.sam
    done
    for c in $s.crev $s.z64.crev $s.W0.crev $s.W.crev; do
        case $c in *.W0.crev) want=$s.W0.expected.sam ;; *.W.crev) want=$s.W.expected.sam ;; *) want=$s.bam.sam ;; esac
        "$SCANTK" gatk PrintReads --java-options "-Xmx1g -XX:ParallelGCThreads=1" -R "$REF" -L 22 \
            --disable-sequence-dictionary-validation true -I "crev:$PWD/$c!/reads.cram" -O $c.htsjdk.sam > $c.htsjdk.log 2>&1 \
            || { echo "  $c: PrintReads failed; see $OUT/$c.htsjdk.log"; status=1; continue; }
        samtools view $c.htsjdk.sam > $c.htsjdk.body
        check "$c" $want $c.htsjdk.body
    done
done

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

echo "--bqsr-table: re-applying the stored table gives the recalibrated qualities"
s=PTA_NA12878_C1
J=(--java-options "-Xmx1g -XX:ParallelGCThreads=1")
if "$SCANTK" gatk BaseRecalibrator "${J[@]}" -R "$REF" -I "$DATA/$s.bam" --known-sites "$DATA/dbsnp.vcf.gz" \
        -O $s.recal.table > $s.bqsr.log 2>&1 &&
   "$SCANTK" gatk ApplyBQSR "${J[@]}" -R "$REF" -I "$DATA/$s.bam" --bqsr-recal-file $s.recal.table \
        --emit-original-quals true --preserve-qscores-less-than 6 --quantize-quals 0 \
        -O $s.recal.bam >> $s.bqsr.log 2>&1 &&
   "$SCANTK" crev make -T "$REF" --bqsr-table $s.recal.table -o $s.bqsr.crev $s.recal.bam 2>> $s.bqsr.log &&
   python3 - $s.bqsr.crev $s.recal.table <<'PY' &&
import json, sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
m = json.loads(z.read("manifest.json"))
assert m["quality_source"].startswith("OQ"), m["quality_source"]
assert m["bqsr"]["apply_bqsr_command"].startswith("ApplyBQSR"), m["bqsr"]
assert z.getinfo("bqsr.recal.table").compress_type == zipfile.ZIP_STORED
assert z.read("bqsr.recal.table") == open(sys.argv[2], "rb").read(), "stored table differs"
open("stored.recal.table", "wb").write(z.read("bqsr.recal.table"))
PY
   "$SCANTK" gatk ApplyBQSR "${J[@]}" -R "$REF" --disable-sequence-dictionary-validation true -I "crev:$PWD/$s.bqsr.crev!/reads.cram" \
        --bqsr-recal-file stored.recal.table --preserve-qscores-less-than 6 --quantize-quals 0 \
        -O $s.reapplied.bam >> $s.bqsr.log 2>&1; then
    samtools view -F 0x704 -q 1 $s.recal.bam | cut -f 1,2,4,11 > $s.recal.quals
    samtools view $s.reapplied.bam | cut -f 1,2,4,11 > $s.reapplied.quals
    check "$s: qualities, BAM vs re-applied" $s.recal.quals $s.reapplied.quals
    if cmp -s <(cut -f 4 $s.recal.quals) <(samtools view -F 0x704 -q 1 "$DATA/$s.bam" | cut -f 11); then
        echo "  recalibration changed no quality, so the check above proves nothing"; status=1
    fi
else
    echo "  FAILED; see $OUT/$s.bqsr.log"; status=1
fi
if "$SCANTK" crev make -T "$REF" --bqsr-table $s.recal.table -o no.crev "$DATA/$s.bam" 2> nopg.log ||
   ! grep -q "no @PG line for ApplyBQSR" nopg.log; then
    echo "  a BAM without an ApplyBQSR @PG line was not refused"; status=1
fi
if "$SCANTK" crev make -T "$REF" --bqsr-table $s.recal.table --apply-bqsr-command ApplyBQSR \
        -o no.crev "$DATA/$s.bam" 2> nooq.log || ! grep -q "no OQ tag" nooq.log; then
    echo "  a BAM without OQ tags was not refused"; status=1
fi
[ -e no.crev ] && { echo "  a refused crev make left no.crev behind"; status=1; }
echo "  refusals: no ApplyBQSR @PG line, no OQ tags"

if [ $status -eq 0 ]; then echo "crev: PASS"; else echo "crev: FAIL"; fi
exit $status
