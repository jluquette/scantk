#!/usr/bin/env bash
# scantk preset (docs/notes/presets.md), in a scratch HOME and preset directory (never the user's own):
#   add (checks), list, show; activate refused without the hook; activate/deactivate through the hook;
#   the dispatcher fills -R/--dbsnp/-T only where the command line does not set them, inside the right
#   argument position, and not with --no-preset; edits after activation warn and keep the snapshot; a changed
#   file is refused; init writes one ~/.bashrc block (idempotent, with a backup); the hook's welcome line
#   (interactive only) and prompt marker.
#
#   tests/preset/run.sh [OUTDIR]          seconds; no build needed (SCANTK_PRESET_ECHO prints arguments)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
OUT=${1:-$ROOT/build/preset-test}
rm -rf "$OUT" && mkdir -p "$OUT/home"
cd "$OUT"
fail() { echo "preset: FAIL: $*"; exit 1; }
export HOME=$OUT/home SCANTK_PRESET_HOME=$OUT/home/presets
unset SCANTK_PRESET SCANTK_PRESET_SHA SCANTK_PRESET_TIME XDG_CONFIG_HOME
SK=$ROOT/bin/scantk
export PATH=$ROOT/bin:$PATH   # the hook runs the scantk on PATH at each call
D=$ROOT/tests/data/na12878
cp "$D/ref22.fa.gz" "$D/ref22.fa.gz.fai" "$D/dbsnp.vcf.gz" .
mkdir -p eagle; : > eagle/p_chr21.bcf; : > eagle/p_chr22.bcf; : > gmap.txt.gz

# add
"$SK" preset add t0 --dbsnp dbsnp.vcf.gz 2> e || { cat e; fail "add without --ref (now allowed)"; }
"$SK" preset rm t0 2> /dev/null
"$SK" preset add t1 --ref nope.fa 2> e && fail "add with a missing reference accepted"
"$SK" preset add t1 --ref ref22.fa.gz --eagle-ref eagle/p.bcf 2> e && fail "--eagle-ref without {chrom} accepted"
"$SK" preset add t1 --ref ref22.fa.gz --dbsnp dbsnp.vcf.gz --eagle-ref 'eagle/p_chr{chrom}.bcf' --genetic-map gmap.txt.gz 2> e \
    || { cat e; fail "add"; }
grep -q "^ref = $OUT/ref22.fa.gz$" presets/t1 2> /dev/null || grep -q "^ref = $OUT/ref22.fa.gz$" home/presets/t1 || fail "add did not store an absolute path"
"$SK" preset add t1 --ref ref22.fa.gz 2> e && fail "add replaced a preset without --force"
"$SK" preset add t2 --ref ref22.fa.gz 2> /dev/null || fail "add t2"
[ "$("$SK" preset list | tr -d ' ' | tr '\n' ,)" = "t1,t2," ] || fail "list: $("$SK" preset list)"
"$SK" preset show t1 | grep "dbsnp .*\[ok\]" > /dev/null || fail "show"
echo "bogus = 1" >> home/presets/t2
( eval "$("$SK" preset hook)"; scantk preset activate t2 ) 2> e && fail "a preset with an unknown key activated"
grep -q "unknown key 'bogus'" e || { cat e; fail "unknown key: wrong message"; }

# set / unset / edit
"$SK" preset add t3 2> /dev/null || fail "add an empty preset"
"$SK" preset set t3 ref=ref22.fa.gz dbsnp=dbsnp.vcf.gz 2> /dev/null || fail "set"
[ "$(grep -v '^#' home/presets/t3)" = "ref = $OUT/ref22.fa.gz
dbsnp = $OUT/dbsnp.vcf.gz" ] || fail "set wrote: $(cat home/presets/t3)"
cp home/presets/t3 t3.before
"$SK" preset set t3 dbsnp=nope.vcf.gz chunks=gmap.txt.gz 2> e && fail "set with a missing file accepted"
cmp -s home/presets/t3 t3.before || fail "a failed set changed the preset (must be all or nothing)"
"$SK" preset set t3 dbsnp 2> e && fail "set without = accepted"
grep -q "not key=value" e || fail "set without =: wrong message"
"$SK" preset set t3 bogus=1 2> e && fail "set with an unknown key accepted"
"$SK" preset set t3 'eagle_ref=eagle/p_chr{chrom}.bcf' dbsnp=gmap.txt.gz 2> /dev/null || fail "set (change + add)"
[ "$(grep -v '^#' home/presets/t3 | cut -d' ' -f1 | tr '\n' ,)" = "ref,dbsnp,eagle_ref," ] || fail "set did not change in place / append: $(cat home/presets/t3)"
grep -q "^dbsnp = $OUT/gmap.txt.gz$" home/presets/t3 || fail "set did not change dbsnp"
"$SK" preset unset t3 dbsnp chunks 2> e || { cat e; fail "unset"; }
grep -q "chunks was not set" e || fail "unset of an unset key: no note"
! grep -q "^dbsnp" home/presets/t3 || fail "unset left dbsnp"
"$SK" preset unset t3 bogus 2> /dev/null && fail "unset of an unknown key accepted"
printf '#!/bin/sh\necho "genetic_map = gmap.txt.gz" >> "$1"\n' > ed_rel.sh
printf '#!/bin/sh\necho "genetic_map = %s/gmap.txt.gz" >> "$1"\n' "$OUT" > ed_ok.sh
printf '#!/bin/sh\necho "bogus = 1" >> "$1"\n' > ed_bad.sh
chmod +x ed_*.sh; cp home/presets/t3 t3.before
EDITOR=$OUT/ed_bad.sh "$SK" preset edit t3 < /dev/null 2> e && fail "edit accepted an unknown key"
cmp -s home/presets/t3 t3.before || fail "an invalid edit changed the preset"
EDITOR=$OUT/ed_rel.sh "$SK" preset edit t3 < /dev/null 2> e && fail "edit accepted a relative path"
grep -q "not an absolute path" e || { cat e; fail "edit relative path: wrong message"; }
EDITOR=$OUT/ed_ok.sh "$SK" preset edit t3 < /dev/null 2> e || { cat e; fail "edit"; }
grep -q "^genetic_map = $OUT/gmap.txt.gz$" home/presets/t3 || fail "edit not saved"
# the hook re-activates the active preset after set/unset/edit (and not after changing another one)
cat > s0.sh <<EOF
set -euo pipefail
eval "\$("$SK" preset hook)"
scantk preset activate t3
s1=\$SCANTK_PRESET_SHA
scantk preset set t3 dbsnp=dbsnp.vcf.gz
[ "\$SCANTK_PRESET_SHA" != "\$s1" ] || { echo "not re-activated after set"; exit 1; }
s2=\$SCANTK_PRESET_SHA
scantk preset set t1 chunks=gmap.txt.gz
[ "\$SCANTK_PRESET_SHA" = "\$s2" ] || { echo "re-activated after changing another preset"; exit 1; }
scantk preset unset t1 chunks
SCANTK_PRESET_ECHO=1 scantk hc -I x.bam 2> hc0.err | tr '\n' ' ' > hc0.args
EOF
bash s0.sh 2> s0.err || { cat s0.err; fail "re-activation session"; }
grep -q "re-activating t3" s0.err || fail "no re-activation message"
grep -q -- "--dbsnp $OUT/dbsnp.vcf.gz" hc0.args || fail "the re-activated preset is not used: $(cat hc0.args)"
! grep -q "edited after activation" hc0.err || fail "warning after a set that re-activated"
"$SK" preset rm t3 2> /dev/null

# the trace setting: yes|no, no file checks; trace=yes acts as --trace on every command, --no-trace overrides
"$SK" preset add t4 --ref ref22.fa.gz 2> /dev/null || fail "add t4"
"$SK" preset set t4 trace=maybe 2> e && fail "trace=maybe accepted"
"$SK" preset set t4 trace=yes 2> e || { cat e; fail "set trace=yes"; }
"$SK" preset show t4 | grep "trace .*yes .*\[setting\]" > /dev/null || fail "show trace: $("$SK" preset show t4)"
cat > s3.sh <<EOF
set -euo pipefail
eval "\$("$SK" preset hook)"
scantk preset activate t4
export SCANTK_PRESET_ECHO=1
scantk hc -I x.bam > /dev/null 2> tr_on.err
scantk hc -I x.bam --no-trace > /dev/null 2> tr_off.err
scantk preset set t4 trace=no
scantk hc -I x.bam > /dev/null 2> tr_no.err
scantk hc --trace -I x.bam > /dev/null 2> tr_flag.err
EOF
bash s3.sh 2> s3.err || { cat s3.err; fail "trace setting session"; }
grep -q "\[trace on\]" tr_on.err || fail "trace=yes did not turn tracing on"
! grep -q "\[trace on\]" tr_off.err || fail "--no-trace did not override trace=yes"
! grep -q "\[trace on\]" tr_no.err || fail "trace=no traced"
grep -q "\[trace on\]" tr_flag.err || fail "--trace with trace=no did not trace"
"$SK" preset rm t4 2> /dev/null

# activate without the hook
"$SK" preset activate t1 2> e && fail "activate without the hook accepted"
grep -q "shell hook" e || fail "activate without the hook: wrong message"

# through the hook (a function, as in an interactive shell after init)
R=$OUT/ref22.fa.gz
cat > s1.sh <<EOF
set -euo pipefail
eval "\$("$SK" preset hook)"
scantk preset activate t1
[ "\$SCANTK_PRESET" = t1 ] && [ -n "\$SCANTK_PRESET_SHA" ] || { echo "not exported"; exit 1; }
export SCANTK_PRESET_ECHO=1
scantk hc -I x.bam -O y.g.vcf.gz | tr '\n' ' ' > hc.args
scantk hc -R other.fa -I x.bam -O y.g.vcf.gz | tr '\n' ' ' > hc_r.args
scantk hc -I x.bam --no-preset -O y.g.vcf.gz | tr '\n' ' ' > hc_np.args
scantk collate region -r 22:1-10 -o o.collate --bulk b --sample b.crev --sample c.crev | tr '\n' ' ' > region.args
scantk collate gather -o g.json r.collate | tr '\n' ' ' > gather.args
scantk collate view r.collate | tr '\n' ' ' > view.args
scantk hcpileup -I c.cram -O c.crev | tr '\n' ' ' > hcpileup.args
scantk crev make --reference my.fa -o c.crev c.bam | tr '\n' ' ' > crevmake.args
scantk preset deactivate
scantk hc -I x.bam -O y.g.vcf.gz | tr '\n' ' ' > hc_off.args
EOF
bash s1.sh 2> s1.err || { cat s1.err; fail "hook session"; }
[ "$(cat hc.args)" = "hc -R $R --dbsnp $OUT/dbsnp.vcf.gz -I x.bam -O y.g.vcf.gz " ] || fail "hc: $(cat hc.args)"
[ "$(cat hc_r.args)" = "hc --dbsnp $OUT/dbsnp.vcf.gz -R other.fa -I x.bam -O y.g.vcf.gz " ] || fail "hc -R: $(cat hc_r.args)"
[ "$(cat hc_np.args)" = "hc -I x.bam -O y.g.vcf.gz " ] || fail "hc --no-preset: $(cat hc_np.args)"
[ "$(cat region.args)" = "collate region -T $R --dbsnp $OUT/dbsnp.vcf.gz -r 22:1-10 -o o.collate --bulk b --sample b.crev --sample c.crev " ] || fail "region: $(cat region.args)"
[ "$(cat gather.args)" = "collate gather --dbsnp $OUT/dbsnp.vcf.gz --eagle-ref $OUT/eagle/p_chr{chrom}.bcf --genetic-map $OUT/gmap.txt.gz -o g.json r.collate " ] \
    || fail "gather: $(cat gather.args)"
[ "$(cat view.args)" = "collate view r.collate " ] || fail "view: $(cat view.args)"
[ "$(cat hcpileup.args)" = "hcpileup -R $R --dbsnp $OUT/dbsnp.vcf.gz -I c.cram -O c.crev " ] || fail "hcpileup: $(cat hcpileup.args)"
[ "$(cat crevmake.args)" = "crev make --reference my.fa -o c.crev c.bam " ] || fail "crev make: $(cat crevmake.args)"
[ "$(cat hc_off.args)" = "hc -I x.bam -O y.g.vcf.gz " ] || fail "after deactivate: $(cat hc_off.args)"
grep -qF "[scantk preset: t1] -R $R --dbsnp" s1.err || fail "no stderr line saying what the preset added"
grep -q "scantk: preset t1 deactivated" s1.err || fail "no deactivate message"

# edited after activation: warn, keep the snapshot; a changed file: refuse; one-off SCANTK_PRESET=NAME
cat > s2.sh <<EOF
set -euo pipefail
eval "\$("$SK" preset hook)"
scantk preset activate t1
export SCANTK_PRESET_ECHO=1
sed -i.bak 's#^dbsnp = .*#dbsnp = /elsewhere.vcf.gz#' "$OUT/home/presets/t1"
scantk hc -I x.bam | tr '\n' ' ' > edited.args
touch -d '2001-01-01' "$OUT/dbsnp.vcf.gz"
if scantk hc -I x.bam > /dev/null 2> changed.err; then echo "changed file accepted"; exit 1; fi
EOF
bash s2.sh 2> s2.err || { cat s2.err; fail "edit/change session"; }
grep -q "edited after activation" s2.err || fail "no warning after editing the preset"
grep -q -- "--dbsnp $OUT/dbsnp.vcf.gz" edited.args || fail "the edit leaked into the active preset: $(cat edited.args)"
grep -q "changed since the preset was activated" changed.err || { cat changed.err; fail "changed file: wrong message"; }
mv home/presets/t1.bak home/presets/t1
SCANTK_PRESET=t1 SCANTK_PRESET_ECHO=1 "$SK" hcpileup -I c.cram -O c.crev 2> /dev/null | grep -x -- "-R" > /dev/null || fail "one-off SCANTK_PRESET=t1"

# init: one block in ~/.bashrc, backup, idempotent; refuses without answers when not a terminal
echo "# my bashrc" > home/.bashrc
"$SK" preset init < /dev/null > /dev/null 2> e && fail "init without a terminal or answers accepted"
"$SK" preset init --bashrc yes --prompt yes > /dev/null || fail "init"
"$SK" preset init --bashrc yes --prompt yes > /dev/null || fail "init (again)"
[ "$(grep -c '^# >>> scantk preset >>>$' home/.bashrc)" -eq 1 ] || fail "init: not exactly one block"
head -1 home/.bashrc | grep -q "my bashrc" || fail "init lost the original content"
[ -f home/.bashrc.scantk-backup ] || fail "init: no backup"
"$SK" preset init --bashrc no --prompt no > init_no.out || fail "init --bashrc no"
grep -q "preset hook --prompt no" init_no.out || fail "init --bashrc no: no line printed"

# the hook in a new interactive shell: welcome line with an inherited preset; prompt marker follows the variable
cat > s3.sh <<EOF
eval "\$("$SK" preset hook --prompt yes)"
PS1='\$ '
__scantk_prompt; echo "P1=\$PS1"
export SCANTK_PRESET=t1; __scantk_prompt; echo "P2=\$PS1"
__scantk_prompt; echo "P3=\$PS1"
unset SCANTK_PRESET; __scantk_prompt; echo "P4=\$PS1"
EOF
bash s3.sh > s3.out 2>&1
grep -qx 'P1=\$ ' s3.out && grep -qx 'P2=\[t1\] \$ ' s3.out && grep -qx 'P3=\[t1\] \$ ' s3.out && grep -qx 'P4=\$ ' s3.out \
    || { cat s3.out; fail "prompt marker"; }
SCANTK_PRESET=t1 SCANTK_PRESET_TIME=then bash -i -c true > /dev/null 2> s4.err < /dev/null || true
grep -q "scantk: preset t1 active (activated then)" s4.err || { cat s4.err; fail "no welcome line in an interactive shell"; }
SCANTK_PRESET=t1 bash -c "eval \"\$(\"$SK\" preset hook)\"" 2> s5.err
[ ! -s s5.err ] || { cat s5.err; fail "the hook printed in a non-interactive shell"; }

# the hook follows PATH: a scantk put first on PATH after the hook was loaded is the one that runs
mkdir -p other; printf '#!/bin/sh\necho "other scantk: $*"\n' > other/scantk; chmod +x other/scantk
cat > s6.sh <<EOF
eval "\$("$SK" preset hook)"
PATH=$OUT/other:\$PATH
scantk hc -x
scantk preset set t1 trace=no
EOF
bash s6.sh > s6.out 2>&1
grep -qx "other scantk: hc -x" s6.out && grep -qx "other scantk: preset set t1 trace=no" s6.out \
    || { cat s6.out; fail "the hook did not run the scantk on PATH"; }
# the ~/.bashrc line falls back to the scantk on PATH when the one that wrote it is gone
sed -n '/^# >>> scantk preset >>>$/,/^# <<< scantk preset <<<$/p' home/.bashrc | sed "s#$SK#$OUT/gone/scantk#g" > s7.rc
bash -c "source s7.rc; type -t scantk" > s7.out 2>&1
grep -qx function s7.out || { cat s7.out; fail "the ~/.bashrc line without its scantk: no hook from PATH"; }
echo "preset: PASS (add checks, set/unset all-or-nothing and in place, edit validated (unknown key, relative path),"
echo "        re-activation after changing the active preset, list/show, unknown key refused, activate needs the hook; options filled per command,"
echo "        explicit options win, --no-preset, deactivate; trace setting; edit warns and keeps the snapshot; changed file refused;"
echo "        one-off SCANTK_PRESET; init block once with backup; welcome line interactive only; prompt marker;"
echo "        the hook runs the scantk on PATH at each call; the ~/.bashrc line falls back to PATH)"
