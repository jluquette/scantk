#!/usr/bin/env python3
"""vcf_records_equal.py [--ignore-info KEY ...] A B: exit 0 if two VCFs have identical records.

"Identical" is scantk hc's pass criterion against GATK HaplotypeCaller: the
#CHROM line and every record line must match byte for byte. Meta-information
lines (##...) may differ, since they name the program and its command line.

--ignore-info KEY drops INFO field KEY from both files' records first, for annotations that only scantk
writes (e.g. SCANTK_HC_NHAP); everything else must still match byte for byte.

Reads .vcf, .vcf.gz and .bcf (.bcf through `bcftools view`). On a mismatch,
prints the record counts and the first few differing lines.
"""
import gzip
import re
import subprocess
import sys


def body(path):
    if path.endswith('.bcf'):
        out = subprocess.run(['bcftools', 'view', path], check=True,
                             capture_output=True, text=True).stdout
        lines = out.splitlines()
    else:
        op = gzip.open if path.endswith('.gz') else open
        with op(path, 'rt') as f:
            lines = f.read().splitlines()
    return [l for l in lines if not l.startswith('##')]


def drop_info(lines, keys):
    if not keys:
        return lines
    pat = re.compile(r'(?:^|;)(?:%s)(?:=[^;]*)?(?=;|$)' % '|'.join(map(re.escape, keys)))
    out = []
    for l in lines:
        if l.startswith('#'):
            out.append(l); continue
        t = l.split('\t')
        if len(t) > 7:
            info = pat.sub('', t[7]).lstrip(';')
            t[7] = info if info else '.'
        out.append('\t'.join(t))
    return out


def main():
    args, keys = sys.argv[1:], []
    while len(args) > 2 and args[0] == '--ignore-info':
        keys.append(args[1]); args = args[2:]
    if len(args) != 2:
        sys.exit(__doc__)
    a, b = drop_info(body(args[0]), keys), drop_info(body(args[1]), keys)
    if a == b:
        print(f"identical: {len(a) - 1} records")
        return 0
    print(f"DIFFERENT: {len(a) - 1} vs {len(b) - 1} records")
    shown = 0
    for i in range(max(len(a), len(b))):
        x = a[i] if i < len(a) else '<missing>'
        y = b[i] if i < len(b) else '<missing>'
        if x != y:
            print(f"  line {i + 1}:\n    A: {x[:200]}\n    B: {y[:200]}")
            shown += 1
            if shown == 5:
                break
    return 1


if __name__ == '__main__':
    sys.exit(main())
