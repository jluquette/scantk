#!/usr/bin/env python3
"""vcf_records_equal.py [--drop-info KEY ...] A B: exit 0 if two VCFs have identical records.

"Identical" is scantk hc's pass criterion against GATK HaplotypeCaller: the
#CHROM line and every record line must match byte for byte. Meta-information
lines (##...) may differ, since they name the program and its command line.

--drop-info KEY removes INFO field KEY from both files' records first (repeatable): for
fields scantk adds that GATK does not write (SCANTK_HC_NHAP).

Reads .vcf, .vcf.gz and .bcf (.bcf through `bcftools view`). On a mismatch,
prints the record counts and the first few differing lines.
"""
import gzip
import subprocess
import sys


def drop_info(line, keys):
    if not keys or line.startswith('#'):
        return line
    f = line.split('\t')
    if len(f) > 7:
        kept = [x for x in f[7].split(';') if x.split('=', 1)[0] not in keys]
        f[7] = ';'.join(kept) if kept else '.'
    return '\t'.join(f)


def body(path, keys=()):
    if path.endswith('.bcf'):
        out = subprocess.run(['bcftools', 'view', path], check=True,
                             capture_output=True, text=True).stdout
        lines = out.splitlines()
    else:
        op = gzip.open if path.endswith('.gz') else open
        with op(path, 'rt') as f:
            lines = f.read().splitlines()
    return [drop_info(l, keys) for l in lines if not l.startswith('##')]


def main():
    args, keys = sys.argv[1:], set()
    while len(args) > 2 and args[0] == '--drop-info':
        keys.add(args[1])
        args = args[2:]
    if len(args) != 2:
        sys.exit(__doc__)
    a, b = body(args[0], keys), body(args[1], keys)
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
