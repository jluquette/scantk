"""Expected reads of a W0 or W CREV, from the reads of its K CREV.

    python3 expect_quals.py SCHEME STRONG_Q REF.fa[.gz] CHROM < K.sam > EXPECTED.sam

Reads SAM records (no header) on CHROM and rewrites each QUAL as scantk crev
make's scheme does: a base that differs from the reference (and, for W, an
inserted base) keeps its quality; any other base becomes Q2 below Q10, Q11
below Q18, else STRONG_Q. Every other field is copied. Written apart from the
C code (and without pysam) so the test checks one against the other.
"""
import gzip
import re
import sys

scheme, strong, ref_path, chrom = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
assert scheme in ('W0', 'W')

opener = gzip.open if ref_path.endswith('.gz') else open
seq, on = [], False
with opener(ref_path, 'rt') as f:
    for line in f:
        if line.startswith('>'):
            if on:
                break
            on = line[1:].split()[0] == chrom
        elif on:
            seq.append(line.strip())
ref = ''.join(seq).upper()
if not ref:
    sys.exit('expect_quals.py: %s not in %s' % (chrom, ref_path))


def level(q):
    return 2 if q < 10 else 11 if q < 18 else strong


for line in sys.stdin:
    f = line.rstrip('\n').split('\t')
    if f[2] != chrom or f[5] == '*' or f[10] == '*':
        sys.stdout.write(line)
        continue
    pos, read, qual = int(f[3]) - 1, f[9], [ord(c) - 33 for c in f[10]]
    keep = [False] * len(read)
    qp = rp = 0
    for n, op in re.findall(r'(\d+)([MIDNSHP=X])', f[5]):
        n = int(n)
        if op in 'M=X':
            for k in range(n):
                rb = ref[pos + rp + k] if pos + rp + k < len(ref) else 'N'
                if read[qp + k].upper() != rb:
                    keep[qp + k] = True
        elif op == 'I' and scheme == 'W':
            for k in range(n):
                keep[qp + k] = True
        if op in 'MIS=X':
            qp += n
        if op in 'MDN=X':
            rp += n
    f[10] = ''.join(chr(33 + (q if k else level(q))) for q, k in zip(qual, keep))
    sys.stdout.write('\t'.join(f) + '\n')
