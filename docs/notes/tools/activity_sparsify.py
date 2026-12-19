#!/usr/bin/env python3
"""sparsify.py IN.pl.gz OUT.act.gz T: E1 exact activity dump -> approximate activity sidecar (ActivitySidecar.java):
keep positions where the reference is not the most likely (PL0 > 0), min(PL1, PL2) < T, or with soft-clipped bases; PLs capped at 255; soft clips as count and sum."""
import gzip, struct, sys
src, dst, T = sys.argv[1], sys.argv[2], int(sys.argv[3])
b = gzip.open(src).read(); i = 0
def utf():
    global i
    n = struct.unpack('>H', b[i:i+2])[0]; s = b[i+2:i+2+n]; i += 2 + n; return s
def vi():
    global i
    v = sh = 0
    while True:
        c = b[i]; i += 1; v |= (c & 0x7f) << sh; sh += 7
        if not c & 0x80: return v
def wv(out, v):
    while v & ~0x7f: out.append((v & 0x7f) | 0x80); v >>= 7
    out.append(v)
assert utf() == b'SCANTK-E1-ACTIVITY-1'; sample = utf()
out = bytearray(); m = b'SCANTK-ACTIVITY-SIDECAR-1'
out += struct.pack('>H', len(m)) + m + struct.pack('>H', len(sample)) + sample + struct.pack('>i', T)
contig = -1; pos = 0; ocontig = -1; opos = 0; n_in = n_out = 0; L = len(b)
while i < L:
    d = vi()
    if d == 0: contig = vi(); pos = 0; d = vi()
    pos += d; pl = (vi(), vi(), vi()); ns = vi(); sc = [vi() for _ in range(ns)]; n_in += 1
    if pl[0] > 0 or min(pl[1], pl[2]) < T or sum(sc) > 0:
        n_out += 1
        if contig != ocontig: out.append(0); wv(out, contig); ocontig = contig; opos = 0
        wv(out, pos - opos); opos = pos
        out += bytes(min(255, x) for x in pl); wv(out, ns); wv(out, sum(sc))
with gzip.open(dst, 'wb') as f: f.write(out)
print(f'{sample.decode()}\tT={T}\tin {n_in}\tkept {n_out}\t{100*n_out/max(n_in,1):.2f}%')
