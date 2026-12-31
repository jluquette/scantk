package io.github.jluquette.scantk.hc;

import java.util.Iterator;
import java.util.List;

import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * Piece E (docs/notes/rust-hc.md): GATK's assembly regions, compared one by one with Rust's region maker
 * (rust/hc/src/regions.rs): span, activity, padded span and the region's reads (query indices, in order).
 * Any difference stops the run.
 */
final class RustRegionCheck implements Iterator<AssemblyRegion> {
    private final Iterator<AssemblyRegion> inner;
    private final RustReads rr;
    private final int k;

    RustRegionCheck(final Iterator<AssemblyRegion> inner, final RustReads rr, final int k) {
        this.inner = inner;
        this.rr = rr;
        this.k = k;
    }

    @Override
    public boolean hasNext() {
        final boolean h = inner.hasNext();
        if (!h) {
            final int[] x = rr.nextRegion(k);
            if (x[0] != 0) {
                throw new IllegalStateException("scantk.rustReads region check (branch " + k + "): GATK has no more regions, Rust has "
                        + x[1] + "-" + x[2]);
            }
        }
        return h;
    }

    @Override
    public AssemblyRegion next() {
        final AssemblyRegion r = inner.next();
        final int[] x = rr.nextRegion(k);
        final List<GATKRead> reads = r.getReads();
        boolean ok = x[0] == 1 && x[1] == r.getStart() && x[2] == r.getEnd() && (x[3] == 1) == r.isActive()
                && x[4] == r.getPaddedSpan().getStart() && x[5] == r.getPaddedSpan().getEnd() && x[6] == reads.size();
        int firstDiff = -1;
        if (ok) {
            for (int i = 0; i < reads.size(); i++) {
                if (RustReads.index(reads.get(i)) != x[7 + i]) {
                    ok = false;
                    firstDiff = i;
                    break;
                }
            }
        }
        if (!ok) {
            throw new IllegalStateException("scantk.rustReads region check (branch " + k + "): GATK " + r.getContig() + ":" + r.getStart()
                    + "-" + r.getEnd() + " active " + r.isActive() + " padded " + r.getPaddedSpan() + " reads " + reads.size()
                    + "; Rust " + (x[0] == 0 ? "none" : x[1] + "-" + x[2] + " active " + (x[3] == 1) + " padded " + x[4] + "-" + x[5]
                    + " reads " + x[6]) + (firstDiff >= 0 ? "; first read difference at " + firstDiff : ""));
        }
        RustReads.REGIONS.incrementAndGet();
        return r;
    }
}
