package io.github.jluquette.scantk.hc;

import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;

import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * Lean mode (scantk.rustLean, tests; docs/notes/rust-hc.md): one branch's assembly regions from Rust, which
 * reads, filters, downsamples and builds the regions itself. Active regions come with their reads (and,
 * in lastLow, the lower-MAPQ reads); inactive regions come without reads and with Rust's reference
 * records in lastRecs. Also keeps the unit's read reach (ScantkHC.Unit) from Rust's raw reads.
 */
final class LeanRegions implements Iterator<AssemblyRegion> {
    private final RustReads rr;
    private final int k;
    private final int low;
    private final SAMFileHeader header;
    private final String contig;
    private final ScantkHC.Unit unit;
    private int[] ahead;

    /** The last region's records (inactive; rs_lean_next's layout) and lower-MAPQ reads (active). */
    int[] lastRecs;
    List<GATKRead> lastLow;
    /** The last active region's reads after finalizeRegion in Rust (ScantkRustFinalize; null: none). */
    RustReads.Final lastFinal;

    LeanRegions(final RustReads rr, final int k, final int low, final SAMFileHeader header, final String contig,
                final ScantkHC.Unit unit) {
        this.rr = rr;
        this.k = k;
        this.low = low;
        this.header = header;
        this.contig = contig;
        this.unit = unit;
    }

    @Override
    public boolean hasNext() {
        if (ahead == null) {
            ahead = rr.leanNext(k, low);
        }
        return ahead[0] == 1;
    }

    @Override
    public AssemblyRegion next() {
        if (!hasNext()) {
            throw new NoSuchElementException();
        }
        final int[] x = ahead;
        ahead = null;
        final boolean active = x[3] == 1;
        final AssemblyRegion r = new AssemblyRegion(new SimpleInterval(contig, x[1], x[2]),
                new SimpleInterval(contig, x[4], x[5]), active, header);
        lastRecs = null;
        lastLow = null;
        lastFinal = null;
        if (active) {
            final List<GATKRead> reads = rr.leanReads();
            final int nHi = x[6];
            for (int i = 0; i < nHi; i++) {
                r.add(reads.get(i));
            }
            lastLow = x[7] >= 0 ? new java.util.ArrayList<>(reads.subList(nHi, reads.size())) : null;
            if (ScantkRustFinalize.MODE != 0
                    && !org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.ON) {
                lastFinal = rr.leanFinal();
            }
        } else {
            lastRecs = x;
        }
        if (unit != null) {
            final long[] reach = rr.reach();
            unit.reach = (int) reach[0];
            unit.nextReach = (int) reach[1];
        }
        return r;
    }
}
