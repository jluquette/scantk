package io.github.jluquette.scantk.hc;

import java.util.Iterator;
import java.util.List;

import org.broadinstitute.hellbender.engine.MultiIntervalShard;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * One engine's view of a read shard: the shard's intervals, and reads that
 * already went through that engine's read pipeline. Iterable once.
 */
final class BranchShard implements MultiIntervalShard<GATKRead> {

    private final List<SimpleInterval> intervals;
    private final List<SimpleInterval> paddedIntervals;
    private Iterator<GATKRead> reads;

    BranchShard(final List<SimpleInterval> intervals, final List<SimpleInterval> paddedIntervals,
                final Iterator<GATKRead> reads) {
        this.intervals = intervals;
        this.paddedIntervals = paddedIntervals;
        this.reads = reads;
    }

    @Override
    public List<SimpleInterval> getIntervals() {
        return intervals;
    }

    @Override
    public List<SimpleInterval> getPaddedIntervals() {
        return paddedIntervals;
    }

    @Override
    public Iterator<GATKRead> iterator() {
        if (reads == null) {
            throw new IllegalStateException("BranchShard can be iterated only once");
        }
        final Iterator<GATKRead> r = reads;
        reads = null;
        return r;
    }
}
