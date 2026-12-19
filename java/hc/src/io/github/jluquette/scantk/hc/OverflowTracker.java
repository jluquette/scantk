package io.github.jluquette.scantk.hc;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;

import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

/**
 * Experiment E2: passes reads through unchanged, in front of GATK's
 * PositionalDownsampler, and records where the downsampler can drop reads.
 *
 * The downsampler keeps at most maxReads reads per alignment start, over all
 * samples together. At a start with more reads than that, any read there may
 * be dropped, so each sample with reads at that start is marked stale over
 * the span of those reads: its pileups there may differ from its
 * single-sample run's. A start is complete once a read with another start
 * passes (or the input ends), which is before the downsampler emits any of
 * that start's reads.
 */
final class OverflowTracker implements Iterator<GATKRead> {

    private final Iterator<GATKRead> in;
    private final SAMFileHeader header;
    private final int maxReads;
    private final List<GATKRead> group = new ArrayList<>();
    private final Map<String, ArrayDeque<int[]>> stale = new HashMap<>();
    private long overflowStarts;
    private long staleSpans;

    OverflowTracker(final Iterator<GATKRead> in, final SAMFileHeader header, final int maxReads) {
        this.in = in;
        this.header = header;
        this.maxReads = maxReads;
    }

    @Override
    public boolean hasNext() {
        final boolean more = in.hasNext();
        if (!more) {
            finishGroup();
        }
        return more;
    }

    @Override
    public GATKRead next() {
        final GATKRead r = in.next();
        if (!group.isEmpty()) {
            final GATKRead g = group.get(0);
            if (g.getStart() != r.getStart() || !g.getContig().equals(r.getContig())) {
                finishGroup();
            }
        }
        group.add(r);
        return r;
    }

    private void finishGroup() {
        if (maxReads > 0 && group.size() > maxReads) {
            overflowStarts++;
            for (final GATKRead r : group) {
                final String sample = ReadUtils.getSampleName(r, header);
                final ArrayDeque<int[]> spans = stale.computeIfAbsent(sample, s -> new ArrayDeque<>());
                final int[] last = spans.peekLast();
                if (last != null && r.getStart() <= last[1] + 1) {
                    last[1] = Math.max(last[1], r.getEnd());
                } else {
                    spans.addLast(new int[]{r.getStart(), r.getEnd()});
                    staleSpans++;
                }
            }
        }
        group.clear();
    }

    /** Whether sample's pileup at pos may differ from its single-sample run's; pos must not go backwards. */
    boolean isStale(final String sample, final int pos) {
        final ArrayDeque<int[]> spans = stale.get(sample);
        if (spans == null) {
            return false;
        }
        while (!spans.isEmpty() && spans.peekFirst()[1] < pos) {
            spans.pollFirst();
        }
        return !spans.isEmpty() && spans.peekFirst()[0] <= pos;
    }

    long overflowStarts() {
        return overflowStarts;
    }

    long staleSpans() {
        return staleSpans;
    }
}
