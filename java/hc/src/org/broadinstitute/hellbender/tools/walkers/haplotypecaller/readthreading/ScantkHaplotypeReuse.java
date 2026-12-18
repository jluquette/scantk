package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.EventMap;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;

/**
 * scantk combine: assemble once from pooled reads, then genotype single cells against the pooled
 * haplotypes. In record mode local assembly stores each region's haplotypes and hands the engine the
 * reference haplotype alone, so the pooled pass does no PairHMM. In replay mode local assembly is
 * skipped and the recorded haplotypes for the same padded reference span are used.
 */
public final class ScantkHaplotypeReuse {
    /** One assembled region: its spans and its non-reference haplotypes. */
    public static final class Region {
        public final SimpleInterval span;
        public final SimpleInterval paddedSpan;
        public final SimpleInterval refLoc;
        public final List<Haplotype> haplotypes;
        /** observe mode only: [start, end] of every event on a non-reference haplotype */
        public List<int[]> eventSpans = Collections.emptyList();

        Region(final SimpleInterval span, final SimpleInterval paddedSpan, final SimpleInterval refLoc,
               final List<Haplotype> haplotypes) {
            this.span = span;
            this.paddedSpan = paddedSpan;
            this.refLoc = refLoc;
            this.haplotypes = haplotypes;
        }
    }

    private static final ThreadLocal<List<Region>> RECORD = new ThreadLocal<>();
    private static final ThreadLocal<Region> REPLAY = new ThreadLocal<>();
    private static final ThreadLocal<List<Region>> OBSERVE = new ThreadLocal<>();
    private static final ThreadLocal<Boolean> OBSERVE_EVENTS = new ThreadLocal<>();
    private static final ThreadLocal<int[]> MISSES = ThreadLocal.withInitial(() -> new int[1]);

    private ScantkHaplotypeReuse() {
    }

    public static void record(final List<Region> sink) {
        RECORD.set(sink);
    }

    public static void replay(final Region r) {
        REPLAY.set(r);
    }

    /** Diagnostics: store each region's haplotypes and event spans, assembly otherwise unchanged. */
    public static void observe(final List<Region> sink, final boolean events) {
        OBSERVE.set(sink);
        OBSERVE_EVENTS.set(events);
    }

    public static void clear() {
        OBSERVE.remove();
        OBSERVE_EVENTS.remove();
        RECORD.remove();
        REPLAY.remove();
    }

    /** Replay attempts whose padded reference span did not match (assembly ran as usual). */
    public static int misses() {
        return MISSES.get()[0];
    }

    static Region replayFor(final SimpleInterval refLoc) {
        final Region r = REPLAY.get();
        if (r == null) {
            return null;
        }
        if (!r.refLoc.equals(refLoc)) {
            MISSES.get()[0]++;
            return null;
        }
        return r;
    }

    static void observed(final AssemblyRegion region, final SimpleInterval refLoc, final byte[] ref,
                         final List<Haplotype> haplotypes) {
        final List<Region> sink = OBSERVE.get();
        if (sink == null) {
            return;
        }
        final List<Haplotype> keep = new ArrayList<>();
        for (final Haplotype h : haplotypes) {
            if (!h.isReference()) {
                keep.add(copy(h));
            }
        }
        final List<int[]> spans = new ArrayList<>();
        if (!keep.isEmpty() && Boolean.TRUE.equals(OBSERVE_EVENTS.get())) {
            EventMap.buildEventMapsForHaplotypes(keep, ref, refLoc, false, 0);
            for (final Haplotype h : keep) {
                for (final Event e : h.getEventMap().getEvents()) {
                    spans.add(new int[] {e.getStart(), e.getEnd()});
                }
            }
        }
        final Region r = new Region(region.getSpan(), region.getPaddedSpan(), refLoc, Collections.unmodifiableList(keep));
        r.eventSpans = spans;
        sink.add(r);
    }

    static boolean recording() {
        return RECORD.get() != null;
    }

    static void store(final AssemblyRegion region, final SimpleInterval refLoc, final List<Haplotype> haplotypes) {
        final List<Haplotype> keep = new ArrayList<>();
        for (final Haplotype h : haplotypes) {
            if (!h.isReference()) {
                keep.add(copy(h));
            }
        }
        RECORD.get().add(new Region(region.getSpan(), region.getPaddedSpan(), refLoc,
                Collections.unmodifiableList(keep)));
    }

    static Haplotype copy(final Haplotype h) {
        final Haplotype c = new Haplotype(h.getBases(), h.isReference(), h.getAlignmentStartHapwrtRef(), h.getCigar());
        c.setGenomeLocation(h.getGenomeLocation());
        c.setScore(h.getScore());
        c.setKmerSize(h.getKmerSize());
        c.setUniquenessValue(h.getUniquenessValue());
        c.setCollapsed(h.isCollapsed());
        return c;
    }
}
