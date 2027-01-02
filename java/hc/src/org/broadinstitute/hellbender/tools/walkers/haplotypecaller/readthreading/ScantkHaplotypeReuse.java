package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.EventMap;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;

/**
 * scantk combine: assemble once from pooled reads, then genotype single cells against the pooled
 * haplotypes. In record mode local assembly stores each region's haplotypes and hands the engine the
 * reference haplotype alone, so the pooled pass does no PairHMM. In replay mode local assembly is
 * skipped and the recorded haplotypes for the same padded reference span are used. The settings live
 * on the engine's ScantkEngineContext (null context: none).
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

    /** Replay misses over the whole run, every engine (log statistics only). */
    private static final AtomicInteger MISSES = new AtomicInteger();

    private ScantkHaplotypeReuse() {
    }

    public static void record(final ScantkEngineContext c, final List<Region> sink) {
        c.reuseRecord = sink;
    }

    public static void replay(final ScantkEngineContext c, final Region r) {
        c.reuseReplay = r;
    }

    /** Diagnostics: store each region's haplotypes and event spans, assembly otherwise unchanged. */
    public static void observe(final ScantkEngineContext c, final List<Region> sink, final boolean events) {
        c.reuseObserve = sink;
        c.reuseObserveEvents = events;
    }

    public static void clear(final ScantkEngineContext c) {
        c.reuseObserve = null;
        c.reuseObserveEvents = false;
        c.reuseRecord = null;
        c.reuseReplay = null;
    }

    /** Replay attempts whose padded reference span did not match (assembly ran as usual). */
    public static int misses() {
        return MISSES.get();
    }

    static Region replayFor(final ScantkEngineContext c, final SimpleInterval refLoc) {
        final Region r = c == null ? null : c.reuseReplay;
        if (r == null) {
            return null;
        }
        if (!r.refLoc.equals(refLoc)) {
            MISSES.incrementAndGet();
            return null;
        }
        return r;
    }

    static void observed(final ScantkEngineContext c, final AssemblyRegion region, final SimpleInterval refLoc, final byte[] ref,
                         final List<Haplotype> haplotypes) {
        final List<Region> sink = c == null ? null : c.reuseObserve;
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
        if (!keep.isEmpty() && c.reuseObserveEvents) {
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

    static boolean recording(final ScantkEngineContext c) {
        return c != null && c.reuseRecord != null;
    }

    static void store(final ScantkEngineContext c, final AssemblyRegion region, final SimpleInterval refLoc, final List<Haplotype> haplotypes) {
        final List<Haplotype> keep = new ArrayList<>();
        for (final Haplotype h : haplotypes) {
            if (!h.isReference()) {
                keep.add(copy(h));
            }
        }
        c.reuseRecord.add(new Region(region.getSpan(), region.getPaddedSpan(), refLoc,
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
