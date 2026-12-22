package io.github.jluquette.scantk.hc;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.function.Predicate;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.transformers.ReadTransformer;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.downsampling.PositionalDownsampler;
import org.broadinstitute.hellbender.utils.downsampling.ReadsDownsamplingIterator;
import org.broadinstitute.hellbender.utils.iterators.ReadFilteringIterator;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

/**
 * One forward decode of every sample's reads over one interval of combine's work, shared by all of the
 * stages after the allele filter (the rescore region stream, each sample's scoring cursors, the indel
 * region stream, the low-MAPQ cursors). Reads are decoded once, put through HaplotypeCaller's load
 * transformer once, and held from the slowest consumer's floor to the furthest read any consumer has
 * asked for. Each consumer sees the reads a query of its own would have returned, in the same order:
 * the reads overlapping its intervals (htsjdk's overlap rule, on the read as decoded), or one sample's.
 *
 * Consumers are taps: forward iterators with their own position. {@link #trim} drops the reads that end
 * before a floor no consumer will ask below again; a tap that has not reached them yet is first asked to
 * catch up (cursors take them in; a region stream that would skip one is counted, which must not happen).
 */
final class ReadTape {
    /** One decoded read: the read after the load transformer, its span and sample as decoded. */
    static final class Entry {
        final GATKRead read;
        final int start, end;
        final String sample;

        Entry(final GATKRead read, final int start, final int end, final String sample) {
            this.read = read;
            this.start = start;
            this.end = end;
            this.sample = sample;
        }
    }

    private final Iterator<GATKRead> source;
    private final ReadTransformer transformer;
    private final SAMFileHeader header;
    private final ArrayList<Entry> held = new ArrayList<>();
    private long base = 0;
    private final List<Tap> taps = new ArrayList<>();
    private final List<Cursor> cursors = new ArrayList<>();
    private final java.util.Map<String, List<Cursor>> bySample = new java.util.HashMap<>();
    private final List<Cursor> anySample = new ArrayList<>();
    private int floor = Integer.MIN_VALUE;
    private int lastStart = Integer.MIN_VALUE;
    long decoded = 0, maxHeld = 0;
    private static final boolean DEBUG = System.getenv("SCANTK_TAPE_DEBUG") != null;

    ReadTape(final Iterator<GATKRead> source, final ReadTransformer transformer, final SAMFileHeader header) {
        this.source = source;
        this.transformer = transformer;
        this.header = header;
    }

    /** The read at absolute index i, decoding as needed; null past the end. */
    private Entry at(final long i) {
        if (i < base) {
            throw new IllegalStateException("read tape: index " + i + " was already dropped (base " + base + ")");
        }
        while (i >= base + held.size()) {
            if (!source.hasNext()) {
                return null;
            }
            GATKRead r = source.next();
            final int s, e;
            if (r instanceof SAMRecordToGATKReadAdapter) {
                final SAMRecord rec = ((SAMRecordToGATKReadAdapter) r).getEncapsulatedSamRecord();
                s = rec.getAlignmentStart();
                e = rec.getReadUnmappedFlag() && s != SAMRecord.NO_ALIGNMENT_START ? s : rec.getAlignmentEnd();
            } else {
                s = r.getStart();
                e = r.getEnd();
            }
            final String sample = ReadUtils.getSampleName(r, header);
            r = transformer.apply(r);
            final Entry en = new Entry(r, s, e, sample);
            lastStart = s;
            held.add(en);
            for (final Cursor c : bySample.getOrDefault(sample, java.util.Collections.emptyList())) {
                c.inbox.add(en);
            }
            for (final Cursor c : anySample) {
                c.inbox.add(en);
            }
            decoded++;
            maxHeld = Math.max(maxHeld, held.size());
            if (DEBUG && (decoded % 100000 == 0 || held.size() == 30000)) {
                final StringBuilder b = new StringBuilder("read tape: decoded " + decoded + " at " + s + ", base " + base
                        + ", held " + held.size() + ", floor " + floor + ", taps");
                for (final Tap t : taps) {
                    final Entry x = t.pos - base < held.size() && t.pos >= base ? held.get((int) (t.pos - base)) : null;
                    b.append(" ").append(t.pos).append(x == null ? "" : "@" + x.start);
                }
                b.append(" held from ").append(held.get(0).start).append(", caller ");
                final StackTraceElement[] st = new Throwable().getStackTrace();
                for (int q = 1; q < Math.min(st.length, 9); q++) {
                    b.append(st[q].getMethodName()).append("<");
                }
                System.err.println(b);
            }
        }
        return held.get((int) (i - base));
    }

    /** Decode one more read; false at the end. */
    private boolean decodeMore() {
        return at(base + held.size()) != null;
    }

    /**
     * Raise the floor (no consumer asks below it again; floors only rise), drop the reads every open region
     * stream has passed, and let the cursors take in and prune what they hold.
     */
    void trim(final int newFloor) {
        floor = Math.max(floor, newFloor);
        long cut = base + held.size();
        for (final Tap t : taps) {
            cut = Math.min(cut, t.pos);
        }
        final int k = (int) (cut - base);
        if (k > 0) {
            held.subList(0, k).clear();
            base = cut;
        }
        for (final Cursor c : cursors) {
            c.catchUp();
            c.prune(floor);
        }
    }

    int floor() {
        return floor;
    }

    /** A forward iterator over the reads a consumer wants. Copies when copy is set (the tape's reads are shared). */
    final class Tap implements Iterator<GATKRead> {
        private long pos = base;
        private Entry pending;
        private final Predicate<Entry> want;
        private final boolean copy;

        Tap(final Predicate<Entry> want, final boolean copy) {
            this.want = want;
            this.copy = copy;
            taps.add(this);
        }

        long position() {
            return pos;
        }

        @Override
        public boolean hasNext() {
            while (pending == null) {
                final Entry e = at(pos);
                if (e == null) {
                    return false;
                }
                pos++;
                if (want.test(e)) {
                    pending = e;
                }
            }
            return true;
        }

        @Override
        public GATKRead next() {
            if (!hasNext()) {
                throw new NoSuchElementException();
            }
            final Entry e = pending;
            pending = null;
            return copy ? e.read.copy() : e.read;
        }

        /** The consumer is done: it no longer holds the tape back. */
        void close() {
            taps.remove(this);
        }
    }

    /** Reads overlapping any of the (sorted, non-overlapping) intervals, as a multi-interval query returns them. */
    Tap overlapping(final List<SimpleInterval> paddedIn) {
        final List<int[]> m = new ArrayList<>();
        final List<SimpleInterval> sorted = new ArrayList<>(paddedIn);
        sorted.sort(java.util.Comparator.comparingInt(SimpleInterval::getStart));
        for (final SimpleInterval x : sorted) {
            if (!m.isEmpty() && x.getStart() <= m.get(m.size() - 1)[1]) {
                m.get(m.size() - 1)[1] = Math.max(m.get(m.size() - 1)[1], x.getEnd());
            } else {
                m.add(new int[] {x.getStart(), x.getEnd()});
            }
        }
        final int[] starts = new int[m.size()], ends = new int[m.size()];
        for (int i = 0; i < m.size(); i++) {
            starts[i] = m.get(i)[0];
            ends[i] = m.get(i)[1];
        }
        return new Tap(e -> {
            int lo = 0, hi = starts.length - 1;
            while (lo <= hi) {  // the last interval starting at or before the read's end
                final int mid = (lo + hi) >>> 1;
                if (starts[mid] <= e.end) {
                    lo = mid + 1;
                } else {
                    hi = mid - 1;
                }
            }
            // merged intervals are disjoint and sorted, so ends rise with starts: only hi can reach back to the read
            return hi >= 0 && ends[hi] >= e.start;
        }, true);
    }

    /**
     * One sample's reads (or every sample's, sample null) through a filter and optional downsampler, held
     * from the tape's floor on and handed out per span, like the per-region queries it replaces.
     * accept, if given, is tested before the filter (the low-MAPQ cursor keeps only reads below --mmq).
     * copyIn: hold private copies (the reads handed out are then the held ones; for consumers that may
     * modify them); otherwise hold the tape's reads and hand out copies.
     */
    final class Cursor {
        final ArrayDeque<Entry> inbox = new ArrayDeque<>();
        private final Predicate<GATKRead> accept;
        private final ReadFilter filter;
        private final int maxPerStart;
        private final SAMFileHeader h;
        private Iterator<GATKRead> chain;  // with a downsampler: built at the first span
        private final ArrayDeque<GATKRead> heldReads = new ArrayDeque<>();
        private final boolean copyIn;
        private PositionalDownsampler downsampler;
        private final RandomStream random;
        private GATKRead peek;
        private boolean started = false;
        private int lastSpanStart = Integer.MIN_VALUE;
        long backwards = 0;

        /**
         * random: the generator state this cursor's downsampler draws from (null: the global one as it is).
         * Until the first span the cursor only keeps raw reads ending at or after the floor; at the first
         * span it starts where a query of that span to the contig's end would have (reads ending at or
         * after the span's start), as the per-region cursors it replaces did. Without a downsampler, reads
         * are tested as they are taken and the tape is decoded only up to the first read past the span;
         * with one, GATK's filtering and downsampling iterators run as before (they look one read ahead).
         */
        Cursor(final String sample, final Predicate<GATKRead> accept, final ReadFilter filter, final int maxPerStart,
               final SAMFileHeader h, final boolean copyIn, final RandomStream random) {
            this.accept = accept;
            this.filter = filter;
            this.maxPerStart = maxPerStart;
            this.h = h;
            this.copyIn = copyIn;
            this.random = random;
            for (final Entry e : held) {
                if (sample == null || sample.equals(e.sample)) {
                    inbox.add(e);
                }
            }
            if (sample == null) {
                anySample.add(this);
            } else {
                bySample.computeIfAbsent(sample, k -> new ArrayList<>()).add(this);
            }
            cursors.add(this);
        }

        private Iterator<GATKRead> makeChain() {
            Iterator<GATKRead> it = new Iterator<GATKRead>() {
                private GATKRead nx;

                @Override
                public boolean hasNext() {
                    while (nx == null) {
                        if (inbox.isEmpty() && !decodeMore()) {
                            return false;
                        }
                        if (inbox.isEmpty()) {
                            continue;
                        }
                        final GATKRead r = inbox.poll().read;
                        if (accept == null || accept.test(r)) {
                            nx = r;
                        }
                    }
                    return true;
                }

                @Override
                public GATKRead next() {
                    if (!hasNext()) {
                        throw new NoSuchElementException();
                    }
                    final GATKRead r = nx;
                    nx = null;
                    return r;
                }
            };
            it = new ReadFilteringIterator(it, filter);
            downsampler = new PositionalDownsampler(maxPerStart, h);
            return new ReadsDownsamplingIterator(it, downsampler);
        }

        long discarded() {
            return downsampler == null ? 0 : downsampler.getNumberOfDiscardedItems();
        }

        private void take(final GATKRead r) {
            heldReads.add(copyIn ? r.copy() : r);
        }

        /**
         * Drop the raw reads below the floor that this cursor has not taken in yet (no span will ask for them;
         * they never reach the filter or the downsampler). Never decodes: only overlapping() pulls the tape.
         */
        void catchUp() {
            while (!inbox.isEmpty() && inbox.peek().end < floor) {
                inbox.poll();
            }
        }

        void prune(final int f) {
            while (!heldReads.isEmpty() && heldReads.peekFirst().getEnd() < f) {
                heldReads.pollFirst();
            }
        }

        /** The held reads overlapping span, in stream order; copies unless copyIn. */
        List<GATKRead> overlapping(final SimpleInterval span) {
            if (span.getStart() < floor) {
                throw new IllegalStateException("read tape: span " + span + " starts below the floor " + floor);
            }
            if (!started) {
                started = true;
                final int s0 = span.getStart();
                inbox.removeIf(e -> e.end < s0);
                if (maxPerStart > 0) {
                    chain = makeChain();
                }
            }
            if (span.getStart() < lastSpanStart) {
                backwards++;
            }
            lastSpanStart = span.getStart();
            if (chain == null) {
                while (true) {
                    if (inbox.isEmpty()) {
                        if (lastStart > span.getEnd() || !decodeMore()) {
                            break;
                        }
                        continue;
                    }
                    final GATKRead r = inbox.peek().read;
                    if (r.getStart() > span.getEnd()) {
                        break;
                    }
                    inbox.poll();
                    if ((accept == null || accept.test(r)) && filter.test(r)) {
                        take(r);
                    }
                }
            } else {
                final Runnable body = () -> {
                    while (true) {
                        if (peek == null) {
                            if (!chain.hasNext()) {
                                break;
                            }
                            peek = chain.next();
                        }
                        if (peek.getStart() > span.getEnd()) {
                            break;
                        }
                        take(peek);
                        peek = null;
                    }
                };
                if (random == null) {
                    body.run();
                } else {
                    random.run(body);
                }
            }
            final List<GATKRead> out = new ArrayList<>();
            for (final GATKRead r : heldReads) {
                if (r.getEnd() >= span.getStart() && r.getStart() <= span.getEnd()) {
                    out.add(copyIn ? r : r.copy());
                }
            }
            return out;
        }
    }

    /** One stream's own state of GATK's global random generators, swapped in around each step it takes. */
    static final class RandomStream {
        private RandomState state;

        RandomStream(final RandomState start) {
            this.state = start;
        }

        void run(final Runnable body) {
            final RandomState outer = RandomState.capture();
            state.restore();
            try {
                body.run();
            } finally {
                state = RandomState.capture();
                outer.restore();
            }
        }

        <T> T get(final java.util.function.Supplier<T> body) {
            final Object[] out = new Object[1];
            run(() -> out[0] = body.get());
            @SuppressWarnings("unchecked")
            final T t = (T) out[0];
            return t;
        }
    }
}
