package io.github.jluquette.scantk.hc;

import java.io.BufferedInputStream;
import java.io.Closeable;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;
import java.util.Queue;
import java.util.TreeMap;
import java.util.zip.GZIPInputStream;

import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.utils.IntervalUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfile;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;
import org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * An approximate per-cell activity sidecar, written by the per-cell run, so that the joint step builds its
 * assembly regions without recomputing activity from every cell's pileups.
 *
 * File (gzip): UTF magic, UTF sample, int threshold T; then records in position order: varint position
 * delta (0 = contig change, followed by varint contig index), three PL bytes (capped at 255), varint number
 * of soft-clip observations, varint their sum. Only positions where the cell's reference-versus-any PLs do
 * not favour the reference (PL[0] > 0) or give min(PL[1], PL[2]) < T, or with soft-clipped bases, are kept: elsewhere the cell is taken as absent, as if
 * its pileup were empty there. Downsampling across cells is ignored.
 */
final class ActivitySidecar {

    static final String MAGIC = "SCANTK-ACTIVITY-SIDECAR-1";

    private ActivitySidecar() { }

    /** Reads one cell's sidecar forward; at() answers for positions in increasing order. */
    static final class Reader implements Closeable {
        private final String path;
        private DataInputStream in;
        String sample;
        int threshold;
        private int curContig, curPos;
        private ActivityCombiner.Part cur;     // null at end
        private int contig;

        Reader(final String path) {
            this.path = path;
            open();
        }

        private void open() {
            try {
                if (in != null) {
                    in.close();
                }
                in = new DataInputStream(new BufferedInputStream(new GZIPInputStream(new FileInputStream(path), 1 << 16), 1 << 16));
                if (!MAGIC.equals(in.readUTF())) {
                    throw new IllegalArgumentException(path + ": not an activity sidecar");
                }
                sample = in.readUTF();
                threshold = in.readInt();
                contig = -1;
                curPos = 0;
                advance();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        private int varint() throws IOException {
            int v = 0, shift = 0, b;
            do {
                b = in.readUnsignedByte();
                v |= (b & 0x7f) << shift;
                shift += 7;
            } while ((b & 0x80) != 0);
            return v;
        }

        private void advance() throws IOException {
            try {
                int d = varint();
                if (d == 0) {
                    contig = varint();
                    curPos = 0;
                    d = varint();
                }
                curContig = contig;
                curPos += d;
                final int[] pl = {in.readUnsignedByte(), in.readUnsignedByte(), in.readUnsignedByte()};
                final int n = varint(), sum = varint();
                final int[] sc = new int[n];
                if (n > 0) {
                    sc[0] = sum;        // the running average needs only the count and the sum
                }
                cur = new ActivityCombiner.Part(pl, sc);
            } catch (final EOFException ex) {
                cur = null;
            }
        }

        private int cmp(final int c, final int p) {
            return curContig != c ? Integer.compare(curContig, c) : Integer.compare(curPos, p);
        }

        /** The cell's part at (contig, pos), or null; positions must not go backwards (else the file is reread). */
        ActivityCombiner.Part at(final int c, final int p) {
            try {
                if (askedContig > c || (askedContig == c && askedPos > p)) {
                    open();
                }
                askedContig = c;
                askedPos = p;
                while (cur != null && cmp(c, p) < 0) {
                    advance();
                }
                return cur != null && cmp(c, p) == 0 ? cur : null;
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        private int askedContig = -1, askedPos = -1;

        @Override
        public void close() {
            try {
                in.close();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }
    }

    /**
     * Assembly regions over intervals, as AssemblyRegionIterator makes them (same BandPassActivityProfile,
     * same region rules), with activity from the sidecars (or, with no sidecars, every interval position
     * active), and each region given the reads of the stream that overlap its padded span.
     */
    static final class RegionIterator implements Iterator<AssemblyRegion> {
        private final Iterator<GATKRead> reads;
        private final SAMFileHeader header;
        private final AssemblyRegionArgumentCollection args;
        private final ActivityCombiner combiner;
        private final Map<String, Reader> files;       // null: intervals only
        private final List<SimpleInterval> loci;
        private final String contig;
        private final int contigIndex;
        private final ActivityProfile profile;
        private int intervalIndex = 0, position;
        private final Queue<AssemblyRegion> pending = new ArrayDeque<>();
        private AssemblyRegion ready;
        private final List<GATKRead> window = new ArrayList<>();
        private GATKRead peeked;
        long positions, samplePositions;
        /** largest read window and region (reads) held, for memory diagnostics */
        /** Largest seen, for the log (thread-safe). */
        static final java.util.concurrent.atomic.LongAccumulator maxWindow = new java.util.concurrent.atomic.LongAccumulator(Math::max, 0),
                maxRegionReads = new java.util.concurrent.atomic.LongAccumulator(Math::max, 0);

        RegionIterator(final Iterator<GATKRead> reads, final List<SimpleInterval> intervals, final SAMFileHeader header,
                       final AssemblyRegionArgumentCollection args, final HaplotypeCallerEngine engine,
                       final Map<String, Reader> files) {
            this.reads = reads;
            this.header = header;
            this.args = args;
            this.loci = intervals;
            this.files = files == null ? null : new TreeMap<>(files);
            this.contig = intervals.get(0).getContig();
            this.contigIndex = header.getSequenceIndex(contig);
            this.combiner = files == null ? null : new ActivityCombiner(engine, intervals.get(0));
            this.profile = new BandPassActivityProfile(args.maxProbPropagationDistance, args.activeProbThreshold,
                    BandPassActivityProfile.MAX_FILTER_SIZE, BandPassActivityProfile.DEFAULT_SIGMA, header);
            position = loci.get(0).getStart();
            ready = loadNext();
        }

        private ActivityProfileState activityAt(final int pos) {
            positions++;
            final SimpleInterval where = new SimpleInterval(contig, pos, pos);
            if (files == null) {
                return new ActivityProfileState(where, 1.0);
            }
            final TreeMap<String, ActivityCombiner.Part> parts = new TreeMap<>();
            for (final Map.Entry<String, Reader> e : files.entrySet()) {
                final ActivityCombiner.Part p = e.getValue().at(contigIndex, pos);
                if (p != null) {
                    parts.put(e.getKey(), p);
                    samplePositions++;
                }
            }
            return combiner.combine(where, parts);
        }

        private boolean advancePosition() {
            if (position < loci.get(intervalIndex).getEnd()) {
                position++;
                return true;
            }
            intervalIndex++;
            if (intervalIndex < loci.size()) {
                position = loci.get(intervalIndex).getStart();
                return true;
            }
            position = -1;
            return false;
        }

        private AssemblyRegion loadNext() {
            AssemblyRegion next = null;
            while (position >= 0 && next == null) {
                final int p = position;
                final ActivityProfileState state = activityAt(p);
                final boolean more = advancePosition();
                if (!profile.isEmpty()) {
                    final boolean force = p != profile.getEnd() + 1;
                    pending.addAll(profile.popReadyAssemblyRegions(args.assemblyRegionPadding,
                            args.minAssemblyRegionSize, args.maxAssemblyRegionSize, force));
                }
                profile.add(state);
                if (!pending.isEmpty() && IntervalUtils.isAfter(new SimpleInterval(contig, p, p),
                        pending.peek().getPaddedSpan(), header.getSequenceDictionary())) {
                    next = pending.poll();
                }
                if (!more) {
                    break;
                }
            }
            if (position < 0 && next == null) {
                if (!profile.isEmpty()) {
                    pending.addAll(profile.popReadyAssemblyRegions(args.assemblyRegionPadding,
                            args.minAssemblyRegionSize, args.maxAssemblyRegionSize, true));
                }
                next = pending.poll();
            }
            if (next != null) {
                fill(next);
            }
            return next;
        }

        /** Gives the region the stream's reads overlapping its padded span; keeps those that may reach later regions. */
        private void fill(final AssemblyRegion region) {
            final SimpleInterval ps = region.getPaddedSpan();
            while (true) {
                if (peeked == null) {
                    if (!reads.hasNext()) {
                        break;
                    }
                    peeked = reads.next();
                }
                if (IntervalUtils.isAfter(peeked, ps, header.getSequenceDictionary())) {
                    break;
                }
                window.add(peeked);
                peeked = null;
            }
            final List<GATKRead> keep = new ArrayList<>(window.size());
            for (final GATKRead r : window) {
                if (ps.overlaps(r)) {
                    region.add(r);
                }
                if (r.getEnd() >= ps.getStart()) {
                    keep.add(r);
                }
            }
            maxWindow.accumulate(window.size());
            maxRegionReads.accumulate(region.getReads().size());
            window.clear();
            window.addAll(keep);
        }

        @Override
        public boolean hasNext() {
            return ready != null;
        }

        @Override
        public AssemblyRegion next() {
            if (ready == null) {
                throw new NoSuchElementException();
            }
            final AssemblyRegion r = ready;
            ready = loadNext();
            return r;
        }
    }
}
