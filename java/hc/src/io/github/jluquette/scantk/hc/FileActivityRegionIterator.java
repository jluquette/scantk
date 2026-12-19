package io.github.jluquette.scantk.hc;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;
import java.util.Queue;
import java.util.Set;
import java.util.TreeMap;

import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkActivityAccess;
import org.broadinstitute.hellbender.utils.IntervalUtils;
import org.broadinstitute.hellbender.utils.MathUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfile;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;
import org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile;
import org.broadinstitute.hellbender.utils.locusiterator.AlignmentStateMachine;
import org.broadinstitute.hellbender.utils.pileup.PileupElement;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

/**
 * Experiment E2: GATK's AssemblyRegionIterator with activity taken from
 * single-sample activity files instead of pileups.
 *
 * Same regions and the same reads in each region, in the same order, and the
 * same reads pulled from the (downsampled) read stream by the time each
 * region is returned; the last matters because the downsampler and the QD
 * annotation share GATK's random generator.
 *
 * How AssemblyRegionIterator behaves, and what this class does instead:
 *  - It calls isActive at every position of the intervals, with an empty
 *    pileup where nothing is covered. Here: each sample's part comes from
 *    its activity file (present where its pileup is non-empty), except where
 *    OverflowTracker marks the sample stale; there the sample's pileup is
 *    rebuilt from the downsampled reads with AlignmentStateMachine, read by
 *    read as LocusIteratorByState does, and its part computed from it.
 *  - Its LocusIteratorByState, wrapped in IntervalAlignmentContextIterator,
 *    has loaded the first covered position at or after the next interval
 *    position, which means every read starting at or before that position
 *    has been pulled, plus one more (PeekableIterator's look-ahead). Here:
 *    the same pulls, with covered positions found from the files.
 *  - Regions: the same BandPassActivityProfile calls, the same pending and
 *    ready logic, and reads given to regions from the same cache.
 */
final class FileActivityRegionIterator implements Iterator<AssemblyRegion> {

    private final Iterator<GATKRead> reads;          // downsampled stream
    private final OverflowTracker overflow;
    private final SAMFileHeader header;
    private final ReferenceDataSource reference;
    private final AssemblyRegionArgumentCollection args;
    private final ReferenceConfidenceModel referenceConfidenceModel;
    private final HaplotypeCallerArgumentCollection hcArgs;
    private final ActivityCombiner combiner;
    private final Map<String, ActivityFile.CompactReader> files;   // sorted sample order
    private final String contig;
    private final int contigIndex;
    private final ActivityProfile activityProfile;

    private final List<SimpleInterval> loci;          // the shard's intervals, one contig
    private int intervalIndex;
    private int position;                              // next interval position to process; -1 when done

    private final Queue<AssemblyRegion> pendingRegions = new ArrayDeque<>();
    private AssemblyRegion readyRegion;
    private List<GATKRead> previousRegionReads;
    private final Queue<GATKRead> readCache = new ArrayDeque<>();
    private final Map<String, ArrayDeque<GATKRead>> recentBySample = new TreeMap<>();
    private GATKRead lastPulled;
    private boolean exhausted;

    // statistics
    long positions;
    long samplePositions;
    long fromFile;
    long rebuilt;

    FileActivityRegionIterator(final Iterator<GATKRead> downsampledReads, final OverflowTracker overflow,
                               final List<SimpleInterval> intervals, final SAMFileHeader header,
                               final ReferenceDataSource reference, final AssemblyRegionArgumentCollection args,
                               final org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine engine,
                               final Map<String, ActivityFile.CompactReader> files) {
        this.reads = downsampledReads;
        this.overflow = overflow;
        this.header = header;
        this.reference = reference;
        this.args = args;
        this.referenceConfidenceModel = ScantkActivityAccess.referenceConfidenceModel(engine);
        this.hcArgs = ScantkActivityAccess.hcArgs(engine);
        this.loci = intervals;
        this.contig = intervals.get(0).getContig();
        this.contigIndex = header.getSequenceIndex(contig);
        this.combiner = new ActivityCombiner(engine, intervals.get(0));
        this.files = new TreeMap<>(files);
        for (final String s : ReadUtils.getSamplesFromHeader(header)) {
            if (!files.containsKey(s)) {
                throw new IllegalArgumentException("no activity file for sample " + s);
            }
            recentBySample.put(s, new ArrayDeque<>());
        }
        args.validate();
        this.activityProfile = new BandPassActivityProfile(args.maxProbPropagationDistance, args.activeProbThreshold,
                BandPassActivityProfile.MAX_FILTER_SIZE, BandPassActivityProfile.DEFAULT_SIGMA, header);

        intervalIndex = 0;
        position = loci.get(0).getStart();
        // PeekableIterator pulls one read when LIBS is built; IntervalAlignmentContextIterator's
        // constructor then loads the first covered position at or after the first interval position.
        pullOne();
        loadContextAtOrAfter(position);
        readyRegion = loadNextAssemblyRegion();
    }

    // ---- read pulls ----------------------------------------------------------------------

    private void pullOne() {
        if (!exhausted && reads.hasNext()) {
            final GATKRead r = reads.next();
            readCache.add(r);
            recentBySample.get(ReadUtils.getSampleName(r, header)).add(r);
            lastPulled = r;
        } else {
            exhausted = true;
        }
    }

    /** Pulls every read starting at or before pos, plus the next one (LIBS's look-ahead). */
    private void pullThrough(final int pos) {
        while (!exhausted && (lastPulled == null || lastPulled.getStart() <= pos)) {
            pullOne();
        }
    }

    private void pullAll() {
        while (!exhausted) {
            pullOne();
        }
    }

    /** As LIBS loading its next context: the first covered position >= pos, pulling reads up to it. */
    private void loadContextAtOrAfter(final int pos) {
        int q = pos;
        while (true) {
            int candidate = -1;
            for (final ActivityFile.CompactReader f : files.values()) {
                final int n = f.nextAtOrAfter(contigIndex, q);
                if (n >= 0 && (candidate < 0 || n < candidate)) {
                    candidate = n;
                }
            }
            if (candidate < 0) {
                pullAll();          // LIBS runs through the remaining reads looking for a context
                return;
            }
            pullThrough(candidate);
            if (isCovered(candidate)) {
                return;
            }
            q = candidate + 1;
        }
    }

    private boolean isCovered(final int pos) {
        for (final Map.Entry<String, ActivityFile.CompactReader> e : files.entrySet()) {
            if (e.getValue().at(contigIndex, pos) == null) {
                continue;
            }
            if (!overflow.isStale(e.getKey(), pos) || !rebuildPileup(e.getKey(), pos).isEmpty()) {
                return true;
            }
        }
        return false;
    }

    // ---- activity ------------------------------------------------------------------------

    private ActivityProfileState activityAt(final int pos) {
        positions++;
        final SimpleInterval where = new SimpleInterval(contig, pos, pos);
        final TreeMap<String, ActivityCombiner.Part> parts = new TreeMap<>();
        byte refBase = 0;
        boolean haveRef = false;
        for (final Map.Entry<String, ActivityFile.CompactReader> e : files.entrySet()) {
            final String sample = e.getKey();
            final ActivityCombiner.Part filePart = e.getValue().at(contigIndex, pos);
            if (filePart == null) {
                continue;     // no coverage in the single-sample run; downsampling cannot add any
            }
            samplePositions++;
            if (!overflow.isStale(sample, pos)) {
                fromFile++;
                parts.put(sample, filePart);
                continue;
            }
            rebuilt++;
            final List<PileupElement> elements = rebuildPileup(sample, pos);
            if (elements.isEmpty()) {
                continue;
            }
            if (!haveRef) {
                refBase = new ReferenceContext(reference, where).getBase();
                haveRef = true;
            }
            final RecordingAverage softClips = new RecordingAverage();
            final double[] gl = ScantkActivityAccess.genotypeLikelihoods(
                    referenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(combiner.ploidy(),
                            new ReadPileup(where, elements), refBase, hcArgs.minBaseQualityScore, softClips,
                            false, hcArgs.activeRegionAltMultiplier));
            parts.put(sample, new ActivityCombiner.Part(
                    htsjdk.variant.variantcontext.GenotypeLikelihoods.fromLog10Likelihoods(gl).getAsPLs(),
                    softClips.observations()));
        }
        return combiner.combine(where, parts);
    }

    /** sample's pileup elements at pos from the downsampled reads, as LocusIteratorByState builds them. */
    private List<PileupElement> rebuildPileup(final String sample, final int pos) {
        final ArrayDeque<GATKRead> recent = recentBySample.get(sample);
        final List<PileupElement> elements = new ArrayList<>();
        for (final GATKRead r : recent) {
            if (r.getStart() > pos) {
                break;
            }
            if (r.getEnd() < pos) {
                continue;
            }
            final AlignmentStateMachine state = new AlignmentStateMachine(r);
            CigarOperator op = state.stepForwardOnGenome();
            while (op != null && state.getGenomePosition() < pos) {
                op = state.stepForwardOnGenome();
            }
            if (op == null || state.getGenomePosition() != pos || op == CigarOperator.N) {
                continue;
            }
            if (ReadUtils.isBaseInsideAdaptor(r, pos)) {
                continue;
            }
            elements.add(state.makePileupElement());
        }
        return elements;
    }

    private void forgetReadsBefore(final int pos) {
        for (final ArrayDeque<GATKRead> recent : recentBySample.values()) {
            // reads are in start order, not end order: drop from the front while finished
            while (!recent.isEmpty() && recent.peekFirst().getEnd() < pos) {
                recent.pollFirst();
            }
        }
    }

    /** A RunningAverage that keeps what was added, in order. */
    private static final class RecordingAverage extends MathUtils.RunningAverage {
        private int[] obs = new int[0];

        @Override
        public void add(final double o) {
            super.add(o);
            obs = java.util.Arrays.copyOf(obs, obs.length + 1);
            obs[obs.length - 1] = (int) o;
        }

        int[] observations() {
            return obs;
        }
    }

    // ---- regions (AssemblyRegionIterator's logic) -----------------------------------------

    @Override
    public boolean hasNext() {
        return readyRegion != null;
    }

    @Override
    public AssemblyRegion next() {
        if (!hasNext()) {
            throw new NoSuchElementException();
        }
        final AssemblyRegion toReturn = readyRegion;
        previousRegionReads = toReturn.getReads();
        readyRegion = loadNextAssemblyRegion();
        return toReturn;
    }

    /** Moves to the next interval position (as IntervalAlignmentContextIterator.next()); false at the end. */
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

    private AssemblyRegion loadNextAssemblyRegion() {
        AssemblyRegion nextRegion = null;
        while (position >= 0 && nextRegion == null) {
            final int p = position;
            forgetReadsBefore(p);
            // p's activity first: the look-ahead below moves the file readers past p.
            final ActivityProfileState state = activityAt(p);
            // locusIterator.next() for p: LIBS then loads the next context at or after p + 1.
            if (advancePosition()) {
                loadContextAtOrAfter(position);
            }
            final SimpleInterval here = new SimpleInterval(contig, p, p);
            if (!activityProfile.isEmpty()) {
                final boolean forceConversion = p != activityProfile.getEnd() + 1;
                pendingRegions.addAll(activityProfile.popReadyAssemblyRegions(args.assemblyRegionPadding,
                        args.minAssemblyRegionSize, args.maxAssemblyRegionSize, forceConversion));
            }
            activityProfile.add(state);
            if (!pendingRegions.isEmpty() && IntervalUtils.isAfter(here, pendingRegions.peek().getPaddedSpan(),
                    header.getSequenceDictionary())) {
                nextRegion = pendingRegions.poll();
            }
        }
        if (position < 0) {
            pullAll();      // while (libs.hasNext()) libs.next()
            if (!activityProfile.isEmpty()) {
                pendingRegions.addAll(activityProfile.popReadyAssemblyRegions(args.assemblyRegionPadding,
                        args.minAssemblyRegionSize, args.maxAssemblyRegionSize, true));
            }
            if (!pendingRegions.isEmpty() && nextRegion == null) {
                nextRegion = pendingRegions.poll();
            }
        }
        if (nextRegion != null) {
            fillWithReads(nextRegion);
        }
        return nextRegion;
    }

    private void fillWithReads(final AssemblyRegion region) {
        if (previousRegionReads != null) {
            for (final GATKRead r : previousRegionReads) {
                if (region.getPaddedSpan().overlaps(r)) {
                    region.add(r);
                }
            }
        }
        while (!readCache.isEmpty()) {
            final GATKRead r = readCache.peek();
            if (IntervalUtils.isAfter(r, region.getPaddedSpan(), header.getSequenceDictionary())) {
                break;
            }
            readCache.poll();
            if (region.getPaddedSpan().overlaps(r)) {
                region.add(r);
            }
        }
    }

    String summary() {
        long records = 0;
        for (final ActivityFile.CompactReader f : files.values()) {
            records += f.records();
        }
        return String.format("positions %d, sample-positions %d, from files %d, rebuilt %d"
                        + " (overflow starts %d, stale spans %d), file records read %d",
                positions, samplePositions, fromFile, rebuilt, overflow.overflowStarts(), overflow.staleSpans(),
                records);
    }

    void close() {
        files.values().forEach(ActivityFile.CompactReader::close);
    }
}
