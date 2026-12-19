package io.github.jluquette.scantk.hc;

import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.GenotypeLikelihoods;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.engine.AlignmentContext;
import org.broadinstitute.hellbender.engine.AssemblyRegionEvaluator;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.tools.walkers.genotyper.MinimalGenotypingEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkActivityAccess;
import org.broadinstitute.hellbender.utils.MathUtils;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;
import org.broadinstitute.hellbender.utils.genotyper.SampleList;
import org.broadinstitute.hellbender.utils.pileup.PileupElement;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

/**
 * Experiment E1: HaplotypeCallerEngine.isActive() rebuilt from per-sample
 * parts, so that the per-sample parts can be computed by single-sample runs
 * and combined by a joint run.
 *
 * isActive() computes, for each sample, reference-versus-any likelihoods from
 * that sample's pileup alone, and soft-clip observations; it then combines
 * the samples with the activity genotyper. This class does the same steps
 * with GATK's own objects, in GATK's order, and can:
 *  - dump: write each sample's parts to an ActivityFile;
 *  - replay: take each sample's parts from single-sample ActivityFiles
 *    instead of the pileup, wherever the joint pileup of that sample is the
 *    one the file was made from (same depth and pileup hash); elsewhere
 *    (for example where joint downsampling dropped reads) compute them from
 *    the pileup;
 *  - verify: also call the engine's own isActive() and count differences.
 *
 * Statistics are logged at the end of the run.
 */
final class ActivityEvaluator implements AssemblyRegionEvaluator {

    private static final Logger logger = LogManager.getLogger(ActivityEvaluator.class);

    private final HaplotypeCallerEngine engine;
    private final ReferenceConfidenceModel referenceConfidenceModel;
    private final HaplotypeCallerArgumentCollection hcArgs;
    private final SampleList samples;
    private final SAMFileHeader header;
    private final Allele fakeRef = ScantkActivityAccess.fakeRefAllele();
    private final Allele fakeAlt = ScantkActivityAccess.fakeAltAllele();
    private final double hqSoftClipThreshold = ScantkActivityAccess.averageHqSoftclipsThreshold();
    private final String label;

    private final ActivityFile.Writer dump;
    private final Map<String, ActivityFile.Reader> replay;
    private final boolean verify;

    private long loci;
    private long samplePositions;
    private long replayed;
    private long replayGlDiffers;
    private long replayPlDiffers;
    private long fallbackMissing;
    private long fallbackChanged;
    private long verifyDiffers;

    ActivityEvaluator(final HaplotypeCallerEngine engine, final SAMFileHeader header, final String label,
                      final String dumpPrefix, final List<String> replayFiles, final boolean verify) {
        this.engine = engine;
        this.referenceConfidenceModel = ScantkActivityAccess.referenceConfidenceModel(engine);
        this.hcArgs = ScantkActivityAccess.hcArgs(engine);
        this.samples = ScantkActivityAccess.samples(engine);
        this.header = header;
        this.label = label;
        this.verify = verify;
        if (hcArgs.alleles != null || hcArgs.pileupDetectionArgs.usePileupDetection) {
            throw new UserException("activity dump/replay does not support --alleles or pileup detection");
        }
        if (dumpPrefix != null) {
            if (samples.numberOfSamples() != 1) {
                throw new UserException("--activity-dump needs a single-sample run");
            }
            dump = new ActivityFile.Writer(dumpPrefix, samples.getSample(0));
        } else {
            dump = null;
        }
        if (replayFiles != null && !replayFiles.isEmpty()) {
            replay = new HashMap<>();
            for (final String f : replayFiles) {
                final ActivityFile.Reader r = new ActivityFile.Reader(f);
                if (replay.put(r.sample, r) != null) {
                    throw new UserException("two activity files for sample " + r.sample);
                }
            }
        } else {
            replay = null;
        }
    }

    @Override
    public ActivityProfileState isActive(final AlignmentContext context, final ReferenceContext ref,
                                         final FeatureContext features) {
        final AlignmentContext fast = new AlignmentContext(context.getLocation(),
                new SampleSplitPileup(context.getBasePileup()), context.hasPileupBeenDownsampled());
        if (context.getBasePileup().isEmpty()) {
            return engine.isActive(fast, ref, features);
        }
        loci++;
        final MinimalGenotypingEngine genotyper = ScantkActivityAccess.localActiveGenotyper(engine, ref);
        final int ploidy = genotyper.getConfiguration().genotypeArgs.samplePloidy;
        final List<Allele> noCall = GATKVariantContextUtils.noCallAlleles(ploidy);
        final int contig = header.getSequenceIndex(context.getContig());
        final int pos = context.getLocation().getStart();

        // As isActive(): the shortcut for one sample, the split otherwise.
        final Map<String, AlignmentContext> split = samples.numberOfSamples() == 1
                ? fast.splitContextBySampleName(samples.getSample(0), header)
                : fast.splitContextBySampleName(header);

        final GenotypesContext genotypes = GenotypesContext.create(split.keySet().size());
        final MathUtils.RunningAverage averageHQSoftClips = new MathUtils.RunningAverage();
        for (final Map.Entry<String, AlignmentContext> sample : split.entrySet()) {
            samplePositions++;
            final ReadPileup pileup = sample.getValue().getBasePileup();
            final ActivityFile.Record mine = perSample(pileup, ploidy, ref.getBase(), contig, pos);
            ActivityFile.Record use = mine;
            if (replay != null) {
                final ActivityFile.Reader r = replay.get(sample.getKey());
                final ActivityFile.Record stored = r == null ? null : r.lookup(contig, pos);
                if (stored == null) {
                    fallbackMissing++;
                } else if (stored.depth != mine.depth || stored.hash != mine.hash) {
                    fallbackChanged++;
                } else {
                    replayed++;
                    if (!Arrays.equals(stored.gl, mine.gl) || !Arrays.equals(stored.softClips, mine.softClips)) {
                        replayGlDiffers++;
                    }
                    if (!Arrays.equals(pls(stored.gl), pls(mine.gl))) {
                        replayPlDiffers++;
                    }
                    use = stored;
                }
            }
            if (dump != null) {
                dump.write(mine, pls(mine.gl));
            }
            for (final int c : use.softClips) {
                averageHQSoftClips.add(c);
            }
            genotypes.add(new GenotypeBuilder(sample.getKey()).alleles(noCall).PL(use.gl).make());
        }

        final double isActiveProb;
        if (genotypes.size() == 1) {
            isActiveProb = genotyper.calculateSingleSampleRefVsAnyActiveStateProfileValue(
                    genotypes.get(0).getLikelihoods().getAsVector());
        } else {
            final VariantContext vcOut = genotyper.calculateGenotypes(new VariantContextBuilder("HCisActive!",
                    context.getContig(), context.getLocation().getStart(), context.getLocation().getEnd(),
                    Arrays.asList(fakeRef, fakeAlt)).genotypes(genotypes).make());
            isActiveProb = vcOut == null ? 0.0 : QualityUtils.qualToProb(vcOut.getPhredScaledQual());
        }
        final ActivityProfileState output = new ActivityProfileState(ref.getInterval(), isActiveProb,
                averageHQSoftClips.mean() > hqSoftClipThreshold
                        ? ActivityProfileState.Type.HIGH_QUALITY_SOFT_CLIPS : ActivityProfileState.Type.NONE,
                averageHQSoftClips.mean());
        final double[] gts = genotypes.get(0).getLikelihoods().getAsVector();
        output.setOriginalActiveProb(gts[MathUtils.maxElementIndex(gts)] - gts[0]);

        if (verify) {
            final ActivityProfileState theirs = engine.isActive(fast, ref, features);
            if (Double.compare(theirs.isActiveProb(), output.isActiveProb()) != 0
                    || theirs.getResultState() != output.getResultState()
                    || Double.compare(theirs.getResultValue().doubleValue(), output.getResultValue().doubleValue()) != 0
                    || Double.compare(theirs.getOriginalActiveProb(), output.getOriginalActiveProb()) != 0) {
                if (verifyDiffers++ < 10) {
                    logger.warn("E1 " + label + ": activity differs from the engine's at " + context.getLocation()
                            + ": " + theirs.isActiveProb() + " vs " + output.isActiveProb());
                }
            }
        }
        return output;
    }

    /** One sample's parts, as isActive() computes them from that sample's pileup. */
    private ActivityFile.Record perSample(final ReadPileup pileup, final int ploidy, final byte refBase,
                                          final int contig, final int pos) {
        final RecordingAverage softClips = new RecordingAverage();
        final double[] gl = ScantkActivityAccess.genotypeLikelihoods(
                referenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase,
                        hcArgs.minBaseQualityScore, softClips, false, hcArgs.activeRegionAltMultiplier));
        final ActivityFile.Record r = new ActivityFile.Record();
        r.contig = contig;
        r.pos = pos;
        r.depth = pileup.size();
        r.hash = hash(pileup);
        System.arraycopy(gl, 0, r.gl, 0, 3);
        r.softClips = softClips.observations();
        return r;
    }

    private static int[] pls(final double[] gl) {
        return GenotypeLikelihoods.fromLog10Likelihoods(gl).getAsPLs();
    }

    /** An order-sensitive hash of what each pileup element contributes. */
    private static long hash(final ReadPileup pileup) {
        long h = 0xcbf29ce484222325L;
        for (final PileupElement e : pileup) {
            h = mix(h, e.getRead().getName().hashCode());
            h = mix(h, e.getRead().isFirstOfPair() ? 1 : 2);
            h = mix(h, e.getRead().getStart());
            h = mix(h, e.getOffset());
            h = mix(h, e.getBase());
            h = mix(h, e.getQual());
            h = mix(h, (e.isDeletion() ? 1 : 0) | (e.isNextToSoftClip() ? 2 : 0)
                    | (e.isBeforeDeletionStart() ? 4 : 0) | (e.isAfterDeletionEnd() ? 8 : 0)
                    | (e.isBeforeInsertion() ? 16 : 0) | (e.isAfterInsertion() ? 32 : 0));
        }
        return h;
    }

    private static long mix(final long h, final long v) {
        long x = (h ^ v) * 0x100000001b3L;
        return x ^ (x >>> 29);
    }

    /** A RunningAverage that also keeps what was added, in order. */
    private static final class RecordingAverage extends MathUtils.RunningAverage {
        private int[] obs = new int[0];

        @Override
        public void add(final double o) {
            super.add(o);
            obs = Arrays.copyOf(obs, obs.length + 1);
            obs[obs.length - 1] = (int) o;
        }

        int[] observations() {
            return obs;
        }
    }

    void finish() {
        if (dump != null) {
            dump.close();
        }
        if (replay != null) {
            replay.values().forEach(ActivityFile.Reader::close);
        }
        logger.info(String.format("E1 %s: loci %d, sample-positions %d, replayed %d (gl differs %d, PL differs %d),"
                        + " computed: no record %d, pileup changed %d; differs from engine %d",
                label, loci, samplePositions, replayed, replayGlDiffers, replayPlDiffers,
                fallbackMissing, fallbackChanged, verifyDiffers));
    }
}
