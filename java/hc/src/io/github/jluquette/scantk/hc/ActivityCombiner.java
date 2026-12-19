package io.github.jluquette.scantk.hc;

import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.SortedMap;

import htsjdk.samtools.util.Locatable;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.broadinstitute.hellbender.tools.walkers.genotyper.MinimalGenotypingEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkActivityAccess;
import org.broadinstitute.hellbender.utils.MathUtils;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

/**
 * The cross-sample half of HaplotypeCallerEngine.isActive(): given each
 * present sample's integer PLs and soft-clip observations at one position,
 * the activity state, computed as the engine computes it.
 *
 * Sample order follows GATK's: the pileup lists samples in the header's
 * sorted order; ReadPileup.splitBySample collects them into a HashSet, fills
 * a HashMap by walking that set, and AlignmentContext.splitContextBySampleName
 * keeps the HashMap's order. The genotypes and the soft-clip running average
 * are fed in that order.
 */
final class ActivityCombiner {

    /** One sample's part at one position. */
    static final class Part {
        final int[] pl;
        final int[] softClips;

        Part(final int[] pl, final int[] softClips) {
            this.pl = pl;
            this.softClips = softClips;
        }
    }

    private final MinimalGenotypingEngine genotyper;
    private final List<Allele> noCall;
    private final Allele fakeRef = ScantkActivityAccess.fakeRefAllele();
    private final Allele fakeAlt = ScantkActivityAccess.fakeAltAllele();
    private final double hqSoftClipThreshold = ScantkActivityAccess.averageHqSoftclipsThreshold();

    ActivityCombiner(final HaplotypeCallerEngine engine, final Locatable anywhere) {
        // SCAN2 sets no custom ploidy regions, so one activity genotyper serves every position.
        this.genotyper = ScantkActivityAccess.localActiveGenotyper(engine, anywhere);
        this.noCall = GATKVariantContextUtils.noCallAlleles(ploidy());
    }

    int ploidy() {
        return genotyper.getConfiguration().genotypeArgs.samplePloidy;
    }

    /**
     * The activity state at one position. parts holds the samples present
     * (non-empty pileup), keyed and iterated in the header's sorted order.
     */
    ActivityProfileState combine(final SimpleInterval where, final SortedMap<String, Part> parts) {
        if (parts.isEmpty()) {
            return new ActivityProfileState(where, 0.0);
        }
        // GATK's order: HashSet in pileup (sorted) order, then a HashMap filled from it.
        final Set<String> set = new HashSet<>();
        set.addAll(parts.keySet());
        final Map<String, Part> split = new HashMap<>();
        for (final String s : set) {
            split.put(s, parts.get(s));
        }

        final GenotypesContext genotypes = GenotypesContext.create(split.keySet().size());
        final MathUtils.RunningAverage averageHQSoftClips = new MathUtils.RunningAverage();
        for (final Map.Entry<String, Part> e : split.entrySet()) {
            for (final int c : e.getValue().softClips) {
                averageHQSoftClips.add(c);
            }
            genotypes.add(new GenotypeBuilder(e.getKey()).alleles(noCall).PL(e.getValue().pl).make());
        }

        final double isActiveProb;
        if (genotypes.size() == 1) {
            isActiveProb = genotyper.calculateSingleSampleRefVsAnyActiveStateProfileValue(
                    genotypes.get(0).getLikelihoods().getAsVector());
        } else {
            final VariantContext vcOut = genotyper.calculateGenotypes(new VariantContextBuilder("HCisActive!",
                    where.getContig(), where.getStart(), where.getEnd(),
                    Arrays.asList(fakeRef, fakeAlt)).genotypes(genotypes).make());
            isActiveProb = vcOut == null ? 0.0 : QualityUtils.qualToProb(vcOut.getPhredScaledQual());
        }
        final ActivityProfileState output = new ActivityProfileState(where, isActiveProb,
                averageHQSoftClips.mean() > hqSoftClipThreshold
                        ? ActivityProfileState.Type.HIGH_QUALITY_SOFT_CLIPS : ActivityProfileState.Type.NONE,
                averageHQSoftClips.mean());
        final double[] gts = genotypes.get(0).getLikelihoods().getAsVector();
        output.setOriginalActiveProb(gts[MathUtils.maxElementIndex(gts)] - gts[0]);
        return output;
    }
}
