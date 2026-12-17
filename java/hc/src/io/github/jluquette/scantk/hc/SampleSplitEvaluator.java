package io.github.jluquette.scantk.hc;

import org.broadinstitute.hellbender.engine.AlignmentContext;
import org.broadinstitute.hellbender.engine.AssemblyRegionEvaluator;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;

/**
 * Activity detection through HaplotypeCallerEngine.isActive(), with each
 * locus's pileup rewrapped as a SampleSplitPileup so that the engine's
 * per-sample split makes one pass over the reads instead of one per sample.
 * The engine's computation is otherwise unchanged.
 */
final class SampleSplitEvaluator implements AssemblyRegionEvaluator {

    private final AssemblyRegionEvaluator engine;

    SampleSplitEvaluator(final AssemblyRegionEvaluator engine) {
        this.engine = engine;
    }

    @Override
    public ActivityProfileState isActive(final AlignmentContext context, final ReferenceContext ref,
                                         final FeatureContext features) {
        final AlignmentContext fast = new AlignmentContext(context.getLocation(),
                new SampleSplitPileup(context.getBasePileup()), context.hasPileupBeenDownsampled());
        return engine.isActive(fast, ref, features);
    }
}
