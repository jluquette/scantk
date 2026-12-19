package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.lang.reflect.Field;
import java.lang.reflect.Method;

import htsjdk.samtools.util.Locatable;
import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.hellbender.tools.walkers.genotyper.MinimalGenotypingEngine;

/**
 * Access to the parts of HaplotypeCallerEngine.isActive() that scantk's
 * activity experiment (E1) recomputes outside the engine: the reference
 * confidence model, the arguments, the activity genotyper and the fake
 * alleles. Protected members are read directly (this class is in the
 * engine's package); private ones by reflection.
 */
public final class ScantkActivityAccess {

    private ScantkActivityAccess() { }

    public static ReferenceConfidenceModel referenceConfidenceModel(final HaplotypeCallerEngine e) {
        return e.referenceConfidenceModel;
    }

    public static HaplotypeCallerArgumentCollection hcArgs(final HaplotypeCallerEngine e) {
        return e.hcArgs;
    }

    public static org.broadinstitute.hellbender.utils.genotyper.SampleList samples(final HaplotypeCallerEngine e) {
        return e.samplesList;
    }

    /** The log10 genotype likelihoods of a reference-versus-any result (package-private field). */
    public static double[] genotypeLikelihoods(final ReferenceConfidenceResult r) {
        return ((RefVsAnyResult) r).genotypeLikelihoods;
    }

    public static MinimalGenotypingEngine localActiveGenotyper(final HaplotypeCallerEngine e, final Locatable where) {
        try {
            final Method m = HaplotypeCallerEngine.class.getDeclaredMethod("getLocalActiveGenotyper", Locatable.class);
            m.setAccessible(true);
            return (MinimalGenotypingEngine) m.invoke(e, where);
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("cannot reach HaplotypeCallerEngine.getLocalActiveGenotyper", ex);
        }
    }

    public static Allele fakeRefAllele() {
        return staticField("FAKE_REF_ALLELE");
    }

    public static Allele fakeAltAllele() {
        return staticField("FAKE_ALT_ALLELE");
    }

    public static double averageHqSoftclipsThreshold() {
        final Double d = staticField("AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD");
        return d;
    }

    @SuppressWarnings("unchecked")
    private static <T> T staticField(final String name) {
        try {
            final Field f = HaplotypeCallerEngine.class.getDeclaredField(name);
            f.setAccessible(true);
            return (T) f.get(null);
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("cannot reach HaplotypeCallerEngine." + name, ex);
        }
    }
}
