package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeAssignmentMethod;
import org.broadinstitute.hellbender.utils.genotyper.GenotypePriorCalculator;

/**
 * scantk combine --panel-sample (2026-12-29): another donor's samples are only counted. In a joint genotyping
 * call that holds both run samples and panel samples, the call (its QUAL and which alleles survive) comes from the
 * run samples alone, as if the panel samples were absent; the panel samples are then genotyped at the surviving
 * alleles (their likelihoods subset, genotypes from their PLs). A call with only panel samples is unchanged.
 */
public final class ScantkPanel {
    /** Set once at startup by scantk combine. */
    public static volatile Set<String> SAMPLES = Collections.emptySet();

    public static void set(final List<String> names) { SAMPLES = Collections.unmodifiableSet(new HashSet<>(names)); }

    public interface Caller { VariantContext call(VariantContext vc); }

    /** The engine's calculateGenotypes, with the run samples alone deciding the call. */
    public static VariantContext call(final VariantContext merged, final GenotypesContext genotypes,
                                      final GenotypePriorCalculator gpc, final Caller caller) {
        final Set<String> panel = SAMPLES;
        if (panel.isEmpty()) {
            return caller.call(new VariantContextBuilder(merged).genotypes(genotypes).make());
        }
        final GenotypesContext run = GenotypesContext.create();
        final GenotypesContext pan = GenotypesContext.create();
        for (final Genotype g : genotypes) {
            (panel.contains(g.getSampleName()) ? pan : run).add(g);
        }
        if (pan.isEmpty() || run.isEmpty()) {
            return caller.call(new VariantContextBuilder(merged).genotypes(genotypes).make());
        }
        final VariantContext runCall = caller.call(new VariantContextBuilder(merged).genotypes(run).make());
        if (runCall == null) {
            return null;
        }
        final GenotypesContext panSub = AlleleSubsettingUtils.subsetAlleles(pan, 2, merged.getAlleles(), runCall.getAlleles(),
                gpc, GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN);
        final GenotypesContext all = GenotypesContext.create(genotypes.size());
        final GenotypesContext rc = runCall.getGenotypes();
        for (final Genotype g : genotypes) {   // the engine's sample order
            final String s = g.getSampleName();
            all.add(panel.contains(s) ? panSub.get(s) : rc.get(s));
        }
        return new VariantContextBuilder(runCall).genotypes(all).make();
    }

    private ScantkPanel() { }
}
