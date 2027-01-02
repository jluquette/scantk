package io.github.jluquette.scantk.hc;

import htsjdk.variant.variantcontext.VariantContext;
import org.broadinstitute.hellbender.engine.AlignmentContext;
import org.broadinstitute.hellbender.engine.AssemblyRegionEvaluator;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.FeatureInput;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;

/**
 * Piece C (docs/notes/rust-hc.md): GATK's isActive, compared at every position with Rust's (RustReads).
 * Positions with a forced allele (GATK returns 1 there before looking at reads) are not compared.
 * The probability must be equal, or within 1e-12 relative (Rust's pow/log10 against Java's); the soft-clip type
 * and value must be equal. Any other difference stops the run.
 */
final class RustActivityCheck implements AssemblyRegionEvaluator {
    private final AssemblyRegionEvaluator inner;
    private final RustReads rr;
    private final int k;
    private final FeatureInput<VariantContext> forced;
    private final boolean forceCallFiltered;

    RustActivityCheck(final AssemblyRegionEvaluator inner, final RustReads rr, final int k,
                      final FeatureInput<VariantContext> forced, final boolean forceCallFiltered) {
        this.inner = inner;
        this.rr = rr;
        this.k = k;
        this.forced = forced;
        this.forceCallFiltered = forceCallFiltered;
    }

    @Override
    public ActivityProfileState isActive(final AlignmentContext context, final ReferenceContext ref, final FeatureContext features) {
        final ActivityProfileState s = inner.isActive(context, ref, features);
        final int pos = ref.getInterval().getStart();
        final double[] r = rr.activity(k, pos, ref.getBase());
        if (forced != null && features.getValues(forced, ref).stream().anyMatch(vc -> forceCallFiltered || vc.isNotFiltered())) {
            RustReads.ACT_FORCED.incrementAndGet();
            return s;
        }
        RustReads.ACT_N.incrementAndGet();
        final double p = s.isActiveProb();
        final boolean hq = s.getResultState() == ActivityProfileState.Type.HIGH_QUALITY_SOFT_CLIPS;
        final boolean typeOk = hq == (r[1] == 1.0) && (!hq || s.getResultValue().doubleValue() == r[2]);
        if (p == r[0] && typeOk) {
            RustReads.ACT_EXACT.incrementAndGet();
        } else if (typeOk && Math.abs(p - r[0]) <= 1e-12 * Math.max(Math.abs(p), Math.abs(r[0]))) {
            RustReads.ACT_ULP.incrementAndGet();
        } else {
            final StringBuilder pile = new StringBuilder();
            if (context != null) {
                for (final org.broadinstitute.hellbender.utils.pileup.PileupElement e : context.getBasePileup()) {
                    pile.append("\n  ").append(e.getRead().getName()).append(' ').append(e.getRead().getCigar()).append(" off ")
                            .append(e.getOffset()).append(" base ").append((char) e.getBase()).append(" q ").append(e.getQual())
                            .append(" del ").append(e.isDeletion()).append(" clip ").append(e.isNextToSoftClip())
                            .append(" ins ").append(e.isBeforeInsertion()).append('/').append(e.isAfterInsertion())
                            .append(" len ").append(e.getRead().getLength());
                }
            }
            throw new IllegalStateException("scantk.rustReads activity check at " + ref.getInterval().getContig() + ":" + pos
                    + " (branch " + k + "): GATK prob " + p + " type " + s.getResultState() + " value " + s.getResultValue()
                    + "; Rust prob " + r[0] + " type " + (r[1] == 1.0 ? "HIGH_QUALITY_SOFT_CLIPS" : "NONE") + " value " + r[2]
                    + "; pileup size " + (context == null ? 0 : context.getBasePileup().size()) + pile);
        }
        return s;
    }
}
