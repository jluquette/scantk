package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.pileup.PileupElement;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * scantk --count-pairs-once (off by default): AD and DP count the two mates of a read pair once.
 *
 * GATK counts reads: where the mates of a pair overlap, both count in AD and DP (classic SCAN2 does
 * the same). With this on, reads are grouped by name and each pair counts at most once:
 *  - variant records: each read's best allele (DepthPerAlleleBySample's rule). Both mates informative
 *    for the same allele, or one informative: one count. Informative for different alleles: the mate
 *    with the higher confidence (likelihood margin) counts; on a tie neither. DP: one per name.
 *  - reference records (GVCF, through ScantkLowMq): the reference model's pileup, where a pair's two
 *    bases become one: the same base keeps the higher base quality; different bases keep the higher
 *    base quality, and neither on a tie.
 * The engine's AD and DP are corrected by the difference between counting every read and counting
 * once, both computed here from the engine's own reads, so the engine's other choices stand. Calling,
 * genotypes and likelihoods are unchanged. AD_MMQn/DP_MMQn (ScantkLowMq) also count a pair once, across
 * the two mapping-quality sets.
 */
public final class ScantkPairs {
    /** Set once at startup by scantk hc / combine --count-pairs-once. */
    public static volatile boolean ON = false;

    /** Totals since start, for the log (summed over engines; thread-safe). */
    public static final java.util.concurrent.atomic.LongAdder calls = new java.util.concurrent.atomic.LongAdder(),
            callMismatch = new java.util.concurrent.atomic.LongAdder(), refRecords = new java.util.concurrent.atomic.LongAdder(),
            refMismatch = new java.util.concurrent.atomic.LongAdder(), collapsed = new java.util.concurrent.atomic.LongAdder();

    public static String summary() {
        return calls + " variant records (" + callMismatch + " where every-read AD differed from the engine's), "
                + refRecords + " reference records (" + refMismatch + " differed), " + collapsed + " pair counts removed";
    }

    /** One read's best allele. */
    static final class Fr {
        final String name;
        final Allele allele;
        final boolean informative;
        final double confidence;

        Fr(final String name, final Allele allele, final boolean informative, final double confidence) {
            this.name = name;
            this.allele = allele;
            this.informative = informative;
            this.confidence = confidence;
        }
    }

    private ScantkPairs() {
    }

    static List<Fr> best(final AlleleLikelihoods<GATKRead, Allele> lk, final String sample) {
        final List<Fr> out = new ArrayList<>();
        for (final AlleleLikelihoods<GATKRead, Allele>.BestAllele ba : lk.bestAllelesBreakingTies(sample)) {
            out.add(new Fr(ba.evidence.getName(), ba.allele, ba.isInformative(), ba.confidence));
        }
        return out;
    }

    /** Counts per allele of alleles; dedup: one per name. Returns counts; out[alleles.size()] = names (DP). */
    static int[] count(final List<Fr> fr, final List<Allele> alleles, final boolean dedup) {
        final int n = alleles.size();
        final int[] c = new int[n + 1];
        final Map<Allele, Integer> ix = new HashMap<>();
        for (int i = 0; i < n; i++) {
            ix.put(alleles.get(i), i);
        }
        if (!dedup) {
            for (final Fr f : fr) {
                c[n]++;
                final Integer i = ix.get(f.allele);
                if (f.informative && i != null) {
                    c[i]++;
                }
            }
            return c;
        }
        final Map<String, List<Fr>> byName = new HashMap<>();
        for (final Fr f : fr) {
            byName.computeIfAbsent(f.name, k -> new ArrayList<>(2)).add(f);
        }
        for (final List<Fr> g : byName.values()) {
            c[n]++;
            final Fr kept = keep(g);
            if (kept != null) {
                final Integer i = ix.get(kept.allele);
                if (i != null) {
                    c[i]++;
                }
            }
        }
        return c;
    }

    /** The informative read a pair (or single read) counts as, or null. */
    private static Fr keep(final List<Fr> g) {
        Fr best = null;
        boolean tie = false;
        for (final Fr f : g) {
            if (!f.informative) {
                continue;
            }
            if (best == null) {
                best = f;
            } else if (f.allele.equals(best.allele)) {
                if (f.confidence > best.confidence) {
                    best = f;
                }
            } else if (f.confidence > best.confidence) {
                best = f;
                tie = false;
            } else if (f.confidence == best.confidence) {
                tie = true;
            }
        }
        return tie ? null : best;
    }

    /**
     * Variant record (HaplotypeCallerGenotypingEngine, after annotation): AD and DP one per pair.
     * lk: the likelihoods the annotation used (DepthPerAlleleBySample's input).
     */
    static VariantContext annotateCall(final ScantkEngineContext ctx, final VariantContext annotatedCall, final VariantContext call,
                                       final AlleleLikelihoods<GATKRead, Allele> lk) {
        if (!ON) {
            return annotatedCall;
        }
        // the call's alleles, as the likelihoods have them (the annotated call's may be trimmed; same order)
        final List<Allele> alleles = call.getAlleles();
        if (alleles.size() != annotatedCall.getNAlleles()) {
            callMismatch.increment();
            return annotatedCall;
        }
        // DepthPerAlleleBySample: best alleles among the call's alleles (the likelihoods marginalized to them)
        final Map<Allele, List<Allele>> subset = new java.util.LinkedHashMap<>();
        for (final Allele al : alleles) {
            if (lk.indexOfAllele(al) < 0) {
                callMismatch.increment();
                return annotatedCall;
            }
            subset.put(al, Collections.singletonList(al));
        }
        final AlleleLikelihoods<GATKRead, Allele> sub = lk.marginalize(subset);
        final Map<String, List<Fr>> high = new HashMap<>();
        if (ctx != null) {
            ctx.pairsHigh = high;
        }
        final GenotypesContext gs = GenotypesContext.create(annotatedCall.getNSamples());
        boolean changed = false;
        for (final Genotype g : annotatedCall.getGenotypes()) {
            if (sub.indexOfSample(g.getSampleName()) < 0 || !g.hasAD() || g.getAD().length != alleles.size()) {
                gs.add(g);
                continue;
            }
            final List<Fr> fr = best(sub, g.getSampleName());
            high.put(g.getSampleName(), fr);
            final int[] a = count(fr, alleles, false);
            final int[] b = count(fr, alleles, true);
            final int[] ad = g.getAD();
            if (!Arrays.equals(Arrays.copyOf(a, alleles.size()), ad)) {
                callMismatch.increment();
            }
            final int[] nad = new int[ad.length];
            int removed = 0;
            for (int i = 0; i < ad.length; i++) {
                nad[i] = Math.max(0, ad[i] - (a[i] - b[i]));
                removed += a[i] - b[i];
            }
            collapsed.add(removed);
            final GenotypeBuilder gb = new GenotypeBuilder(g).AD(nad);
            if (g.hasDP()) {
                gb.DP(Math.max(0, g.getDP() - (a[alleles.size()] - b[alleles.size()])));
            }
            gs.add(gb.make());
            changed = true;
        }
        calls.increment();
        return changed ? new VariantContextBuilder(annotatedCall).genotypes(gs).make() : annotatedCall;
    }

    /** The current variant record's best alleles of a sample's reads (from annotateCall), or empty. */
    static List<Fr> high(final ScantkEngineContext ctx, final String sample) {
        final Map<String, List<Fr>> m = ctx == null ? null : ctx.pairsHigh;
        final List<Fr> l = m == null ? null : m.get(sample);
        return l == null ? Collections.emptyList() : l;
    }

    /** A pileup with each pair's two elements made one (see the class comment). */
    static ReadPileup oncePerPair(final ReadPileup p) {
        final Map<String, PileupElement> first = new HashMap<>();
        final Set<PileupElement> drop = Collections.newSetFromMap(new IdentityHashMap<>());
        for (final PileupElement e : p) {
            final String name = e.getRead().getName();
            final PileupElement o = first.putIfAbsent(name, e);
            if (o == null) {
                continue;
            }
            final boolean same = e.isDeletion() == o.isDeletion() && (e.isDeletion() || e.getBase() == o.getBase());
            final int qe = e.isDeletion() ? 0 : e.getQual(), qo = o.isDeletion() ? 0 : o.getQual();
            if (qe > qo) {
                drop.add(o);
            } else if (qe < qo || same) {
                drop.add(e);
            } else {
                drop.add(e);
                drop.add(o);
            }
        }
        return drop.isEmpty() ? p : p.makeFilteredPileup(e -> !drop.contains(e));
    }

    /** Names that appear more than once in a pileup. */
    static int pairs(final ReadPileup p) {
        final Map<String, Integer> n = new HashMap<>();
        int k = 0;
        for (final PileupElement e : p) {
            if (n.merge(e.getRead().getName(), 1, Integer::sum) == 2) {
                k++;
            }
        }
        return k;
    }
}
