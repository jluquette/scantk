package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.vcf.VCFFormatHeaderLine;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import htsjdk.variant.vcf.VCFHeaderLineType;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.BiPredicate;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.filters.ReadFilterLibrary;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.IndexedAlleleList;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.locusiterator.LocusIteratorByState;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadCoordinateComparator;

/**
 * scantk: reads below the calling mapping quality, scored but never assembled.
 *
 * The engine calls at a high minimum mapping quality (SCAN2: 60): activity,
 * assembly, genotypes and every standard field come from those reads alone and
 * are unchanged. Around each engine call scantk hands this class the region's
 * reads with mapping quality from a lower threshold (SCAN2: 1) up to the calling
 * one. They go through the engine's own read preparation (finalizeRegion, trimming
 * to the genotyping region, the genotyping read filter) and are scored by the
 * engine's PairHMM against the haplotypes the high-MAPQ reads assembled. Their
 * counts are added to the standard ones:
 *
 *  - variant records: AD_MMQn and DP_MMQn are AD and DP over both read sets,
 *    counted exactly as GATK counts AD and DP (informative reads only);
 *  - reference records (GVCF): the same from the reference-confidence pileup
 *    rules (reference vs non-reference bases, GATK's base-quality cut).
 *
 * As in GATK, reads below --mapping-quality-threshold-for-genotyping (default 20)
 * are not scored, so they count in neither field; --low-mmq-scoring-min changes it.
 */
public final class ScantkLowMq {

    /** What one engine needs; one per engine. */
    public static final class Config {
        final HaplotypeCallerEngine engine;
        final int scoringMin;
        final String adKey;
        final String dpKey;

        /** scoringMin below 0 means the engine's --mapping-quality-threshold-for-genotyping. */
        public Config(final HaplotypeCallerEngine engine, final int lowMmq, final int scoringMin) {
            this.engine = engine;
            this.scoringMin = scoringMin >= 0 ? scoringMin : engine.hcArgs.mappingQualityThreshold;
            this.adKey = adKey(lowMmq);
            this.dpKey = dpKey(lowMmq);
        }

        public int scoringMinimum() {
            return scoringMin;
        }
    }

    public static String adKey(final int lowMmq) {
        return "AD_MMQ" + lowMmq;
    }

    public static String dpKey(final int lowMmq) {
        return "DP_MMQ" + lowMmq;
    }

    public static List<VCFFormatHeaderLine> headerLines(final int lowMmq) {
        return Arrays.asList(
                new VCFFormatHeaderLine(adKey(lowMmq), VCFHeaderLineCount.R, VCFHeaderLineType.Integer,
                        "Allelic depths as AD, also counting reads with mapping quality " + lowMmq
                        + " and up, scored against the haplotypes but not used for assembly or genotypes"),
                new VCFFormatHeaderLine(dpKey(lowMmq), 1, VCFHeaderLineType.Integer,
                        "Depth as DP, also counting reads with mapping quality " + lowMmq
                        + " and up, scored against the haplotypes but not used for assembly or genotypes"));
    }

    /** Totals since start, for the log. */
    /** Totals since start, for the log (summed over engines; thread-safe). */
    public static final LongAdder regions = new LongAdder(), lowReads = new LongAdder(), scoredReads = new LongAdder(),
            scoredRegions = new LongAdder(), annotatedCalls = new LongAdder(), mismatchedCalls = new LongAdder(),
            refRecords = new LongAdder();

    public static String summary() {
        return regions + " regions, " + lowReads + " lower-MAPQ reads handed in, " + scoredReads + " scored in "
                + scoredRegions + " genotyped regions, " + annotatedCalls + " variant records and " + refRecords
                + " reference records annotated, " + mismatchedCalls + " records left without (allele count changed)";
    }

    /** One region's state; lives on the engine's ScantkEngineContext. */
    static final class State {
        final Config cfg;
        final List<GATKRead> raw;
        final SimpleInterval span;
        final SimpleInterval padded;
        final boolean active;
        AssemblyRegion prepared;               // finalized like the engine's region, not yet filtered
        List<Haplotype> scoredFor;
        SimpleInterval scoredSpan;
        AlleleLikelihoods<GATKRead, Haplotype> scored;  // realigned, as the engine's genotyping likelihoods
        // ScantkPairs.ON: the engine's own (calling-MAPQ) reads, for reference records
        List<GATKRead> highRaw;                 // the region's reads before the engine call (copies)
        AssemblyRegion highPrepared;
        List<GATKRead> highGeno;                // the engine's realigned genotyping reads (one sample)
        SimpleInterval highWindow;

        State(final Config cfg, final List<GATKRead> raw, final AssemblyRegion region) {
            this.cfg = cfg;
            this.raw = raw;
            this.span = region.getSpan();
            this.padded = region.getPaddedSpan();
            this.active = region.isActive();
        }

        HaplotypeCallerEngine e() {
            return cfg.engine;
        }

        AssemblyRegion prepared() {
            if (prepared == null) {
                prepared = prepare(raw);
            }
            return prepared;
        }

        AssemblyRegion highPrepared() {
            if (highPrepared == null) {
                highPrepared = prepare(highRaw);
            }
            return highPrepared;
        }

        private AssemblyRegion prepare(final List<GATKRead> reads) {
            final HaplotypeCallerEngine e = e();
            final HaplotypeCallerArgumentCollection a = e.hcArgs;
            final AssemblyRegion out = new AssemblyRegion(span, padded, active, e.readsHeader);
            for (final GATKRead r : reads) {
                if (padded.overlaps(r)) {
                    out.add(r);
                }
            }
            AssemblyBasedCallerUtils.finalizeRegion(out, a.assemblerArgs.errorCorrectReads,
                    a.dontUseSoftClippedBases, (byte) (a.minBaseQualityScore - 1), e.readsHeader, e.samplesList,
                    !a.doNotCorrectOverlappingBaseQualities, a.softClipLowQualityEnds,
                    a.overrideSoftclipFragmentCheck, a.pileupDetectionArgs.usePileupDetection);
            return out;
        }

        /** HaplotypeCallerEngine.filterNonPassingReads, with this class's scoring threshold. */
        List<GATKRead> passing(final List<GATKRead> reads) {
            final HaplotypeCallerArgumentCollection a = e().hcArgs;
            final List<GATKRead> out = new ArrayList<>(reads.size());
            for (final GATKRead r : reads) {
                if (AlignmentUtils.unclippedReadLength(r) < 10
                        || r.getMappingQuality() < cfg.scoringMin
                        || !ReadFilterLibrary.MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE.test(r)
                        || (a.keepRG != null && !r.getReadGroup().equals(a.keepRG))) {
                    continue;
                }
                out.add(r);
            }
            return out;
        }

        /** The engine's genotyping steps for these reads: trim, drop stubs, filter, PairHMM, realign. */
        void score(final List<Haplotype> haplotypes, final SimpleInterval refLoc, final SimpleInterval window) {
            final HaplotypeCallerEngine e = e();
            final SAMFileHeader h = e.readsHeader;
            // The engine's genotyping region: its span is the window and its padded span the (trimmed)
            // haplotypes' extent; refLoc is the untrimmed padded reference, used only for realignment.
            Haplotype refHap = null;
            for (final Haplotype hap : haplotypes) {
                if (hap.isReference()) {
                    refHap = hap;
                }
            }
            final AssemblyRegion t = prepared().trim(window, new SimpleInterval(refHap.getGenomeLocation()));
            final List<GATKRead> reads = new ArrayList<>();
            for (final GATKRead r : t.getReads()) {
                if (AlignmentUtils.unclippedReadLength(r) >= AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING) {
                    reads.add(r);
                }
            }
            final List<GATKRead> pass = passing(reads);
            if (DEBUG) {
                for (final GATKRead r : pass) {
                    System.err.println("LOWMQ   read " + r.getName() + " " + r.getStart() + "-" + r.getEnd() + " " + r.getCigar()
                            + " mq=" + r.getMappingQuality() + " len=" + r.getLength() + " hapLen=" + haplotypes.get(0).length()
                            + " hapLoc=" + haplotypes.get(0).getGenomeLocation());
                }
                System.err.println("LOWMQ score " + window + " raw=" + raw.size() + " prepared=" + prepared().getReads().size()
                        + " trimmed=" + t.getReads().size() + " nostub=" + reads.size() + " pass=" + pass.size());
            }
            final Map<String, List<GATKRead>> bySample = AssemblyBasedCallerUtils.splitReadsBySample(e.samplesList, h, pass);
            if (pass.isEmpty()) {
                scored = new AlleleLikelihoods<>(e.samplesList, new IndexedAlleleList<>(haplotypes), bySample);
            } else {
                scored = e.likelihoodCalculationEngine.computeReadLikelihoods(haplotypes, h, e.samplesList, bySample, true);
                final HaplotypeCallerArgumentCollection a = e.hcArgs;
                if (!(a.pileupDetectionArgs.generatePDHaplotypes && !a.pileupDetectionArgs.useDeterminedHaplotypesDespitePdhmmMode)) {
                    scored.changeEvidence(AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype(
                            scored, refHap, refLoc, e.aligner, a.getReadToHaplotypeSWParameters()));
                }
                scoredReads.add(pass.size());
                if (DEBUG) {
                    System.err.println("LOWMQ   after PairHMM: " + scored.evidenceCount() + " of " + pass.size());
                }
            }
            scoredRegions.increment();
            scoredFor = haplotypes;
            scoredSpan = window;
        }
    }

    private static final boolean DEBUG = System.getenv("SCANTK_LOWMQ_DEBUG") != null;

    private ScantkLowMq() {
    }

    /** Before an engine call: the region's lower-MAPQ reads (sorted; not modified). */
    public static void begin(final ScantkEngineContext ctx, final Config cfg, final List<GATKRead> low, final AssemblyRegion region) {
        final State st = new State(cfg, low, region);
        if (ScantkPairs.ON) {
            st.highRaw = new ArrayList<>(region.getReads().size());
            for (final GATKRead r : region.getReads()) {
                st.highRaw.add(r.copy());
            }
        }
        ctx.lowMq = st;
        regions.increment();
        lowReads.add(low.size());
    }

    public static void clear(final ScantkEngineContext ctx) {
        if (ctx != null) {
            ctx.lowMq = null;
            ctx.pairsHigh = null;
        }
    }

    /** ScantkPairs.ON: the engine's realigned genotyping reads and window (single-sample engines). */
    static void genotyping(final ScantkEngineContext ctx, final AlleleLikelihoods<GATKRead, Haplotype> readLikelihoods,
                           final SimpleInterval window) {
        final State s = ctx == null ? null : ctx.lowMq;
        if (!ScantkPairs.ON || s == null || readLikelihoods.numberOfSamples() != 1) {
            return;
        }
        s.highGeno = new ArrayList<>(readLikelihoods.sampleEvidence(0));
        s.highWindow = window;
    }

    /**
     * After the engine call: adds the fields to reference records (variant records
     * have them from annotateCall), then forgets the region.
     */
    public static List<VariantContext> finish(final ScantkEngineContext ctx, final List<VariantContext> calls) {
        final State s = ctx.lowMq;
        ctx.lowMq = null;
        if (s == null || calls.isEmpty()) {
            return calls;
        }
        boolean anyVariant = false;
        boolean anyRef = false;
        for (final VariantContext vc : calls) {
            if (vc.getAlternateAlleles().isEmpty()) {
                continue; // a REF-only record (a forced site no allele survived at): no allele, nothing to add
            }
            if (isRefRecord(vc)) {
                anyRef = true;
            } else {
                anyVariant = true;
            }
        }
        if (!anyRef) {
            return calls;
        }
        // Which reads the engine's reference model used: with variant records, the realigned genotyping
        // reads inside the genotyping window and the unrealigned region reads in the flanks; without, the
        // unrealigned region reads throughout (referenceModelForNoVariation).
        final boolean genotyped = anyVariant && s.scored != null;
        Map<Integer, ReadPileup> inWindow = null;
        Map<Integer, ReadPileup> unaligned = null;
        final boolean pairs = ScantkPairs.ON && s.highRaw != null;
        final boolean hGenotyped = pairs && anyVariant && s.highGeno != null;
        Map<Integer, ReadPileup> hIn = null, hOut = null;
        final List<VariantContext> out = new ArrayList<>(calls.size());
        for (final VariantContext vc : calls) {
            if (vc.getAlternateAlleles().isEmpty()) {
                out.add(vc);
                continue;
            }
            if (!isRefRecord(vc)) {
                out.add(vc);
                continue;
            }
            final int p = vc.getStart();
            final ReadPileup low;
            if (genotyped && s.scoredSpan.getStart() <= p && p <= s.scoredSpan.getEnd()) {
                if (inWindow == null) {
                    inWindow = pileups(s, new ArrayList<>(s.scored.sampleEvidence(0)), s.scoredSpan);
                }
                low = inWindow.get(p);
            } else {
                if (unaligned == null) {
                    unaligned = pileups(s, s.passing(s.prepared().getReads()), s.span);
                }
                low = unaligned.get(p);
            }
            if (pairs) {
                final ReadPileup high;
                if (hGenotyped && s.highWindow.getStart() <= p && p <= s.highWindow.getEnd()) {
                    if (hIn == null) {
                        hIn = pileups(s, new ArrayList<>(s.highGeno), s.highWindow);
                    }
                    high = hIn.get(p);
                } else {
                    if (hOut == null) {
                        hOut = pileups(s, s.passing(s.highPrepared().getReads()), s.span);
                    }
                    high = hOut.get(p);
                }
                out.add(addRefPairs(vc, s.cfg, high, low, refBase(vc)));
            } else {
                out.add(addRef(vc, s.cfg, low, refBase(vc)));
            }
            refRecords.increment();
        }
        return out;
    }

    private static byte refBase(final VariantContext vc) {
        return vc.getReference().getBases()[0];
    }

    private static boolean isRefRecord(final VariantContext vc) {
        for (final Allele a : vc.getAlternateAlleles()) {
            if (!a.equals(Allele.NON_REF_ALLELE)) {
                return false;
            }
        }
        return true;
    }

    /** The region's pileups by position over span (positions with no reads are absent). */
    private static Map<Integer, ReadPileup> pileups(final State s, final List<GATKRead> reads, final SimpleInterval span) {
        final Map<Integer, ReadPileup> out = new HashMap<>();
        if (reads.isEmpty()) {
            return out;
        }
        final HaplotypeCallerEngine e = s.e();
        reads.sort(new ReadCoordinateComparator(e.readsHeader));
        final LocusIteratorByState libs = new LocusIteratorByState(reads.iterator(), LocusIteratorByState.NO_DOWNSAMPLING,
                e.samplesList.asSetOfSamples(), e.readsHeader, true);
        org.broadinstitute.hellbender.engine.AlignmentContext next = libs.advanceToLocus(span.getStart(), true);
        while (next != null && next.getLocation().getStart() <= span.getEnd()) {
            out.put(next.getLocation().getStart(), next.getBasePileup());
            next = libs.hasNext() ? libs.next() : null;
        }
        return out;
    }

    private static int[] refVsAny(final Config cfg, final ReadPileup pileup, final byte refBase) {
        if (pileup == null || pileup.isEmpty()) {
            return new int[] {0, 0};
        }
        final ReferenceConfidenceResult r = cfg.engine.referenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(
                cfg.engine.hcArgs.standardArgs.genotypeArgs.samplePloidy, pileup, refBase,
                (byte) 6 /* ReferenceConfidenceModel.BASE_QUAL_THRESHOLD */, null, true);
        return r.getAD();
    }

    private static ReadPileup union(final ReadPileup a, final ReadPileup b) {
        if (a == null || a.isEmpty()) {
            return b;
        }
        if (b == null || b.isEmpty()) {
            return a;
        }
        final List<org.broadinstitute.hellbender.utils.pileup.PileupElement> l = new ArrayList<>(a.size() + b.size());
        a.forEach(l::add);
        b.forEach(l::add);
        return new ReadPileup(a.getLocation(), l);
    }

    /**
     * ScantkPairs.ON reference record: AD and DP corrected to one count per pair (the engine's counts minus
     * the difference between every read and once per pair in its reads' pileup), and AD_MMQn/DP_MMQn from
     * the union of both read sets, once per pair.
     */
    private static VariantContext addRefPairs(final VariantContext vc, final Config cfg, final ReadPileup high,
                                              final ReadPileup low, final byte refBase) {
        final int[] a = refVsAny(cfg, high, refBase);
        final int[] b = high == null ? new int[] {0, 0} : refVsAny(cfg, ScantkPairs.oncePerPair(high), refBase);
        final int dupHigh = high == null ? 0 : ScantkPairs.pairs(high);
        final ReadPileup u = union(high, low);
        final int[] bu = u == null ? new int[] {0, 0} : refVsAny(cfg, ScantkPairs.oncePerPair(u), refBase);
        final GenotypesContext gs = GenotypesContext.create(vc.getNSamples());
        for (final Genotype g : vc.getGenotypes()) {
            final int[] ad = g.hasAD() ? g.getAD() : new int[] {0, 0};
            if (ad[0] != a[0] || ad[1] != a[1]) {
                ScantkPairs.refMismatch.increment();
            }
            final int[] nad = {Math.max(0, ad[0] - (a[0] - b[0])), Math.max(0, ad[1] - (a[1] - b[1]))};
            ScantkPairs.collapsed.add((a[0] - b[0]) + (a[1] - b[1]));
            final int dp = g.hasDP() ? Math.max(0, g.getDP() - dupHigh) : nad[0] + nad[1];
            final int addR = bu[0] - b[0], addN = bu[1] - b[1];
            gs.add(new GenotypeBuilder(g).AD(nad).DP(dp)
                    .attribute(cfg.adKey, Arrays.asList(nad[0] + addR, nad[1] + addN))
                    .attribute(cfg.dpKey, dp + addR + addN).make());
        }
        ScantkPairs.refRecords.increment();
        return new VariantContextBuilder(vc).genotypes(gs).make();
    }

    /** Reference record: the reference model's {ref, non-ref} counts of the pileup, added to AD and DP. */
    private static VariantContext addRef(final VariantContext vc, final Config cfg, final ReadPileup pileup, final byte refBase) {
        int ref = 0;
        int nonRef = 0;
        if (pileup != null && !pileup.isEmpty()) {
            final ReferenceConfidenceResult r = cfg.engine.referenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(
                    cfg.engine.hcArgs.standardArgs.genotypeArgs.samplePloidy, pileup, refBase,
                    (byte) 6 /* ReferenceConfidenceModel.BASE_QUAL_THRESHOLD */, null, true);
            final int[] ad = r.getAD();
            ref = ad[0];
            nonRef = ad[1];
        }
        final GenotypesContext gs = GenotypesContext.create(vc.getNSamples());
        for (final Genotype g : vc.getGenotypes()) {
            final int[] ad = g.hasAD() ? g.getAD() : new int[] {0, 0};
            final int dp = g.hasDP() ? g.getDP() : ad[0] + ad[1];
            gs.add(new GenotypeBuilder(g)
                    .attribute(cfg.adKey, Arrays.asList(ad[0] + ref, ad[1] + nonRef))
                    .attribute(cfg.dpKey, dp + ref + nonRef).make());
        }
        return new VariantContextBuilder(vc).genotypes(gs).make();
    }

    /**
     * Called by the (shadowed) genotyping engine for each annotated call: the lower-MAPQ
     * reads' informative counts for the call's alleles, added to AD and DP.
     */
    static VariantContext annotateCall(final ScantkEngineContext ctx, final VariantContext annotatedCall, final VariantContext call,
                                       final Map<Allele, List<Haplotype>> alleleMapper,
                                       final SimpleInterval overlap,
                                       final BiPredicate<GATKRead, SimpleInterval> qualifies,
                                       final boolean emitReferenceConfidence, final List<Haplotype> haplotypes,
                                       final SimpleInterval refLoc, final SimpleInterval window) {
        final State s = ctx == null ? null : ctx.lowMq;
        if (s == null) {
            return annotatedCall;
        }
        if (s.scoredFor != haplotypes) {
            s.score(haplotypes, refLoc, window);
        }
        final List<Allele> callAlleles = call.getAlleles();
        if (annotatedCall.getNAlleles() != callAlleles.size()) {
            mismatchedCalls.increment();
            return annotatedCall;
        }
        // HaplotypeCallerGenotypingEngine's steps for the annotation likelihoods
        final AlleleLikelihoods<GATKRead, Allele> a = s.scored.marginalize(alleleMapper);
        a.retainEvidence(r -> qualifies.test(r, overlap));
        if (emitReferenceConfidence) {
            a.addNonReferenceAllele(Allele.NON_REF_ALLELE);
        }
        if (callAlleles.size() != a.numberOfAlleles()) {
            a.updateNonRefAlleleLikelihoods(new IndexedAlleleList<>(callAlleles));
        }
        // DepthPerAlleleBySample: informative best alleles among the call's alleles
        final Map<Allele, List<Allele>> subset = new LinkedHashMap<>();
        for (final Allele al : callAlleles) {
            subset.put(al, Collections.singletonList(al));
        }
        final AlleleLikelihoods<GATKRead, Allele> sub = a.marginalize(subset);
        if (DEBUG) {
            System.err.println("LOWMQ   call " + call.getStart() + " " + callAlleles + " retained=" + a.evidenceCount());
        }
        final GenotypesContext gs = GenotypesContext.create(annotatedCall.getNSamples());
        for (final Genotype g : annotatedCall.getGenotypes()) {
            if (ScantkPairs.ON) {
                // one per pair across both read sets: the call's (already once-per-pair) AD plus what the
                // lower-MAPQ reads add to the calling-MAPQ reads' once-per-pair counts
                final List<ScantkPairs.Fr> hi = ScantkPairs.high(ctx, g.getSampleName());
                final List<ScantkPairs.Fr> un = new ArrayList<>(hi);
                un.addAll(ScantkPairs.best(sub, g.getSampleName()));
                final int n = callAlleles.size();
                final int[] bh = ScantkPairs.count(hi, callAlleles, true), bu = ScantkPairs.count(un, callAlleles, true);
                final int[] ad = g.hasAD() && g.getAD().length == n ? g.getAD() : new int[n];
                final List<Integer> mm = new ArrayList<>(n);
                int low = 0;
                for (int i = 0; i < n; i++) {
                    final int c = bu[i] - bh[i];
                    low += c;
                    mm.add(ad[i] + c);
                }
                final int dp = g.hasDP() ? g.getDP() : Arrays.stream(ad).sum();
                gs.add(new GenotypeBuilder(g).attribute(s.cfg.adKey, mm).attribute(s.cfg.dpKey, dp + low).make());
                continue;
            }
            final Map<Allele, Integer> counts = new HashMap<>();
            for (final AlleleLikelihoods<GATKRead, Allele>.BestAllele ba : sub.bestAllelesBreakingTies(g.getSampleName())) {
                if (ba.isInformative()) {
                    counts.merge(ba.allele, 1, Integer::sum);
                }
            }
            final int n = callAlleles.size();
            final int[] ad = g.hasAD() && g.getAD().length == n ? g.getAD() : new int[n];
            final List<Integer> mm = new ArrayList<>(n);
            int low = 0;
            for (int i = 0; i < n; i++) {
                final int c = counts.getOrDefault(callAlleles.get(i), 0);
                low += c;
                mm.add(ad[i] + c);
            }
            final int dp = g.hasDP() ? g.getDP() : Arrays.stream(ad).sum();
            gs.add(new GenotypeBuilder(g).attribute(s.cfg.adKey, mm).attribute(s.cfg.dpKey, dp + low).make());
        }
        annotatedCalls.increment();
        return new VariantContextBuilder(annotatedCall).genotypes(gs).make();
    }
}
