package io.github.jluquette.scantk.hc;

import java.util.ArrayList;
import java.util.Collection;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.ArgumentCollection;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.AssemblyRegionEvaluator;
import org.broadinstitute.hellbender.engine.AssemblyRegionIterator;
import org.broadinstitute.hellbender.engine.AssemblyRegionWalker;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.MultiIntervalLocalReadShard;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.ScantkEngineAccess;
import org.broadinstitute.hellbender.engine.filters.CountingReadFilter;
import org.broadinstitute.hellbender.engine.filters.MappingQualityReadFilter;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.tools.walkers.annotator.Annotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.HaplotypeFilteringAnnotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceMode;
import org.broadinstitute.hellbender.transformers.DRAGENMappingQualityReadTransformer;
import org.broadinstitute.hellbender.transformers.ReadTransformer;
import org.broadinstitute.hellbender.utils.IntervalUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.downsampling.ReadsDownsampler;
import org.broadinstitute.hellbender.utils.downsampling.ReadsDownsamplingIterator;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.iterators.ReadFilteringIterator;
import org.broadinstitute.hellbender.utils.iterators.ReadTransformingIterator;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * scantk hc: SCAN2's replacement for GATK HaplotypeCaller.
 *
 * Creates and drives GATK's HaplotypeCallerEngine, wired exactly as GATK
 * 4.7.0.0's HaplotypeCaller wires it. With --mmq-output it calls at several
 * minimum mapping qualities from a single pass over the reads: one engine per
 * threshold, each writing its own VCF, each identical to a separate
 * HaplotypeCaller run at that threshold.
 *
 * How one pass stays identical to separate runs:
 *  - Each contig's reads are read once and split (ReadTee) into one stream per
 *    engine; each engine gets its own copy of every read.
 *  - Each stream goes through GATK's read pipeline in GATK's order: pre-filter
 *    transformer, read filters plus the engine's MAPQ threshold, post-filter
 *    transformer, a positional downsampler of its own, then GATK's
 *    AssemblyRegionIterator.
 *  - GATK's global random generators (downsampling, QD jitter) are swapped per
 *    engine (RandomState), so each engine sees the draws a solo run would.
 *  - The engine furthest behind always advances next, which keeps the reads
 *    buffered between engines to about one assembly region's worth.
 *
 * Activity detection splits each locus's pileup by sample in one pass
 * (SampleSplitEvaluator) instead of GATK's one pass per sample; the engine's
 * computation and its results are unchanged.
 *
 * DRAGEN and flow-based modes are refused: SCAN2 uses neither, and the
 * exactness tests do not cover them.
 */
@CommandLineProgramProperties(
        summary = "SCAN2 variant discovery: GATK HaplotypeCaller's engine driven by scantk, "
                + "optionally at several minimum mapping qualities from one pass over the reads "
                + "(each output identical to GATK HaplotypeCaller at that threshold)",
        oneLineSummary = "SCAN2 variant discovery (HaplotypeCaller-compatible)",
        programGroup = ShortVariantDiscoveryProgramGroup.class
)
public final class ScantkHC extends AssemblyRegionWalker {

    @ArgumentCollection
    private HaplotypeCallerArgumentCollection hcArgs = new HaplotypeCallerArgumentCollection();

    @Argument(fullName = StandardArgumentDefinitions.OUTPUT_LONG_NAME,
              shortName = StandardArgumentDefinitions.OUTPUT_SHORT_NAME,
              doc = "File to which variants should be written (calls at --minimum-mapping-quality)")
    public GATKPath outputVCF;

    @Argument(fullName = "mmq-output",
              doc = "Also call at a higher minimum mapping quality, from the same pass over the reads: "
                    + "MMQ:PATH. May be repeated. Each output is identical to a separate run with "
                    + "--minimum-mapping-quality MMQ. MMQ must be at least --minimum-mapping-quality.",
              optional = true)
    public List<String> mmqOutputs = new ArrayList<>();

    @Argument(fullName = "call-mmq",
              doc = "Call at this minimum mapping quality (activity, assembly, genotypes and every standard field), "
                    + "and score the reads from --minimum-mapping-quality up to it against the same haplotypes, "
                    + "recording AD and DP over both read sets as FORMAT AD_MMQn and DP_MMQn "
                    + "(n = --minimum-mapping-quality). Not with --mmq-output or banded GVCF output.",
              optional = true)
    public Integer callMmq = null;

    @Argument(fullName = "count-pairs-once",
              doc = "AD and DP (and AD_MMQn/DP_MMQn) count the two mates of an overlapping read pair once: the same "
                    + "allele once; different alleles, the mate with the higher confidence (reference records: base "
                    + "quality), neither on a tie. Calls, genotypes and likelihoods are unchanged. Needs --call-mmq. "
                    + "Default off: every read counts, as GATK and classic SCAN2", optional = true)
    public boolean countPairsOnce = false;

    @Argument(fullName = "low-mmq-scoring-min",
              doc = "With --call-mmq: lowest mapping quality of the reads scored for AD_MMQn/DP_MMQn. Default: "
                    + "--mapping-quality-threshold-for-genotyping (20), which is what GATK counts in AD and DP "
                    + "when it calls at --minimum-mapping-quality n",
              optional = true)
    public int lowScoringMin = -1;

    /** --call-mmq: the lower threshold (n), the reads between, and the engine hook. */
    private int lowMmq = -1;

    @Argument(fullName = "per-contig-random-state",
              doc = "Start every contig from the random state a run of that contig alone would have, so a "
                    + "contig's output does not depend on which other contigs the run covers (GATK's "
                    + "downsampler and QD jitter otherwise carry their random state from contig to contig). "
                    + "false: carry it, as GATK does (for exact comparisons with multi-contig GATK runs).",
              optional = true)
    public boolean perContigRandomState = true;

    /** The --call-mmq lower-MAPQ reads of one contig, handed out per region (padded span). */
    private static final class LowReads {
        private final Iterator<GATKRead> reads;
        private final java.util.ArrayDeque<GATKRead> held = new java.util.ArrayDeque<>();
        private GATKRead peek = null;

        LowReads(final Iterator<GATKRead> reads) {
            this.reads = reads;
        }

        /** Reads overlapping span, in order; spans must not move backwards. */
        List<GATKRead> overlapping(final SimpleInterval span) {
            while (true) {
                if (peek == null) {
                    if (!reads.hasNext()) {
                        break;
                    }
                    peek = reads.next();
                }
                if (peek.getStart() > span.getEnd()) {
                    break;
                }
                held.add(peek);
                peek = null;
            }
            held.removeIf(r -> r.getEnd() < span.getStart());
            final List<GATKRead> out = new ArrayList<>();
            for (final GATKRead r : held) {
                if (r.getStart() <= span.getEnd()) {
                    out.add(r);
                }
            }
            return out;
        }
    }

    // Experiment E1 (activity from single-sample runs); see ActivityEvaluator.
    @Argument(fullName = "activity-dump", doc = "E1: write this single-sample run's activity inputs to "
              + "PREFIX.mmqN.e1.gz and PREFIX.mmqN.pl.gz", optional = true)
    public String activityDump = null;

    @Argument(fullName = "activity-replay", doc = "E1: take each sample's activity inputs from its "
              + "single-sample dump PREFIX (repeat once per sample)", optional = true)
    public List<String> activityReplay = new ArrayList<>();

    @Argument(fullName = "activity-verify", doc = "E1: also compute activity with the engine and count differences",
              optional = true)
    public boolean activityVerify = false;

    @Argument(fullName = "activity-regions", doc = "E2: build assembly regions from the --activity-replay "
              + "files without pileups (pileups only where downsampling may have changed them)", optional = true)
    public boolean activityRegions = false;

    @Argument(fullName = "activity-only", doc = "E2: with --activity-dump, write activity only; call no regions",
              optional = true)
    public boolean activityOnly = false;

    /** INFO on a GVCF's variant records: non-reference haplotypes of the region (combine's own tag is SCANTK_NHAP) */
    static final String HC_NHAP = "SCANTK_HC_NHAP";

    @Argument(fullName = "region-log", doc = "E1: write each assembly region to PREFIX.mmqN.regions.tsv",
              optional = true)
    public String regionLog = null;

    @Argument(fullName = "debug-region", doc = "Debug: at the active region holding CONTIG:POS, write its reads to "
              + "PREFIX.mmqN.bam and call it N more times with shifted identity hashes, logging any difference "
              + "(CONTIG:POS:N:PREFIX)", optional = true)
    public String debugRegion = null;

    @Argument(fullName = "assembly-screen", doc = "E4b: TSV of CONTIG START END SAMPLE[,SAMPLE...] (1-based, "
              + "inclusive); an assembly region that overlaps these lines keeps only the reads of the samples they "
              + "name, and a region that overlaps none keeps no reads. For discovery runs: genotypes of screened-out "
              + "samples are not meaningful", optional = true)
    public String assemblyScreen = null;

    @Argument(fullName = "screen-assembly-only", doc = "E4b: with --assembly-screen, screened-out samples' reads "
              + "are left out of local assembly only; every sample is still genotyped against the haplotypes",
              optional = true)
    public boolean screenAssemblyOnly = false;

    /** E4b --assembly-screen lines, by contig, in file order. */
    private java.util.Map<String, java.util.List<Object[]>> screen = null;

    private java.util.Set<String> screenedSamples(final AssemblyRegion region) {
        final java.util.Set<String> keep = new java.util.HashSet<>();
        for (final Object[] e : screen.getOrDefault(region.getContig(), java.util.Collections.emptyList())) {
            if ((int) e[0] <= region.getPaddedSpan().getEnd() && (int) e[1] >= region.getPaddedSpan().getStart()) {
                keep.addAll((java.util.Set<String>) e[2]);
            }
        }
        return keep;
    }

    private void loadScreen() {
        screen = new java.util.HashMap<>();
        try {
            for (final String line : java.nio.file.Files.readAllLines(java.nio.file.Paths.get(assemblyScreen))) {
                if (line.isEmpty() || line.startsWith("#")) {
                    continue;
                }
                final String[] t = line.split("\t");
                screen.computeIfAbsent(t[0], k -> new java.util.ArrayList<>()).add(new Object[] {
                        Integer.parseInt(t[1]), Integer.parseInt(t[2]),
                        new java.util.HashSet<>(java.util.Arrays.asList(t.length > 3 ? t[3].split(",") : new String[0]))});
            }
        } catch (final java.io.IOException e) {
            throw new UserException.CouldNotReadInputFile(assemblyScreen, e);
        }
    }

    /** One engine: a mapping-quality threshold and everything that calls at it. */
    private static final class Branch {
        final int mmq;
        final GATKPath path;
        HaplotypeCallerEngine engine;
        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext ctx;
        VariantContextWriter writer;
        CountingReadFilter readFilter;
        RandomState random;
        RandomState startRandom;   // the state at the start of the first contig
        Iterator<AssemblyRegion> regions;
        FileActivityRegionIterator fileRegions;
        ActivityEvaluator activity;
        java.io.PrintWriter regionLog;
        long[] pulled = new long[1];
        int position;
        boolean done;
        // --unit-size: this branch's state in the current unit
        int prevEnd;
        boolean prevActive;
        boolean emitting;
        boolean verifying;
        int cutFrom;
        int cutTo;
        final List<int[]> head = new ArrayList<>();   // boundaries from the start cut (start, end, active)
        final List<int[]> tail = new ArrayList<>();   // boundaries from the end cut
        htsjdk.variant.vcf.VCFEncoder encoder;        // --threads: this worker's encoder for this branch
        htsjdk.variant.vcf.VCFEncoder checkEncoder;   // 4g check without --threads
        Bgzf bgzf;                                    // --threads, BGZF output: this worker's compressor for this branch
        RustReads rr;                                 // scantk.rustReads: the worker's source (piece D checks)

        Branch(final int mmq, final GATKPath path) {
            this.mmq = mmq;
            this.path = path;
        }
    }

    private final List<Branch> branches = new ArrayList<>();

    @Argument(fullName = "i-reads-output",
              doc = "Write the I reads to this BAM: reads whose most likely haplotype (first engine) carries an "
                    + "indel the read overlaps, and reads whose own alignment has an insertion or deletion. "
                    + "Tag XI:i is a bit field: 1 best haplotype has an indel, 2 the read is informative for it, "
                    + "4 the read's CIGAR has I or D, 8 companion: the best haplotype has an indel the read does not "
                    + "overlap and the read is informative for that haplotype. Tag XE:Z lists the haplotype's indels the read overlaps "
                    + "(POS:REF:ALT;...). Calls are unchanged.",
              optional = true)
    public GATKPath iReadsOutput = null;

    /** --i-reads-output: one contig's I reads (first seen wins the record; flags merge over regions). */
    private static final class IRead {
        final GATKRead read;
        final byte[] quals;   // copied before the engine call (its overlapping-mate fix may change them)
        int flags;
        java.util.TreeSet<String> events;
        IRead(final GATKRead read, final byte[] quals, final int flags) {
            this.read = read;
            this.quals = quals;
            this.flags = flags;
        }
    }
    private htsjdk.samtools.SAMFileWriter iWriter = null;
    private SAMFileHeader iHeader = null;
    private final java.util.LinkedHashMap<String, IRead> iBuffer = new java.util.LinkedHashMap<>();
    private final long[] iCounts = new long[16];   // reads written by flag combination

    @Argument(fullName = "unit-size",
              doc = "Threading step 3 (test): process each contig as work units of about this many bases, each "
                    + "traversed on its own and cut where it and its neighbour provably agree (docs/notes/"
                    + "hc-threading.md 6.2); output identical to a run without units. 0: one unit per contig",
              optional = true)
    public int unitSize = 0;

    @Argument(fullName = "unit-random-cuts",
              doc = "Test: with --unit-size, unit lengths are drawn uniformly from 1 to twice --unit-size with this seed",
              optional = true)
    public Long unitRandomSeed = null;

    @Argument(fullName = "threads",
              doc = "Traversal threads: each contig is cut into work units (--unit-size; default from the contig and "
                    + "the thread count) run in parallel, one set of engines per thread; output identical to one thread",
              optional = true)
    public int threads = 1;

    /** A unit's traversal starts this far before its core, so it has settled by the core's first cut. */
    static final int UNIT_LEAD = 1000;
    /** Region boundaries compared between neighbouring units after the cut (bases). */
    static final int UNIT_VERIFY = 2000;
    /** Activity at a position is exact this far from where a traversal starts (band-pass 50 bp, padding 100). */
    static final int UNIT_SETTLE = 151;

    /**
     * One work unit of a contig: traversal from `a` over the contig's intervals; emits regions from its
     * start cut (the first qualifying active start at or after `s`; unit 0 from the beginning) up to its
     * end cut (the next unit's start cut, found by the same rule from the next unit's parameters).
     * A cut is an active region that follows an inactive one at the position before it: such starts
     * depend only on activity values, which are exact UNIT_SETTLE bases past a traversal's start and
     * past reads whose downsampling could differ (reach).
     */
    static final class Unit {
        final int index;
        final int a;            // traversal start
        final int s;            // core start (cuts at or after it)
        final List<SimpleInterval> intervals;   // the contig's intervals clipped to [a, end]
        final int padStart;     // first padded position read
        Unit next;
        int reach;              // max end of reads starting before padStart (its own; from the next unit for next)
        int nextReach;

        Unit(final int index, final int a, final int s, final List<SimpleInterval> contigIntervals, final int padding) {
            this.index = index;
            this.a = a;
            this.s = s;
            this.intervals = new ArrayList<>();
            for (final SimpleInterval i : contigIntervals) {
                if (i.getEnd() >= a) {
                    intervals.add(new SimpleInterval(i.getContig(), Math.max(i.getStart(), a), i.getEnd()));
                }
            }
            this.padStart = intervals.isEmpty() ? a : Math.max(1, intervals.get(0).getStart() - padding);
            this.reach = 0;
        }

        /** The interval (clipped to this unit) holding pos, or null. */
        SimpleInterval intervalOf(final int pos) {
            for (final SimpleInterval i : intervals) {
                if (i.getStart() <= pos && pos <= i.getEnd()) {
                    return i;
                }
            }
            return null;
        }

        /** Whether an active start at q may be this unit's start cut, given the reach of early reads. */
        boolean cutOk(final int q, final int reachOfEarlyReads) {
            final SimpleInterval i = intervalOf(q);
            return i != null && q >= s && q >= i.getStart() + UNIT_SETTLE && q >= reachOfEarlyReads + UNIT_SETTLE;
        }
    }

    private java.util.Random unitRandom = null;
    private Worker main = null;                         // the first worker: the tool's own engines and sources
    private final List<Worker> workers = new ArrayList<>();

    @Override
    public List<ReadFilter> getDefaultReadFilters() {
        return HaplotypeCallerEngine.makeStandardHCReadFilters();
    }

    @Override
    protected String[] customCommandLineValidation() {
        // HaplotypeCallerArgumentCollection's isDragenGATKMode() and
        // isFlowBasedCallingMode() are package-private; these are their bodies.
        final boolean dragen = hcArgs.dragen3412mode || hcArgs.dragen378Mode;
        final boolean flow = hcArgs.flowMode != HaplotypeCallerArgumentCollection.FlowMode.NONE;
        if (dragen || flow) {
            throw new UserException("scantk hc does not support DRAGEN or flow-based calling modes");
        }
        return null;
    }

    @Override
    public ReadTransformer makePreReadFilterTransformer() {
        return HaplotypeCallerEngine.makeStandardHCReadTransformer();
    }

    @Override
    public ReadTransformer makePostReadFilterTransformer() {
        return super.makePostReadFilterTransformer().andThen(
                hcArgs.transformDRAGENMapQ ? new DRAGENMappingQualityReadTransformer() : ReadTransformer.identity());
    }

    @Override
    public List<Class<? extends Annotation>> getDefaultVariantAnnotationGroups() {
        return HaplotypeCallerEngine.getStandardHaplotypeCallerAnnotationGroups();
    }

    @Override
    public boolean useVariantAnnotations() {
        return true;
    }

    private boolean referenceConfidenceMode() {
        return hcArgs.emitReferenceConfidence != ReferenceConfidenceMode.NONE;
    }

    @Override
    public Collection<Annotation> makeVariantAnnotations() {
        final Collection<Annotation> annotations = super.makeVariantAnnotations();
        if (hcArgs.filterAlleles) {
            annotations.add(new HaplotypeFilteringAnnotation());
        }
        return referenceConfidenceMode()
                ? HaplotypeCallerEngine.filterReferenceConfidenceAnnotations(annotations)
                : annotations;
    }

    @Override
    public AssemblyRegionEvaluator assemblyRegionEvaluator() {
        return branches.get(0).engine;
    }

    @Override
    public boolean shouldTrackPileupsForAssemblyRegions() {
        return hcArgs.pileupDetectionArgs.usePileupDetection;
    }

    /** The --minimum-mapping-quality in force (GATK's MappingQualityReadFilter, default 20 for HaplotypeCaller). */
    private int baseMinimumMappingQuality() {
        final GATKReadFilterPluginDescriptor rfp =
                getCommandLineParser().getPluginDescriptor(GATKReadFilterPluginDescriptor.class);
        for (final ReadFilter f : rfp.getResolvedInstances()) {
            if (f instanceof MappingQualityReadFilter) {
                return ((MappingQualityReadFilter) f).minMappingQualityScore;
            }
        }
        throw new UserException("scantk hc requires the MappingQualityReadFilter (it is on by default)");
    }

    private void makeBranches() {
        final int base = baseMinimumMappingQuality();
        if (countPairsOnce) {
            if (callMmq == null) {
                throw new UserException.BadInput("--count-pairs-once needs --call-mmq");
            }
            org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.ON = true;
        }
        if (callMmq != null) {
            if (!mmqOutputs.isEmpty()) {
                throw new UserException.BadInput("--call-mmq cannot be combined with --mmq-output");
            }
            if (callMmq <= base) {
                throw new UserException.BadInput("--call-mmq " + callMmq + " must be above --minimum-mapping-quality " + base);
            }
            if (hcArgs.emitReferenceConfidence == ReferenceConfidenceMode.GVCF) {
                throw new UserException.BadInput("--call-mmq needs -ERC BP_RESOLUTION or NONE (banded GVCF blocks would drop "
                        + "the per-position AD_MMQn/DP_MMQn)");
            }
            lowMmq = base;
            branches.add(new Branch(callMmq, outputVCF));
            if (assemblyRegionOut != null) {
                throw new UserException("scantk hc does not support --assembly-region-out");
            }
            return;
        }
        branches.add(new Branch(base, outputVCF));
        final Set<String> paths = new HashSet<>();
        paths.add(outputVCF.toString());
        for (final String spec : mmqOutputs) {
            final int colon = spec.indexOf(':');
            final int mmq;
            try {
                mmq = Integer.parseInt(spec.substring(0, Math.max(colon, 0)));
            } catch (final NumberFormatException ex) {
                throw new UserException.BadInput("--mmq-output must be MMQ:PATH, got '" + spec + "'");
            }
            final String path = spec.substring(colon + 1);
            if (mmq < base) {
                throw new UserException.BadInput("--mmq-output " + spec + ": MMQ " + mmq
                        + " is below --minimum-mapping-quality " + base);
            }
            if (path.isEmpty() || !paths.add(path)) {
                throw new UserException.BadInput("--mmq-output " + spec + ": missing or repeated output path");
            }
            branches.add(new Branch(mmq, new GATKPath(path)));
        }
        if (assemblyRegionOut != null) {
            throw new UserException("scantk hc does not support --assembly-region-out");
        }
    }

    /**
     * GATK's non-random positional downsampling (read-name hash), unless -Dscantk.downsampling=random
     * (tests against stock GATK only): see {@link Downsampling}. GATK reads this from a field
     * initializer, before this class's fields exist, so it must not depend on arguments.
     */
    @Override
    public boolean nonRandomDownsamplingMode() {
        return Downsampling.NON_RANDOM;
    }

    @Override
    public void onTraversalStart() {
        org.broadinstitute.hellbender.engine.ScantkEngineAccess.setFeatureLookahead(this);
        makeBranches();
        if (unitSize < 0) {
            throw new UserException.BadInput("--unit-size must be 0 or more");
        }
        if (threads < 1) {
            throw new UserException.BadInput("--threads must be at least 1");
        }
        // Always one OpenMP thread in GKL's PairHMM: GATK's default of 4 uses more than one core when the user
        // asked for one, and GKL's OpenMP threads run without flush-to-zero (far more CPU for the same
        // output). --threads is the way to use more cores.
        try {
            final java.lang.reflect.Field f = hcArgs.likelihoodArgs.pairHMMNativeArgs.getClass()
                    .getDeclaredField("pairHmmNativeThreads");
            f.setAccessible(true);
            final int asked = f.getInt(hcArgs.likelihoodArgs.pairHMMNativeArgs);
            if (asked != 1 && asked != 4) {
                logger.warn("scantk hc: --native-pair-hmm-threads " + asked + " ignored: the PairHMM always runs on"
                        + " one thread per engine; use --threads for more cores");
            }
            f.setInt(hcArgs.likelihoodArgs.pairHMMNativeArgs, 1);
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("scantk hc: cannot set --native-pair-hmm-threads", ex);
        }
        if (unitSize > 0 || threads > 1) {
            if (!Downsampling.NON_RANDOM) {
                throw new UserException("--unit-size and --threads need non-random downsampling (the default)");
            }
            if (activityDump != null || !activityReplay.isEmpty() || activityVerify || activityRegions || activityOnly
                    || regionLog != null || debugRegion != null || assemblyScreen != null) {
                throw new UserException("--unit-size and --threads do not support the E1/E2/E4b or debug options");
            }
            if (unitRandomSeed != null) {
                unitRandom = new java.util.Random(unitRandomSeed);
            }
        } else if (unitRandomSeed != null) {
            throw new UserException.BadInput("--unit-random-cuts needs --unit-size");
        }
        if (referenceConfidenceMode() && hcArgs.maxMnpDistance > 0) {
            logger.warn("MNP support enabled in GVCF mode: generated GVCFs that contain MNPs can only be genotyped individually");
        }
        final SAMFileHeader header = getHeaderForReads();
        if (iReadsOutput != null) {
            iHeader = header.clone();
            iHeader.setSortOrder(SAMFileHeader.SortOrder.coordinate);
            iWriter = new htsjdk.samtools.SAMFileWriterFactory().setCreateIndex(false)
                    .makeBAMWriter(iHeader, false, iReadsOutput.toPath());
            logger.info("scantk hc: I reads -> " + iReadsOutput);
        }
        final SAMSequenceDictionary dict = header.getSequenceDictionary();
        // Every engine starts from the random state a solo run would have here.
        final RandomState start = RandomState.capture();
        for (final Branch b : branches) {
            start.restore();
            buildEngine(b, header);
            b.writer = b.engine.makeVCFWriter(b.path, dict, createOutputVariantIndex, createOutputVariantMD5,
                    outputSitesOnlyVCFs);
            final Set<htsjdk.variant.vcf.VCFHeaderLine> toolLines = new java.util.LinkedHashSet<>(getDefaultToolVCFHeaderLines());
            toolLines.add(new htsjdk.variant.vcf.VCFInfoHeaderLine(HC_NHAP, 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer,
                    "Non-reference haplotypes this sample's own assembly gave the region, as scored by the pair-HMM (variant records only)"));
            if (lowMmq >= 0) {
                toolLines.addAll(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.headerLines(lowMmq));
            }
            b.engine.writeHeader(b.writer, dict, toolLines);
            if (activityRegions) {
                if (activityReplay.isEmpty() || activityDump != null || activityVerify) {
                    throw new UserException("--activity-regions needs --activity-replay, without dump or verify");
                }
            } else if (activityDump != null || !activityReplay.isEmpty() || activityVerify) {
                final List<String> replayFiles = new ArrayList<>();
                for (final String prefix : activityReplay) {
                    replayFiles.add(prefix + ".mmq" + b.mmq + ".e1.gz");
                }
                b.activity = new ActivityEvaluator(b.engine, header, "MAPQ " + b.mmq,
                        activityDump == null ? null : activityDump + ".mmq" + b.mmq, replayFiles, activityVerify);
            }
            if (regionLog != null) {
                try {
                    b.regionLog = new java.io.PrintWriter(new java.io.BufferedWriter(
                            new java.io.FileWriter(regionLog + ".mmq" + b.mmq + ".regions.tsv")));
                } catch (final java.io.IOException ex) {
                    throw new UserException.CouldNotCreateOutputFile(regionLog, ex);
                }
            }
            b.random = RandomState.capture();
            b.startRandom = b.random;
            logger.info("scantk hc: calling at minimum mapping quality " + b.mmq + " -> " + b.path);
        }
        main = new Worker(branches, RustReads.ON ? rustReads() : ScantkEngineAccess.reads(this), ScantkEngineAccess.reference(this), features);
        workers.add(main);
        if (lowMmq >= 0) {
            main.lowRandom = RandomState.capture();
            main.lowStartRandom = main.lowRandom;
            logger.info("scantk hc: scoring reads with mapping quality " + lowMmq + "-" + (callMmq - 1)
                    + " for AD_MMQ" + lowMmq + "/DP_MMQ" + lowMmq + " (genotyping threshold " + main.lowConfig.scoringMinimum() + ")");
        }
    }

    /** A branch's engine, its context and read filter (the first worker's, or a further thread's). */
    private void buildEngine(final Branch b, final SAMFileHeader header) {
        final VariantAnnotatorEngine annotatorEngine = new VariantAnnotatorEngine(
                makeVariantAnnotations(), hcArgs.dbsnp.dbsnp, hcArgs.comps, referenceConfidenceMode(), false);
        b.engine = new HaplotypeCallerEngine(hcArgs, assemblyRegionArgs, createOutputBamIndex, createOutputBamMD5,
                header,
                new CachingIndexedFastaSequenceFile(referenceArguments.getReferenceSpecifier()),
                annotatorEngine);
        NativePairHMM.install(b.engine);
        b.ctx = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext.attach(b.engine);
        b.readFilter = makeReadFilter();
    }

    /** A further traversal thread's worker: its own engines and sources. */
    private final java.util.Set<RustReads> rustConstsSet = java.util.Collections.newSetFromMap(new java.util.concurrent.ConcurrentHashMap<>());

    /** Piece C: GATK's own isActive constants and tables, handed to Rust (rust/hc/src/activity.rs Consts). */
    private void rustConsts(final RustReads rr, final HaplotypeCallerEngine engine) {
        try {
            final Object gen = field(engine, HaplotypeCallerEngine.class, "defaultActiveRegionEvaluationGenotyperEngine");
            final Object afc = field(gen, org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypingEngine.class, "alleleFrequencyCalculator");
            final Class<?> afcClass = org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.AlleleFrequencyCalculator.class;
            final double refPc = (Double) field(afc, afcClass, "refPseudocount");
            final double snpPc = (Double) field(afc, afcClass, "snpPseudocount");
            final int ploidy = ((org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypingEngine<?>) gen).getConfiguration().genotypeArgs.samplePloidy;
            if (ploidy != 2) {
                throw new UserException("scantk.rustReads: ploidy " + ploidy + " (only 2 is implemented in Rust)");
            }
            final Object rcm = field(engine, HaplotypeCallerEngine.class, "referenceConfidenceModel");
            final byte delQual = (Byte) field(rcm, org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel.class,
                    "refModelDeletionQuality");
            final Class<?> jt = Class.forName("org.broadinstitute.hellbender.utils.MathUtils$JacobianLogTable");
            final double[] cache = (double[]) staticField(jt, "cache");
            final double maxTol = (Double) staticField(jt, "MAX_TOLERANCE");
            final double invStep = (Double) staticField(jt, "INV_STEP");
            final double[] d = new double[256 + cache.length + 12];
            for (int q = 0; q < 256; q++) {   // GATK's table stops at MAX_QUAL (254); 255 is never a base quality here
                d[q] = q <= org.broadinstitute.hellbender.utils.QualityUtils.MAX_QUAL
                        ? org.broadinstitute.hellbender.utils.QualityUtils.qualToProbLog10((byte) q) : Double.NaN;
            }
            System.arraycopy(cache, 0, d, 256, cache.length);
            int i = 256 + cache.length;
            d[i++] = maxTol;
            d[i++] = invStep;
            d[i++] = org.broadinstitute.hellbender.utils.MathUtils.LOG10_ONE_THIRD;
            d[i++] = Math.log10(ploidy);
            d[i++] = Math.log10(1);
            for (int n = 0; n <= 2; n++) {
                d[i++] = org.broadinstitute.hellbender.utils.MathUtils.logToLog10(
                        org.apache.commons.math3.util.CombinatoricsUtils.binomialCoefficientLog(ploidy, n)
                        + org.apache.commons.math3.special.Gamma.logGamma(n + snpPc)
                        + org.apache.commons.math3.special.Gamma.logGamma(ploidy - n + refPc));
            }
            d[i++] = hcArgs.activeRegionAltMultiplier;
            d[i++] = 6.0;   // HaplotypeCallerEngine.AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD
            rr.setConsts(java.util.Arrays.copyOf(d, i), cache.length,
                    new int[] {hcArgs.minBaseQualityScore, delQual, 28 /* ReferenceConfidenceModel.HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD */});
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("scantk.rustReads: cannot read GATK's isActive constants", ex);
        }
    }

    /**
     * Piece D: the reference model's constants and tables from GATK's own objects (rust/hc/src/refconf.rs
     * RcConsts); false (no checks) for a setup the Rust reference model does not implement.
     */
    private boolean rustRefConsts(final RustReads rr, final HaplotypeCallerEngine engine,
                                  final org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.Config low) {
        final String unsupported = !referenceConfidenceMode() ? "no reference confidence"
                : !hcArgs.dontUseSoftClippedBases ? "soft-clipped bases used"
                : hcArgs.softClipLowQualityEnds ? "--soft-clip-low-quality-ends"
                : hcArgs.assemblerArgs.errorCorrectReads ? "error correction"
                : hcArgs.pileupDetectionArgs.usePileupDetection ? "pileup detection"
                : hcArgs.keepRG != null ? "--keep-read-group"
                : hcArgs.sampleNameToUse != null ? "--sample-name"
                : hcArgs.standardArgs.genotypeArgs.supportVariants != null ? "--population-callset"
                : hcArgs.overrideSoftclipFragmentCheck ? "--override-fragment-softclip-check"
                : hcArgs.likelihoodArgs.likelihoodEngineImplementation.name().startsWith("Flow") ? "flow-based"
                : getHeaderForReads().getReadGroups().stream().map(g -> g.getSample()).distinct().count() != 1 ? "several samples"
                : null;
        if (unsupported != null) {
            logger.info("scantk.rustReads: inactive-region checks off (" + unsupported + ")");
            return false;
        }
        try {
            final Class<?> rcmClass = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel.class;
            final Object rcm = field(engine, HaplotypeCallerEngine.class, "referenceConfidenceModel");
            final int maxN = (Integer) staticField(rcmClass, "MAX_N_INDEL_INFORMATIVE_READS");
            final java.lang.reflect.Method m = rcmClass.getDeclaredMethod("getIndelPLs", int.class, int.class);
            m.setAccessible(true);
            final double[] d = new double[3 * (maxN + 1)];
            for (int n = 0; n <= maxN; n++) {
                final double[] v = ((htsjdk.variant.variantcontext.GenotypeLikelihoods) m.invoke(rcm, 2, n)).getAsVector();
                System.arraycopy(v, 0, d, 3 * n, 3);
            }
            final int[] b = {
                (Byte) field(engine, HaplotypeCallerEngine.class, "minTailQuality"),
                hcArgs.mappingQualityThreshold,
                low == null ? 0 : low.scoringMinimum(),
                org.broadinstitute.hellbender.utils.fragments.FragmentUtils.HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL,
                (Byte) staticField(rcmClass, "BASE_QUAL_THRESHOLD"),
                (Integer) field(rcm, rcmClass, "indelInformativeDepthIndelSize"),
                (Integer) staticField(HaplotypeCallerEngine.class, "READ_LENGTH_FILTER_THRESHOLD"),
                hcArgs.doNotCorrectOverlappingBaseQualities ? 0 : 1,
                org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.ON ? 1 : 0,
                lowMmq,   // 4g: the AD_MMQn key (-1: none)
            };
            final byte[] t = new byte[65536];
            for (int x = 0; x < 256; x++) {
                for (int y = 0; y < 256; y++) {
                    t[x * 256 + y] = (byte) (org.broadinstitute.hellbender.utils.Nucleotide.intersect((byte) x, (byte) y) ? 1 : 0);
                }
            }
            rr.setRcConsts(d, b, t);
            if (hcArgs.dbsnp.dbsnp != null) {   // 4e: rsIDs on Rust's variant records
                rr.setDbsnp(hcArgs.dbsnp.dbsnp.getFeaturePath());
            }
            if (org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.FLOW_CHECK) {   // 4g (ii)
                rr.setFlow(flowInts(engine, low), hcArgs.alleles != null ? hcArgs.alleles.getFeaturePath() : "");
            }
            return true;
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("scantk.rustReads: cannot read GATK's reference model constants", ex);
        }
    }

    /** 4g (ii): the engine settings Rust's own active-region flow needs (rust/hc/src/source.rs rs_set_flow). */
    private int[] flowInts(final HaplotypeCallerEngine engine,
                           final org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.Config low)
            throws ReflectiveOperationException {
        final List<Integer> v = new ArrayList<>();
        final java.util.function.DoubleConsumer bits = x -> {
            final long b = Double.doubleToRawLongBits(x);
            v.add((int) (b >>> 32));
            v.add((int) b);
        };
        final org.broadinstitute.hellbender.tools.walkers.haplotypecaller.LikelihoodEngineArgumentCollection la = hcArgs.likelihoodArgs;
        bits.accept(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils.getGlobalMismatchingRateFromArgs(la));
        v.add(la.disableSymmetricallyNormalizeAllelesToReference ? 0 : 1);
        bits.accept(la.expectedErrorRatePerBase);
        v.add(la.enableDynamicReadDisqualification ? 1 : 0);
        final org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters rsw = hcArgs.getReadToHaplotypeSWParameters();
        v.addAll(java.util.Arrays.asList(rsw.getMatchValue(), rsw.getMismatchPenalty(), rsw.getGapOpenPenalty(), rsw.getGapExtendPenalty()));
        v.add(low == null ? -1 : low.scoringMinimum());
        final org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection ra =
                (org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection) field(engine, HaplotypeCallerEngine.class, "scantkRegionArgs");
        v.addAll(java.util.Arrays.asList(ra.snpPaddingForGenotyping, ra.indelPaddingForGenotyping, ra.strPaddingForGenotyping));
        final org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters hsw = hcArgs.getHaplotypeToReferenceSWParameters();
        v.addAll(java.util.Arrays.asList(hsw.getMatchValue(), hsw.getMismatchPenalty(), hsw.getGapOpenPenalty(), hsw.getGapExtendPenalty()));
        v.add(hcArgs.maxMnpDistance);
        v.add(hcArgs.informativeReadOverlapMargin);
        v.add(hcArgs.emitReferenceConfidence != org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceMode.NONE ? 1 : 0);
        final org.broadinstitute.hellbender.tools.walkers.genotyper.StandardCallerArgumentCollection sc = hcArgs.standardArgs;
        v.add(sc.annotateAllSitesWithPLs ? 1 : 0);
        v.add(sc.outputMode == org.broadinstitute.hellbender.tools.walkers.genotyper.OutputMode.EMIT_ALL_ACTIVE_SITES ? 1 : 0);
        v.add(sc.outputMode == org.broadinstitute.hellbender.tools.walkers.genotyper.OutputMode.EMIT_ALL_CONFIDENT_SITES ? 1 : 0);
        v.add(hcArgs.emitReferenceConfidence != org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceMode.NONE ? 1 : 0);
        v.add(sc.genotypeArgs.maxAlternateAlleles);
        bits.accept(sc.genotypeArgs.snpHeterozygosity);
        bits.accept(sc.genotypeArgs.indelHeterozygosity);
        bits.accept(sc.genotypeArgs.heterozygosityStandardDeviation);
        bits.accept(sc.genotypeArgs.standardConfidenceForCalling);
        v.add(hcArgs.mappingQualityThreshold);
        v.add(hcArgs.forceCallFiltered ? 1 : 0);
        v.add(new org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList(
                org.broadinstitute.hellbender.utils.read.ReadUtils.getSamplesFromHeader(getHeaderForReads())).numberOfSamples());
        v.add(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.ON ? 1 : 0);
        final int[] a = new int[v.size()];
        for (int i = 0; i < a.length; i++) {
            a[i] = v.get(i);
        }
        return a;
    }

    /** Piece E: GATK's region settings and band-pass kernel (rust/hc/src/regions.rs RegionArgs). */
    private void rustRegionArgs(final RustReads rr, final SAMFileHeader header) {
        try {
            final org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile bp =
                    new org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile(
                            assemblyRegionArgs.maxProbPropagationDistance, assemblyRegionArgs.activeProbThreshold,
                            org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile.MAX_FILTER_SIZE,
                            org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile.DEFAULT_SIGMA, header);
            final Class<?> c = org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile.class;
            final double[] kernel = (double[]) field(bp, c, "gaussianKernel");
            final int fs = (Integer) field(bp, c, "filterSize");
            rr.setRegionArgs(new int[] {assemblyRegionArgs.assemblyRegionPadding, assemblyRegionArgs.minAssemblyRegionSize,
                    assemblyRegionArgs.maxAssemblyRegionSize, assemblyRegionArgs.maxProbPropagationDistance, fs},
                    assemblyRegionArgs.activeProbThreshold, kernel);
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("scantk.rustReads: cannot read GATK's band-pass filter", ex);
        }
    }

    /** Piece E: the shard's intervals and forced-allele spans, for Rust's region makers. */
    private void rustShard(final RustReads rr, final List<SimpleInterval> ivs,
                           final org.broadinstitute.hellbender.engine.FeatureManager features) {
        final String contig = ivs.get(0).getContig();
        final long[] iv = new long[2 * ivs.size()];
        for (int i = 0; i < ivs.size(); i++) {
            if (!ivs.get(i).getContig().equals(contig)) {
                throw new IllegalStateException("scantk.rustReads: a shard over several contigs");
            }
            iv[2 * i] = ivs.get(i).getStart();
            iv[2 * i + 1] = ivs.get(i).getEnd();
        }
        // A unit's intervals reach the contig's end (units stop at the next unit's cut), so a query through
        // the FeatureManager decoded every forced site from here on and its cache kept them all for the unit
        // (about 130 MB per worker for a whole-chromosome bulk). The spans come from forcedSpans() instead.
        final List<Long> f = new ArrayList<>();
        if (hcArgs.alleles != null) {
            final int[][] fs = forcedSpans().get(contig);
            if (fs != null) {
                final int[] sp = fs[0];
                final int n = sp.length / 2;
                for (final SimpleInterval x : ivs) {
                    // records overlapping x, in file order (as the FeatureManager's query returns them)
                    for (int i = firstEndingAtOrAfter(fs[1], x.getStart()); i < n && sp[2 * i] <= x.getEnd(); i++) {
                        if (sp[2 * i + 1] >= x.getStart()) {
                            f.add((long) sp[2 * i]);
                            f.add((long) sp[2 * i + 1]);
                        }
                    }
                }
            }
        }
        final long[] fa = new long[f.size()];
        for (int i = 0; i < fa.length; i++) {
            fa[i] = f.get(i);
        }
        rr.shard(contig, iv, fa);
    }

    /** forcedSpans(): per contig, {start0, end0, start1, end1, ...} in file order, and the running maximum of ends. */
    private volatile java.util.Map<String, int[][]> forcedSpans;

    /**
     * The forced-allele records' (start, end) by contig, in file order, read once and shared by the workers:
     * the records rustShard passes on (not filtered, unless --force-call-filtered-alleles).
     */
    private java.util.Map<String, int[][]> forcedSpans() {
        final java.util.Map<String, int[][]> m = forcedSpans;
        if (m != null) {
            return m;
        }
        synchronized (this) {
            if (forcedSpans == null) {
                final java.util.Map<String, List<Integer>> acc = new java.util.LinkedHashMap<>();
                try (org.broadinstitute.hellbender.engine.FeatureDataSource<VariantContext> src =
                             new org.broadinstitute.hellbender.engine.FeatureDataSource<>(hcArgs.alleles, 0, VariantContext.class)) {
                    for (final VariantContext vc : src) {
                        if (hcArgs.forceCallFiltered || vc.isNotFiltered()) {
                            final List<Integer> l = acc.computeIfAbsent(vc.getContig(), c -> new ArrayList<>());
                            l.add(vc.getStart());
                            l.add(vc.getEnd());
                        }
                    }
                }
                final java.util.Map<String, int[][]> out = new java.util.HashMap<>();
                for (final java.util.Map.Entry<String, List<Integer>> e : acc.entrySet()) {
                    final int[] a = new int[e.getValue().size()];
                    final int[] pm = new int[a.length / 2];
                    for (int i = 0; i < a.length; i++) {
                        a[i] = e.getValue().get(i);
                    }
                    for (int i = 0; i < pm.length; i++) {
                        if (i > 0 && a[2 * i] < a[2 * i - 2]) {
                            throw new UserException("--alleles " + hcArgs.alleles.getFeaturePath() + " is not sorted at "
                                    + e.getKey() + ":" + a[2 * i]);
                        }
                        pm[i] = Math.max(i > 0 ? pm[i - 1] : Integer.MIN_VALUE, a[2 * i + 1]);
                    }
                    out.put(e.getKey(), new int[][] {a, pm});
                }
                forcedSpans = out;
            }
            return forcedSpans;
        }
    }

    /** The first record whose end (or an earlier record's) reaches pos: no record before it overlaps pos or later. */
    private static int firstEndingAtOrAfter(final int[] pm, final int pos) {
        int lo = 0, hi = pm.length;
        while (lo < hi) {
            final int mid = (lo + hi) >>> 1;
            if (pm[mid] < pos) lo = mid + 1; else hi = mid;
        }
        return lo;
    }

    private static Object field(final Object o, final Class<?> c, final String name) throws ReflectiveOperationException {
        final java.lang.reflect.Field f = c.getDeclaredField(name);
        f.setAccessible(true);
        return f.get(o);
    }

    private static Object staticField(final Class<?> c, final String name) throws ReflectiveOperationException {
        return field(null, c, name);
    }

    /** scantk.rustReads (tests): a worker's reads from htslib through the Rust launcher (see RustReads). */
    private RustReads rustReads() {
        return new RustReads(ScantkEngineAccess.readPathStrings(this), ScantkEngineAccess.referencePathString(this),
                getHeaderForReads());
    }

    private Worker newWorker(final SAMFileHeader header) {
        final List<Branch> bs = new ArrayList<>();
        for (final Branch t : branches) {
            final Branch b = new Branch(t.mmq, t.path);
            buildEngine(b, header);
            bs.add(b);
        }
        final Worker w = new Worker(bs, RustReads.ON ? rustReads() : ScantkEngineAccess.newReads(this), ScantkEngineAccess.newReference(this),
                ScantkEngineAccess.newFeatures(this));
        w.swapRandom = false;
        return w;
    }

    /** One pass over each contig's reads, feeding every engine (see the class comment). */
    @Override
    public void traverse() {
        final SAMFileHeader header = getHeaderForReads();
        final ReferenceDataSource reference = ScantkEngineAccess.reference(this);
        final List<SimpleInterval> intervals = hasUserSuppliedIntervals()
                ? ScantkEngineAccess.userIntervals(this)
                : IntervalUtils.getAllIntervalsForReference(header.getSequenceDictionary());

        if (threads > 1) {
            runThreaded(IntervalUtils.groupIntervalsByContig(intervals), header);
            logSummaries();
            return;
        }
        for (final List<SimpleInterval> contigIntervals : IntervalUtils.groupIntervalsByContig(intervals)) {
            if (perContigRandomState) {
                // each contig as if run alone: whole chromosomes give the same output however they are grouped
                for (final Branch b : branches) {
                    b.random = b.startRandom;
                }
                if (main.lowStartRandom != null) {
                    main.lowRandom = main.lowStartRandom;
                }
            }
            if (unitSize <= 0) {
                main.runPipelines(contigIntervals, null, header, reference);
            } else {
                runUnits(contigIntervals, header, reference);
            }
            flushIReads();
        }
        logSummaries();
    }

    private void logSummaries() {
        if (RustReads.ON) {
            logger.info("scantk.rustReads: reads from htslib; " + RustReads.CHECKED.get()
                    + " branch reads checked against Rust's filters and downsampling, all equal");
            logger.info("scantk.rustReads: " + RustReads.REGIONS.get() + " assembly regions equal (span, activity, reads)");
            logger.info("scantk.rustReads: inactive regions: " + RustReads.REF_REGIONS.get() + " regions, "
                    + RustReads.REF_RECORDS.get() + " reference records equal");
            logger.info("scantk.rustReads: activity at " + RustReads.ACT_N.get() + " positions: " + RustReads.ACT_EXACT.get()
                    + " equal, " + RustReads.ACT_ULP.get() + " within 1e-12; " + RustReads.ACT_FORCED.get() + " forced (not compared)");
        }
        for (int k = 0; k < branches.size(); k++) {
            if (workers.size() == 1) {
                logger.info("MAPQ " + branches.get(k).mmq + ": " + branches.get(k).readFilter.getSummaryLine());
            } else {
                long n = 0;
                for (final Worker w : workers) {
                    n += w.branches.get(k).readFilter.getFilteredCount();
                }
                logger.info("MAPQ " + branches.get(k).mmq + ": " + n + " reads filtered (" + workers.size()
                        + " threads; units overlap, so reads near cuts count twice)");
            }
        }
        if (lowMmq >= 0) {
            logger.info("AD_MMQ" + lowMmq + ": " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.summary());
        }
        if (countPairsOnce) {
            logger.info("--count-pairs-once: " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.summary());
        }
    }

    /** --unit-size: the contig as work units, each traversed alone; checks every handover (see Unit). */
    private void runUnits(final List<SimpleInterval> contigIntervals, final SAMFileHeader header,
                          final ReferenceDataSource reference) {
        final List<Unit> units = makeUnits(contigIntervals);
        final int nb = branches.size();
        final int[] prevCutTo = new int[nb];
        final List<List<int[]>> prevTail = new ArrayList<>();
        final StringBuilder cuts = new StringBuilder();
        for (final Unit u : units) {
            main.runPipelines(u.intervals, u, header, reference);
            for (int k = 0; k < nb; k++) {
                final Branch b = branches.get(k);
                if (u.index > 0) {
                    checkHandover(b.mmq, u, prevCutTo[k], prevTail.get(k), b.cutFrom, b.head);
                }
                prevCutTo[k] = b.cutTo;
                if (prevTail.size() <= k) {
                    prevTail.add(new ArrayList<>());
                }
                prevTail.set(k, new ArrayList<>(b.tail));
            }
            if (u.next != null) {
                cuts.append(cuts.length() == 0 ? "" : ",").append(branches.get(0).cutTo);
            }
        }
        logger.info("scantk hc: " + contigIntervals.get(0).getContig() + " in " + units.size() + " units, cuts (MAPQ "
                + branches.get(0).mmq + ") at " + cuts);
    }

    /** A contig's units: --unit-size (or random lengths), or with --threads and no size, from the span and threads. */
    private List<Unit> makeUnits(final List<SimpleInterval> contigIntervals) {
        final int pad = assemblyRegionArgs.assemblyRegionPadding;
        final int lo = contigIntervals.get(0).getStart();
        final int hi = contigIntervals.get(contigIntervals.size() - 1).getEnd();
        final int size = unitSize > 0 ? unitSize
                : (int) Math.max(50_000L, Math.min(1_000_000L, (hi - lo + 1L) / (16L * threads)));
        final List<Unit> units = new ArrayList<>();
        units.add(new Unit(0, lo, lo, contigIntervals, pad));
        for (int x = lo; ; ) {
            x += unitRandom == null ? size : 1 + unitRandom.nextInt(2 * size);
            if (x > hi) {
                break;
            }
            final Unit v = new Unit(units.size(), Math.max(lo, x - UNIT_LEAD), x, contigIntervals, pad);
            if (v.intervals.isEmpty()) {
                break;
            }
            units.get(units.size() - 1).next = v;
            units.add(v);
        }
        return units;
    }

    /** Encoded VCF lines of one branch, up to CHUNK_BYTES, with their coordinates for the index. */
    private static final class Chunk {
        byte[] bytes = new byte[1 << 16];
        int used;
        int[] end = new int[1024], start = new int[1024], stop = new int[1024];   // per record: end offset, VCF start, VCF end
        int n;
        byte[] z;     // Bgzf: the lines as whole BGZF blocks (bytes and end then null)
        long[] rel;   // Bgzf: each record's virtual offset from the first block

        /** Bytes held (compressed when compressed). */
        int held() {
            return z != null ? z.length : used;
        }

        void add(final byte[] line, final int vcfStart, final int vcfEnd) {
            if (used + line.length > bytes.length) {
                bytes = java.util.Arrays.copyOf(bytes, Math.max(2 * bytes.length, used + line.length));
            }
            System.arraycopy(line, 0, bytes, used, line.length);
            used += line.length;
            if (n == end.length) {
                end = java.util.Arrays.copyOf(end, 2 * n);
                start = java.util.Arrays.copyOf(start, 2 * n);
                stop = java.util.Arrays.copyOf(stop, 2 * n);
            }
            end[n] = used;
            start[n] = vcfStart;
            stop[n] = vcfEnd;
            n++;
        }
    }

    /**
     * A worker's BGZF compressor for one branch (BGZF output only): a chunk's lines become whole BGZF blocks
     * (htsjdk's BlockCompressedOutputStream with the writer's defaults) on the worker, so the writer only
     * copies them and a finished unit waiting for its turn holds compressed bytes.
     */
    static final class Bgzf {
        private static final class Buf extends java.io.ByteArrayOutputStream {
            byte[] buf() { return buf; }
        }
        private final Buf buf = new Buf();
        private final htsjdk.samtools.util.BlockCompressedOutputStream z =
                new htsjdk.samtools.util.BlockCompressedOutputStream(buf, (java.nio.file.Path) null);

        /** Compresses c's lines into c.z (whole blocks) with each record's virtual offset in c.rel; drops the lines. */
        void compress(final Chunk c) {
            try {
                buf.reset();
                final long base = z.getFilePointer();   // block-aligned: every compress ends with a flush
                c.rel = new long[c.n];
                int off = 0;
                for (int j = 0; j < c.n; j++) {
                    c.rel[j] = z.getFilePointer() - base;
                    z.write(c.bytes, off, c.end[j] - off);
                    off = c.end[j];
                }
                z.flush();
            } catch (final java.io.IOException ex) {
                throw new htsjdk.samtools.util.RuntimeIOException("scantk: BGZF compression", ex);
            }
            c.z = java.util.Arrays.copyOf(buf.buf(), buf.size());
            c.bytes = null;
            c.end = null;
        }
    }

    /** Chunk size: a full chunk is handed to the writer's queue for its unit (property for tests only). */
    private static final int CHUNK_BYTES = Integer.getInteger("scantk.hc.chunkBytes", 1 << 20);

    /** Workers compress their output (BGZF outputs; property for tests only: false = the writer compresses). */
    private static final boolean WORKER_BGZF = !"false".equals(System.getProperty("scantk.hc.workerBgzf"));

    /** A unit that is not yet the writer's waits once it holds this much encoded output (property for tests only). */
    private static final long UNIT_BUFFER_CAP = Long.getLong("scantk.hc.unitBufferCap", 256L << 20);

    /**
     * A unit's called regions: each branch's records as encoded VCF lines (encoded on the worker; about
     * 130 bytes a record instead of a VariantContext) in chunks of CHUNK_BYTES; I-read inputs; and each
     * branch's cuts for the handover check. Full chunks go to a queue that the writer drains once the
     * unit is the next to write (`head`), so a long unit (one that spans an N gap or a centromere, where
     * no cut can be placed) streams to the output instead of being held whole. A unit that is not yet the
     * head waits once it holds UNIT_BUFFER_CAP; the head never waits, so the run always progresses.
     */
    private static final class UnitOutput implements Sink {
        final Unit unit;
        final int nb;
        List<Branch> branches;   // the worker's (for their encoders)
        final Chunk[] cur;
        final List<java.util.ArrayDeque<Chunk>> full = new ArrayList<>();   // guarded by this
        long held;               // bytes in `full`, guarded by this
        boolean head;            // guarded by this
        boolean done;            // guarded by this
        final List<List<SimpleInterval>> spans = new ArrayList<>();
        final List<IPart> iparts = new ArrayList<>();
        final int[] cutFrom, cutTo;
        final List<List<int[]>> head0 = new ArrayList<>(), tail = new ArrayList<>();

        UnitOutput(final Unit unit, final int nb) {
            this.unit = unit;
            this.nb = nb;
            cur = new Chunk[nb];
            cutFrom = new int[nb];
            cutTo = new int[nb];
            for (int k = 0; k < nb; k++) {
                cur[k] = new Chunk();
                full.add(new java.util.ArrayDeque<>());
                spans.add(new ArrayList<>());
            }
        }

        @Override
        public void region(final int k, final AssemblyRegion region, final List<VariantContext> recs, final IPart ip) {
            final htsjdk.variant.vcf.VCFEncoder enc = branches.get(k).encoder;
            for (final VariantContext vc : recs) {
                cur[k].add((enc.encode(vc) + "\n").getBytes(htsjdk.variant.vcf.VCFEncoder.VCF_CHARSET), vc.getStart(), vc.getEnd());
                if (cur[k].used >= CHUNK_BYTES) {
                    pass(k);
                }
            }
            spans.get(k).add(region.getSpan());
            if (ip != null) {
                iparts.add(ip);
            }
        }

        /** Hands branch k's current chunk to the writer's queue; waits while over the cap and not the head. */
        private void pass(final int k) {
            compress(k);
            passLocked(k);
        }

        /** Bgzf: compress branch k's current chunk on this (the worker's) thread. */
        private void compress(final int k) {
            final Bgzf z = branches.get(k).bgzf;
            if (z != null && cur[k].n > 0) {
                z.compress(cur[k]);
            }
        }

        private synchronized void passLocked(final int k) {
            full.get(k).add(cur[k]);
            held += cur[k].held();
            cur[k] = new Chunk();
            notifyAll();
            try {
                while (!head && held >= UNIT_BUFFER_CAP) {
                    wait();
                }
            } catch (final InterruptedException ex) {
                Thread.currentThread().interrupt();
                throw new IllegalStateException("scantk hc: interrupted", ex);
            }
        }

        void finish(final List<Branch> bs) {
            for (int k = 0; k < bs.size(); k++) {
                final Branch b = bs.get(k);
                cutFrom[k] = b.cutFrom;
                cutTo[k] = b.cutTo;
                head0.add(new ArrayList<>(b.head));
                tail.add(new ArrayList<>(b.tail));
            }
            for (int k = 0; k < nb; k++) {
                compress(k);
            }
            synchronized (this) {
                for (int k = 0; k < nb; k++) {
                    if (cur[k].n > 0) {
                        full.get(k).add(cur[k]);
                        held += cur[k].held();
                        cur[k] = new Chunk();
                    }
                }
                done = true;
                notifyAll();
            }
        }

        /** Writer side: marks this unit the head; then each call returns the chunks queued so far (null when done). */
        synchronized List<java.util.ArrayDeque<Chunk>> take(final java.util.concurrent.Future<?> f) throws InterruptedException {
            if (!head) {
                head = true;
                notifyAll();
            }
            while (held == 0 && !done) {
                if (f.isDone()) {
                    return null;   // failed: the caller's get() throws
                }
                wait(200);
            }
            if (held == 0) {
                return null;
            }
            final List<java.util.ArrayDeque<Chunk>> got = new ArrayList<>();
            for (int k = 0; k < nb; k++) {
                got.add(new java.util.ArrayDeque<>(full.get(k)));
                full.get(k).clear();
            }
            held = 0;
            notifyAll();
            return got;
        }
    }

    /**
     * --threads: every contig's units on a pool of workers (each with its own engines and sources);
     * this thread writes the units in order as they complete, checking every handover. At most
     * 4 x threads units are in flight (a slow unit holds back the writer, not the workers), so the held
     * output stays bounded.
     */
    private void runThreaded(final List<List<SimpleInterval>> contigs, final SAMFileHeader header) {
        final java.util.concurrent.BlockingQueue<Worker> idle = new java.util.concurrent.LinkedBlockingQueue<>();
        idle.add(main);
        while (workers.size() < threads) {
            final Worker w = newWorker(header);
            workers.add(w);
            idle.add(w);
        }
        main.swapRandom = false;
        final List<htsjdk.variant.variantcontext.writer.ScantkRawVcf> raw = new ArrayList<>();
        for (final Branch b : branches) {
            raw.add(new htsjdk.variant.variantcontext.writer.ScantkRawVcf(b.writer));
        }
        for (final Worker w : workers) {
            for (int k = 0; k < branches.size(); k++) {
                w.branches.get(k).encoder = raw.get(k).newEncoder();
                w.branches.get(k).bgzf = raw.get(k).isBgzf() && WORKER_BGZF ? new Bgzf() : null;
            }
        }
        final List<Unit> all = new ArrayList<>();
        final List<Integer> contigEnd = new ArrayList<>();   // index in `all` of each contig's last unit
        for (final List<SimpleInterval> c : contigs) {
            all.addAll(makeUnits(c));
            contigEnd.add(all.size() - 1);
        }
        logger.info("scantk hc: " + threads + " threads, " + all.size() + " units over " + contigs.size() + " contig(s)");
        // -Dscantk.histoEvery=SECONDS (tests): the live heap's largest classes on stderr every SECONDS
        final long histoEvery = Long.getLong("scantk.histoEvery", 0L);
        if (histoEvery > 0) {
            final Thread h = new Thread(() -> {
                try {
                    final javax.management.ObjectName dc = new javax.management.ObjectName("com.sun.management:type=DiagnosticCommand");
                    final javax.management.MBeanServer ms = java.lang.management.ManagementFactory.getPlatformMBeanServer();
                    final long t0 = System.nanoTime();
                    while (true) {
                        Thread.sleep(histoEvery * 1000L);
                        final String out = (String) ms.invoke(dc, "gcClassHistogram", new Object[] {new String[0]},
                                new String[] {String[].class.getName()});
                        final String[] lines = out.split("\n");
                        final StringBuilder sb = new StringBuilder(String.format("SCANTK_HISTO %.0f s%n", (System.nanoTime() - t0) / 1e9));
                        for (int i = 0; i < Math.min(lines.length, 22); i++) sb.append(lines[i]).append('\n');
                        sb.append(lines[lines.length - 1]).append('\n');
                        System.err.print(sb);
                    }
                } catch (final InterruptedException e) {
                    Thread.currentThread().interrupt();
                } catch (final Exception e) {
                    System.err.println("SCANTK_HISTO failed: " + e);
                }
            }, "scantk-histo");
            h.setDaemon(true);
            h.start();
        }
        // GKL's initNative set flush-to-zero on this thread only (MXCSR is per thread): give the
        // workers the same state, else GKL's AVX PairHMM is several times slower on them.
        final int ftz = Fpu.threadFtz();
        logger.info("scantk hc: flush-to-zero on the calling thread: " + (ftz < 0 ? "unknown" : ftz == 1 ? "on" : "off")
                + (ftz >= 0 ? " (copied to workers)" : ""));
        if (ftz < 0 && threads > 1) {
            logger.warn("scantk hc: scantk's native library is missing (make build/libscantkhc.so), so workers run "
                    + "GKL's PairHMM without flush-to-zero: several times the CPU (same output)");
        }
        final java.util.concurrent.ExecutorService pool = java.util.concurrent.Executors.newFixedThreadPool(threads, r -> {
            final Thread t = new Thread(() -> {
                if (ftz >= 0) {
                    Fpu.setFtz(ftz == 1);
                }
                r.run();
            }, "scantk-hc-worker");
            t.setDaemon(true);
            return t;
        });
        final int nb = branches.size();
        final java.util.ArrayDeque<java.util.concurrent.Future<UnitOutput>> inFlight = new java.util.ArrayDeque<>();
        final java.util.ArrayDeque<UnitOutput> outs = new java.util.ArrayDeque<>();
        int submitted = 0;
        UnitOutput prev = null;
        final StringBuilder cuts = new StringBuilder();
        try {
            for (int i = 0; i < all.size(); i++) {
                while (submitted < all.size() && inFlight.size() < 4 * threads) {
                    final Unit u = all.get(submitted++);
                    final UnitOutput uo = new UnitOutput(u, nb);
                    outs.add(uo);
                    inFlight.add(pool.submit(() -> {
                        final Worker w = idle.take();
                        try {
                            uo.branches = w.branches;
                            w.sink = uo;
                            w.runPipelines(u.intervals, u, header, w.reference);
                            uo.finish(w.branches);
                            return uo;
                        } finally {
                            w.sink = direct;
                            idle.put(w);
                        }
                    }));
                }
                final java.util.concurrent.Future<UnitOutput> fut = inFlight.poll();
                final UnitOutput out = outs.poll();
                final String contig = out.unit.intervals.get(0).getContig();
                try {
                    // write this unit's chunks as they come (records are written before its handover check;
                    // a failed check stops the run)
                    for (List<java.util.ArrayDeque<Chunk>> got; (got = out.take(fut)) != null; ) {
                        for (int k = 0; k < nb; k++) {
                            for (final Chunk c : got.get(k)) {
                                if (c.z != null) {
                                    raw.get(k).addBlocks(contig, c.n, c.start, c.stop, c.rel, c.z, c.z.length);
                                    continue;
                                }
                                int off = 0;
                                for (int j = 0; j < c.n; j++) {
                                    raw.get(k).add(contig, c.start[j], c.stop[j], c.bytes, off, c.end[j] - off);
                                    off = c.end[j];
                                }
                            }
                        }
                    }
                    fut.get();
                } catch (final java.util.concurrent.ExecutionException ex) {
                    final Throwable c = ex.getCause();
                    if (c instanceof RuntimeException) {
                        throw (RuntimeException) c;
                    }
                    throw new IllegalStateException("scantk hc: worker failed", c);
                } catch (final InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    throw new IllegalStateException("scantk hc: interrupted", ex);
                }
                final Unit u = out.unit;
                for (int k = 0; k < nb; k++) {
                    if (u.index > 0) {
                        checkHandover(branches.get(k).mmq, u, prev.cutTo[k], prev.tail.get(k), out.cutFrom[k], out.head0.get(k));
                    }
                    if (k == 0) {
                        for (final SimpleInterval sp : out.spans.get(k)) {
                            progressMeter.update(sp);
                        }
                    }
                }
                for (final IPart ip : out.iparts) {
                    collectIReads(ip.reads, ip.quals, ip.flags, ip.events);
                }
                if (u.next != null) {
                    cuts.append(cuts.length() == 0 ? "" : ",").append(out.cutTo[0]);
                }
                prev = out;
                if (contigEnd.contains(i)) {
                    flushIReads();
                    logger.info("scantk hc: " + u.intervals.get(0).getContig() + " in " + (u.index + 1)
                            + " units, cuts (MAPQ " + branches.get(0).mmq + ") at " + cuts);
                    cuts.setLength(0);
                    prev = null;
                }
            }
        } finally {
            pool.shutdownNow();
            // let workers leave native code before closeTool closes their readers (a failing run's
            // cleanup must not pull a Rust reader from under a worker)
            try {
                if (!pool.awaitTermination(120, java.util.concurrent.TimeUnit.SECONDS)) {
                    logger.warn("scantk hc: workers still running 120 s after the traversal stopped");
                }
            } catch (final InterruptedException e) {
                Thread.currentThread().interrupt();
            }
        }
    }

    /** The neighbouring units agree: the same cut, and the same region boundaries after it. */
    private static void checkHandover(final int mmq, final Unit u, final int prevCutTo, final List<int[]> prevTail,
                                      final int cutFrom, final List<int[]> head) {
        String why = null;
        if (prevCutTo != cutFrom) {
            why = "previous unit cut at " + prevCutTo + ", this unit starts at " + cutFrom;
        } else if (prevCutTo >= 0) {
            final List<int[]> h = new ArrayList<>();
            for (final int[] x : head) {
                if (x[0] < prevCutTo + UNIT_VERIFY) {
                    h.add(x);
                }
            }
            if (h.size() != prevTail.size()) {
                why = "region counts after the cut differ: " + prevTail.size() + " vs " + h.size();
            } else {
                for (int i = 0; i < h.size(); i++) {
                    if (!java.util.Arrays.equals(h.get(i), prevTail.get(i))) {
                        why = "region " + java.util.Arrays.toString(prevTail.get(i)) + " vs " + java.util.Arrays.toString(h.get(i));
                        break;
                    }
                }
            }
        }
        if (why != null) {
            throw new IllegalStateException("scantk hc: unit " + u.index + " (MAPQ " + mmq + ", "
                    + u.intervals.get(0).getContig() + ", core from " + u.s + "): handover check failed: " + why);
        }
    }

    /** I-read inputs of one called region (first engine only). */
    private static final class IPart {
        final List<GATKRead> reads;
        final List<byte[]> quals;
        final java.util.Map<String, Integer> flags;
        final java.util.Map<String, java.util.TreeSet<String>> events;

        IPart(final List<GATKRead> reads, final List<byte[]> quals, final java.util.Map<String, Integer> flags,
              final java.util.Map<String, java.util.TreeSet<String>> events) {
            this.reads = reads;
            this.quals = quals;
            this.flags = flags;
            this.events = events;
        }
    }

    /** Where a worker's called regions go: straight to the outputs, or into a unit's buffer. */
    private interface Sink {
        void region(int k, AssemblyRegion region, List<VariantContext> records, IPart ip);
    }

    /** The outputs, in traversal order (one thread, or the writer replaying units in order). */
    private void write(final int k, final SimpleInterval span, final List<VariantContext> records, final IPart ip) {
        final VariantContextWriter w = branches.get(k).writer;
        for (final VariantContext vc : records) {
            w.add(vc);
        }
        if (ip != null) {
            collectIReads(ip.reads, ip.quals, ip.flags, ip.events);
        }
        if (k == 0) {
            progressMeter.update(span);
        }
    }

    private final Sink direct = (k, region, records, ip) -> write(k, region.getSpan(), records, ip);

    /**
     * Everything one traversal owns: its engines (one Branch per MAPQ threshold), its reads,
     * reference and feature sources, the lower-MAPQ stream and the current unit. The first worker
     * uses the tool's own engines and sources; with --threads each further worker has its own.
     */
    private final class Worker {
        final List<Branch> branches;
        final org.broadinstitute.hellbender.engine.ReadsDataSource reads;
        final ReferenceDataSource reference;
        final org.broadinstitute.hellbender.engine.FeatureManager features;
        LowReads low = null;
        RandomState lowRandom = null;
        RandomState lowStartRandom = null;
        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.Config lowConfig = null;
        Unit unit = null;
        ReadTee unitTee = null;
        Sink sink = direct;
        boolean swapRandom = true;   // GATK's global random state per engine (one thread only)
        boolean refCheck;            // scantk.rustReads: check inactive regions' reference records (piece D)

        Worker(final List<Branch> branches, final org.broadinstitute.hellbender.engine.ReadsDataSource reads,
               final ReferenceDataSource reference, final org.broadinstitute.hellbender.engine.FeatureManager features) {
            this.branches = branches;
            this.reads = reads;
            this.reference = reference;
            this.features = features;
            if (lowMmq >= 0) {
                lowConfig = new org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.Config(
                        branches.get(0).engine, lowMmq, lowScoringMin);
            }
        }

        /** One traversal of intervals (one contig's, or a unit's) feeding every engine. */
        private void runPipelines(final List<SimpleInterval> ivs, final Unit u, final SAMFileHeader header,
                                  final ReferenceDataSource reference) {
            // No transformers, filter or downsampler: raw reads in the shard's padded intervals.
            final MultiIntervalLocalReadShard shard = new MultiIntervalLocalReadShard(
                    ivs, assemblyRegionArgs.assemblyRegionPadding, reads);
            Iterator<GATKRead> raw = shard.iterator();
            if (u != null) {
                // the reach of reads that start before a unit's first padded position (see Unit)
                final Iterator<GATKRead> inner = raw;
                raw = new Iterator<GATKRead>() {
                    @Override public boolean hasNext() { return inner.hasNext(); }
                    @Override public GATKRead next() {
                        final GATKRead r = inner.next();
                        if (r.getStart() < u.padStart) {
                            u.reach = Math.max(u.reach, r.getEnd());
                        }
                        if (u.next != null && r.getStart() < u.next.padStart && r.getEnd() >= u.next.padStart) {
                            u.nextReach = Math.max(u.nextReach, r.getEnd());
                        }
                        return r;
                    }
                };
            }
            final RustReads rr = reads instanceof RustReads ? (RustReads) reads : null;
            if (rr != null) {
                // piece B: the same branches in Rust (docs/notes/rust-hc.md), checked against GATK's below
                final int nb = branches.size() + (lowMmq >= 0 ? 1 : 0);
                final int[] mins = new int[nb], maxs = new int[nb];
                for (int k = 0; k < branches.size(); k++) {
                    mins[k] = branches.get(k).mmq;
                    maxs[k] = 256;
                }
                if (lowMmq >= 0) {
                    mins[nb - 1] = lowMmq;
                    maxs[nb - 1] = callMmq;
                }
                rr.configure(mins, maxs, Math.max(0, assemblyRegionArgs.maxReadsPerAlignmentStart));
                if (!rustConstsSet.contains(rr)) {
                    rustConsts(rr, branches.get(0).engine);
                    refCheck = rustRefConsts(rr, branches.get(0).engine, lowConfig);
                    rustRegionArgs(rr, header);
                    rustConstsSet.add(rr);
                }
                rustShard(rr, ivs, features);
            }
            // lean mode (scantk.rustLean, tests): Rust reads, builds the regions and computes inactive regions'
            // records; Java gets active regions with their reads (LeanRegions)
            final boolean lean = rr != null && RustReads.LEAN;
            if (lean) {
                if (activityRegions || assemblyRegionArgs.forceActive || iWriter != null || assemblyScreen != null
                        || debugRegion != null || regionLog != null || activityOnly || !refCheck) {
                    throw new UserException("scantk.rustLean: an option or setup lean mode does not support");
                }
                if (u != null) {
                    rr.setReach(u.padStart, u.next != null ? u.next.padStart : 0);
                }
            }
            final ReadTee tee = lean ? null : new ReadTee(raw, branches.size() + (lowMmq >= 0 ? 1 : 0));
            unit = u;
            unitTee = tee;
            if (lowMmq >= 0 && !lean) {
                // GATK's order as for the engines, on the reads between the two thresholds only
                final int lo = lowMmq;
                final int hi = callMmq;
                final int k = branches.size();
                tee.keepOnly(k, r -> r.getMappingQuality() >= lo && r.getMappingQuality() < hi);
                final ReadFilter lowFilter = makeReadFilter();
                Iterator<GATKRead> reads = tee.branch(k);
                reads = new ReadTransformingIterator(reads, makePreReadFilterTransformer());
                reads = new ReadFilteringIterator(reads, lowFilter.and(new ReadFilter() {
                    private static final long serialVersionUID = 1L;
                    @Override
                    public boolean test(final GATKRead read) {
                        return read.getMappingQuality() >= lo && read.getMappingQuality() < hi;
                    }
                }));
                reads = new ReadTransformingIterator(reads, makePostReadFilterTransformer());
                final ReadsDownsampler downsampler = createDownsampler();
                if (downsampler != null) {
                    reads = new ReadsDownsamplingIterator(reads, downsampler);
                }
                if (rr != null) {
                    reads = rr.check(reads, k, "MAPQ " + lo + "-" + (hi - 1));
                }
                low = new LowReads(reads);
            }

            for (int k = 0; k < branches.size(); k++) {
                final Branch b = branches.get(k);
                if (lean) {
                    b.rr = rr;
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext.setRefConfReads(b.engine, rr);
                    if (swapRandom) {
                        b.random.restore();
                    }
                    b.regions = new LeanRegions(rr, k, lowMmq >= 0 ? branches.size() : -1, header, ivs.get(0).getContig(), u);
                } else {
                // GATK's order (MultiIntervalLocalReadShard.iterator): pre-transform,
                // filter, post-transform, downsample.
                Iterator<GATKRead> reads = tee.branch(k);
                reads = new ReadTransformingIterator(reads, makePreReadFilterTransformer());
                final int mmq = b.mmq;
                reads = new ReadFilteringIterator(reads,
                        b.readFilter.and(new ReadFilter() {
                            private static final long serialVersionUID = 1L;
                            @Override
                            public boolean test(final GATKRead read) {
                                return read.getMappingQuality() >= mmq;
                            }
                        }));
                reads = new ReadTransformingIterator(reads, makePostReadFilterTransformer());
                OverflowTracker overflow = null;
                if (activityRegions) {
                    overflow = new OverflowTracker(reads, header, assemblyRegionArgs.maxReadsPerAlignmentStart);
                    reads = overflow;
                }
                final ReadsDownsampler downsampler = createDownsampler();
                if (downsampler != null) {
                    reads = new ReadsDownsamplingIterator(reads, downsampler);
                }
                if (rr != null) {
                    reads = rr.check(reads, k, "MAPQ " + mmq + "+");
                    b.rr = rr;
                }
                if (regionLog != null) {
                    final Iterator<GATKRead> inner = reads;
                    final long[] count = b.pulled;
                    reads = new Iterator<GATKRead>() {
                        @Override public boolean hasNext() { return inner.hasNext(); }
                        @Override public GATKRead next() { count[0]++; return inner.next(); }
                    };
                }
                if (swapRandom) {
                    b.random.restore();
                }
                if (activityRegions) {
                    final java.util.Map<String, ActivityFile.CompactReader> files = new java.util.HashMap<>();
                    for (final String prefix : activityReplay) {
                        final ActivityFile.CompactReader f =
                                new ActivityFile.CompactReader(prefix + ".mmq" + b.mmq + ".pl.gz");
                        files.put(f.sample, f);
                    }
                    if (b.fileRegions != null) {
                        logger.info("E2 MAPQ " + b.mmq + ": " + b.fileRegions.summary());
                        b.fileRegions.close();
                    }
                    b.fileRegions = new FileActivityRegionIterator(reads, overflow, shard.getIntervals(), header,
                            reference, assemblyRegionArgs, b.engine, files);
                    b.regions = b.fileRegions;
                } else
                b.regions = new AssemblyRegionIterator(
                        new BranchShard(shard.getIntervals(), shard.getPaddedIntervals(), reads),
                        header, reference, features, b.activity != null ? b.activity
                                : rr != null ? new RustActivityCheck(new SampleSplitEvaluator(b.engine), rr, k, hcArgs.alleles, hcArgs.forceCallFiltered)
                                : new SampleSplitEvaluator(b.engine), assemblyRegionArgs,
                        shouldTrackPileupsForAssemblyRegions());
                if (rr != null && b.activity == null) {
                    b.regions = new RustRegionCheck(b.regions, rr, k);
                }
                }
                if (swapRandom) {
                    b.random = RandomState.capture();
                }
                b.position = -1;
                b.done = false;
                b.prevEnd = -1;
                b.prevActive = false;
                b.emitting = u == null || u.index == 0;
                b.verifying = false;
                b.cutFrom = -1;
                b.cutTo = -1;
                b.head.clear();
                b.tail.clear();
            }

            Branch next;
            while ((next = furthestBehind()) != null) {
                step(next, reference);
            }
            unit = null;
            unitTee = null;
        }

        /**
         * --unit-size: whether this branch calls and writes the region; tracks the cuts and, past the end
         * cut, the boundaries to compare with the next unit (uncalled), then stops the branch.
         */
        private boolean unitGate(final Branch b, final AssemblyRegion region) {
            final int q = region.getStart();
            final boolean flipStart = region.isActive() && !b.prevActive && b.prevEnd == q - 1;
            b.prevEnd = region.getEnd();
            b.prevActive = region.isActive();
            final int[] bounds = {q, region.getEnd(), region.isActive() ? 1 : 0};
            if (b.verifying) {
                if (q >= b.cutTo + UNIT_VERIFY) {
                    b.done = true;
                    if (unitTee != null) {
                        unitTee.drop(branches.indexOf(b));
                    }
                    return false;
                }
                b.tail.add(bounds);
                addHead(b, bounds);
                return false;
            }
            if (!b.emitting) {
                if (!flipStart || !unit.cutOk(q, unit.reach)) {
                    return false;
                }
                b.emitting = true;
                b.cutFrom = q;
            }
            if (unit.next != null && flipStart && unit.next.cutOk(q, unit.nextReach)) {
                b.emitting = false;
                b.verifying = true;
                b.cutTo = q;
                b.tail.add(bounds);
                addHead(b, bounds);
                return false;
            }
            addHead(b, bounds);
            return true;
        }

        private static void addHead(final Branch b, final int[] bounds) {
            if (b.cutFrom >= 0 && bounds[0] < b.cutFrom + UNIT_VERIFY) {
                b.head.add(bounds);
            }
        }

        private Branch furthestBehind() {
            Branch best = null;
            for (final Branch b : branches) {
                if (!b.done && (best == null || b.position < best.position)) {
                    best = b;
                }
            }
            return best;
        }

        /** --debug-region: dump the region's reads, then call it again under shifted identity hashes. */
        private void debugRegion(final Branch b, final AssemblyRegion region, final FeatureContext features,
                                 final ReferenceContext reference, final List<VariantContext> calls) {
            final String[] f = debugRegion.split(":");
            final int pos = Integer.parseInt(f[1]);
            if (!region.getContig().equals(f[0]) || pos < region.getStart() || pos > region.getEnd()) {
                return;
            }
            final int n = Integer.parseInt(f[2]);
            final String prefix = f[3] + ".mmq" + b.mmq;
            final SAMFileHeader header = getHeaderForReads().clone();
            header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
            try (htsjdk.samtools.SAMFileWriter w = new htsjdk.samtools.SAMFileWriterFactory()
                    .makeBAMWriter(header, false, new java.io.File(prefix + ".bam"))) {
                region.getReads().forEach(r -> w.addAlignment(r.convertToSAMRecord(header)));
            }
            final String want = describe(calls);
            try (java.io.PrintWriter log = new java.io.PrintWriter(new java.io.FileWriter(prefix + ".txt"))) {
                log.println("region\t" + region.getContig() + ":" + region.getStart() + "-" + region.getEnd()
                        + "\treads\t" + region.getReads().size());
                log.println("call0\t" + want);
                final RandomState saved = RandomState.capture();
                for (int i = 1; i <= n; i++) {
                    for (int k = 0; k < 7 * i; k++) {
                        System.identityHashCode(new Object());
                    }
                    saved.restore();
                    final String got = describe(b.engine.callRegion(region, features, reference));
                    log.println("repeat" + i + "\t" + (got.equals(want) ? "same" : "DIFFERENT\t" + got));
                }
                saved.restore();
            } catch (final java.io.IOException ex) {
                throw new UserException.CouldNotCreateOutputFile(prefix + ".txt", ex);
            }
        }

        private int[] indices(final List<GATKRead> reads) {
            final int[] x = new int[reads.size()];
            for (int i = 0; i < x.length; i++) {
                x[i] = RustReads.index(reads.get(i));
                if (x[i] < 0) {
                    throw new IllegalStateException("scantk.rustReads piece D: a region read without its query index");
                }
            }
            return x;
        }

        /** Piece D: Rust's reference records for this inactive region against the engine's (+ ScantkLowMq's). */
        private void checkRefConf(final Branch b, final AssemblyRegion region, final ReferenceContext referenceContext,
                                  final int[] hi, final int[] lo, final List<VariantContext> calls) {
            final SimpleInterval span = region.getSpan();
            final SimpleInterval padded = region.getPaddedSpan();
            final byte[] ref = referenceContext.getBases(padded).clone();
            for (int i = 0; i < ref.length; i++) {
                ref[i] = (byte) Character.toUpperCase((char) ref[i]);
            }
            final int[] o = b.rr.refConf(hi, lo, span.getStart(), span.getEnd(), padded.getStart(), padded.getEnd(), ref);
            final int n = span.size();
            if (calls.size() != n) {
                throw new IllegalStateException("scantk.rustReads piece D: " + span + " has " + calls.size() + " records, not " + n);
            }
            for (int i = 0; i < n; i++) {
                final VariantContext vc = calls.get(i);
                final htsjdk.variant.variantcontext.Genotype g = vc.getGenotype(0);
                final int[] ad = g.getAD();
                final int[] pl = g.getPL();
                final int j = 9 * i;
                boolean ok = vc.getStart() == span.getStart() + i && ad != null && pl != null && pl.length == 3
                        && ad[0] == o[j] && ad[1] == o[j + 1] && g.getDP() == o[j + 2] && g.getGQ() == o[j + 3]
                        && pl[0] == o[j + 4] && pl[1] == o[j + 5] && pl[2] == o[j + 6];
                String low = "";
                if (lo != null && ok) {
                    final Object la = g.getExtendedAttribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq));
                    final Object ld = g.getExtendedAttribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq));
                    final String want = "[" + (ad[0] + o[j + 7]) + ", " + (ad[1] + o[j + 8]) + "]";
                    final String wantDp = String.valueOf(g.getDP() + o[j + 7] + o[j + 8]);
                    ok = la != null && ld != null && la.toString().equals(want) && ld.toString().equals(wantDp);
                    low = " " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq) + " " + la + "/" + want + " " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq) + " " + ld + "/" + wantDp;
                }
                if (!ok) {
                    throw new IllegalStateException("scantk.rustReads piece D mismatch at " + vc.getContig() + ":" + vc.getStart()
                            + " (region " + span + ", padded " + padded + ", " + hi.length + " reads" + (lo == null ? "" : ", "
                            + lo.length + " lower-MAPQ") + "): GATK AD " + java.util.Arrays.toString(ad) + " DP " + g.getDP()
                            + " GQ " + g.getGQ() + " PL " + java.util.Arrays.toString(pl) + "; Rust AD [" + o[j] + ", " + o[j + 1]
                            + "] DP " + o[j + 2] + " GQ " + o[j + 3] + " PL [" + o[j + 4] + ", " + o[j + 5] + ", " + o[j + 6] + "]"
                            + " lowAD [" + o[j + 7] + ", " + o[j + 8] + "]" + low);
                }
            }
            RustReads.REF_REGIONS.incrementAndGet();
            RustReads.REF_RECORDS.addAndGet(n);
        }

        /**
         * Lean mode: an inactive region's reference records from Rust's numbers, as GATK's
         * makeReferenceConfidenceVariantContext and ScantkLowMq.addRef build them.
         */
        private List<VariantContext> leanRecords(final AssemblyRegion region, final int[] x) {
            final int n = region.getSpan().size();
            final List<VariantContext> out = new ArrayList<>(n);
            final String contig = region.getContig();
            final String sample = getHeaderForReads().getReadGroups().get(0).getSample();
            final String adKey = lowMmq >= 0 ? org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq) : null;
            final String dpKey = lowMmq >= 0 ? org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq) : null;
            for (int i = 0; i < n; i++) {
                final int j = 8 + 10 * i;
                final int pos = region.getStart() + i;
                final int base = x[j + 9] & 0xff;
                if (refAlleles[base] == null) {
                    final htsjdk.variant.variantcontext.Allele ref = htsjdk.variant.variantcontext.Allele.create((byte) base, true);
                    refAlleles[base] = java.util.Collections.unmodifiableList(
                            java.util.Arrays.asList(ref, htsjdk.variant.variantcontext.Allele.NON_REF_ALLELE));
                    refHoms[base] = java.util.Collections.unmodifiableList(
                            org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils.homozygousAlleleList(ref, 2));
                }
                final htsjdk.variant.variantcontext.VariantContextBuilder vcb = new htsjdk.variant.variantcontext.VariantContextBuilder(
                        "HC", contig, pos, pos, refAlleles[base]);
                final htsjdk.variant.variantcontext.GenotypeBuilder gb = new htsjdk.variant.variantcontext.GenotypeBuilder(sample, refHoms[base]);
                gb.AD(new int[] {x[j], x[j + 1]});
                gb.DP(x[j + 2]);
                gb.PL(new int[] {x[j + 4], x[j + 5], x[j + 6]});
                gb.GQ(x[j + 3]);
                if (adKey != null) {
                    gb.attribute(adKey, java.util.Arrays.asList(x[j] + x[j + 7], x[j + 1] + x[j + 8]));
                    gb.attribute(dpKey, x[j + 2] + x[j + 7] + x[j + 8]);
                }
                // the genotype's alleles are the record's own, so htsjdk's genotype check has nothing to find
                out.add(vcb.genotypesNoValidation(htsjdk.variant.variantcontext.GenotypesContext.create(gb.make()).immutable()).make());
            }
            return out;
        }

        /** leanRecords' per-base allele lists (ref + NON_REF, and the hom-ref genotype), built once per worker. */
        private final List<htsjdk.variant.variantcontext.Allele>[] refAlleles = newAlleleLists();
        private final List<htsjdk.variant.variantcontext.Allele>[] refHoms = newAlleleLists();

        @SuppressWarnings("unchecked")
        private List<htsjdk.variant.variantcontext.Allele>[] newAlleleLists() {
            return (List<htsjdk.variant.variantcontext.Allele>[]) new List<?>[256];
        }

        /** Calls one assembly region for one engine, with that engine's random state in place. */
        private void step(final Branch b, final ReferenceDataSource reference) {
            if (swapRandom) {
                b.random.restore();
            }
            if (!b.regions.hasNext()) {
                b.done = true;
            } else {
                final AssemblyRegion region = b.regions.next();
                if (assemblyRegionArgs.forceActive) {
                    ScantkEngineAccess.setIsActive(region, true);
                }
                if (unit != null && !unitGate(b, region)) {
                    b.position = region.getStart();
                    return;
                }
                final ReferenceContext referenceContext = new ReferenceContext(reference, region.getPaddedSpan());
                final FeatureContext featureContext = new FeatureContext(features, region.getPaddedSpan());
                final long seedBefore = b.regionLog != null ? RandomState.seedFingerprint() : 0;
                NativePairHMM.resetHaplotypes();
                b.ctx.beginRegion();
                if (assemblyScreen != null) {
                    if (screen == null) {
                        loadScreen();
                    }
                    final java.util.Set<String> keep = screenedSamples(region);
                    final SAMFileHeader h = getHeaderForReads();
                    final List<org.broadinstitute.hellbender.utils.read.GATKRead> drop = new java.util.ArrayList<>();
                    for (final org.broadinstitute.hellbender.utils.read.GATKRead r : region.getReads()) {
                        if (!keep.contains(org.broadinstitute.hellbender.utils.read.ReadUtils.getSampleName(r, h))) {
                            drop.add(r);
                        }
                    }
                    if (screenAssemblyOnly) {
                        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ScantkAssemblyScreen.set(b.ctx,
                                r -> keep.contains(org.broadinstitute.hellbender.utils.read.ReadUtils.getSampleName(r, h)));
                    } else {
                        region.removeAll(drop);
                    }
                }
                final boolean iReads = iWriter != null && b == branches.get(0);
                List<GATKRead> iOrig = null;
                List<byte[]> iQuals = null;
                if (iReads) {
                    iOrig = new ArrayList<>(region.getReads());
                    iQuals = new ArrayList<>(iOrig.size());
                    for (final GATKRead r : iOrig) {
                        iQuals.add(r.getBaseQualities());
                    }
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkIReads.begin(b.ctx);
                }
                // piece D: the region's reads (and lower-MAPQ reads) as Rust's query indices, before the engine clips them
                final LeanRegions leanRegions = b.regions instanceof LeanRegions ? (LeanRegions) b.regions : null;
                final boolean dCheck = refCheck && b.rr != null && !region.isActive() && !activityOnly && assemblyScreen == null
                        && leanRegions == null;
                int[] dHi = null;
                int[] dLo = null;
                if (dCheck) {
                    dHi = indices(region.getReads());
                }
                java.util.Map<String, Integer> iFlags = java.util.Collections.emptyMap();
                java.util.Map<String, java.util.TreeSet<String>> iEvents = java.util.Collections.emptyMap();
                List<VariantContext> calls;
                if (low != null && !activityOnly) {
                    // the lower-MAPQ stream has its own random state (its downsampler), like an engine
                    final RandomState mine = swapRandom ? RandomState.capture() : null;
                    if (swapRandom) {
                        lowRandom.restore();
                    }
                    final List<GATKRead> lowReads = low.overlapping(region.getPaddedSpan());
                    if (swapRandom) {
                        lowRandom = RandomState.capture();
                        mine.restore();
                    }
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.begin(b.ctx, lowConfig, lowReads, region);
                    if (dCheck) {
                        dLo = indices(lowReads);
                    }
                }
                final boolean leanLow = leanRegions != null && region.isActive() && lowConfig != null;
                if (leanLow) {
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.begin(b.ctx, lowConfig,
                            leanRegions.lastLow, region);
                }
                // ScantkPairs copied the raw reads in ScantkLowMq.begin above, so Rust may finalize (4f iii)
                if (leanRegions != null && region.isActive() && ScantkRustFinalize.MODE != 0 && !activityOnly) {
                    ScantkRustFinalize.apply(region, leanRegions.lastFinal, b.rr, hcArgs, getHeaderForReads());
                    if (org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.FLOW_CHECK) {   // 4g (ii)
                        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.flowBegin(region, getHeaderForReads());
                    }
                }
                if (leanRegions != null && !region.isActive() && !activityOnly
                        && org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.FLOW_CHECK) {   // 4g (iii)
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.flowInactive(b.rr);
                }
                try {
                    calls = activityOnly ? java.util.Collections.emptyList()
                            : leanRegions != null && !region.isActive() ? leanRecords(region, leanRegions.lastRecs)
                            : b.engine.callRegion(region, featureContext, referenceContext);
                    if (low != null || leanLow) {
                        calls = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.finish(b.ctx, calls);
                    }
                    if (leanRegions != null && region.isActive()) {   // SCANTK 4f (ii) check (no-op unless set)
                        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.recordsCheck(region, calls);
                    }
                } finally {
                    if (iReads) {
                        iEvents = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkIReads.events(b.ctx);
                        iFlags = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkIReads.finish(b.ctx);
                    }
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ScantkAssemblyScreen.clear(b.ctx);
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.clear(b.ctx);
                }
                if (dCheck) {
                    checkRefConf(b, region, referenceContext, dHi, dLo, calls);
                }
                if (debugRegion != null && region.isActive() && !activityOnly) {
                    debugRegion(b, region, featureContext, referenceContext, calls);
                }
                final int nhap = Math.max(0, b.ctx.haplotypeCount() - 1);
                final List<VariantContext> out = new ArrayList<>(calls.size());
                for (final VariantContext vc : calls) {
                    // variant records only: reference blocks stay as GATK writes them
                    final boolean variant = vc.getAlternateAlleles().stream().anyMatch(x -> !x.isNonRefAllele());
                    out.add(variant ? new htsjdk.variant.variantcontext.VariantContextBuilder(vc).attribute(HC_NHAP, nhap).make() : vc);
                }
                if (leanRegions != null) {   // SCANTK 4g check (no-op unless set)
                    if (b.encoder == null && b.checkEncoder == null) {
                        b.checkEncoder = new htsjdk.variant.variantcontext.writer.ScantkRawVcf(b.writer).newEncoder();
                    }
                    if (region.isActive()) {
                        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.linesCheck(region, out,
                                b.encoder != null ? b.encoder : b.checkEncoder);
                    }
                    org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkRustGeno.flowCheck(region, out,
                            b.encoder != null ? b.encoder : b.checkEncoder);
                }
                sink.region(branches.indexOf(b), region, out, iReads ? new IPart(iOrig, iQuals, iFlags, iEvents) : null);
                if (b.regionLog != null) {
                    b.regionLog.println(region.getContig() + "\t" + region.getStart() + "\t" + region.getEnd()
                            + "\t" + region.isActive() + "\t" + b.pulled[0] + "\t" + region.getReads().size()
                            + "\t" + seedBefore + "\t" + RandomState.seedFingerprint()
                            + "\t" + b.ctx.haplotypeCount() + "\t" + Long.toHexString(b.ctx.haplotypeFingerprint()));
                }
                b.position = region.getStart();
            }
            if (swapRandom) {
                b.random = RandomState.capture();
            }
        }
    }

    private void collectIReads(final List<GATKRead> reads, final List<byte[]> quals, final java.util.Map<String, Integer> flags,
                               final java.util.Map<String, java.util.TreeSet<String>> events) {
        for (int i = 0; i < reads.size(); i++) {
            final GATKRead r = reads.get(i);
            final String key = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkIReads.key(r);
            int f = flags.getOrDefault(key, 0);
            if (org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkIReads.cigarHasIndel(r)) {
                f |= org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkIReads.CIGAR_INDEL;
            }
            IRead have = iBuffer.get(key);
            if (have != null) {
                have.flags |= f;
            } else if (f != 0) {
                have = new IRead(r, quals.get(i), f);
                iBuffer.put(key, have);
            }
            final java.util.TreeSet<String> ev = events.get(key);
            if (have != null && ev != null) {
                if (have.events == null) {
                    have.events = new java.util.TreeSet<>();
                }
                have.events.addAll(ev);
            }
        }
    }

    private void flushIReads() {
        if (iWriter == null) {
            return;
        }
        for (final IRead ir : iBuffer.values()) {
            final htsjdk.samtools.SAMRecord rec = ir.read.convertToSAMRecord(iHeader);
            rec.setBaseQualities(ir.quals);
            rec.setAttribute("XI", ir.flags);
            if (ir.events != null) {
                rec.setAttribute("XE", String.join(";", ir.events));
            }
            iWriter.addAlignment(rec);
            iCounts[ir.flags & 15]++;
        }
        iBuffer.clear();
    }

    private static String describe(final List<VariantContext> calls) {
        final StringBuilder sb = new StringBuilder();
        for (final VariantContext vc : calls) {
            sb.append(vc.toStringDecodeGenotypes()).append(" | ");
        }
        return sb.toString();
    }

    @Override
    public void apply(final AssemblyRegion region, final ReferenceContext referenceContext,
                      final FeatureContext featureContext) {
        throw new IllegalStateException("scantk hc runs its own traversal");
    }

    @Override
    public void closeTool() {
        if (main != null && main.reads instanceof RustReads) {
            main.reads.close();   // the engine does not own it
        }
        for (final Worker w : workers) {
            if (w == main) {
                continue;
            }
            for (final Branch b : w.branches) {
                if (b.engine != null) {
                    b.engine.shutdown();
                }
            }
            w.reads.close();
            w.reference.close();
            if (w.features != null) {
                w.features.close();
            }
        }
        if (iWriter != null) {
            iWriter.close();
            logger.info("I reads by XI flags (1 hap indel, 2 informative, 4 CIGAR indel, 8 companion): "
                    + java.util.stream.IntStream.range(1, 16).mapToObj(i -> i + "=" + iCounts[i])
                            .collect(java.util.stream.Collectors.joining(" ")));
        }
        for (final Branch b : branches) {
            if (b.writer != null) {
                b.writer.close();
            }
            if (b.activity != null) {
                b.activity.finish();
            }
            if (b.fileRegions != null) {
                logger.info("E2 MAPQ " + b.mmq + ": " + b.fileRegions.summary());
                b.fileRegions.close();
            }
            if (b.regionLog != null) {
                b.regionLog.close();
            }
            if (b.engine != null) {
                b.engine.shutdown();
            }
        }
    }
}
