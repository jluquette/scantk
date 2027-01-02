package io.github.jluquette.scantk.hc;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.VariantContextUtils;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.NavigableSet;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.stream.Collectors;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.ArgumentCollection;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.CommandLinePluginDescriptor;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKAnnotationPluginDescriptor;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.cmdline.argumentcollections.DbsnpArgumentCollection;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.AssemblyRegionIterator;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.FeatureInput;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.GATKTool;
import org.broadinstitute.hellbender.engine.MultiIntervalLocalReadShard;
import org.broadinstitute.hellbender.engine.ReadsPathDataSource;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.ScantkEngineAccess;
import org.broadinstitute.hellbender.engine.filters.MappingQualityReadFilter;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsAnnotationArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsEngine;
import org.broadinstitute.hellbender.tools.walkers.ReferenceConfidenceVariantContextMerger;
import org.broadinstitute.hellbender.tools.walkers.annotator.Annotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.StandardAnnotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.StrandBiasBySample;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceMode;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ScantkAssemblyScreen;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ScantkHaplotypeReuse;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.downsampling.PositionalDownsampler;
import org.broadinstitute.hellbender.utils.downsampling.ReadsDownsamplingIterator;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.iterators.ReadFilteringIterator;
import org.broadinstitute.hellbender.utils.iterators.ReadTransformingIterator;
import htsjdk.samtools.SAMRecord;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import org.broadinstitute.hellbender.transformers.ReadTransformer;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

/**
 * scantk combine: the joint phase of two-phase calling (lean, single process; one MAPQ per run).
 *
 * Inputs per cell: its GVCF (BP_RESOLUTION, from scantk hc on the cell's BAM), its W CREV,
 * and its indel events (the evidence-window member). Stages, for each interval:
 *  1. candidates: every alt allele in any cell's GVCF, normalized to the longest REF there;
 *  2. one pileup pass over all cells' W reads counting, per cell, reads showing each candidate;
 *  3. filter: keep an allele if its finding cells' PL[0] sum reaches --min-finder-pl, or reads in
 *     another cell show it; a cell "lacks" a position when reads in it show a kept allele its
 *     GVCF does not hold;
 *  4. rescoring: each cell's lacking positions re-genotyped from its own W reads with HaplotypeCaller's
 *     engine (forced union alleles, no pruning, GVCF records), replacing its GVCF records there;
 *  5. indel intervals (union indels, padded): one multi-sample HaplotypeCaller pass, assembly only from
 *     cells whose indel windows overlap (every cell genotyped); its calls replace the merge inside;
 *  6. everywhere else, GATK's GenotypeGVCFs engine on the (patched) cell records, in process.
 * Without --cell-reads only stage 6 runs (CombineGVCFs + GenotypeGVCFs of the GVCFs).
 */
@CommandLineProgramProperties(
        summary = "Joint phase of scantk's two-phase calling: genotype per-cell GVCFs together in one process, "
                + "rescoring from W CREVs and reassembling at indels",
        oneLineSummary = "Joint genotyping from per-cell GVCFs and W CREVs (scantk two-phase calling)",
        programGroup = ShortVariantDiscoveryProgramGroup.class)
public final class ScantkCombine extends GATKTool {

    @Argument(fullName = "gvcf", doc = "A cell's GVCF (BP_RESOLUTION, indexed); one per cell")
    public List<String> gvcfs = new ArrayList<>();

    @Argument(fullName = "cell-reads", doc = "A cell's reads (W CREV: crev:PATH!/reads.cram), in --gvcf order",
              optional = true)
    public List<String> cellReads = new ArrayList<>();

    @Argument(fullName = "indel-events", doc = "A cell's indel events (TSV), in --gvcf order. Without them, the "
              + "events come from the CIGARs of the reads combine already reads (see --read-indel-events). "
              + "Kept for comparison; to be removed", optional = true)
    public List<String> indelEvents = new ArrayList<>();

    @Argument(fullName = "read-indel-events", doc = "Without --indel-events: take each cell's indel evidence "
              + "windows from the CIGAR indels of its reads, counted in the pileup pass (as indel_events.py: "
              + "mapped, primary or supplementary, not QC-fail or duplicate, MAPQ >= 60 when --mmq >= 60, else "
              + ">= 1). false: the cell's own GVCF indels only", optional = true)
    public boolean readIndelEvents = true;

    @Argument(fullName = "activity", doc = "A cell's approximate activity sidecar (scantk hc --activity-sidecar); "
            + "give one per cell, in any order, with --indel-regions sidecar", optional = true)
    public List<String> activity = new ArrayList<>();

    @Argument(fullName = "indel-regions", doc = "How joint reassembly regions are made: activity (from every cell's "
            + "pileups, as HaplotypeCaller), sidecar (from the cells' --activity files), or intervals (each indel "
            + "interval made active, cut at the maximum region size)", optional = true)
    public String indelRegions = "activity";

    private Map<String, ActivitySidecar.Reader> sidecars = null;

    @Argument(fullName = "mmq", doc = "Minimum mapping quality of the reads (as for the GVCFs)", optional = true)
    public int mmq = 20;

    @Argument(fullName = "hc-args", doc = "HaplotypeCaller arguments for rescoring and indel calling", optional = true)
    public String hcArgString = "--dont-use-soft-clipped-bases --min-base-quality-score 10";

    @Argument(fullName = "gatk-accuracy",
              doc = "Sets the accuracy options at once. default: --reassembly-scope indel, read gate on, "
                    + "--min-finder-pl 20, indel-interval screen on, --max-haplotypes 32. max: --reassembly-scope lacking --no-read-gate "
                    + "--min-finder-pl 0 --no-screen --max-haplotypes 128. "
                    + "Any of those options given on its own overrides the preset's value", optional = true)
    public String accuracy = "default";

    // The options below that --gatk-accuracy sets are null until given; resolveAccuracy() fills the
    // effective values (minFinderPl, noScreen, noReadGate, reassemblyScope, maxHaplotypes).

    @Argument(fullName = "min-finder-pl", doc = "Keep an allele if its finding cells' PL[0] sum reaches this "
              + "(--gatk-accuracy default: 20, max: 0)", optional = true)
    public Double minFinderPlArg = null;
    private double minFinderPl;

    @Argument(fullName = "indel-padding", doc = "Padding of union indels into indel intervals", optional = true)
    public int indelPadding = 50;

    @Argument(fullName = "window-padding", doc = "Padding of each cell's indel evidence windows", optional = true)
    public int windowPadding = 25;

    @Argument(fullName = "indel-min-qual", doc = "QUAL needed for indel-interval calls", optional = true)
    public double indelMinQual = 30;

    @Argument(fullName = "no-rescore", doc = "Skip rescoring", optional = true)
    public boolean noRescore = false;

    @Argument(fullName = "exclude-positions", doc = "Experimental: file of CONTIG<TAB>POS lines; every candidate allele "
              + "at these positions is dropped before the indel intervals and rescoring (status excluded)", optional = true)
    public String excludePositions = null;
    private java.util.Set<Integer> excluded = null;
    private long excludedAlleles = 0;

    @Argument(fullName = "no-indel", doc = "Skip the indel intervals", optional = true)
    public boolean noIndel = false;

    @Argument(fullName = "indel-score-drop", doc = "Experimental: reads of the joint indel stage left out of the "
              + "pair-HMM and genotyping after assembly: nonpart (samples the assembly screen left out), nooverlap (reads "
              + "overlapping no union allele of the region), noindel (reads with no I, D or S CIGAR op whose overlapped "
              + "union alleles are all indels). Dropped reads count nowhere, DP included", optional = true)
    public List<String> indelScoreDrop = new ArrayList<>();
    private long isdReads = 0, isdNonpart = 0, isdNooverlap = 0, isdNoindel = 0;

    @Argument(fullName = "no-screen", doc = "Assemble indel intervals from all cells (--gatk-accuracy max)",
              optional = true)
    public Boolean noScreenArg = null;
    private boolean noScreen;

    @Argument(fullName = "no-read-gate",
              doc = "Rescore a cell wherever its GVCF lacks a union allele, not only where its reads show it "
                    + "(--gatk-accuracy max)", optional = true)
    public Boolean noReadGateArg = null;
    private boolean noReadGate;

    @Argument(fullName = "reassembly-scope",
              doc = "Where joint reassembly (all cells genotyped) replaces the GVCF merge: indel (union indels), "
                    + "lacking (also union sites where some cell lacks an allele), all (the whole interval) "
                    + "(--gatk-accuracy default: indel, max: lacking)", optional = true)
    public String reassemblyScopeArg = null;
    private String reassemblyScope;

    @Argument(fullName = "reassembly-genotyping",
              doc = "Inside reassembly intervals: joint (every cell genotyped jointly against the pooled haplotypes; "
                    + "the calls replace the GVCF merge) or patch (pooled reads only assemble; cells lacking a union "
                    + "allele are scored alone against the pooled haplotypes and patched into the GVCF merge)",
              optional = true)
    public String reassemblyGenotyping = "joint";

    @Argument(fullName = "min-qual-bound",
              doc = "Drop a union allele from rescoring and reassembly when an upper bound on its joint QUAL is below "
                    + "this: the finders' GVCF PL[0] plus, for every other cell, its supporting reads times "
                    + "--qual-bound-read-phred. The allele still reaches the GVCF merge from its finders. 0: off",
              optional = true)
    public int minQualBound = 0;

    @Argument(fullName = "qual-bound-read-phred",
              doc = "Most evidence one supporting read can add, in phred, for --min-qual-bound", optional = true)
    public int qualBoundReadPhred = 45;

    @Argument(fullName = "max-haplotypes",
              doc = "Joint reassembly: most haplotypes taken from each assembly graph (HaplotypeCaller's "
                    + "--max-num-haplotypes-in-population). Calls from joint reassembly carry INFO "
                    + NHAP + " (non-reference haplotypes assembled in the region) and " + HAPCAP
                    + " (the region reached this limit). --gatk-accuracy default: 32 (an approximation); max: 128 "
                    + "(HaplotypeCaller's own default)", optional = true)
    public Integer maxHaplotypesArg = null;
    private int maxHaplotypes;

    static final String NHAP = "SCANTK_NHAP", HAPCAP = "SCANTK_HAPCAP";


    /** The effective accuracy options: each one given on its own, else --gatk-accuracy's value. */
    private void resolveAccuracy() {
        if (!"default".equals(accuracy) && !"max".equals(accuracy)) {
            throw new UserException.BadInput("--gatk-accuracy: default or max, not " + accuracy);
        }
        final boolean max = "max".equals(accuracy);
        minFinderPl = minFinderPlArg != null ? minFinderPlArg : (max ? 0 : 20);
        noScreen = noScreenArg != null ? noScreenArg : max;
        noReadGate = noReadGateArg != null ? noReadGateArg : max;
        reassemblyScope = reassemblyScopeArg != null ? reassemblyScopeArg : (max ? "lacking" : "indel");
        maxHaplotypes = maxHaplotypesArg != null ? maxHaplotypesArg : (max ? 128 : 32);
        logger.info(String.format("scantk combine: --gatk-accuracy %s: --reassembly-scope %s, read gate %s, "
                + "--min-finder-pl %s, indel-interval screen %s, --max-haplotypes %d",
                accuracy, reassemblyScope, noReadGate ? "off" : "on", minFinderPl, noScreen ? "off" : "on",
                maxHaplotypes));
    }

    @Argument(fullName = "screen-ref-gq",
              doc = "Joint reassembly: a cell whose GVCF has no variant record over an assembly region and GQ >= this "
                    + "at every record there is assembled but not genotyped by PairHMM; it gets 0/0 from its GVCF "
                    + "reference record in the region's calls. 0: off", optional = true)
    public int screenRefGq = 0;

    @Argument(fullName = "always-sample",
              doc = "A sample (e.g. the bulk) that is never screened: it assembles every joint-reassembly region, is "
                    + "rescored at every union allele its GVCF lacks (no read gate), and is never dropped by "
                    + "--screen-ref-gq. May be given more than once", optional = true)
    public List<String> alwaysSamples = new ArrayList<>();

    @Argument(fullName = "bulk-subthreshold-counts",
              doc = "Experimental (ireads-experiments.md section 29): the indel stage also reports calls below "
                    + "--indel-min-qual, and each --always-sample sample's AD at their alleles goes to --locus-metrics "
                    + "(bulk_*_after) for loci inside indel intervals. Changes output records too: calling at confidence 0 keeps alleles HC "
                    + "would trim, which changes other samples' counts at those sites (section 29)", optional = true)
    public boolean bulkSubthresholdCounts = false;

    @Argument(fullName = "count-pairs-once",
              doc = "AD and DP (and AD_MMQn/DP_MMQn) count the two mates of an overlapping read pair once (as scantk hc "
                    + "--count-pairs-once). Default off: every read counts, as GATK and classic SCAN2", optional = true)
    public boolean countPairsOnce = false;

    /** HaplotypeCaller arguments of the indel stage. */
    private String indelHcExtra() {
        return "--max-num-haplotypes-in-population " + maxHaplotypes
                + (bulkSubthresholdCounts ? " --standard-min-confidence-threshold-for-calling 0" : "");
    }

    /** An allele trimmed to its shortest form: common suffix, then common prefix (one base kept). */
    private static String normKey(final String sample, int pos, String ref, String alt) {
        while (ref.length() > 1 && alt.length() > 1 && ref.charAt(ref.length() - 1) == alt.charAt(alt.length() - 1)) {
            ref = ref.substring(0, ref.length() - 1);
            alt = alt.substring(0, alt.length() - 1);
        }
        while (ref.length() > 1 && alt.length() > 1 && ref.charAt(0) == alt.charAt(0)) {
            ref = ref.substring(1);
            alt = alt.substring(1);
            pos++;
        }
        return sample + "\t" + pos + "\t" + ref + "\t" + alt;
    }

    @Argument(fullName = "rescore-assembly",
              doc = "Rescoring a cell where its GVCF lacks a union allele: none (its reads scored against the reference "
                    + "with the union alleles inserted one at a time, no assembly) or pooled (assembly from its own reads, "
                    + "the other cells rescored in the region and --rescore-finders finders; only its own reads scored; "
                    + "one assembly per rescored cell and region) or shared (one assembly per region from the "
                    + "--always-sample samples and the --rescore-finders finders, capped by --max-haplotypes; every "
                    + "sample lacking a locus there is then scored, own reads only, against those haplotypes)",
              optional = true)
    public String rescoreAssembly = "none";

    @Argument(fullName = "rescore-finders",
              doc = "With --rescore-assembly pooled or shared: for each union allele a rescored sample lacks, the K cells "
                    + "holding it with the most GVCF AD for it also feed assembly (not scored)", optional = true)
    public int rescoreFinders = 0;
    private long helperRegions = 0, helperSamples = 0, helperReads = 0, rescoreRegions = 0;

    @Argument(fullName = "min-cell-alt-reads",
              doc = "Drop a union allele from everything (rescoring, indel intervals, output) unless some cell other than "
                    + "the --always-sample samples has at least this many alt reads for it (its GVCF AD if its GVCF calls the allele, else its pileup), or an "
                    + "--always-sample sample's GVCF holds it. 0: off", optional = true)
    public int minCellAltReads = 0;
    private long locusDropped = 0, droppedSitesSkipped = 0;

    @Argument(fullName = "extra-alleles",
              doc = "A sites VCF of alleles no GVCF names (collate's sharing-test gains, found by pileup) to treat as "
                    + "union alleles: the same filters, rescoring and indel intervals as GVCF alleles, and force-genotyped "
                    + "in the indel stage (emitted whatever their QUAL), so that every sample is counted against the same "
                    + "haplotypes there", optional = true)
    public String extraAlleles = null;
    /** --extra-alleles by position: {REF, ALT} pairs */
    private TreeMap<Integer, List<String[]>> extra = null;
    private FeatureInput<VariantContext> extraInput = null;
    private long extraAdded = 0;

    @Argument(fullName = "indel-intervals-output",
              doc = "Write the indel intervals (CHROM, START, END; 1-based, inclusive) to this file: inside them the "
                    + "indel stage's calls are the only output", optional = true)
    public String indelIntervalsOutput = null;

    @Argument(fullName = "panel-sample",
              doc = "A cross-sample panel sample (another donor's): never admitted to an indel interval's assembly for carrying "
                    + "an allele there (see --carrier-min-alt); joint calls (QUAL, surviving alleles) come from the run samples alone "
                    + "(ScantkPanel). May be given more than once", optional = true)
    public List<String> panelSamples = new ArrayList<>();

    @Argument(fullName = "carrier-min-alt",
              doc = "A run cell whose GVCF calls a union allele inside an indel interval with at least this many alt reads "
                    + "(GVCF AD) joins that interval's assembly (default 2, as the 1-read locus filter). Testing: a negative value turns carrier admission off",
              optional = true)
    public int carrierMinAlt = 2;

    @Argument(fullName = "locus-metrics",
              doc = "Write one row per union allele to this TSV: what activity, assembly and PairHMM scoring used there "
                    + "(samples, reads, haplotypes, time) and the counts it got", optional = true)
    public String locusMetrics = null;

    /** FORMAT flag on a genotype that --screen-ref-gq took from the GVCF reference record (not scored by PairHMM). */
    static final String SCREENED = "SCR";
    private long screenedCellRegions = 0, cellRegions = 0;

    @Argument(fullName = "diagnostics", doc = "Write per-region, per-cell read and haplotype counts of joint "
              + "reassembly, with each region's time, to this TSV; and each rescoring region's time to TSV.rescore.tsv", optional = true)
    public String diagnostics = null;

    @Argument(fullName = "low-mmq", doc = "Also report AD and DP down to this mapping quality as FORMAT AD_MMQn/DP_MMQn: "
              + "the GVCFs must come from scantk hc --minimum-mapping-quality n --call-mmq (their AD_MMQn/DP_MMQn), and "
              + "wherever this run scores reads (rescoring, joint reassembly) the cells' reads with mapping quality from n "
              + "up to --mmq are scored against the haplotypes, never assembled and never used for genotypes",
              optional = true)
    public Integer lowMmq = null;

    @Argument(fullName = "low-mmq-scoring-min", doc = "With --low-mmq: lowest mapping quality scored (default "
              + "--mapping-quality-threshold-for-genotyping, 20, as GATK counts AD and DP)", optional = true)
    public int lowScoringMin = -1;

    private final Map<HaplotypeCallerEngine, org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.Config> lowConfigs = new java.util.IdentityHashMap<>();
    private long lowMismatch = 0;
    /**
     * --low-mmq reads come from a second data source over the same files: a query on the source an
     * AssemblyRegionIterator is reading would end that iterator's stream.
     */
    private final Map<ReadsPathDataSource, ReadsPathDataSource> lowSources = new java.util.IdentityHashMap<>();

    private ReadsPathDataSource openReads(final List<Path> paths) {
        final ReadsPathDataSource ds = shareDictionaries(new ReadsPathDataSource(paths, readerFactory()));
        if (lowMmq != null) {
            lowSources.put(ds, shareDictionaries(new ReadsPathDataSource(paths, readerFactory())));
        }
        return ds;
    }

    /** BAMs whose contigs differ in order or names from the reference's are read through ContigTranslatingReader. */
    private htsjdk.samtools.SamReaderFactory readerFactory() {
        return ContigTranslatingReader.factory(makeSamReaderFactory(), getReferenceDictionary());
    }

    /**
     * One sequence dictionary object per distinct dictionary among the BAM headers (each cell's, in each
     * data source, and the merged one): with hg38's 3,366 contigs a dictionary is about 2 MB, and two data
     * sources hold every cell's header, so without sharing each cell costs about 8 MB of heap for
     * dictionaries alone.
     *
     * Real projects mix BAMs aligned to slightly different builds of one genome (with or without alt,
     * decoy or HLA contigs, other UR/AS/M5 tags) and with different aligner settings. So a header's
     * dictionary is replaced only by one that is equal in every field: SAMSequenceDictionary.equals
     * compares each contig's index, name, length, alternative names and all attributes. (Not
     * isSameDictionary: when both sides carry M5 it skips the names, and it ignores UR/AS/SP.) A dictionary
     * that differs in anything keeps its own object and starts a group of its own; the reads' contig
     * indices and the header merger's index translation (built earlier, keyed by header identity) are
     * unchanged in every case.
     */
    private final Map<Integer, List<SAMSequenceDictionary>> sharedDicts = new HashMap<>();
    private int dictsShared = 0;

    private ReadsPathDataSource shareDictionaries(final ReadsPathDataSource ds) {
        try {
            final java.lang.reflect.Field f = ReadsPathDataSource.class.getDeclaredField("readers");
            f.setAccessible(true);
            @SuppressWarnings("unchecked")
            final Map<htsjdk.samtools.SamReader, ?> readers = (Map<htsjdk.samtools.SamReader, ?>) f.get(ds);
            for (final htsjdk.samtools.SamReader r : readers.keySet()) {
                share(r.getFileHeader());
            }
        } catch (final ReflectiveOperationException | RuntimeException ex) {
            logger.warn("scantk combine: could not share BAM sequence dictionaries (" + ex + "); continuing without");
            return ds;
        }
        share(ds.getHeader());
        return ds;
    }

    private void share(final SAMFileHeader h) {
        final SAMSequenceDictionary d = h.getSequenceDictionary();
        if (d == null || d.isEmpty()) {
            return;
        }
        final List<SAMSequenceDictionary> same = sharedDicts.computeIfAbsent(d.size(), k -> new ArrayList<>());
        for (final SAMSequenceDictionary c : same) {
            if (c == d) {
                return;
            }
            if (c.equals(d)) {
                h.setSequenceDictionary(c);
                dictsShared++;
                return;
            }
        }
        same.add(d);
    }

    /** Every BAM must have a contig matching each traversed contig (else its reads would silently be missing). */
    private void checkReadContigs(final ReadsPathDataSource ds, final List<SimpleInterval> intervals) {
        final Map<htsjdk.samtools.SamReader, ?> readers;
        try {
            final java.lang.reflect.Field f = ReadsPathDataSource.class.getDeclaredField("readers");
            f.setAccessible(true);
            @SuppressWarnings("unchecked")
            final Map<htsjdk.samtools.SamReader, ?> r = (Map<htsjdk.samtools.SamReader, ?>) f.get(ds);
            readers = r;
        } catch (final ReflectiveOperationException | RuntimeException ex) {
            return;
        }
        for (final htsjdk.samtools.SamReader r : readers.keySet()) {
            final SAMSequenceDictionary d = r.getFileHeader().getSequenceDictionary();
            for (final SimpleInterval iv : intervals) {
                if (d != null && !d.isEmpty() && d.getSequence(iv.getContig()) == null) {
                    throw new UserException.BadInput(String.format("%s: no contig matches the reference's %s "
                            + "(contigs are matched by md5, then name, then name without \"chr\")",
                            r.getResourceDescription(), iv.getContig()));
                }
            }
        }
    }

    private void closeReads(final ReadsPathDataSource ds) {
        lowCursors.remove(ds);
        final ReadsPathDataSource low = lowSources.remove(ds);
        if (low != null) {
            low.close();
        }
        ds.close();
    }
    private java.io.PrintWriter diag = null, rdiag = null;

    private boolean patchMode() {
        if (!"joint".equals(reassemblyGenotyping) && !"patch".equals(reassemblyGenotyping)) {
            throw new UserException.BadInput("--reassembly-genotyping: joint or patch");
        }
        return "patch".equals(reassemblyGenotyping);
    }

    @Argument(fullName = StandardArgumentDefinitions.OUTPUT_LONG_NAME,
              shortName = StandardArgumentDefinitions.OUTPUT_SHORT_NAME, doc = "Output VCF")
    public GATKPath outputFile;

    @Argument(fullName = "keep-combined-raw-annotations", shortName = "keep-combined",
              doc = "If specified, keep the combined raw annotations (as GenotypeGVCFs)",
              mutex = {GenotypeGVCFsAnnotationArgumentCollection.KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME},
              optional = true)
    protected boolean keepCombined = false;

    @ArgumentCollection
    private GenotypeCalculationArgumentCollection genotypeArgs = new GenotypeCalculationArgumentCollection();

    @ArgumentCollection
    private final DbsnpArgumentCollection dbsnp = new DbsnpArgumentCollection();

    final GenotypeGVCFsAnnotationArgumentCollection genotypeGVCFsAnnotationArgs = new GenotypeGVCFsAnnotationArgumentCollection();

    private static final int INDEL_SUPPORT_WINDOW = 10, MIN_PILEUP_BQ = 10, RESCORE_PADDING = 100;

    @Override
    public boolean requiresReference() {
        return true;
    }

    @Override
    public boolean useVariantAnnotations() {
        return true;
    }

    @Override
    public List<? extends CommandLinePluginDescriptor<?>> getPluginDescriptors() {
        return Arrays.asList(new GATKReadFilterPluginDescriptor(getDefaultReadFilters()),
                new GATKAnnotationPluginDescriptor(genotypeGVCFsAnnotationArgs,
                        getDefaultVariantAnnotations(), getDefaultVariantAnnotationGroups()));
    }

    @Override
    public List<Class<? extends Annotation>> getDefaultVariantAnnotationGroups() {
        return Collections.singletonList(StandardAnnotation.class);
    }

    /** A candidate in one cell's GVCF: its REF, real alts and PL[0]. */
    private static final class Cand {
        final String ref;
        final List<String> alts;
        final int pl0;
        /** the cell's GVCF AD for each of alts (0 where it has none) */
        final List<Integer> ads;

        Cand(final String ref, final List<String> alts, final int pl0, final List<Integer> ads) {
            this.ref = ref;
            this.alts = alts;
            this.pl0 = pl0;
            this.ads = ads;
        }
    }

    /** One cell: its GVCF, read forward, and what the joint step learns about it. */
    private static final class Cell {
        private static final org.apache.logging.log4j.Logger clog = org.apache.logging.log4j.LogManager.getLogger(ScantkCombine.class);
        final VCFFileReader reader;
        final String sample;
        final String path;
        final String reads;
        final String events;
        Iterator<VariantContext> it;
        VariantContext next;
        final List<VariantContext> active = new ArrayList<>();
        final TreeMap<Integer, Cand> cands = new TreeMap<>();
        /** pileup: position -> allele key (base, +L, -L) -> reads */
        final Map<Integer, Map<String, Integer>> pile = new HashMap<>();
        final TreeSet<Integer> lack = new TreeSet<>();
        final Map<Integer, VariantContext> override = new HashMap<>();
        final List<int[]> windows = new ArrayList<>();
        /** this piece's indel evidence windows from read CIGARs (start << 32 | end), when no events file */
        final Set<Long> readEvents = new HashSet<>();
        /**
         * This GVCF's contigs against the reference's (null: no contig lines to match). A GVCF made with
         * another build of the genome may name contigs differently (22 vs chr22): queries go out under
         * the GVCF's names, records and indel events come back under the reference's.
         */
        final ContigTranslatingReader.Match contigs;

        Cell(final String path, final String reads, final String events, final SAMSequenceDictionary reference) {
            this.path = path;
            reader = new VCFFileReader(new File(path), true);
            final List<String> s = reader.getFileHeader().getGenotypeSamples();
            if (s.size() != 1) {
                throw new UserException.BadInput(path + ": expected one sample, found " + s.size());
            }
            sample = s.get(0);
            this.reads = reads;
            this.events = events;
            final ContigTranslatingReader.Match m = ContigTranslatingReader.Match.of(gvcfDict(reader.getFileHeader()), reference, path);
            contigs = m == null || m.fileToCanon.isEmpty() ? null : m;
            if (m != null && !m.m5Differ.isEmpty()) {
                clog.warn(String.format("%s: %d contigs have the reference's name and length but another MD5, e.g. %s",
                        new File(path).getName(), m.m5Differ.size(), m.m5Differ.get(0)));
            }
            if (contigs != null) {
                clog.info(String.format("%s: %d contigs read under the reference's names (e.g. %s)",
                        new File(path).getName(), contigs.renamed.size(), contigs.renamed.get(0)));
            }
        }

        String toFile(final String contig) {
            return contigs == null ? contig : contigs.toFile(contig);
        }

        /**
         * Keep only the contig lines of the contigs this run reads: with hg38's 3,366 contigs a GVCF header
         * holds about 3 MB of contig lines, kept for every cell for the whole run (1,000 cells: 3 GB).
         * Records decode without them; the output header is built before this.
         */
        void trimContigs(final java.util.Set<String> needed) {
            final VCFHeader h = reader.getFileHeader();
            final List<htsjdk.samtools.SAMSequenceRecord> keep = new ArrayList<>();
            for (final htsjdk.variant.vcf.VCFContigHeaderLine l : h.getContigLines()) {
                if (needed.contains(toCanon(l.getID()))) {
                    keep.add(l.getSAMSequenceRecord());
                }
            }
            if (keep.size() < h.getContigLines().size()) {
                h.setSequenceDictionary(new SAMSequenceDictionary(keep));
            }
        }

        /** Whether this GVCF has a contig matching the reference's (true when it lists no contigs). */
        boolean hasContig(final String contig) {
            final SAMSequenceDictionary d = reader.getFileHeader().getSequenceDictionary();
            return d == null || d.isEmpty() || d.getSequence(toFile(contig)) != null;
        }

        /** The contig lines as a dictionary, with md5= kept as M5 (htsjdk's getSequenceDictionary drops it). */
        static SAMSequenceDictionary gvcfDict(final VCFHeader h) {
            final List<htsjdk.variant.vcf.VCFContigHeaderLine> lines = h.getContigLines();
            if (lines.isEmpty()) {
                return null;
            }
            final List<htsjdk.samtools.SAMSequenceRecord> recs = new ArrayList<>(lines.size());
            for (final htsjdk.variant.vcf.VCFContigHeaderLine l : lines) {
                final htsjdk.samtools.SAMSequenceRecord r = l.getSAMSequenceRecord();
                final String md5 = l.getGenericFields().get("md5");
                if (md5 != null) {
                    r.setMd5(md5);
                }
                recs.add(r);
            }
            return new SAMSequenceDictionary(recs);
        }

        String toCanon(final String contig) {
            return contigs == null ? contig : contigs.toCanon(contig);
        }

        /** This GVCF's records over iv (reference names), under the reference's contig names. */
        htsjdk.samtools.util.CloseableIterator<VariantContext> open(final SimpleInterval iv) {
            final htsjdk.samtools.util.CloseableIterator<VariantContext> raw = reader.query(toFile(iv.getContig()), iv.getStart(), iv.getEnd());
            if (contigs == null) {
                return raw;
            }
            final String canon = iv.getContig();
            return new htsjdk.samtools.util.CloseableIterator<VariantContext>() {
                @Override
                public boolean hasNext() {
                    return raw.hasNext();
                }

                @Override
                public VariantContext next() {
                    return new VariantContextBuilder(raw.next()).chr(canon).make();
                }

                @Override
                public void close() {
                    raw.close();
                }
            };
        }

        void query(final SimpleInterval iv) {
            it = open(iv);
            next = it.hasNext() ? it.next() : null;
            active.clear();
        }

        /** Reads in this cell showing ref>alt at p (indels: same type and length within 10 bp). */
        int support(final int p, String ref, String alt) {
            while (ref.length() > 1 && alt.length() > 1 && ref.charAt(ref.length() - 1) == alt.charAt(alt.length() - 1)) {
                ref = ref.substring(0, ref.length() - 1);
                alt = alt.substring(0, alt.length() - 1);
            }
            if (ref.length() == alt.length()) {
                if (ref.length() == 1) {
                    return pile.getOrDefault(p, Collections.emptyMap()).getOrDefault(alt.toUpperCase(), 0);
                }
                return indelReads(p, null);
            }
            final String want = ref.length() == 1 ? "+" + (alt.length() - 1)
                    : alt.length() == 1 ? "-" + (ref.length() - 1) : null;
            return indelReads(p, want);
        }

        private int indelReads(final int p, final String key) {
            int n = 0;
            for (int q = p - INDEL_SUPPORT_WINDOW; q <= p + INDEL_SUPPORT_WINDOW; q++) {
                final Map<String, Integer> m = pile.get(q);
                if (m == null) {
                    continue;
                }
                for (final Map.Entry<String, Integer> e : m.entrySet()) {
                    final char c = e.getKey().charAt(0);
                    if ((c == '+' || c == '-') && (key == null || key.equals(e.getKey()))) {
                        n += e.getValue();
                    }
                }
            }
            return n;
        }
    }

    /** One cell's GVCF read forward once over an interval, for the screen (regions come in order). */
    private static final class GvcfCursor implements AutoCloseable {
        private final VCFFileReader reader;
        private final htsjdk.samtools.util.CloseableIterator<VariantContext> it;
        private final java.util.ArrayDeque<VariantContext> buf = new java.util.ArrayDeque<>();
        private VariantContext next;

        GvcfCursor(final Cell c, final SimpleInterval iv) {
            reader = new VCFFileReader(new File(c.path), true);
            it = c.contigs == null ? reader.query(iv.getContig(), iv.getStart(), iv.getEnd()) : renamed(reader, c, iv);
            next = it.hasNext() ? it.next() : null;
        }

        /** As Cell.open, over this cursor's own reader (the cell's may be mid-query). */
        private static htsjdk.samtools.util.CloseableIterator<VariantContext> renamed(final VCFFileReader r, final Cell c,
                                                                                      final SimpleInterval iv) {
            final htsjdk.samtools.util.CloseableIterator<VariantContext> raw = r.query(c.toFile(iv.getContig()), iv.getStart(), iv.getEnd());
            final String canon = iv.getContig();
            return new htsjdk.samtools.util.CloseableIterator<VariantContext>() {
                @Override
                public boolean hasNext() {
                    return raw.hasNext();
                }

                @Override
                public VariantContext next() {
                    return new VariantContextBuilder(raw.next()).chr(canon).make();
                }

                @Override
                public void close() {
                    raw.close();
                }
            };
        }

        /** The records overlapping [s, e]; s never decreases between calls. */
        List<VariantContext> window(final int s, final int e) {
            buf.removeIf(v -> v.getEnd() < s);
            while (next != null && next.getStart() <= e) {
                if (next.getEnd() >= s) {
                    buf.add(next);
                }
                next = it.hasNext() ? it.next() : null;
            }
            final List<VariantContext> out = new ArrayList<>();
            for (final VariantContext v : buf) {
                if (v.getStart() <= e && v.getEnd() >= s) {
                    out.add(v);
                }
            }
            return out;
        }

        @Override
        public void close() {
            it.close();
            reader.close();
        }
    }

    /** --locus-metrics: what each stage saw and did at one union allele. */
    private static final class Stat {
        final int pos;
        final String ref, alt;
        String status = null;
        int gvcfCells = 0, maxGvcfAd = 0, altCells = 0, maxAlt = 0, sumAlt = 0;
        String bulk = null;
        boolean bulkGvcf = false;
        int bulkAlt = -1, bulkDp = -1;

        Stat(final int pos, final String ref, final String alt) {
            this.pos = pos;
            this.ref = ref;
            this.alt = alt;
        }
    }

    /** --rescore-assembly shared: one region, assembled once, then scored per lacking sample. */
    private static final class Shared {
        final int id;
        final SimpleInterval span, padded;
        final TreeSet<Integer> loci = new TreeSet<>();
        final Set<String> participants = new LinkedHashSet<>(), finders = new LinkedHashSet<>(), scored = new TreeSet<>();
        int asmReads = 0, allReads = 0, scoreSamples = 0;
        long scoreReads = 0, asmNs = 0, scoreNs = 0;
        ScantkHaplotypeReuse.Region rec = null;
        boolean fallback = false;

        Shared(final int id, final SimpleInterval span, final SimpleInterval padded) {
            this.id = id;
            this.span = span;
            this.padded = padded;
        }
    }

    /** What stages 1-3 found in one interval. */
    private static final class Work {
        final SimpleInterval iv;
        final TreeMap<Integer, String> refs = new TreeMap<>();
        final TreeMap<Integer, TreeSet<String>> union = new TreeMap<>();
        final List<SimpleInterval> indelIntervals = new ArrayList<>();
        final List<Set<String>> screen = new ArrayList<>();
        final List<VariantContext> indelCalls = new ArrayList<>();
        /** --bulk-subthreshold-counts: always-sample [ref, alt, dp] at indel-stage alleles, by normKey */
        final Map<String, int[]> bulkSub = new HashMap<>();
        /** --reassembly-genotyping patch: the pooled assembly of each region */
        final List<ScantkHaplotypeReuse.Region> pooled = new ArrayList<>();
        /** --min-cell-alt-reads: alleles dropped at each position */
        final Map<Integer, Set<String>> dropped = new HashMap<>();
        /** --locus-metrics: one row per union allele, in filter order */
        final List<Stat> stats = new ArrayList<>();
        /** --rescore-assembly shared: the regions, and the region holding each lacked position */
        final List<Shared> shared = new ArrayList<>();
        final Map<Integer, Shared> sharedAt = new HashMap<>();

        Work(final SimpleInterval iv) {
            this.iv = iv;
        }

        boolean insideIndel(final int p) {
            int lo = 0, hi = indelIntervals.size() - 1;
            while (lo <= hi) {
                final int mid = (lo + hi) >>> 1;
                final SimpleInterval x = indelIntervals.get(mid);
                if (p < x.getStart()) {
                    hi = mid - 1;
                } else if (p > x.getEnd()) {
                    lo = mid + 1;
                } else {
                    return true;
                }
            }
            return false;
        }
    }

    /** HaplotypeCaller's argument collections, filled from an argument string. */
    public static final class HcArgs {
        @ArgumentCollection
        public HaplotypeCallerArgumentCollection hc = new HaplotypeCallerArgumentCollection();
        @ArgumentCollection
        public AssemblyRegionArgumentCollection region = new AssemblyRegionArgumentCollection();
        List<Annotation> annotations;
    }

    private HcArgs parseHcArgs(final String extra) {
        final HcArgs a = new HcArgs();
        final GATKAnnotationPluginDescriptor ad = new GATKAnnotationPluginDescriptor(
                Collections.emptyList(), HaplotypeCallerEngine.getStandardHaplotypeCallerAnnotationGroups());
        final CommandLineArgumentParser p = new CommandLineArgumentParser(a, Collections.singletonList(ad),
                Collections.emptySet());
        // SCANTK_NO_DOWNSAMPLE=1: no positional downsampling (tests that compare read handling without random draws)
        final String all = (hcArgString + " " + extra
                + ("1".equals(System.getenv("SCANTK_NO_DOWNSAMPLE")) ? " --max-reads-per-alignment-start 0" : "")).trim();
        if (!p.parseArguments(System.err, all.isEmpty() ? new String[0] : all.split("\\s+"))) {
            throw new UserException.BadInput("--hc-args: could not parse '" + all + "'");
        }
        a.hc.dbsnp.dbsnp = dbsnp.dbsnp;
        final Collection<Annotation> anns = new ArrayList<>(ad.getResolvedInstances());
        a.annotations = new ArrayList<>(a.hc.emitReferenceConfidence != ReferenceConfidenceMode.NONE
                ? HaplotypeCallerEngine.filterReferenceConfidenceAnnotations(anns) : anns);
        return a;
    }

    private ReadFilter hcReadFilter(final SAMFileHeader header) {
        final List<ReadFilter> filters = HaplotypeCallerEngine.makeStandardHCReadFilters();
        for (final ReadFilter f : filters) {
            if (f instanceof MappingQualityReadFilter) {
                ((MappingQualityReadFilter) f).minMappingQualityScore = mmq;
            }
        }
        return ReadFilter.fromList(filters, header);
    }

    /** The scantk context of an engine from engine(). */
    private static org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext ctx(final HaplotypeCallerEngine e) {
        return org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext.of(e);
    }

    private HaplotypeCallerEngine engine(final HcArgs a, final SAMFileHeader header) {
        final VariantAnnotatorEngine ae = new VariantAnnotatorEngine(a.annotations, a.hc.dbsnp.dbsnp, a.hc.comps,
                a.hc.emitReferenceConfidence != ReferenceConfidenceMode.NONE, false);
        final HaplotypeCallerEngine e = new HaplotypeCallerEngine(a.hc, a.region, false, false, header,
                new CachingIndexedFastaSequenceFile(referenceArguments.getReferenceSpecifier()), ae);
        NativePairHMM.install(e);
        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext.attach(e);
        if (lowMmq != null) {
            lowConfigs.put(e, new org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.Config(e, lowMmq, lowScoringMin));
        }
        return e;
    }

    /**
     * Shuts an engine down and forgets it. lowConfigs holds each engine (and through it its reference
     * reader, .fai index, dictionary and sequence cache); without the remove every cell's rescoring
     * engine stayed reachable for the whole run, about 41 copies at 41 cells.
     */
    private void shutdown(final HaplotypeCallerEngine e) {
        try {
            e.shutdown();
        } finally {
            lowConfigs.remove(e);
        }
    }

    /**
     * --low-mmq: one data source's reads with mapping quality from --low-mmq up to --mmq, handed out per
     * region. One query runs forward from the first span to the contig's end; a span before the last
     * one's start (a new stage or contig) starts a new query.
     */
    private final class LowCursor {
        private final ReadsPathDataSource ds;
        private final ReadFilter filter;
        private Iterator<GATKRead> reads = null;
        private String contig = null;
        private int floor = 0;
        private final java.util.ArrayDeque<GATKRead> held = new java.util.ArrayDeque<>();
        private GATKRead peek = null;

        LowCursor(final ReadsPathDataSource ds) {
            this.ds = ds;
            final List<ReadFilter> filters = HaplotypeCallerEngine.makeStandardHCReadFilters();
            for (final ReadFilter f : filters) {
                if (f instanceof MappingQualityReadFilter) {
                    ((MappingQualityReadFilter) f).minMappingQualityScore = lowMmq;
                }
            }
            this.filter = ReadFilter.fromList(filters, ds.getHeader());
        }

        List<GATKRead> overlapping(final SimpleInterval span) {
            if (reads == null || !span.getContig().equals(contig) || span.getStart() < floor) {
                contig = span.getContig();
                final int len = ds.getHeader().getSequenceDictionary().getSequence(contig).getSequenceLength();
                reads = new ReadTransformingIterator(ds.query(new SimpleInterval(contig, span.getStart(), len)),
                        loadTransformer());
                held.clear();
                peek = null;
            }
            floor = span.getStart();
            while (true) {
                if (peek == null) {
                    if (!reads.hasNext()) {
                        break;
                    }
                    final GATKRead r = reads.next();
                    if (r.getMappingQuality() >= mmq || !filter.test(r)) {
                        continue;
                    }
                    peek = r;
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

    /**
     * One sample's reads handed out per region, as cellReads would give them (HaplotypeCaller's
     * transformer, read filters and downsampler), from one forward query per contig instead of a query
     * per region: a CRAM query seeks and decodes a whole container for the few reads a region needs.
     * Spans must not move backwards except onto a new contig or a new pass (that restarts the query).
     * Each region gets its own copies (HaplotypeCaller may modify a region's reads; padded spans overlap).
     */
    private final class ReadCursor {
        private final ReadsPathDataSource ds;
        private final HcArgs a;
        private Iterator<GATKRead> reads = null;
        private String contig = null;
        private int floor = 0;
        private final java.util.ArrayDeque<GATKRead> held = new java.util.ArrayDeque<>();
        private GATKRead peek = null;

        ReadCursor(final ReadsPathDataSource ds, final HcArgs a) {
            this.ds = ds;
            this.a = a;
        }

        List<GATKRead> overlapping(final SimpleInterval span) {
            if (reads == null || !span.getContig().equals(contig) || span.getStart() < floor) {
                final SAMFileHeader h = ds.getHeader();
                contig = span.getContig();
                final int len = h.getSequenceDictionary().getSequence(contig).getSequenceLength();
                Iterator<GATKRead> it = ds.query(new SimpleInterval(contig, span.getStart(), len));
                it = new ReadTransformingIterator(it, loadTransformer());
                it = new ReadFilteringIterator(it, hcReadFilter(h));
                if (a.region.maxReadsPerAlignmentStart > 0) {
                    it = new ReadsDownsamplingIterator(it, Downsampling.positional(a.region.maxReadsPerAlignmentStart, h));
                }
                reads = it;
                held.clear();
                peek = null;
            }
            floor = span.getStart();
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
                    out.add(r.copy());
                }
            }
            return out;
        }
    }

    private final Map<ReadsPathDataSource, LowCursor> lowCursors = new java.util.IdentityHashMap<>();

    private List<GATKRead> lowReads(final ReadsPathDataSource ds, final SimpleInterval padded) {
        return lowCursors.computeIfAbsent(ds, d -> new LowCursor(lowSources.get(d))).overlapping(padded);
    }

    /** e.callRegion, with --low-mmq's reads scored against the region's haplotypes. */
    /** call, with the low-MAPQ reads given (from a read tape cursor) instead of read from ds. */
    private List<VariantContext> callLow(final HaplotypeCallerEngine e, final ReadTape.Cursor low, final AssemblyRegion region) {
        final ReferenceContext ref = new ReferenceContext(ScantkEngineAccess.reference(this), region.getPaddedSpan());
        final FeatureContext feat = new FeatureContext(features, region.getPaddedSpan());
        if (lowMmq == null) {
            return e.callRegion(region, feat, ref);
        }
        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.begin(ctx(e), lowConfigs.get(e), low.overlapping(region.getPaddedSpan()), region);
        try {
            return org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.finish(ctx(e), e.callRegion(region, feat, ref));
        } finally {
            org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.clear(ctx(e));
        }
    }

    private ReadFilter lowReadFilter(final SAMFileHeader header) {
        final List<ReadFilter> filters = HaplotypeCallerEngine.makeStandardHCReadFilters();
        for (final ReadFilter f : filters) {
            if (f instanceof MappingQualityReadFilter) {
                ((MappingQualityReadFilter) f).minMappingQualityScore = lowMmq;
            }
        }
        return ReadFilter.fromList(filters, header);
    }

    private List<VariantContext> call(final HaplotypeCallerEngine e, final ReadsPathDataSource ds, final AssemblyRegion region) {
        final ReferenceContext ref = new ReferenceContext(ScantkEngineAccess.reference(this), region.getPaddedSpan());
        final FeatureContext feat = new FeatureContext(features, region.getPaddedSpan());
        if (lowMmq == null) {
            return e.callRegion(region, feat, ref);
        }
        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.begin(ctx(e), lowConfigs.get(e), lowReads(ds, region.getPaddedSpan()), region);
        try {
            return org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.finish(ctx(e), e.callRegion(region, feat, ref));
        } finally {
            org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.clear(ctx(e));
        }
    }

    private static int[] ints(final Object o) {
        if (o instanceof int[]) {
            return (int[]) o;
        }
        if (o instanceof List) {
            return ((List<?>) o).stream().mapToInt(x -> Integer.parseInt(x.toString())).toArray();
        }
        return java.util.Arrays.stream(o.toString().split(",")).mapToInt(Integer::parseInt).toArray();
    }

    /** A GVCF record with each genotype's AD/DP replaced by its AD_MMQn/DP_MMQn. */
    private VariantContext lowAsStandard(final VariantContext vc) {
        final String ak = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq), dk = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq);
        final List<Genotype> gs = new ArrayList<>();
        for (final Genotype g : vc.getGenotypes()) {
            if (g.hasExtendedAttribute(ak)) {
                final GenotypeBuilder b = new GenotypeBuilder(g).AD(ints(g.getExtendedAttribute(ak)));
                if (g.hasExtendedAttribute(dk)) {
                    b.DP(ints(g.getExtendedAttribute(dk))[0]);
                }
                gs.add(b.make());
            } else {
                gs.add(g);
            }
        }
        return new VariantContextBuilder(vc).genotypes(gs).make();
    }

    /** HaplotypeCaller's read stream over intervals, as a stock run with -L intervals would see it. */
    private AssemblyRegionIterator regions(final HcArgs a, final HaplotypeCallerEngine e, final ReadsPathDataSource ds,
                                           final List<SimpleInterval> intervals) {
        final SAMFileHeader h = ds.getHeader();
        final MultiIntervalLocalReadShard shard = new MultiIntervalLocalReadShard(intervals, a.region.assemblyRegionPadding, ds);
        Iterator<GATKRead> reads = shard.iterator();
        reads = new ReadTransformingIterator(reads, loadTransformer());
        reads = new ReadFilteringIterator(reads, hcReadFilter(h));
        if (a.region.maxReadsPerAlignmentStart > 0) {
            reads = new ReadsDownsamplingIterator(reads, Downsampling.positional(a.region.maxReadsPerAlignmentStart, h));
        }
        return new AssemblyRegionIterator(new BranchShard(shard.getIntervals(), shard.getPaddedIntervals(), reads),
                h, ScantkEngineAccess.reference(this), features, e, a.region, false);
    }

    /** The read stream regions() gives AssemblyRegionIterator: padded intervals, HC's transformer, filters, downsampler. */
    private Iterator<GATKRead> regionReads(final HcArgs a, final ReadsPathDataSource ds, final List<SimpleInterval> intervals) {
        final SAMFileHeader h = ds.getHeader();
        final MultiIntervalLocalReadShard shard = new MultiIntervalLocalReadShard(intervals, a.region.assemblyRegionPadding, ds);
        Iterator<GATKRead> reads = shard.iterator();
        reads = new ReadTransformingIterator(reads, loadTransformer());
        reads = new ReadFilteringIterator(reads, hcReadFilter(h));
        if (a.region.maxReadsPerAlignmentStart > 0) {
            reads = new ReadsDownsamplingIterator(reads, Downsampling.positional(a.region.maxReadsPerAlignmentStart, h));
        }
        return reads;
    }

    private static boolean realAlt(final Allele a) {
        return !a.isSymbolic() && !a.equals(Allele.SPAN_DEL);
    }

    private static boolean hasRealAlt(final VariantContext vc) {
        return vc.getAlternateAlleles().stream().anyMatch(ScantkCombine::realAlt);
    }

    private static List<SimpleInterval> mergeSpans(final String contig, final List<int[]> spans) {
        spans.sort(Comparator.comparingInt(x -> x[0]));
        final List<SimpleInterval> out = new ArrayList<>();
        int a = -1, b = -1;
        for (final int[] s : spans) {
            if (a >= 0 && s[0] <= b) {
                b = Math.max(b, s[1]);
            } else {
                if (a >= 0) {
                    out.add(new SimpleInterval(contig, a, b));
                }
                a = Math.max(1, s[0]);
                b = s[1];
            }
        }
        if (a >= 0) {
            out.add(new SimpleInterval(contig, a, b));
        }
        return out;
    }

    // ---- stage 1: candidates
    private void candidates(final Work w, final List<Cell> cells) {
        for (final Cell c : cells) {
            c.query(w.iv);
            while (c.next != null) {
                final VariantContext vc = c.next;
                c.next = c.it.hasNext() ? c.it.next() : null;
                if (!hasRealAlt(vc) || vc.getStart() < w.iv.getStart()) {
                    continue;
                }
                final List<String> alts = vc.getAlternateAlleles().stream().filter(ScantkCombine::realAlt)
                        .map(Allele::getBaseString).collect(Collectors.toList());
                final int[] pl = vc.getGenotype(0).getPL();
                final int[] gad = vc.getGenotype(0).getAD();
                final List<Integer> ads = new ArrayList<>();
                for (int i = 1; i < vc.getNAlleles(); i++) {
                    if (realAlt(vc.getAlleles().get(i))) {
                        ads.add(gad != null && gad.length > i ? gad[i] : 0);
                    }
                }
                c.cands.put(vc.getStart(), new Cand(vc.getReference().getBaseString(), alts, pl == null ? 0 : pl[0], ads));
                final String longest = w.refs.get(vc.getStart());
                if (longest == null || vc.getReference().length() > longest.length()) {
                    w.refs.put(vc.getStart(), vc.getReference().getBaseString());
                }
            }
        }
        final Map<Integer, List<String[]>> ex = extraIn(w);
        for (final Map.Entry<Integer, List<String[]>> e : ex.entrySet()) {
            for (final String[] ra : e.getValue()) {
                final String longest = w.refs.get(e.getKey());
                if (longest == null || ra[0].length() > longest.length()) {
                    w.refs.put(e.getKey(), ra[0]);
                }
            }
        }
        for (final Cell c : cells) {
            for (final Map.Entry<Integer, Cand> e : c.cands.subMap(w.iv.getStart(), true, w.iv.getEnd(), true).entrySet()) {
                final String lr = w.refs.get(e.getKey());
                final TreeSet<String> u = w.union.computeIfAbsent(e.getKey(), k -> new TreeSet<>());
                for (final String a : e.getValue().alts) {
                    u.add(a + lr.substring(e.getValue().ref.length()));
                }
            }
        }
        // --extra-alleles: union alleles like the GVCFs' (no cell's GVCF holds them, so every cell whose reads show
        // one lacks it; the filters below apply as to any allele)
        for (final Map.Entry<Integer, List<String[]>> e : ex.entrySet()) {
            final String lr = w.refs.get(e.getKey());
            final TreeSet<String> u = w.union.computeIfAbsent(e.getKey(), k -> new TreeSet<>());
            for (final String[] ra : e.getValue()) {
                if (lr.startsWith(ra[0]) && u.add(ra[1] + lr.substring(ra[0].length()))) {
                    extraAdded++;
                }
            }
        }
    }

    /** The --extra-alleles inside w's interval (empty without the option); loaded on first use. */
    private Map<Integer, List<String[]>> extraIn(final Work w) {
        if (extraAlleles == null) {
            return Collections.emptyMap();
        }
        if (extra == null) {
            extra = new TreeMap<>();
            try {
                for (final String l : java.nio.file.Files.readAllLines(java.nio.file.Paths.get(extraAlleles))) {
                    if (l.isEmpty() || l.startsWith("#")) {
                        continue;
                    }
                    final String[] f = l.split("\t");
                    if (f.length < 5) {
                        throw new UserException.BadInput("--extra-alleles: a record with " + f.length + " columns: " + l);
                    }
                    for (final String alt : f[4].split(",")) {
                        extra.computeIfAbsent(Integer.parseInt(f[1]), k -> new ArrayList<>()).add(new String[] {f[3], alt});
                    }
                }
            } catch (final java.io.IOException ex) {
                throw new UserException.CouldNotReadInputFile(extraAlleles, ex);
            }
            logger.info("--extra-alleles: " + extra.values().stream().mapToInt(List::size).sum() + " alleles at "
                    + extra.size() + " positions");
        }
        return extra.subMap(w.iv.getStart(), true, w.iv.getEnd(), true);
    }

    /** Is vc at an --extra-alleles position (forced, emitted whatever its QUAL)? */
    private boolean extraAt(final VariantContext vc) {
        return extra != null && !extra.subMap(vc.getStart(), true, vc.getEnd(), true).isEmpty();
    }

    /** The indel stage's HaplotypeCaller arguments, with --extra-alleles as given alleles. */
    private HcArgs indelHcArgs() {
        final HcArgs a = parseHcArgs(indelHcExtra());
        if (extraAlleles != null) {
            if (extraInput == null) {
                // a plain VCF: index it (GATK queries given alleles by interval)
                final File vf = new File(extraAlleles), ix = new File(extraAlleles + ".idx");
                try {
                    htsjdk.tribble.index.IndexFactory.createDynamicIndex(vf, new htsjdk.variant.vcf.VCFCodec()).write(ix);
                } catch (final IOException ex) {
                    throw new UserException.CouldNotCreateOutputFile(ix, ex);
                }
                @SuppressWarnings("unchecked")
                final FeatureInput<VariantContext> fi = (FeatureInput<VariantContext>)
                        addFeatureInputsAfterInitialization(extraAlleles, "extra_alleles", VariantContext.class, 0);
                extraInput = fi;
            }
            a.hc.alleles = extraInput;
        }
        return a;
    }

    // ---- stage 2: pileup of all cells' W reads at the candidates
    private void pileup(final Work w, final List<Cell> cells, final ReadsPathDataSource all) {
        final Set<Integer> snvAt = new HashSet<>(), indelAt = new HashSet<>();
        for (final Map.Entry<Integer, TreeSet<String>> e : w.union.entrySet()) {
            final int p = e.getKey();
            snvAt.add(p);
            if (w.refs.get(p).length() > 1 || e.getValue().stream().anyMatch(a -> a.length() != 1)) {
                for (int q = p - INDEL_SUPPORT_WINDOW; q <= p + INDEL_SUPPORT_WINDOW; q++) {
                    indelAt.add(q);
                }
            }
        }
        final SAMFileHeader h = all.getHeader();
        final Map<String, Cell> bySample = new HashMap<>();
        cells.forEach(c -> bySample.put(c.sample, c));
        final ReadFilter filter = hcReadFilter(h);
        // Indel events from the reads' CIGARs (cells without an events file): the query widens so that
        // every read whose events could reach an indel interval (union indel + --indel-padding) through
        // a window (+ --window-padding) is seen; only reads on the piece itself go to the pileup.
        final boolean tally = readIndelEvents && cells.stream().anyMatch(c -> c.events == null);
        cells.forEach(c -> c.readEvents.clear());
        int margin = 0;
        if (tally) {
            final int maxRef = w.refs.values().stream().mapToInt(String::length).max().orElse(1);
            margin = indelPadding + windowPadding + maxRef + 1;
        }
        final int evMapq = mmq >= 60 ? 60 : 1;
        final Iterator<GATKRead> it = all.query(margin == 0 ? w.iv
                : new SimpleInterval(w.iv.getContig(), Math.max(1, w.iv.getStart() - margin), w.iv.getEnd() + margin));
        while (it.hasNext()) {
            final GATKRead r = it.next();
            final Cell c = bySample.get(ReadUtils.getSampleName(r, h));
            if (c == null) {
                continue;
            }
            if (tally && c.events == null && !r.isUnmapped() && !r.isSecondaryAlignment() && !r.failsVendorQualityCheck()
                    && !r.isDuplicate() && r.getMappingQuality() >= evMapq) {
                tallyIndels(r, c.readEvents);
            }
            if (r.getEnd() < w.iv.getStart() || r.getStart() > w.iv.getEnd() || !filter.test(r)) {
                continue;
            }
            final byte[] bases = r.getBasesNoCopy(), quals = r.getBaseQualitiesNoCopy();
            int ref = r.getStart(), rd = 0;
            for (final CigarElement ce : r.getCigarElements()) {
                final int n = ce.getLength();
                switch (ce.getOperator()) {
                    case M: case EQ: case X:
                        for (int i = 0; i < n; i++) {
                            if (snvAt.contains(ref + i) && quals[rd + i] >= MIN_PILEUP_BQ) {
                                c.pile.computeIfAbsent(ref + i, k -> new HashMap<>())
                                        .merge(String.valueOf((char) Character.toUpperCase(bases[rd + i])), 1, Integer::sum);
                            }
                        }
                        ref += n;
                        rd += n;
                        break;
                    case I:
                        if (rd > 0 && indelAt.contains(ref - 1) && quals[rd - 1] >= MIN_PILEUP_BQ) {
                            c.pile.computeIfAbsent(ref - 1, k -> new HashMap<>()).merge("+" + n, 1, Integer::sum);
                        }
                        rd += n;
                        break;
                    case D:
                        if (rd > 0 && indelAt.contains(ref - 1) && quals[rd - 1] >= MIN_PILEUP_BQ) {
                            c.pile.computeIfAbsent(ref - 1, k -> new HashMap<>()).merge("-" + n, 1, Integer::sum);
                        }
                        ref += n;
                        break;
                    case N:
                        ref += n;
                        break;
                    case S:
                        rd += n;
                        break;
                    default:
                        break;
                }
            }
        }
    }

    /**
     * A read's CIGAR indels as evidence windows, as loadWindows makes them from indel_events.py's lines:
     * a deletion of n bases before reference position q (1-based) spans [q - pad, q + n - 1 + pad], an
     * insertion before q spans [q - pad, q - 1 + pad].
     */
    private void tallyIndels(final GATKRead r, final Set<Long> out) {
        int ref = r.getStart();
        for (final CigarElement ce : r.getCigarElements()) {
            final int n = ce.getLength();
            switch (ce.getOperator()) {
                case M: case EQ: case X: case N:
                    ref += n;
                    break;
                case D:
                    out.add(((long) (ref - windowPadding) << 32) | ((ref + n - 1 + windowPadding) & 0xffffffffL));
                    ref += n;
                    break;
                case I:
                    out.add(((long) (ref - windowPadding) << 32) | ((ref - 1 + windowPadding) & 0xffffffffL));
                    break;
                default:
                    break;
            }
        }
    }

    /** --exclude-positions (one contig per run, as collate calls combine) */
    private boolean excludedAt(final int p) {
        if (excluded == null) {
            excluded = new HashSet<>();
            try {
                for (final String l : java.nio.file.Files.readAllLines(java.nio.file.Paths.get(excludePositions))) {
                    final String[] f = l.trim().split("\\s+");
                    if (f.length >= 2 && !f[0].startsWith("#")) {
                        excluded.add(Integer.parseInt(f[1]));
                    }
                }
            } catch (final java.io.IOException ex) {
                throw new UserException.CouldNotReadInputFile(excludePositions, ex);
            }
            logger.info("--exclude-positions: " + excluded.size() + " positions");
        }
        return excluded.contains(p);
    }

    // ---- stage 3: allele filter, lacking positions, indel intervals and their screens
    private int[] filter(final Work w, final List<Cell> cells) {
        int before = 0, after = 0;
        for (final Iterator<Map.Entry<Integer, TreeSet<String>>> ei = w.union.entrySet().iterator(); ei.hasNext(); ) {
            final Map.Entry<Integer, TreeSet<String>> e = ei.next();
            final int p = e.getKey();
            final String lr = w.refs.get(p);
            before += e.getValue().size();
            e.getValue().removeIf(a -> {
                final Stat st = locusMetrics == null ? null : stat(w, cells, p, lr, a);
                if (excludePositions != null && excludedAt(p)) {
                    excludedAlleles++;
                    w.dropped.computeIfAbsent(p, k -> new HashSet<>()).add(a);
                    if (st != null) {
                        st.status = "excluded";
                    }
                    return true;
                }
                if (minCellAltReads > 0) {
                    boolean bulkHolds = false;
                    int most = 0;
                    for (final Cell c : cells) {
                        if (alwaysSamples.contains(c.sample)) {
                            bulkHolds |= holds(c, p, lr, a);
                        } else {
                            // a cell whose GVCF calls the allele counts its GVCF AD (HaplotypeCaller's, as
                            // collate's final counts); others their pileup (rescoring has not run yet)
                            most = Math.max(most, holds(c, p, lr, a) ? adFor(c, p, lr, a) : c.support(p, lr, a));
                        }
                    }
                    if (!bulkHolds && most < minCellAltReads) {
                        locusDropped++;
                        w.dropped.computeIfAbsent(p, k -> new HashSet<>()).add(a);
                        if (st != null) {
                            st.status = "dropped_cell_alt_reads";
                        }
                        return true;
                    }
                }
                final boolean drop = filterOut(cells, p, lr, a);
                if (drop && st != null) {
                    st.status = "dropped_finder_filter";
                }
                return drop;
            });
            after += e.getValue().size();
            if (e.getValue().isEmpty()) {
                ei.remove();
            }
        }
        return lackAndIntervals(w, cells, before, after);
    }

    /** --locus-metrics: the activity counts of union allele a at p, before any filter. */
    private Stat stat(final Work w, final List<Cell> cells, final int p, final String lr, final String a) {
        final Stat s = new Stat(p, lr, a);
        for (final Cell c : cells) {
            final int sup = c.support(p, lr, a);
            final boolean h = holds(c, p, lr, a);
            if (alwaysSamples.contains(c.sample)) {
                if (s.bulk == null) {
                    s.bulk = c.sample;
                    s.bulkGvcf = h;
                    s.bulkAlt = sup;
                    int dp = 0;
                    for (final Map.Entry<String, Integer> x : c.pile.getOrDefault(p, Collections.emptyMap()).entrySet()) {
                        final char k = x.getKey().charAt(0);
                        if (k != '+' && k != '-') {
                            dp += x.getValue();
                        }
                    }
                    s.bulkDp = dp;
                }
                continue;
            }
            if (h) {
                s.gvcfCells++;
                s.maxGvcfAd = Math.max(s.maxGvcfAd, adFor(c, p, lr, a));
            }
            if (sup > 0) {
                s.altCells++;
                s.maxAlt = Math.max(s.maxAlt, sup);
                s.sumAlt += sup;
            }
        }
        w.stats.add(s);
        return s;
    }

    /** The finder-PL and QUAL-bound allele filters (true: drop a). */
    private boolean filterOut(final List<Cell> cells, final int p, final String lr, final String a) {
        int pl0 = 0;
        final List<Cell> others = new ArrayList<>();
        for (final Cell c : cells) {
            if (holds(c, p, lr, a)) {
                pl0 += c.cands.get(p).pl0;
            } else {
                others.add(c);
            }
        }
        if (pl0 < minFinderPl && others.stream().noneMatch(c -> c.support(p, lr, a) > 0)) {
            return true;
        }
        if (minQualBound > 0) {
            long bound = pl0;
            for (final Cell c : others) {
                bound += (long) c.support(p, lr, a) * qualBoundReadPhred;
            }
            if (bound < minQualBound) {
                qualPruned++;
                return true;
            }
        }
        return false;
    }

    /** Stage 3, after the allele filters: each cell's lacking positions, the indel intervals and their screens. */
    private int[] lackAndIntervals(final Work w, final List<Cell> cells, final int before, final int after) {
        for (final Cell c : cells) {
            for (final Map.Entry<Integer, TreeSet<String>> e : w.union.entrySet()) {
                final int p = e.getKey();
                final String lr = w.refs.get(p);
                if (e.getValue().stream().anyMatch(a -> !holds(c, p, lr, a) && (noReadGate || alwaysSamples.contains(c.sample) || c.support(p, lr, a) > 0))) {
                    c.lack.add(p);
                }
            }
        }
        final List<int[]> spans = new ArrayList<>();
        for (final Map.Entry<Integer, TreeSet<String>> e : w.union.entrySet()) {
            final String lr = w.refs.get(e.getKey());
            final int p = e.getKey();
            if (e.getValue().stream().anyMatch(a -> a.length() != lr.length())
                    || ("lacking".equals(reassemblyScope) && cells.stream().anyMatch(c -> c.lack.contains(p)))) {
                spans.add(new int[] {p - indelPadding, p + lr.length() + indelPadding});
            }
        }
        if ("all".equals(reassemblyScope)) {
            w.indelIntervals.add(w.iv);
        } else if ("indel".equals(reassemblyScope) || "lacking".equals(reassemblyScope)) {
            w.indelIntervals.addAll(mergeSpans(w.iv.getContig(), spans));
        } else {
            throw new UserException.BadInput("--reassembly-scope: indel, lacking or all");
        }
        for (final SimpleInterval x : w.indelIntervals) {
            final Set<String> keep = new HashSet<>();
            for (final Cell c : cells) {
                if (c.windows.stream().anyMatch(y -> y[0] <= x.getEnd() && y[1] >= x.getStart())) {
                    keep.add(c.sample);
                }
            }
            // a run cell whose GVCF calls a union allele inside the interval (>= --carrier-min-alt alt reads) assembles
            // too: the indel stage's calls replace every other source there, so its allele must reach the assembly
            if (carrierMinAlt >= 0) {
                for (final Map.Entry<Integer, TreeSet<String>> e : w.union.subMap(x.getStart(), true, x.getEnd(), true).entrySet()) {
                    final String lr = w.refs.get(e.getKey());
                    for (final Cell c : cells) {
                        if (!keep.contains(c.sample) && !panelSamples.contains(c.sample)
                                && e.getValue().stream().anyMatch(a -> heldAd(c, e.getKey(), lr, a) >= carrierMinAlt)) {
                            keep.add(c.sample);
                            carriersAdded++;
                        }
                    }
                }
            }
            w.screen.add(keep);
        }
        return new int[] {before, after};
    }

    private long carriersAdded = 0;

    /** The cell's GVCF AD for union allele a at p (-1 if its GVCF does not call it). */
    private static int heldAd(final Cell c, final int p, final String lr, final String a) {
        final Cand k = c.cands.get(p);
        if (k == null) {
            return -1;
        }
        for (int i = 0; i < k.alts.size(); i++) {
            if ((k.alts.get(i) + lr.substring(k.ref.length())).equals(a)) {
                return i < k.ads.size() ? k.ads.get(i) : 0;
            }
        }
        return -1;
    }

    private static boolean holds(final Cell c, final int p, final String lr, final String a) {
        final Cand k = c.cands.get(p);
        if (k == null) {
            return false;
        }
        for (final String x : k.alts) {
            if ((x + lr.substring(k.ref.length())).equals(a)) {
                return true;
            }
        }
        return false;
    }

    private void loadWindows(final Cell c, final String contig) {
        c.windows.clear();
        if (c.events != null) {
            final int col = mmq >= 60 ? 6 : 5;
            try {
                for (final String line : Files.readAllLines(Paths.get(c.events))) {
                    final String[] t = line.split("\t");
                    if (t.length > col && c.toCanon(t[0]).equals(contig) && Integer.parseInt(t[col].trim()) > 0) {
                        c.windows.add(new int[] {Integer.parseInt(t[1]) + 1 - windowPadding,
                                Integer.parseInt(t[2]) + windowPadding});
                    }
                }
            } catch (final IOException ex) {
                throw new UserException.CouldNotReadInputFile(c.events, ex);
            }
        }
        if (c.events == null && readIndelEvents) {
            for (final long k : c.readEvents) {
                c.windows.add(new int[] {(int) (k >> 32), (int) k});
            }
        }
        for (final Map.Entry<Integer, Cand> e : c.cands.entrySet()) {
            final Cand k = e.getValue();
            if (k.alts.stream().anyMatch(a -> a.length() != k.ref.length())) {
                c.windows.add(new int[] {e.getKey() - windowPadding, e.getKey() + k.ref.length() + windowPadding});
            }
        }
    }

    // ---- stage 4: rescoring each cell at its lacking positions
    private void rescore(final List<Work> works, final Cell c, final HcArgs a, final List<Cell> cells,
                         final ReadsPathDataSource all) {
        final ReadsPathDataSource ds = openReads(Collections.singletonList(new GATKPath(c.reads).toPath()));
        try {
            final HaplotypeCallerEngine e = engine(a, ds.getHeader());
            try {
                replayPooled(works, c, a, e, ds);
                rescoreAlone(works, c, a, e, ds, cells, all);
            } finally {
                shutdown(e);
            }
        } finally {
            closeReads(ds);
        }
    }

    /** --reassembly-genotyping patch: score this cell against the pooled haplotypes where it lacks an allele. */
    private void replayPooled(final List<Work> works, final Cell c, final HcArgs a, final HaplotypeCallerEngine e,
                              final ReadsPathDataSource ds) {
        final SAMFileHeader h = ds.getHeader();
        final ReferenceDataSource reference = ScantkEngineAccess.reference(this);
        for (final Work w : works) {
            for (final ScantkHaplotypeReuse.Region r : w.pooled) {
                final NavigableSet<Integer> here = c.lack.subSet(r.span.getStart(), true, r.span.getEnd(), true);
                if (r.haplotypes.isEmpty() || here.isEmpty()) {
                    continue;
                }
                final AssemblyRegion region = new AssemblyRegion(r.span, r.paddedSpan, true, h);
                region.addAll(cellReads(ds, r.paddedSpan, a, h));
                ScantkHaplotypeReuse.replay(ctx(e), r);
                try {
                    for (final VariantContext vc : call(e, ds, region)) {
                        if (here.contains(vc.getStart()) && !c.override.containsKey(vc.getStart())) {
                            c.override.put(vc.getStart(), vc);
                        }
                    }
                } finally {
                    ScantkHaplotypeReuse.clear(ctx(e));
                }
                replayed++;
            }
        }
    }

    private long replayed = 0, qualPruned = 0;

    /**
     * Read tags HaplotypeCaller can use (GATK 4.7.0.0 source): RG (sample), BI/BD (PairHMM indel
     * penalties), OQ (--use-original-qualities), NM/SA/XM (pileup detection). Every other tag is
     * dropped when a read is loaded: reading RG decodes all of a BAM record's tags into objects,
     * about 40% of a read's heap with typical aligner tags, and a removed tag is not decoded again.
     */
    static final Set<String> KEPT_TAGS = Set.of("RG", "BI", "BD", "OQ", "NM", "SA", "XM");

    /** HaplotypeCaller's standard load transformer, then unused tags removed. */
    private static ReadTransformer loadTransformer() {
        return HaplotypeCallerEngine.makeStandardHCReadTransformer().andThen(ScantkCombine::stripTags);
    }

    static GATKRead stripTags(final GATKRead read) {
        if (read instanceof SAMRecordToGATKReadAdapter) {
            final SAMRecord rec = ((SAMRecordToGATKReadAdapter) read).getEncapsulatedSamRecord();
            rec.getCigar();  // a CIGAR of over 65,535 operations is decoded from the CG tag: decode it first
            for (final SAMRecord.SAMTagAndValue t : rec.getAttributes()) {
                if (!KEPT_TAGS.contains(t.tag)) {
                    rec.setAttribute(t.tag, null);
                }
            }
        }
        return read;
    }

    /** One cell's reads over a span, through HaplotypeCaller's transformer, filters and downsampler. */
    private List<GATKRead> cellReads(final ReadsPathDataSource ds, final SimpleInterval span, final HcArgs a,
                                     final SAMFileHeader h) {
        Iterator<GATKRead> reads = ds.query(span);
        reads = new ReadTransformingIterator(reads, loadTransformer());
        reads = new ReadFilteringIterator(reads, hcReadFilter(h));
        if (a.region.maxReadsPerAlignmentStart > 0) {
            reads = new ReadsDownsamplingIterator(reads, Downsampling.positional(a.region.maxReadsPerAlignmentStart, h));
        }
        final List<GATKRead> out = new ArrayList<>();
        reads.forEachRemaining(out::add);
        return out;
    }

    /** Read tag on helper reads (other cells' reads relabelled into a rescored cell's region: assembly only). */
    private static final String HELPER_TAG = "XH";

    /**
     * --rescore-assembly pooled: add to a rescored cell's region the reads of the other cells rescored there and,
     * for each union allele it lacks there, of the --rescore-finders cells holding it with the most GVCF AD.
     * They take the cell's read group (the engine is single-sample) and HELPER_TAG, which drops them after assembly.
     */
    private void addHelpers(final List<Work> works, final AssemblyRegion region, final Cell c, final List<Cell> cells,
                            final ReadsPathDataSource all, final HcArgs a, final String rg) {
        final SimpleInterval sp = region.getSpan();
        final Set<String> helpers = new LinkedHashSet<>();
        for (final Cell o : cells) {
            if (o != c && !o.lack.subSet(sp.getStart(), true, sp.getEnd(), true).isEmpty()) {
                helpers.add(o.sample);
            }
        }
        if (rescoreFinders > 0) {
            for (final int p : c.lack.subSet(sp.getStart(), true, sp.getEnd(), true)) {
                final Work w = works.stream().filter(x -> x.iv.getStart() <= p && x.iv.getEnd() >= p).findFirst().orElse(null);
                if (w == null || w.union.get(p) == null) {
                    continue;
                }
                final String lr = w.refs.get(p);
                for (final String al : w.union.get(p)) {
                    if (holds(c, p, lr, al)) {
                        continue;
                    }
                    cells.stream().filter(o -> o != c && holds(o, p, lr, al))
                            .sorted(Comparator.comparingInt((Cell o) -> -adFor(o, p, lr, al)).thenComparingInt(o -> -o.cands.get(p).pl0))
                            .limit(rescoreFinders).forEach(o -> helpers.add(o.sample));
                }
            }
        }
        if (helpers.isEmpty()) {
            return;
        }
        helperRegions++;
        helperSamples += helpers.size();
        final SAMFileHeader ah = all.getHeader();
        final List<GATKRead> merged = new ArrayList<>(region.getReads());
        for (final GATKRead r : cellReads(all, region.getPaddedSpan(), a, ah)) {
            if (helpers.contains(ReadUtils.getSampleName(r, ah))) {
                final GATKRead x = r.copy();
                if (rg != null) {
                    x.setReadGroup(rg);
                }
                x.setAttribute(HELPER_TAG, 1);
                merged.add(x);
                helperReads++;
            }
        }
        merged.sort(Comparator.comparingInt(GATKRead::getStart));
        region.clearReads();
        region.addAll(merged);
    }

    /** The cell's GVCF AD for union allele a at p (0 if it does not hold it). */
    private static int adFor(final Cell c, final int p, final String lr, final String a) {
        final Cand k = c.cands.get(p);
        if (k == null) {
            return 0;
        }
        for (int i = 0; i < k.alts.size(); i++) {
            if ((k.alts.get(i) + lr.substring(k.ref.length())).equals(a)) {
                return i < k.ads.size() ? k.ads.get(i) : 0;
            }
        }
        return 0;
    }

    /** Rescoring from this cell's reads alone, with the union alleles forced. */
    private void rescoreAlone(final List<Work> works, final Cell c, final HcArgs a, final HaplotypeCallerEngine e,
                              final ReadsPathDataSource ds, final List<Cell> cells, final ReadsPathDataSource all) {
        final boolean pooled = "pooled".equals(rescoreAssembly);
        final String rg = ds.getHeader().getReadGroups().isEmpty() ? null : ds.getHeader().getReadGroups().get(0).getId();
        final Map<String, List<int[]>> spans = new TreeMap<>();
        for (final Work w : works) {
            for (final int p : c.lack.subSet(w.iv.getStart(), true, w.iv.getEnd(), true)) {
                if (c.override.containsKey(p) || (!noIndel && !patchMode() && w.insideIndel(p))) {
                    continue;  // done from the pooled haplotypes, or joint reassembly replaces the merge there
                }
                spans.computeIfAbsent(w.iv.getContig(), k -> new ArrayList<>()).add(
                        new int[] {p - RESCORE_PADDING, p + w.refs.get(p).length() - 1 + RESCORE_PADDING});
            }
        }
        if (spans.isEmpty()) {
            return;
        }
        {
            final ReferenceDataSource reference = ScantkEngineAccess.reference(this);
            for (final Map.Entry<String, List<int[]>> s : spans.entrySet()) {
                final AssemblyRegionIterator it = regions(a, e, ds, mergeSpans(s.getKey(), s.getValue()));
                while (it.hasNext()) {
                    final AssemblyRegion region = it.next();
                    final long t0 = System.nanoTime();
                    if (pooled) {
                        rescoreRegions++;
                        addHelpers(works, region, c, cells, all, a, rg);
                        ScantkAssemblyScreen.setGenotypingDrop(ctx(e), r -> r.hasAttribute(HELPER_TAG));
                    }
                    try {
                        for (final VariantContext vc : call(e, ds, region)) {
                            if (c.lack.contains(vc.getStart()) && !c.override.containsKey(vc.getStart())) {
                                c.override.put(vc.getStart(), vc);
                            }
                        }
                    } finally {
                        if (pooled) {
                            ScantkAssemblyScreen.setGenotypingDrop(ctx(e), null);
                        }
                    }
                    if (rdiag != null) {
                        final SimpleInterval sp = region.getSpan();
                        rdiag.printf("%s\t%d\t%d\t%s\t%d\t%d%n", sp.getContig(), sp.getStart(), sp.getEnd(), c.sample,
                                c.lack.subSet(sp.getStart(), true, sp.getEnd(), true).size(), System.nanoTime() - t0);
                    }
                }
            }
        }
    }

    /** --rescore-assembly shared: half-width of the active span around each lacked position before merging. */
    private static final int SHARED_SPAN_PADDING = 25;
    private long sharedFallbacks = 0;
    /** shared rescoring timers (ns): phase (a) region stream, scoring engine setup, scoring read queries, scoring calls */
    private long tRegions = 0, tSetup = 0, tQuery = 0, tCall = 0;
    /** SCANTK_QUERY_PER_REGION=1: the old per-region read queries in shared scoring (for timing and output checks) */
    private final boolean queryPerRegion = System.getenv("SCANTK_QUERY_PER_REGION") != null;

    /**
     * --rescore-assembly shared. (a) Regions: the positions some sample lacks (outside indel intervals),
     * each widened by SHARED_SPAN_PADDING, merged, cut into assembly regions with every position active.
     * (b) One assembly per region from the --always-sample samples' reads and, for each allele a sample
     * lacks there, the --rescore-finders cells holding it with the most GVCF AD; --max-haplotypes caps it.
     * The haplotypes are recorded, not genotyped. (c) Each sample lacking a position in the region is
     * scored, its own reads only, against the recorded haplotypes (forced union alleles added as usual).
     */
    private void sharedRescore(final List<Work> works, final List<Cell> cells, final ReadsPathDataSource all,
                               final HcArgs scoreArgs) {
        final SAMFileHeader h = all.getHeader();
        final SAMSequenceDictionary dict = getBestAvailableSequenceDictionary();
        final HcArgs asmArgs = parseHcArgs("--max-num-haplotypes-in-population " + maxHaplotypes);
        final Set<String> present = cells.stream().map(c -> c.sample).collect(Collectors.toSet());
        final ReferenceDataSource reference = ScantkEngineAccess.reference(this);
        final HaplotypeCallerEngine ae = engine(asmArgs, h);
        try {
            for (final Work w : works) {
                final TreeMap<Integer, Set<String>> lackers = new TreeMap<>();
                for (final Cell c : cells) {
                    for (final int p : c.lack.subSet(w.iv.getStart(), true, w.iv.getEnd(), true)) {
                        if (noIndel || !w.insideIndel(p)) {
                            lackers.computeIfAbsent(p, k -> new TreeSet<>()).add(c.sample);
                        }
                    }
                }
                if (lackers.isEmpty()) {
                    continue;
                }
                final int clen = dict.getSequence(w.iv.getContig()).getSequenceLength();
                final List<int[]> spans = new ArrayList<>();
                for (final int p : lackers.keySet()) {
                    spans.add(new int[] {p - SHARED_SPAN_PADDING,
                            Math.min(clen, p + w.refs.get(p).length() - 1 + SHARED_SPAN_PADDING)});
                }
                final List<SimpleInterval> ivs = mergeSpans(w.iv.getContig(), spans);
                final Iterator<AssemblyRegion> it = new ActivitySidecar.RegionIterator(regionReads(asmArgs, all, ivs), ivs, h,
                        asmArgs.region, ae, null);
                while (true) {
                    final long tr = System.nanoTime();
                    if (!it.hasNext()) {
                        tRegions += System.nanoTime() - tr;
                        break;
                    }
                    final AssemblyRegion region = it.next();
                    tRegions += System.nanoTime() - tr;
                    final SimpleInterval sp = region.getSpan();
                    final java.util.NavigableMap<Integer, Set<String>> here = lackers.subMap(sp.getStart(), true, sp.getEnd(), true);
                    if (here.isEmpty()) {
                        continue;
                    }
                    final Shared s = new Shared(w.shared.size(), sp, region.getPaddedSpan());
                    for (final String b : alwaysSamples) {
                        if (present.contains(b)) {
                            s.participants.add(b);
                        }
                    }
                    for (final Map.Entry<Integer, Set<String>> x : here.entrySet()) {
                        final int p = x.getKey();
                        s.loci.add(p);
                        s.scored.addAll(x.getValue());
                        w.sharedAt.put(p, s);
                        if (rescoreFinders <= 0 || w.union.get(p) == null) {
                            continue;
                        }
                        final String lr = w.refs.get(p);
                        for (final String al : w.union.get(p)) {
                            final boolean lacked = cells.stream().anyMatch(c -> x.getValue().contains(c.sample) && !holds(c, p, lr, al));
                            if (!lacked) {
                                continue;
                            }
                            cells.stream().filter(o -> !alwaysSamples.contains(o.sample) && holds(o, p, lr, al))
                                    .sorted(Comparator.comparingInt((Cell o) -> -adFor(o, p, lr, al)).thenComparingInt(o -> -o.cands.get(p).pl0))
                                    .limit(rescoreFinders).forEach(o -> {
                                        s.finders.add(o.sample);
                                        s.participants.add(o.sample);
                                    });
                        }
                    }
                    for (final GATKRead r : region.getReads()) {
                        s.allReads++;
                        if (s.participants.contains(ReadUtils.getSampleName(r, h))) {
                            s.asmReads++;
                        }
                    }
                    final List<ScantkHaplotypeReuse.Region> rec = new ArrayList<>();
                    ScantkAssemblyScreen.set(ctx(ae), r -> s.participants.contains(ReadUtils.getSampleName(r, h)));
                    ScantkHaplotypeReuse.record(ctx(ae), rec);
                    final long t0 = System.nanoTime();
                    try {
                        ae.callRegion(region, new FeatureContext(features, region.getPaddedSpan()),
                                new ReferenceContext(reference, region.getPaddedSpan()));
                    } finally {
                        ScantkAssemblyScreen.clear(ctx(ae));
                        ScantkHaplotypeReuse.clear(ctx(ae));
                    }
                    s.asmNs = System.nanoTime() - t0;
                    s.rec = rec.isEmpty() ? null : rec.get(rec.size() - 1);
                    w.shared.add(s);
                }
            }
        } finally {
            shutdown(ae);
        }
        for (final Cell c : cells) {
            if (works.stream().noneMatch(w -> w.shared.stream().anyMatch(s -> s.scored.contains(c.sample)))) {
                continue;
            }
            final long ts = System.nanoTime();
            final ReadsPathDataSource ds = openReads(Collections.singletonList(new GATKPath(c.reads).toPath()));
            try {
                final SAMFileHeader ch = ds.getHeader();
                final HaplotypeCallerEngine e = engine(scoreArgs, ch);
                final ReadCursor cursor = queryPerRegion ? null : new ReadCursor(ds, scoreArgs);
                tSetup += System.nanoTime() - ts;
                try {
                    for (final Work w : works) {
                        for (final Shared s : w.shared) {
                            if (!s.scored.contains(c.sample)) {
                                continue;
                            }
                            final AssemblyRegion region = s.rec == null ? new AssemblyRegion(s.span, s.padded, true, ch)
                                    : new AssemblyRegion(s.rec.span, s.rec.paddedSpan, true, ch);
                            final long tq = System.nanoTime();
                            final List<GATKRead> rs = cursor == null ? cellReads(ds, region.getPaddedSpan(), scoreArgs, ch)
                                    : cursor.overlapping(region.getPaddedSpan());
                            region.addAll(rs);
                            tQuery += System.nanoTime() - tq;
                            s.scoreReads += rs.size();
                            s.scoreSamples++;
                            if (s.rec != null) {
                                ScantkHaplotypeReuse.replay(ctx(e), s.rec);
                            } else {
                                s.fallback = true;
                                sharedFallbacks++;  // nothing recorded: this sample's own reads assemble
                            }
                            final long t0 = System.nanoTime();
                            try {
                                for (final VariantContext vc : call(e, ds, region)) {
                                    final int p = vc.getStart();
                                    if (s.loci.contains(p) && c.lack.contains(p) && !c.override.containsKey(p)) {
                                        c.override.put(p, vc);
                                    }
                                }
                            } finally {
                                ScantkHaplotypeReuse.clear(ctx(e));
                            }
                            s.scoreNs += System.nanoTime() - t0;
                            tCall += System.nanoTime() - t0;
                        }
                    }
                } finally {
                    shutdown(e);
                }
            } finally {
                closeReads(ds);
            }
        }
        logSharedRescore(works);
    }

    private void logSharedRescore(final List<Work> works) {
        long n = 0, haps = 0, part = 0, fin = 0, scored = 0, asmR = 0, scoreR = 0;
        for (final Work w : works) {
            for (final Shared s : w.shared) {
                n++;
                haps += s.rec == null ? 0 : s.rec.haplotypes.size();
                part += s.participants.size();
                fin += s.finders.size();
                scored += s.scoreSamples;
                asmR += s.asmReads;
                scoreR += s.scoreReads;
            }
        }
        logger.info(String.format("scantk combine: shared rescoring: %d regions; per region: participants %.2f (finders %.2f), "
                + "assembly reads %.1f, non-reference haplotypes %.2f, scored samples %.2f, scored reads %.1f; "
                + "regions with nothing recorded %d; seconds: region stream %.1f, scoring setup %.1f, scoring read queries %.1f, "
                + "scoring calls %.1f", n, part / (double) Math.max(1, n), fin / (double) Math.max(1, n),
                asmR / (double) Math.max(1, n), haps / (double) Math.max(1, n), scored / (double) Math.max(1, n),
                scoreR / (double) Math.max(1, n), sharedFallbacks, tRegions / 1e9, tSetup / 1e9, tQuery / 1e9, tCall / 1e9));
    }

    /** The AD of union allele a (at p, longest REF lr) in rescored record vc's genotype: {ref, alt, DP}, or null. */
    private static int[] adOf(final VariantContext vc, final String lr, final String a) {
        if (vc == null || vc.getNSamples() == 0 || !vc.getGenotype(0).hasAD()) {
            return null;
        }
        final Genotype g = vc.getGenotype(0);
        final int[] ad = g.getAD();
        final String vr = vc.getReference().getBaseString();
        int alt = 0;
        for (int i = 1; i < vc.getNAlleles() && i < ad.length; i++) {
            final String x = vc.getAlleles().get(i).getBaseString();
            final String xn = lr.length() >= vr.length() ? x + lr.substring(vr.length()) : null;
            if (a.equals(xn) || (lr.length() < vr.length() && (a + vr.substring(lr.length())).equals(x))) {
                alt = ad[i];
            }
        }
        return new int[] {ad[0], alt, g.hasDP() ? g.getDP() : -1};
    }

    /** --locus-metrics: one row per union allele. */
    private void writeMetrics(final List<Work> works, final List<Cell> cells) {
        try (java.io.PrintWriter out = new java.io.PrintWriter(locusMetrics)) {
            out.println(String.join("\t", "contig", "pos", "ref", "alt", "type", "status",
                    "gvcf_cells", "max_gvcf_ad", "alt_read_cells", "max_cell_alt_reads", "sum_cell_alt_reads",
                    "bulk", "bulk_gvcf", "bulk_alt_reads", "bulk_depth", "lacking_cells", "bulk_lacking",
                    "region", "region_start", "region_end", "region_loci",
                    "asm_samples", "asm_finders", "asm_reads", "region_reads", "asm_haplotypes", "asm_cap", "asm_ms",
                    "scored_samples", "scored_reads", "score_ms",
                    "bulk_ref_after", "bulk_alt_after", "bulk_dp_after", "max_lacking_cell_alt_after"));
            final Map<String, Cell> by = new HashMap<>();
            cells.forEach(c -> by.put(c.sample, c));
            for (final Work w : works) {
                for (final Stat s : w.stats) {
                    final int p = s.pos;
                    int lacking = 0, maxAfter = -1;
                    boolean bulkLacking = false;
                    for (final Cell c : cells) {
                        final boolean lacks = c.lack.contains(p) && !holds(c, p, s.ref, s.alt)
                                && (noReadGate || alwaysSamples.contains(c.sample) || c.support(p, s.ref, s.alt) > 0);
                        if (!lacks) {
                            continue;
                        }
                        if (alwaysSamples.contains(c.sample)) {
                            bulkLacking |= c.sample.equals(s.bulk);
                        } else {
                            lacking++;
                            final int[] ad = adOf(c.override.get(p), s.ref, s.alt);
                            if (ad != null) {
                                maxAfter = Math.max(maxAfter, ad[1]);
                            }
                        }
                    }
                    final Shared r = w.sharedAt.get(p);
                    String status = s.status;
                    if (status == null) {
                        status = !noIndel && w.insideIndel(p) ? "indel_interval"
                                : lacking == 0 && !bulkLacking ? "not_lacked" : r != null ? "rescored" : "lacked_not_rescored";
                    }
                    int[] b = s.bulk == null ? null : adOf(by.get(s.bulk).override.get(p), s.ref, s.alt);
                    if (b == null && s.bulk != null && bulkSubthresholdCounts && "indel_interval".equals(status)) {
                        b = w.bulkSub.get(normKey(s.bulk, p, s.ref, s.alt));
                    }
                    final String na = ".";
                    final List<Object> row = new ArrayList<>(Arrays.asList(w.iv.getContig(), p, s.ref, s.alt,
                            s.ref.length() == s.alt.length() ? "snv" : "indel", status,
                            s.gvcfCells, s.maxGvcfAd, s.altCells, s.maxAlt, s.sumAlt,
                            s.bulk == null ? na : s.bulk, s.bulk == null ? na : (s.bulkGvcf ? 1 : 0),
                            s.bulk == null ? na : s.bulkAlt, s.bulk == null ? na : s.bulkDp, lacking, bulkLacking ? 1 : 0));
                    if (r == null) {
                        row.addAll(Collections.nCopies(14, na));
                    } else {
                        final int nh = r.rec == null ? -1 : r.rec.haplotypes.size();
                        row.addAll(Arrays.asList(r.id, r.span.getStart(), r.span.getEnd(), r.loci.size(),
                                r.participants.size(), r.finders.size(), r.asmReads, r.allReads,
                                nh < 0 ? na : nh, nh < 0 ? na : (nh + 1 >= maxHaplotypes ? 1 : 0),
                                String.format("%.1f", r.asmNs / 1e6), r.scoreSamples, r.scoreReads,
                                String.format("%.1f", r.scoreNs / 1e6)));
                    }
                    if (b == null) {
                        row.addAll(Arrays.asList(na, na, na));
                    } else {
                        row.add(b[0]);
                        row.add(b[1]);
                        row.add(b[2] < 0 ? na : String.valueOf(b[2]));
                    }
                    row.add(maxAfter < 0 ? na : maxAfter);
                    out.println(row.stream().map(String::valueOf).collect(Collectors.joining("\t")));
                }
            }
        } catch (final IOException ex) {
            throw new UserException.CouldNotCreateOutputFile(locusMetrics, ex);
        }
    }

    // ---- decode once: the rescore and indel stages over one shared forward read stream

    /** SCANTK_DECODE_ONCE=0: the stages read on their own, as before (for timing and output checks). */
    private final boolean decodeOnceOn = !"0".equals(System.getenv("SCANTK_DECODE_ONCE"));
    /** How far below the earliest pending region the read tape keeps reads (trimmed scoring spans, smoothing). */
    private static final int TAPE_SAFETY = 2000;

    /** The cells' read-group ids, if no two cells share one (reads from the merged source keep their ids), else null. */
    private Map<String, SAMFileHeader> cellHeaders(final List<Cell> cells) {
        final Map<String, SAMFileHeader> out = new HashMap<>();
        final Set<String> ids = new HashSet<>();
        for (final Cell c : cells) {
            final ReadsPathDataSource ds = new ReadsPathDataSource(Collections.singletonList(new GATKPath(c.reads).toPath()), readerFactory());
            try {
                final SAMFileHeader ch = ds.getHeader();
                for (final htsjdk.samtools.SAMReadGroupRecord rg : ch.getReadGroups()) {
                    if (!ids.add(rg.getId())) {
                        return null;
                    }
                }
                out.put(c.sample, ch);
            } finally {
                ds.close();
            }
        }
        return out;
    }

    /** A region stream's reads from the tape: reads overlapping the padded intervals, HC's filters and downsampler. */
    private Iterator<GATKRead> tapeRegionReads(final ReadTape tape, final HcArgs a, final List<SimpleInterval> intervals,
                                               final SAMFileHeader h, final SAMSequenceDictionary dict, final List<PositionalDownsampler> ds,
                                               final List<ReadTape.Tap> taps) {
        final List<SimpleInterval> padded = intervals.stream()
                .map(x -> x.expandWithinContig(a.region.assemblyRegionPadding, dict)).collect(Collectors.toList());
        final ReadTape.Tap tap = tape.overlapping(padded);
        taps.add(tap);
        Iterator<GATKRead> reads = tap;
        reads = new ReadFilteringIterator(reads, hcReadFilter(h));
        if (a.region.maxReadsPerAlignmentStart > 0) {
            final PositionalDownsampler d = Downsampling.positional(a.region.maxReadsPerAlignmentStart, h);
            ds.add(d);
            reads = new ReadsDownsamplingIterator(reads, d);
        }
        return reads;
    }

    /**
     * The shared rescoring (as sharedRescore) and the indel stage (as indels) in one forward pass per work
     * interval: one read tape (every sample's reads decoded once), the two region streams advanced together
     * in position order, each rescoring region's cells scored right after its assembly, reads dropped once
     * every pending region has passed them.
     */
    private void decodeOnce(final List<Work> works, final List<Cell> cells, final ReadsPathDataSource all,
                            final HcArgs scoreArgs, final Map<String, SAMFileHeader> cellHeader,
                            final HcArgs indelArgs, final HaplotypeCallerEngine indelEngine) {
        final SAMFileHeader h = all.getHeader();
        final SAMSequenceDictionary dict = getBestAvailableSequenceDictionary();
        final ReferenceDataSource reference = ScantkEngineAccess.reference(this);
        final HcArgs asmArgs = scoreArgs == null ? null : parseHcArgs("--max-num-haplotypes-in-population " + maxHaplotypes);
        final HaplotypeCallerEngine ae = asmArgs == null ? null : engine(asmArgs, h);
        final Set<String> present = cells.stream().map(c -> c.sample).collect(Collectors.toSet());
        final Map<String, HaplotypeCallerEngine> cellEngine = new HashMap<>();
        final List<PositionalDownsampler> downsamplers = new ArrayList<>();
        final List<ReadTape.Cursor> allCursors = new ArrayList<>();
        long decoded = 0, maxHeld = 0, asmNs = 0, indelNs = 0, backwards = 0;
        final long t00 = System.nanoTime();
        // each stream draws from its own state of GATK's global generators, all starting from the state here
        // (the old stage-by-stage order drew rescoring, then each cell, then the indel stage, one after another)
        final RandomState start = RandomState.capture();
        if (DUMP != null) {
            // GATK's java.util.Random as stage 4 (and the indel stage) start: each read stream draws from a copy
            try {
                Files.createDirectories(Paths.get(DUMP));
                Files.write(Paths.get(DUMP, "stage4.random.tsv"), (RandomState.describe() + "\n").getBytes());
            } catch (final IOException ex) {
                throw new UserException.CouldNotCreateOutputFile(DUMP, ex);
            }
        }
        try {
            for (final Work w : works) {
                // the rescoring regions, as sharedRescore makes them
                final TreeMap<Integer, Set<String>> lackers = new TreeMap<>();
                List<SimpleInterval> ivs = Collections.emptyList();
                if (scoreArgs != null) {
                    for (final Cell c : cells) {
                        for (final int p : c.lack.subSet(w.iv.getStart(), true, w.iv.getEnd(), true)) {
                            if (noIndel || !w.insideIndel(p)) {
                                lackers.computeIfAbsent(p, k -> new TreeSet<>()).add(c.sample);
                            }
                        }
                    }
                    if (!lackers.isEmpty()) {
                        final int clen = dict.getSequence(w.iv.getContig()).getSequenceLength();
                        final List<int[]> spans = new ArrayList<>();
                        for (final int p : lackers.keySet()) {
                            spans.add(new int[] {p - SHARED_SPAN_PADDING,
                                    Math.min(clen, p + w.refs.get(p).length() - 1 + SHARED_SPAN_PADDING)});
                        }
                        ivs = mergeSpans(w.iv.getContig(), spans);
                    }
                }
                final boolean doIndel = indelArgs != null && !w.indelIntervals.isEmpty();
                if (ivs.isEmpty() && !doIndel) {
                    continue;
                }
                // one read tape over everything either stream needs
                final List<int[]> need = new ArrayList<>();
                for (final SimpleInterval x : ivs) {
                    final int pad = asmArgs.region.assemblyRegionPadding + TAPE_SAFETY;
                    need.add(new int[] {x.getStart() - pad, x.getEnd() + pad});
                }
                if (doIndel) {
                    for (final SimpleInterval x : w.indelIntervals) {
                        final int pad = indelArgs.region.assemblyRegionPadding + TAPE_SAFETY;
                        need.add(new int[] {x.getStart() - pad, x.getEnd() + pad});
                    }
                }
                final int clen = dict.getSequence(w.iv.getContig()).getSequenceLength();
                // one contiguous span: the per-cell cursors it replaces read everything from their first region on
                int lo = Integer.MAX_VALUE, hi = 0;
                for (final int[] x : need) {
                    lo = Math.min(lo, x[0]);
                    hi = Math.max(hi, x[1]);
                }
                final List<SimpleInterval> needed = Collections.singletonList(
                        new SimpleInterval(w.iv.getContig(), Math.max(1, lo), Math.min(clen, hi)));
                all.setTraversalBounds(needed);
                final ReadTape tape = new ReadTape(all.iterator(), loadTransformer(), h);
                final ReadTape.RandomStream rRng = new ReadTape.RandomStream(start), iRng = new ReadTape.RandomStream(start);
                final List<ReadTape.Tap> rTap = new ArrayList<>(), iTap = new ArrayList<>();
                final List<SimpleInterval> rIvs = ivs;
                final Iterator<AssemblyRegion> rIt = rIvs.isEmpty() ? Collections.emptyIterator()
                        : rRng.get(() -> new ActivitySidecar.RegionIterator(tapeRegionReads(tape, asmArgs, rIvs, h, dict, downsamplers, rTap),
                                rIvs, h, asmArgs.region, ae, null));
                Iterator<AssemblyRegion> iIt = Collections.emptyIterator();
                final Map<String, GvcfCursor> gcursors = new HashMap<>();
                ReadTape.Cursor lowAll = null;
                if (doIndel) {
                    final Iterator<GATKRead> ir = tapeRegionReads(tape, indelArgs, w.indelIntervals, h, dict, downsamplers, iTap);
                    if ("activity".equals(indelRegions)) {
                        final List<SimpleInterval> padded = w.indelIntervals.stream()
                                .map(x -> x.expandWithinContig(indelArgs.region.assemblyRegionPadding, dict)).collect(Collectors.toList());
                        iIt = iRng.get(() -> new AssemblyRegionIterator(new BranchShard(w.indelIntervals, padded, ir), h, reference,
                                features, indelEngine, indelArgs.region, false));
                    } else {
                        if ("sidecar".equals(indelRegions) && sidecars == null) {
                            sidecars = new HashMap<>();
                            for (final String f : activity) {
                                final ActivitySidecar.Reader r = new ActivitySidecar.Reader(f);
                                sidecars.put(r.sample, r);
                            }
                            for (final Cell c : cells) {
                                if (!sidecars.containsKey(c.sample)) {
                                    throw new UserException.BadInput("--indel-regions sidecar: no --activity file for " + c.sample);
                                }
                            }
                        } else if (!"intervals".equals(indelRegions) && !"sidecar".equals(indelRegions)) {
                            throw new UserException.BadInput("--indel-regions: activity, sidecar or intervals");
                        }
                        iIt = iRng.get(() -> new ActivitySidecar.RegionIterator(ir, w.indelIntervals, h, indelArgs.region, indelEngine,
                                "sidecar".equals(indelRegions) ? sidecars : null));
                    }
                    if (screenRefGq > 0) {
                        for (final Cell c : cells) {
                            gcursors.put(c.sample, new GvcfCursor(c, w.iv));
                        }
                    }
                    if (lowMmq != null) {
                        lowAll = tape.new Cursor(null, r -> r.getMappingQuality() < mmq, lowReadFilter(h), 0, h, true, null);
                    }
                }
                final Map<String, ReadTape.Cursor> scoreCursor = new HashMap<>(), lowCursor = new HashMap<>();
                final Map<String, ReadTape.RandomStream> cellRng = new HashMap<>();
                if (!ivs.isEmpty()) {
                    for (final Cell c : cells) {
                        final SAMFileHeader ch = cellHeader.get(c.sample);
                        final ReadTape.RandomStream rng = new ReadTape.RandomStream(start);
                        cellRng.put(c.sample, rng);
                        final ReadTape.Cursor sc = tape.new Cursor(c.sample, null, hcReadFilter(ch),
                                scoreArgs.region.maxReadsPerAlignmentStart, ch, false, rng);
                        scoreCursor.put(c.sample, sc);
                        allCursors.add(sc);
                        if (lowMmq != null) {
                            lowCursor.put(c.sample, tape.new Cursor(c.sample, r -> r.getMappingQuality() < mmq, lowReadFilter(ch), 0, ch,
                                    true, null));
                        }
                    }
                }
                final ReadTape.Cursor lowAllF = lowAll;
                AssemblyRegion rHead = null, iHead = null;
                try {
                    while (true) {
                        if (rHead == null && !rTap.isEmpty()) {
                            rHead = rRng.get(() -> rIt.hasNext() ? rIt.next() : null);
                            if (rHead == null) {
                                rTap.forEach(ReadTape.Tap::close);
                                rTap.clear();
                            }
                        }
                        if (iHead == null && !iTap.isEmpty()) {
                            final Iterator<AssemblyRegion> ii = iIt;
                            iHead = iRng.get(() -> ii.hasNext() ? ii.next() : null);
                            if (iHead == null) {
                                iTap.forEach(ReadTape.Tap::close);
                                iTap.clear();
                            }
                        }
                        if (rHead == null && iHead == null) {
                            break;
                        }
                        int low = Integer.MAX_VALUE;
                        if (rHead != null) {
                            low = Math.min(low, rHead.getPaddedSpan().getStart());
                        }
                        if (iHead != null) {
                            low = Math.min(low, iHead.getPaddedSpan().getStart());
                        }
                        tape.trim(low - TAPE_SAFETY);
                        if (rHead != null && (iHead == null || rHead.getSpan().getStart() <= iHead.getSpan().getStart())) {
                            final AssemblyRegion region = rHead;
                            rHead = null;
                            final long t0 = System.nanoTime();
                            final Shared s = rRng.get(() -> assembleShared(w, region, lackers, present, cells, h, ae, reference));
                            asmNs += System.nanoTime() - t0;
                            if (s != null) {
                                for (final Cell c : cells) {
                                    if (s.scored.contains(c.sample)) {
                                        final SAMFileHeader ch = cellHeader.get(c.sample);
                                        HaplotypeCallerEngine e = cellEngine.get(c.sample);
                                        if (e == null) {
                                            final long ts = System.nanoTime();
                                            e = engine(scoreArgs, ch);
                                            cellEngine.put(c.sample, e);
                                            tSetup += System.nanoTime() - ts;
                                        }
                                        scoreShared(s, c, e, ch, scoreCursor.get(c.sample), lowCursor.get(c.sample), cellRng.get(c.sample));
                                    }
                                }
                            }
                        } else {
                            final AssemblyRegion region = iHead;
                            iHead = null;
                            final long t0 = System.nanoTime();
                            iRng.run(() -> indelRegion(w, region, h, cells, gcursors, indelEngine, r -> callLow(indelEngine, lowAllF, r)));
                            indelNs += System.nanoTime() - t0;
                        }
                    }
                } finally {
                    gcursors.values().forEach(GvcfCursor::close);
                }
                decoded += tape.decoded;
                maxHeld = Math.max(maxHeld, tape.maxHeld);
                for (final ReadTape.Cursor c : scoreCursor.values()) {
                    backwards += c.backwards;
                }
            }
        } finally {
            all.setTraversalBounds((List<SimpleInterval>) null);
            if (ae != null) {
                shutdown(ae);
            }
            cellEngine.values().forEach(this::shutdown);
        }
        long discards = downsamplers.stream().mapToLong(PositionalDownsampler::getNumberOfDiscardedItems).sum()
                + allCursors.stream().mapToLong(ReadTape.Cursor::discarded).sum();
        logger.info(String.format("scantk combine: decode once: %d reads decoded, at most %d held, scoring spans going back %d, "
                + "downsampled away %d; seconds: total %.1f, rescore assembly %.1f, rescore scoring %.1f (read handout %.1f), "
                + "indel regions %.1f", decoded, maxHeld, backwards, discards, (System.nanoTime() - t00) / 1e9, asmNs / 1e9,
                tCall / 1e9, tQuery / 1e9, indelNs / 1e9));
        if (scoreArgs != null) {
            logSharedRescore(works);
        }
    }

    /** One shared-rescoring region's assembly (sharedRescore's phase b); null if no lacked position falls in it. */
    private Shared assembleShared(final Work w, final AssemblyRegion region, final TreeMap<Integer, Set<String>> lackers,
                                  final Set<String> present, final List<Cell> cells, final SAMFileHeader h,
                                  final HaplotypeCallerEngine ae, final ReferenceDataSource reference) {
        final SimpleInterval sp = region.getSpan();
        final java.util.NavigableMap<Integer, Set<String>> here = lackers.subMap(sp.getStart(), true, sp.getEnd(), true);
        if (here.isEmpty()) {
            return null;
        }
        final Shared s = new Shared(w.shared.size(), sp, region.getPaddedSpan());
        for (final String b : alwaysSamples) {
            if (present.contains(b)) {
                s.participants.add(b);
            }
        }
        for (final Map.Entry<Integer, Set<String>> x : here.entrySet()) {
            final int p = x.getKey();
            s.loci.add(p);
            s.scored.addAll(x.getValue());
            w.sharedAt.put(p, s);
            if (rescoreFinders <= 0 || w.union.get(p) == null) {
                continue;
            }
            final String lr = w.refs.get(p);
            for (final String al : w.union.get(p)) {
                final boolean lacked = cells.stream().anyMatch(c -> x.getValue().contains(c.sample) && !holds(c, p, lr, al));
                if (!lacked) {
                    continue;
                }
                cells.stream().filter(o -> !alwaysSamples.contains(o.sample) && holds(o, p, lr, al))
                        .sorted(Comparator.comparingInt((Cell o) -> -adFor(o, p, lr, al)).thenComparingInt(o -> -o.cands.get(p).pl0))
                        .limit(rescoreFinders).forEach(o -> {
                            s.finders.add(o.sample);
                            s.participants.add(o.sample);
                        });
            }
        }
        for (final GATKRead r : region.getReads()) {
            s.allReads++;
            if (s.participants.contains(ReadUtils.getSampleName(r, h))) {
                s.asmReads++;
            }
        }
        final List<ScantkHaplotypeReuse.Region> rec = new ArrayList<>();
        ScantkAssemblyScreen.set(ctx(ae), r -> s.participants.contains(ReadUtils.getSampleName(r, h)));
        ScantkHaplotypeReuse.record(ctx(ae), rec);
        final long t0 = System.nanoTime();
        try {
            ae.callRegion(region, new FeatureContext(features, region.getPaddedSpan()),
                    new ReferenceContext(reference, region.getPaddedSpan()));
        } finally {
            ScantkAssemblyScreen.clear(ctx(ae));
            ScantkHaplotypeReuse.clear(ctx(ae));
        }
        s.asmNs = System.nanoTime() - t0;
        s.rec = rec.isEmpty() ? null : rec.get(rec.size() - 1);
        w.shared.add(s);
        return s;
    }

    /** One cell scored against one shared region's recorded haplotypes (sharedRescore's phase c). */
    private void scoreShared(final Shared s, final Cell c, final HaplotypeCallerEngine e, final SAMFileHeader ch,
                             final ReadTape.Cursor cursor, final ReadTape.Cursor low, final ReadTape.RandomStream rng) {
        final AssemblyRegion region = s.rec == null ? new AssemblyRegion(s.span, s.padded, true, ch)
                : new AssemblyRegion(s.rec.span, s.rec.paddedSpan, true, ch);
        final long tq = System.nanoTime();
        final List<GATKRead> rs = cursor.overlapping(region.getPaddedSpan());
        region.addAll(rs);
        tQuery += System.nanoTime() - tq;
        s.scoreReads += rs.size();
        s.scoreSamples++;
        if (s.rec != null) {
            ScantkHaplotypeReuse.replay(ctx(e), s.rec);
        } else {
            s.fallback = true;
            sharedFallbacks++;
        }
        final long t0 = System.nanoTime();
        try {
            for (final VariantContext vc : rng.get(() -> callLow(e, low, region))) {
                final int p = vc.getStart();
                if (s.loci.contains(p) && c.lack.contains(p) && !c.override.containsKey(p)) {
                    c.override.put(p, vc);
                }
            }
        } finally {
            ScantkHaplotypeReuse.clear(ctx(e));
        }
        s.scoreNs += System.nanoTime() - t0;
        tCall += System.nanoTime() - t0;
    }

    // ---- stage 5: indel intervals, one multi-sample pass with screened assembly
    private void indels(final Work w, final HaplotypeCallerEngine e, final HcArgs a, final ReadsPathDataSource all,
                        final List<Cell> cells) {
        if (w.indelIntervals.isEmpty()) {
            return;
        }
        final SAMFileHeader h = all.getHeader();
        final Iterator<AssemblyRegion> it;
        if ("activity".equals(indelRegions)) {
            it = regions(a, e, all, w.indelIntervals);
        } else {
            if ("sidecar".equals(indelRegions) && sidecars == null) {
                sidecars = new HashMap<>();
                for (final String f : activity) {
                    final ActivitySidecar.Reader r = new ActivitySidecar.Reader(f);
                    sidecars.put(r.sample, r);
                }
                for (final Cell c : cells) {
                    if (!sidecars.containsKey(c.sample)) {
                        throw new UserException.BadInput("--indel-regions sidecar: no --activity file for " + c.sample);
                    }
                }
            } else if (!"intervals".equals(indelRegions) && !"sidecar".equals(indelRegions)) {
                throw new UserException.BadInput("--indel-regions: activity, sidecar or intervals");
            }
            it = new ActivitySidecar.RegionIterator(regionReads(a, all, w.indelIntervals), w.indelIntervals, h,
                    a.region, e, "sidecar".equals(indelRegions) ? sidecars : null);
        }
        final ReferenceDataSource reference = ScantkEngineAccess.reference(this);
        final Map<String, GvcfCursor> cursors = new HashMap<>();
        if (screenRefGq > 0 && !patchMode()) {
            for (final Cell c : cells) {
                cursors.put(c.sample, new GvcfCursor(c, w.iv));
            }
        }
        try {
            while (it.hasNext()) {
                indelRegion(w, it.next(), h, cells, cursors, e, r -> call(e, all, r));
            }
        } finally {
            cursors.values().forEach(GvcfCursor::close);
        }
    }

    /** One indel-stage region: screens, the joint call (caller), the calls kept, diagnostics. */
    private void indelRegion(final Work w, final AssemblyRegion region, final SAMFileHeader h, final List<Cell> cells,
                             final Map<String, GvcfCursor> cursors, final HaplotypeCallerEngine engine,
                             final java.util.function.Function<AssemblyRegion, List<VariantContext>> caller) {
        final org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext ec = ctx(engine);
        Set<String> screenKeep = null;
        if (!noScreen) {
            final Set<String> keep = new HashSet<>();
            for (int i = 0; i < w.indelIntervals.size(); i++) {
                if (w.indelIntervals.get(i).overlaps(region.getPaddedSpan())) {
                    keep.addAll(w.screen.get(i));
                    keep.addAll(alwaysSamples);
                }
            }
            ScantkAssemblyScreen.set(ec, r -> keep.contains(ReadUtils.getSampleName(r, h)));
            screenKeep = keep;
        }
        final java.util.function.Predicate<GATKRead> scoreDrop = indelScoreDrop.isEmpty() ? null
                : scoreDropPredicate(w, region, screenKeep, h);
        if (patchMode()) {
            ScantkHaplotypeReuse.record(ec, w.pooled);
        }
        final Map<String, Cell> screened = new HashMap<>();
        if (screenRefGq > 0 && !patchMode()) {
            for (final Cell c : cells) {
                cellRegions++;
                if (!alwaysSamples.contains(c.sample) && confidentRef(cursors.get(c.sample), region.getSpan())) {
                    screened.put(c.sample, c);
                }
            }
            screenedCellRegions += screened.size();
            if (!screened.isEmpty()) {
                ScantkAssemblyScreen.setGenotypingDrop(ec, scoreDrop == null
                        ? r -> screened.containsKey(ReadUtils.getSampleName(r, h))
                        : r -> screened.containsKey(ReadUtils.getSampleName(r, h)) || scoreDrop.test(r));
            } else if (scoreDrop != null) {
                ScantkAssemblyScreen.setGenotypingDrop(ec, scoreDrop);
            }
        } else if (scoreDrop != null) {
            ScantkAssemblyScreen.setGenotypingDrop(ec, scoreDrop);
        }
        final List<ScantkHaplotypeReuse.Region> seen = new ArrayList<>();
        final List<Object[]> snap = new ArrayList<>();
        if (!patchMode()) {
            ScantkHaplotypeReuse.observe(ec, seen, diag != null);
        }
        if (diag != null && !patchMode()) {
            for (final GATKRead r : region.getReads()) {
                snap.add(new Object[] {ReadUtils.getSampleName(r, h), r.getStart(), r.getEnd(), r.getLength()});
            }
        }
        final int dumpReads = region.getReads().size();
        final long t0 = System.nanoTime();
        try {
            final List<VariantContext> calls = caller.apply(region);
            if (DUMP != null) {
                // each indel-stage region: spans, reads before finalizing, assemblers, the raw calls, its haplotypes
                final SimpleInterval sp = region.getSpan(), pp = region.getPaddedSpan();
                final String key = sp.getContig() + "\t" + sp.getStart() + "\t" + sp.getEnd() + "\t" + pp.getStart() + "\t" + pp.getEnd();
                final ScantkHaplotypeReuse.Region last = seen.isEmpty() ? null : seen.get(seen.size() - 1);
                indelDumpRegions.add(key + "\t" + dumpReads + "\t" + (screenKeep == null ? "." : String.join(",", new TreeSet<>(screenKeep)))
                        + "\t" + calls.size() + "\t" + (last == null ? -1 : last.haplotypes.size()));
                if (last != null) {
                    for (int i = 0; i < last.haplotypes.size(); i++) {
                        final org.broadinstitute.hellbender.utils.haplotype.Haplotype x = last.haplotypes.get(i);
                        indelDumpHaps.add(key + "\t" + i + "\t" + x.getAlignmentStartHapwrtRef() + "\t" + x.getCigar() + "\t" + x.getScore()
                                + "\t" + x.getKmerSize() + "\t" + x.getBaseString());
                    }
                }
            }
            for (final VariantContext vc : calls) {
                if (bulkSubthresholdCounts && w.insideIndel(vc.getStart())) {
                    for (final String bs : alwaysSamples) {
                        final Genotype g = vc.getGenotype(bs);
                        if (g == null || !g.hasAD()) {
                            continue;
                        }
                        final int[] ad = g.getAD();
                        final String r0 = vc.getReference().getBaseString();
                        for (int ai = 1; ai < vc.getNAlleles() && ai < ad.length; ai++) {
                            final Allele al = vc.getAlternateAllele(ai - 1);
                            if (al.isSymbolic() || al.equals(Allele.SPAN_DEL)) {
                                continue;
                            }
                            w.bulkSub.put(normKey(bs, vc.getStart(), r0, al.getBaseString()),
                                    new int[] {ad[0], ad[ai], g.hasDP() ? g.getDP() : -1});
                        }
                    }
                }
                if ((vc.getPhredScaledQual() >= indelMinQual || extraAt(vc)) && w.insideIndel(vc.getStart())) {
                    final VariantContextBuilder b = new VariantContextBuilder(
                            screened.isEmpty() ? vc : homRefFromGvcf(vc, screened, cursors));
                    if (!seen.isEmpty()) {
                        final int n = seen.get(seen.size() - 1).haplotypes.size();
                        b.attribute(NHAP, n);
                        if (n >= maxHaplotypes) {
                            b.attribute(HAPCAP, true);
                        }
                    }
                    w.indelCalls.add(b.make());
                }
            }
        } finally {
            ScantkAssemblyScreen.clear(ec);
            ScantkHaplotypeReuse.clear(ec);
        }
        if (diag != null) {
            final long ns = System.nanoTime() - t0;
            if (!seen.isEmpty()) {
                writeDiag(seen.get(seen.size() - 1), snap, ns);
            } else {
                diag.printf("%s\t%d\t%d\t0\t0\t0\t-\t%d\t0\t0\t0\t%d%n", region.getSpan().getContig(),
                        region.getSpan().getStart(), region.getSpan().getEnd(), snap.size(), ns);
            }
        }
    }

    /** The cell's GVCF over span: no record with a real alt, and GQ >= screenRefGq everywhere. */
    private boolean confidentRef(final GvcfCursor cur, final SimpleInterval span) {
        final List<VariantContext> recs = cur.window(span.getStart(), span.getEnd());
        for (final VariantContext vc : recs) {
            final Genotype g = vc.getGenotype(0);
            if (hasRealAlt(vc) || !g.hasGQ() || g.getGQ() < screenRefGq) {
                return false;
            }
        }
        return !recs.isEmpty();
    }

    /** vc with each screened cell's genotype taken from its GVCF reference record at vc's start. */
    private VariantContext homRefFromGvcf(final VariantContext vc, final Map<String, Cell> screened,
                                          final Map<String, GvcfCursor> cursors) {
        final int nAlt = vc.getNAlleles() - 1;
        final List<Genotype> gts = new ArrayList<>();
        for (final Genotype g : vc.getGenotypes()) {
            final Cell c = screened.get(g.getSampleName());
            VariantContext rec = null;
            if (c != null) {
                for (final VariantContext x : cursors.get(c.sample).window(vc.getStart(), vc.getStart())) {
                    if (x.getStart() <= vc.getStart() && x.getEnd() >= vc.getStart()) {
                        rec = x;
                        break;
                    }
                }
            }
            final Genotype r = rec == null ? null : rec.getGenotype(0);
            if (r == null || !r.hasPL() || r.getPL().length != 3) {
                gts.add(g);
                continue;
            }
            final int[] p = r.getPL();
            final int[] pl = new int[(nAlt + 1) * (nAlt + 2) / 2];
            int i = 0;
            for (int k = 0; k <= nAlt; k++) {
                for (int j = 0; j <= k; j++) {
                    pl[i++] = (j == 0 && k == 0) ? 0 : (j == 0 ? p[1] : p[2]);
                }
            }
            final int[] ad = new int[nAlt + 1];
            if (r.hasAD()) {
                ad[0] = r.getAD()[0];
            }
            final GenotypeBuilder gb = new GenotypeBuilder(g.getSampleName(), Collections.nCopies(2, vc.getReference()))
                    .DP(r.hasDP() ? r.getDP() : ad[0]).GQ(r.hasGQ() ? r.getGQ() : p[1]).AD(ad).PL(pl).attribute(SCREENED, 1);
            if (lowMmq != null && r.hasExtendedAttribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq))) {
                final List<Integer> ad1 = new ArrayList<>(Collections.nCopies(nAlt + 1, 0));
                ad1.set(0, ints(r.getExtendedAttribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq)))[0]);
                gb.attribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq), ad1);
                if (r.hasExtendedAttribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq))) {
                    gb.attribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq), ints(r.getExtendedAttribute(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq)))[0]);
                }
            }
            gts.add(gb.make());
        }
        final VariantContextBuilder b = new VariantContextBuilder(vc).genotypes(gts);
        VariantContextUtils.calculateChromosomeCounts(b, true);
        return b.make();
    }

    private void writeDiag(final ScantkHaplotypeReuse.Region r, final List<Object[]> reads, final long ns) {
        final Map<String, long[]> by = new TreeMap<>();
        for (final Object[] x : reads) {
            final int s0 = (Integer) x[1], e0 = (Integer) x[2], len = (Integer) x[3];
            boolean inf = false;
            for (final int[] ev : r.eventSpans) {
                if (s0 <= ev[1] + 1 && e0 >= ev[0] - 1) {
                    inf = true;
                    break;
                }
            }
            final long[] v = by.computeIfAbsent((String) x[0], k -> new long[4]);
            v[0]++;
            v[1] += len;
            if (inf) {
                v[2]++;
                v[3] += len;
            }
        }
        long hapBases = r.refLoc.size();
        for (final org.broadinstitute.hellbender.utils.haplotype.Haplotype hp : r.haplotypes) {
            hapBases += hp.length();
        }
        for (final Map.Entry<String, long[]> e : by.entrySet()) {
            final long[] v = e.getValue();
            diag.printf("%s\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d%n", r.span.getContig(), r.span.getStart(),
                    r.span.getEnd(), r.haplotypes.size(), r.eventSpans.size(), hapBases, e.getKey(), v[0], v[1], v[2], v[3], ns);
        }
    }

    /** --indel-score-drop: which of a region's reads skip the pair-HMM (counted per rule, first rule that applies). */
    private java.util.function.Predicate<GATKRead> scoreDropPredicate(final Work w, final AssemblyRegion region,
                                                                     final Set<String> screenKeep, final SAMFileHeader h) {
        final boolean nonpart = indelScoreDrop.contains("nonpart"), nooverlap = indelScoreDrop.contains("nooverlap"),
                noindel = indelScoreDrop.contains("noindel");
        final SimpleInterval ps = region.getPaddedSpan();
        final List<int[]> al = new ArrayList<>();   // start, end, 1 if indel
        for (final Map.Entry<Integer, TreeSet<String>> e : w.union.subMap(ps.getStart() - 200, true, ps.getEnd(), true).entrySet()) {
            final String lr = w.refs.get(e.getKey());
            for (final String a : e.getValue()) {
                final int end = e.getKey() + lr.length() - 1;
                if (end >= ps.getStart()) {
                    al.add(new int[] {e.getKey(), end, a.length() != lr.length() ? 1 : 0});
                }
            }
        }
        return r -> {
            isdReads++;
            if (nonpart && screenKeep != null && !screenKeep.contains(ReadUtils.getSampleName(r, h))) {
                isdNonpart++;
                return true;
            }
            final int s0 = r.getSoftStart(), e0 = r.getSoftEnd();
            boolean any = false, snv = false;
            for (final int[] x : al) {
                if (s0 <= x[1] + 1 && e0 >= x[0] - 1) {
                    any = true;
                    snv |= x[2] == 0;
                }
            }
            if (nooverlap && !any) {
                isdNooverlap++;
                return true;
            }
            if (noindel && any && !snv && r.getCigarElements().stream().noneMatch(c -> c.getOperator() == htsjdk.samtools.CigarOperator.I
                    || c.getOperator() == htsjdk.samtools.CigarOperator.D || c.getOperator() == htsjdk.samtools.CigarOperator.S)) {
                isdNoindel++;
                return true;
            }
            return false;
        };
    }

    // ---- stage 6: in-process CombineGVCFs + GenotypeGVCFs
    private void genotype(final Work w, final List<Cell> cells, final GenotypeGVCFsEngine engine,
                          final ReferenceConfidenceVariantContextMerger merger, final List<VariantContext> out,
                          final long[] counts) {
        final SimpleInterval iv = w.iv;
        cells.forEach(c -> c.query(iv));
        while (true) {
            int p = Integer.MAX_VALUE;
            for (final Cell c : cells) {
                if (c.next != null) {
                    p = Math.min(p, c.next.getStart());
                }
            }
            if (p == Integer.MAX_VALUE) {
                break;
            }
            boolean variant = false;
            final List<VariantContext> here = new ArrayList<>();
            for (final Cell c : cells) {
                final int pos = p;
                c.active.removeIf(vc -> vc.getEnd() < pos);
                // as CombineGVCFs: a cell's new record replaces its earlier overlapping ones
                if (c.next != null && c.next.getStart() == p) {
                    c.active.clear();
                }
                final VariantContext patch = c.override.get(p);
                while (c.next != null && c.next.getStart() == p) {
                    if (patch == null) {
                        variant |= hasRealAlt(c.next);
                        c.active.add(c.next);
                    }
                    c.next = c.it.hasNext() ? c.it.next() : null;
                }
                if (patch != null) {
                    variant |= hasRealAlt(patch);
                    c.active.add(patch);
                }
                here.addAll(c.active);
            }
            if (!variant || p < iv.getStart() || (!patchMode() && w.insideIndel(p))) {
                continue;
            }
            if (w.dropped.containsKey(p) && !w.union.containsKey(p)) {
                droppedSitesSkipped++;  // --min-cell-alt-reads dropped every allele here
                continue;
            }
            counts[0]++;
            final SimpleInterval loc = new SimpleInterval(iv.getContig(), p, p);
            final VariantContext vc = engine.callRegion(loc, here,
                    new ReferenceContext(ScantkEngineAccess.reference(this), loc),
                    new FeatureContext(features, loc), merger, false, 3.5, 3.0, 1e-3, false);
            if (vc != null && !GATKVariantContextUtils.isSpanningDeletionOnly(vc)) {
                if (lowMmq == null) {
                    out.add(vc);
                } else {
                    // the second genotyping must not consume random draws (QD jitter) the next sites would get
                    final RandomState random = RandomState.capture();
                    final VariantContext low = engine.callRegion(loc,
                            here.stream().map(this::lowAsStandard).collect(Collectors.toList()),
                            new ReferenceContext(ScantkEngineAccess.reference(this), loc),
                            new FeatureContext(features, loc), merger, false, 3.5, 3.0, 1e-3, false);
                    random.restore();
                    out.add(withLow(vc, low));
                }
            }
        }
    }

    /**
     * --low-mmq: vc with AD_MMQn/DP_MMQn from low, the same GVCF records genotyped with AD/DP swapped
     * for AD_MMQn/DP_MMQn (so GATK's own allele remapping carries them; genotypes depend on PLs only).
     */
    private VariantContext withLow(final VariantContext vc, final VariantContext low) {
        if (low == null || !low.getAlleles().equals(vc.getAlleles())) {
            lowMismatch++;
            return vc;
        }
        final String ak = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq), dk = org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.dpKey(lowMmq);
        final List<Genotype> gs = new ArrayList<>();
        for (final Genotype g : vc.getGenotypes()) {
            final Genotype l = low.getGenotype(g.getSampleName());
            final GenotypeBuilder b = new GenotypeBuilder(g);
            if (l != null && l.hasAD()) {
                b.attribute(ak, java.util.Arrays.stream(l.getAD()).boxed().collect(Collectors.toList()));
            }
            if (l != null && l.hasDP()) {
                b.attribute(dk, l.getDP());
            }
            gs.add(b.make());
        }
        return new VariantContextBuilder(vc).genotypes(gs).make();
    }

    private static final class Clock {
        final Map<String, Double> secs = new java.util.LinkedHashMap<>();
        long t = System.nanoTime();

        void lap(final String stage) {
            final long now = System.nanoTime();
            secs.merge(stage, (now - t) / 1e9, Double::sum);
            t = now;
        }
    }

    /**
     * SCANTK_COMBINE_DUMP=DIR (tests of the Rust port, docs/notes/combine-rust.md): the state after stage 3
     * (DIR/stage3.*) and after stages 4-5 (DIR/stage5.*), as sorted text tables; stage 5 also writes each
     * sample's rescored records and the indel-stage calls as VCF.
     */
    private static final String DUMP = System.getenv("SCANTK_COMBINE_DUMP");
    /** SCANTK_COMBINE_DUMP: the indel stage's regions and their haplotypes, in processing order */
    private final List<String> indelDumpRegions = new ArrayList<>(), indelDumpHaps = new ArrayList<>();

    private void dump(final String stage, final List<Work> works, final List<Cell> cells) {
        if (DUMP == null) {
            return;
        }
        final String d = DUMP + "/" + stage;
        try {
            Files.createDirectories(Paths.get(DUMP));
            try (java.io.PrintWriter u = new java.io.PrintWriter(d + ".union.tsv");
                 java.io.PrintWriter iv = new java.io.PrintWriter(d + ".intervals.tsv");
                 java.io.PrintWriter sh = new java.io.PrintWriter(d + ".shared.tsv")) {
                u.println("contig\tpos\tref\talt\tstatus");
                iv.println("contig\tstart\tend\tassemblers");
                sh.println("contig\tid\tstart\tend\tpad_start\tpad_end\tloci\tparticipants\tfinders\tscored\tfallback");
                for (final Work w : works) {
                    final String ct = w.iv.getContig();
                    final TreeSet<Integer> ps = new TreeSet<>(w.union.keySet());
                    ps.addAll(w.dropped.keySet());
                    for (final int p : ps) {
                        final TreeSet<String> all = new TreeSet<>(w.union.getOrDefault(p, new TreeSet<>()));
                        final Set<String> dr = w.dropped.getOrDefault(p, Collections.emptySet());
                        all.addAll(dr);
                        for (final String a : all) {
                            u.println(ct + "\t" + p + "\t" + w.refs.getOrDefault(p, ".") + "\t" + a + "\t"
                                    + (dr.contains(a) ? "dropped" : "kept"));
                        }
                    }
                    for (int i = 0; i < w.indelIntervals.size(); i++) {
                        final SimpleInterval x = w.indelIntervals.get(i);
                        iv.println(ct + "\t" + x.getStart() + "\t" + x.getEnd() + "\t"
                                + (i < w.screen.size() ? String.join(",", new TreeSet<>(w.screen.get(i))) : "."));
                    }
                    for (final Shared s : w.shared) {
                        sh.println(ct + "\t" + s.id + "\t" + s.span.getStart() + "\t" + s.span.getEnd() + "\t"
                                + s.padded.getStart() + "\t" + s.padded.getEnd() + "\t"
                                + s.loci.stream().map(String::valueOf).collect(Collectors.joining(",")) + "\t"
                                + String.join(",", new TreeSet<>(s.participants)) + "\t" + String.join(",", new TreeSet<>(s.finders))
                                + "\t" + String.join(",", s.scored) + "\t" + s.fallback);
                    }
                }
            }
            try (java.io.PrintWriter c1 = new java.io.PrintWriter(d + ".cells.tsv")) {
                c1.println("sample\tkind\tpos\tvalue");
                for (final Cell c : cells) {
                    for (final Map.Entry<Integer, Cand> e : c.cands.entrySet()) {
                        c1.println(c.sample + "\tcand\t" + e.getKey() + "\t" + e.getValue().ref + ":" + String.join(",", e.getValue().alts)
                                + ":" + e.getValue().pl0 + ":" + e.getValue().ads.stream().map(String::valueOf).collect(Collectors.joining(",")));
                    }
                    for (final int p : new TreeSet<>(c.pile.keySet())) {
                        final TreeMap<String, Integer> m = new TreeMap<>(c.pile.get(p));
                        c1.println(c.sample + "\tpile\t" + p + "\t" + m.entrySet().stream().map(e -> e.getKey() + "=" + e.getValue())
                                .collect(Collectors.joining(",")));
                    }
                    for (final int p : c.lack) {
                        c1.println(c.sample + "\tlack\t" + p + "\t.");
                    }
                    final List<int[]> ws = new ArrayList<>(c.windows);
                    ws.sort(Comparator.<int[]>comparingInt(x -> x[0]).thenComparingInt(x -> x[1]));
                    for (final int[] x : ws) {
                        c1.println(c.sample + "\twindow\t" + x[0] + "\t" + x[1]);
                    }
                }
            }
            if ("stage5".equals(stage)) {
                // GATK's java.util.Random as stage 6 starts (QualByDepth's jitter draws from it)
                try (java.io.PrintWriter rw = new java.io.PrintWriter(d + ".random.tsv")) {
                    rw.println(RandomState.describe());
                }
                try (java.io.PrintWriter iw = new java.io.PrintWriter(d + ".indelregions.tsv")) {
                    iw.println("contig\tspan_start\tspan_end\tpad_start\tpad_end\treads\tassemblers\tcalls\thaps");
                    indelDumpRegions.forEach(iw::println);
                }
                try (java.io.PrintWriter iw = new java.io.PrintWriter(d + ".indelhaps.tsv")) {
                    iw.println("contig\tspan_start\tspan_end\tpad_start\tpad_end\thap\tstart_wrt_ref\tcigar\tscore\tkmer\tbases");
                    indelDumpHaps.forEach(iw::println);
                }
                // each shared region's recorded (pooled) haplotypes, as replayed for the scored cells
                try (java.io.PrintWriter hw = new java.io.PrintWriter(d + ".haps.tsv")) {
                    hw.println("contig\tid\tspan_start\tspan_end\tpad_start\tpad_end\tref_start\tref_end\thap\tstart_wrt_ref\tcigar\tscore\tkmer\tbases");
                    for (final Work w : works) {
                        for (final Shared s : w.shared) {
                            if (s.rec == null) {
                                continue;
                            }
                            final ScantkHaplotypeReuse.Region r = s.rec;
                            for (int i = 0; i < r.haplotypes.size(); i++) {
                                final org.broadinstitute.hellbender.utils.haplotype.Haplotype x = r.haplotypes.get(i);
                                hw.println(r.span.getContig() + "\t" + s.id + "\t" + r.span.getStart() + "\t" + r.span.getEnd() + "\t"
                                        + r.paddedSpan.getStart() + "\t" + r.paddedSpan.getEnd() + "\t" + r.refLoc.getStart() + "\t"
                                        + r.refLoc.getEnd() + "\t" + i + "\t" + x.getAlignmentStartHapwrtRef() + "\t" + x.getCigar() + "\t"
                                        + x.getScore() + "\t" + x.getKmerSize() + "\t" + x.getBaseString());
                            }
                            if (r.haplotypes.isEmpty()) {
                                hw.println(r.span.getContig() + "\t" + s.id + "\t" + r.span.getStart() + "\t" + r.span.getEnd() + "\t"
                                        + r.paddedSpan.getStart() + "\t" + r.paddedSpan.getEnd() + "\t" + r.refLoc.getStart() + "\t"
                                        + r.refLoc.getEnd() + "\t-1\t.\t.\t.\t.\t.");
                            }
                        }
                    }
                }
                for (final Cell c : cells) {
                    final VCFHeader h = new VCFHeader(c.reader.getFileHeader().getMetaDataInInputOrder(), Collections.singletonList(c.sample));
                    try (VariantContextWriter vw = new htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder()
                            .setOutputFile(d + ".override." + c.sample + ".vcf").unsetOption(htsjdk.variant.variantcontext.writer.Options.INDEX_ON_THE_FLY)
                            .setOption(htsjdk.variant.variantcontext.writer.Options.ALLOW_MISSING_FIELDS_IN_HEADER).build()) {
                        vw.writeHeader(h);
                        for (final int p : new TreeSet<>(c.override.keySet())) {
                            vw.add(c.override.get(p));
                        }
                    }
                }
                final VCFHeader h = new VCFHeader(cells.get(0).reader.getFileHeader().getMetaDataInInputOrder(),
                        cells.stream().map(c -> c.sample).collect(Collectors.toList()));
                try (VariantContextWriter vw = new htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder()
                        .setOutputFile(d + ".indelcalls.vcf").unsetOption(htsjdk.variant.variantcontext.writer.Options.INDEX_ON_THE_FLY)
                        .setOption(htsjdk.variant.variantcontext.writer.Options.ALLOW_MISSING_FIELDS_IN_HEADER).build()) {
                    vw.writeHeader(h);
                    for (final Work w : works) {
                        final List<VariantContext> v = new ArrayList<>(w.indelCalls);
                        v.sort(Comparator.comparingInt(VariantContext::getStart));
                        v.forEach(vw::add);
                    }
                }
            }
        } catch (final IOException ex) {
            throw new UserException.CouldNotCreateOutputFile(d, ex);
        }
    }

    @Override
    public void traverse() {
        org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPanel.set(panelSamples);
        if (countPairsOnce) {
            org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.ON = true;
        }
        if (gvcfs.isEmpty()) {
            throw new UserException.BadInput("give each cell's GVCF with --gvcf");
        }
        final boolean full = !cellReads.isEmpty();
        if (full && cellReads.size() != gvcfs.size()) {
            throw new UserException.BadInput("--cell-reads: give one per --gvcf, in the same order");
        }
        if (!indelEvents.isEmpty() && indelEvents.size() != gvcfs.size()) {
            throw new UserException.BadInput("--indel-events: give one per --gvcf, in the same order");
        }
        if (full && features == null) {
            throw new UserException.BadInput("rescoring needs --dbsnp");
        }
        resolveAccuracy();
        final Clock clock = new Clock();
        if (diagnostics != null) {
            try {
                diag = new java.io.PrintWriter(diagnostics);
                rdiag = new java.io.PrintWriter(diagnostics + ".rescore.tsv");
            } catch (final IOException ex) {
                throw new UserException.CouldNotCreateOutputFile(diagnostics, ex);
            }
            diag.println("contig\tstart\tend\thaps\tevents\thap_bases\tsample\treads\tread_bases\tinf_reads\tinf_bases\tregion_ns");
            rdiag.println("contig\tstart\tend\tsample\tlacking\tregion_ns");
        }
        final List<Cell> cells = new ArrayList<>();
        for (int i = 0; i < gvcfs.size(); i++) {
            cells.add(new Cell(gvcfs.get(i), full ? cellReads.get(i) : null,
                    indelEvents.isEmpty() ? null : indelEvents.get(i), getReferenceDictionary()));
        }
        if (lowMmq != null) {
            if (lowMmq >= mmq) {
                throw new UserException.BadInput("--low-mmq must be below --mmq");
            }
            for (final Cell c : cells) {
                if (!c.reader.getFileHeader().hasFormatLine(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq))) {
                    throw new UserException.BadInput("--low-mmq " + lowMmq + ": " + c.path + " has no FORMAT "
                            + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq) + " (make it with scantk hc --minimum-mapping-quality " + lowMmq
                            + " --call-mmq " + mmq + ")");
                }
            }
        }
        // in sample-name order, as CombineGVCFs merges its inputs (alt allele order follows it)
        cells.sort(Comparator.comparing(c -> c.sample));
        final VCFHeader first = cells.get(0).reader.getFileHeader();
        final VCFHeader combined = new VCFHeader(first.getMetaDataInInputOrder(),
                cells.stream().map(c -> c.sample).collect(Collectors.toList()));
        // The output's contig lines come from the first GVCF; when its contigs differ in names or order
        // from the reference's (another build of the genome), write the reference's instead.
        final ContigTranslatingReader.Match firstContigs =
                ContigTranslatingReader.Match.of(first.getSequenceDictionary(), getReferenceDictionary(), cells.get(0).path);
        if (firstContigs != null && (!firstContigs.identity
                || first.getSequenceDictionary().size() != getReferenceDictionary().size())) {
            combined.setSequenceDictionary(getReferenceDictionary());
        }
        final SAMSequenceDictionary dict = getBestAvailableSequenceDictionary();
        final List<SimpleInterval> intervals = hasUserSuppliedIntervals() ? getTraversalIntervals()
                : dict.getSequences().stream()
                        .map(s -> new SimpleInterval(s.getSequenceName(), 1, s.getSequenceLength()))
                        .collect(Collectors.toList());
        final List<Work> works = intervals.stream().map(Work::new).collect(Collectors.toList());
        // a cell whose contigs could not be matched to the reference's would silently add nothing
        final java.util.Set<String> traversed = intervals.stream().map(SimpleInterval::getContig)
                .collect(Collectors.toCollection(java.util.LinkedHashSet::new));
        for (final String contig : traversed) {
            for (final Cell c : cells) {
                if (!c.hasContig(contig)) {
                    throw new UserException.BadInput(String.format("%s: no contig matches the reference's %s "
                            + "(contigs are matched by md5, then name, then name without \"chr\")", c.path, contig));
                }
            }
        }
        cells.forEach(c -> c.trimContigs(traversed));

        ReadsPathDataSource all = null;
        HaplotypeCallerEngine indelEngine = null;
        if (full) {
            final List<Path> paths = cells.stream().map(c -> new GATKPath(c.reads).toPath()).collect(Collectors.toList());
            all = openReads(paths);
            checkReadContigs(all, intervals);
            long lack = 0, kept = 0;
            int before = 0, after = 0, nIndel = 0;
            for (final Work w : works) {
                candidates(w, cells);
                clock.lap("candidates");
                pileup(w, cells, all);
                clock.lap("pileup");
                for (final Cell c : cells) {
                    loadWindows(c, w.iv.getContig());
                }
                final int[] ba = filter(w, cells);
                before += ba[0];
                after += ba[1];
                nIndel += w.indelIntervals.size();
                kept += w.screen.stream().mapToInt(Set::size).sum();
                clock.lap("filter");
            }
            for (final Cell c : cells) {
                lack += c.lack.size();
            }
            dump("stage3", works, cells);
            logger.info(String.format("scantk combine: union alleles %d -> %d after the read filter; lacking positions per cell %.1f; "
                    + "%d indel intervals, cells kept per interval %.2f of %d; QUAL bound dropped %d", before, after, lack / (double) cells.size(),
                    nIndel, kept / (double) Math.max(1, nIndel), cells.size(), qualPruned)
                    + (extraAlleles == null ? "" : "; --extra-alleles added to the union " + extraAdded)
                    + "; carrier cells added to interval assemblies " + carriersAdded);

            HcArgs indelArgs = null;
            final Map<String, SAMFileHeader> cellHeader = decodeOnceOn && !patchMode() && !queryPerRegion
                    && (noRescore || lack == 0 || "shared".equals(rescoreAssembly)) ? cellHeaders(cells) : null;
            final boolean once = cellHeader != null;
            if (decodeOnceOn && !once) {
                logger.warn("scantk combine: decode once not used (options, or two cells share a read-group id)");
            }
            HcArgs onceScoreArgs = null;
            if (!noIndel && patchMode()) {
                indelArgs = indelHcArgs();
                indelEngine = engine(indelArgs, all.getHeader());
                for (final Work w : works) {
                    indels(w, indelEngine, indelArgs, all, cells);
                }
                clock.lap("pooled assembly");
                logger.info("scantk combine: pooled assembly regions " + works.stream().mapToInt(w -> w.pooled.size()).sum()
                        + ", with variation " + works.stream().mapToLong(w -> w.pooled.stream()
                                .filter(r -> !r.haplotypes.isEmpty()).count()).sum());
            }
            if (!noRescore && lack > 0) {
                final File unionFile = new File(outputFile.toString() + ".union.vcf");
                final VCFHeader uh = new VCFHeader();
                uh.setSequenceDictionary(dict);
                try (VariantContextWriter uw = createVCFWriter(new GATKPath(unionFile.getPath()))) {
                    uw.writeHeader(uh);
                    for (final Work w : works) {
                        for (final Map.Entry<Integer, TreeSet<String>> e : w.union.entrySet()) {
                            final List<Allele> al = new ArrayList<>();
                            al.add(Allele.create(w.refs.get(e.getKey()), true));
                            e.getValue().forEach(a -> al.add(Allele.create(a, false)));
                            uw.add(new VariantContextBuilder("union", w.iv.getContig(), e.getKey(),
                                    e.getKey() + w.refs.get(e.getKey()).length() - 1, al).make());
                        }
                    }
                }
                @SuppressWarnings("unchecked")
                final FeatureInput<VariantContext> alleles = (FeatureInput<VariantContext>)
                        addFeatureInputsAfterInitialization(unionFile.getPath(), "alleles", VariantContext.class, 0);
                if (!"none".equals(rescoreAssembly) && !"pooled".equals(rescoreAssembly) && !"shared".equals(rescoreAssembly)) {
                    throw new UserException.BadInput("--rescore-assembly: none, pooled or shared");
                }
                final HcArgs rescoreArgs = parseHcArgs("shared".equals(rescoreAssembly)
                        ? "--emit-ref-confidence BP_RESOLUTION --max-num-haplotypes-in-population " + maxHaplotypes
                        : "pooled".equals(rescoreAssembly) ? "--emit-ref-confidence BP_RESOLUTION"
                        : "--min-pruning 1000000 --emit-ref-confidence BP_RESOLUTION");
                rescoreArgs.hc.alleles = alleles;
                if (once) {
                    onceScoreArgs = rescoreArgs;
                } else if ("shared".equals(rescoreAssembly)) {
                    sharedRescore(works, cells, all, rescoreArgs);
                } else {
                    for (final Cell c : cells) {
                        rescore(works, c, rescoreArgs, cells, all);
                    }
                }
                if ("pooled".equals(rescoreAssembly)) {
                    logger.info(String.format("scantk combine: pooled rescoring: %d regions, %d with helpers; helper samples %d, "
                            + "helper reads %d (finders per lacking allele %d)", rescoreRegions, helperRegions, helperSamples,
                            helperReads, rescoreFinders));
                }
                if (!once) {
                    clock.lap("rescore");
                    logger.info("scantk combine: rescored records patched in: "
                            + cells.stream().mapToInt(c -> c.override.size()).sum() + "; single-cell scorings against pooled haplotypes "
                            + replayed + " (padded-span mismatches " + ScantkHaplotypeReuse.misses() + ")");
                }
            }
            if (once) {
                if (!noIndel) {
                    indelArgs = indelHcArgs();
                    indelEngine = engine(indelArgs, all.getHeader());
                }
                decodeOnce(works, cells, all, onceScoreArgs, cellHeader, indelArgs, indelEngine);
                clock.lap("rescore+indel");
                if (onceScoreArgs != null) {
                    logger.info("scantk combine: rescored records patched in: "
                        + cells.stream().mapToInt(c -> c.override.size()).sum() + "; single-cell scorings against pooled haplotypes "
                        + replayed + " (padded-span mismatches " + ScantkHaplotypeReuse.misses() + ")");
                }
            }
            if (excludePositions != null) {
                logger.info("scantk combine: --exclude-positions dropped " + excludedAlleles + " union alleles");
            }
            if (minCellAltReads > 0) {
                logger.info(String.format("scantk combine: --min-cell-alt-reads %d dropped %d union alleles", minCellAltReads, locusDropped));
            }
            // --bulk-subthreshold-counts fills metrics from the indel stage, so outside decode-once the
            // metrics wait for it; otherwise they are written here, as before.
            final boolean metricsAfterIndel = bulkSubthresholdCounts && !once && !noIndel && !patchMode();
            if (locusMetrics != null && !metricsAfterIndel) {
                writeMetrics(works, cells);
            }
            if (once) {
                if (noIndel) {
                    works.forEach(w -> w.indelIntervals.clear());
                }
            } else if (!noIndel && !patchMode()) {
                indelArgs = indelHcArgs();
                indelEngine = engine(indelArgs, all.getHeader());
                for (final Work w : works) {
                    indels(w, indelEngine, indelArgs, all, cells);
                }
                clock.lap("indel");
                if (locusMetrics != null && metricsAfterIndel) {
                    writeMetrics(works, cells);
                }
            } else {
                works.forEach(w -> w.indelIntervals.clear());
            }
        }

        if (full) {
            dump("stage5", works, cells);
        }
        final Collection<Annotation> annotations = makeVariantAnnotations();
        final VariantAnnotatorEngine annotationEngine = new VariantAnnotatorEngine(annotations, dbsnp.dbsnp,
                Collections.emptyList(), false, keepCombined, Collections.emptySet());
        final ReferenceConfidenceVariantContextMerger merger =
                new ReferenceConfidenceVariantContextMerger(annotationEngine, combined, false, false, true);
        final boolean keepSB = annotations.stream().anyMatch(a -> a instanceof StrandBiasBySample);
        final GenotypeGVCFsEngine engine = new GenotypeGVCFsEngine(annotationEngine, genotypeArgs, false, combined, keepSB);
        final Set<VCFHeaderLine> lines = new LinkedHashSet<>(getDefaultToolVCFHeaderLines());
        if (lowMmq != null) {
            lines.addAll(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.headerLines(lowMmq));
        }
        if (indelEngine != null) {
            lines.addAll(indelEngine.makeVCFHeader(dict, Collections.emptySet()).getMetaDataInInputOrder());
            lines.add(new htsjdk.variant.vcf.VCFInfoHeaderLine(NHAP, 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer,
                    "scantk combine: non-reference haplotypes assembled in the joint-reassembly region of this call"));
            lines.add(new htsjdk.variant.vcf.VCFInfoHeaderLine(HAPCAP, 0, htsjdk.variant.vcf.VCFHeaderLineType.Flag,
                    "scantk combine: the joint-reassembly region of this call reached --max-haplotypes"));
        }
        if (screenRefGq > 0) {
            lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(SCREENED, 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer,
                    "scantk combine: 1 if --screen-ref-gq took this genotype from the GVCF reference record (not scored)"));
        }
        if (indelIntervalsOutput != null) {
            try (java.io.PrintWriter pw = new java.io.PrintWriter(indelIntervalsOutput)) {
                for (final Work w : works) {
                    for (final SimpleInterval x : w.indelIntervals) {
                        pw.printf("%s\t%d\t%d%n", x.getContig(), x.getStart(), x.getEnd());
                    }
                }
            } catch (final java.io.IOException ex) {
                throw new UserException.CouldNotCreateOutputFile(indelIntervalsOutput, ex);
            }
        }
        VariantContextWriter writer = createVCFWriter(outputFile);
        writer = engine.setupVCFWriter(lines, keepCombined, dbsnp, writer);
        final long[] counts = new long[1];
        long written = 0;
        for (final Work w : works) {
            final List<VariantContext> out = new ArrayList<>();
            genotype(w, cells, engine, merger, out, counts);
            out.addAll(w.indelCalls);
            out.sort(Comparator.comparingInt(VariantContext::getStart));
            out.forEach(writer::add);
            written += out.size();
        }
        clock.lap("genotype");
        writer.close();
        if (rdiag != null) {
            rdiag.close();
        }
        if (diag != null) {
            diag.close();
        }
        if (indelEngine != null) {
            shutdown(indelEngine);
        }
        if (all != null) {
            closeReads(all);
        }
        cells.forEach(c -> c.reader.close());
        logger.info("scantk combine: " + counts[0] + " positions genotyped from GVCF records, " + written + " records written");
        if (minCellAltReads > 0) {
            logger.info("scantk combine: sites skipped in genotyping, every allele dropped by --min-cell-alt-reads: " + droppedSitesSkipped);
        }
        if (lowMmq != null) {
            logger.info("scantk combine: " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.adKey(lowMmq) + ": " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkLowMq.summary()
                    + "; GVCF-genotyped records without (allele mismatch) " + lowMismatch);
            if (countPairsOnce) {
                logger.info("scantk combine: --count-pairs-once: " + org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkPairs.summary());
            }
        }
        if (screenRefGq > 0) {
            logger.info(String.format("scantk combine: cell-regions screened out of joint genotyping %d of %d",
                    screenedCellRegions, cellRegions));
        }
        logger.info("scantk combine: indel stage held at most " + ActivitySidecar.RegionIterator.maxWindow.get()
                + " reads in its window, " + ActivitySidecar.RegionIterator.maxRegionReads.get() + " in one region");
        logger.info("scantk combine: BAM sequence dictionaries: " + sharedDicts.values().stream().mapToInt(List::size).sum()
                + " distinct, " + dictsShared + " header copies shared");
        if (!indelScoreDrop.isEmpty()) {
            logger.info(String.format("scantk combine: --indel-score-drop %s: %d of %d reads left out of the pair-HMM (nonpart %d, "
                    + "nooverlap %d, noindel %d)", String.join(",", indelScoreDrop), isdNonpart + isdNooverlap + isdNoindel, isdReads,
                    isdNonpart, isdNooverlap, isdNoindel));
        }
        logger.info("scantk combine: seconds by stage " + clock.secs.entrySet().stream()
                .map(e -> String.format("%s %.1f", e.getKey(), e.getValue())).collect(Collectors.joining(", ")));
    }
}
