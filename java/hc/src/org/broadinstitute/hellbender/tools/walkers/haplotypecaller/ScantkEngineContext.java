package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.util.List;
import java.util.function.Predicate;

import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ScantkHaplotypeReuse;

/**
 * SCANTK: the mutable state of one HaplotypeCallerEngine that scantk reads or adds, kept with that engine
 * so that several engines can run in one JVM, on any threads (docs/notes/hc-threading.md, 6.1). Attached
 * to every genotyping engine of a HaplotypeCallerEngine (its default one and its per-ploidy ones); the
 * shadowed HaplotypeCallerGenotypingEngine writes into it.
 *
 * Attached also to its ReadThreadingAssembler (shadowed). Holds: the assembly screen and haplotype
 * reuse settings (readthreading.ScantkAssemblyScreen, ScantkHaplotypeReuse; set by scantk around each
 * engine call), and the haplotypes the region's read likelihoods were computed for (SCANTK_HC_NHAP and the
 * region log). These were statics of NativePairHMM, set only when scantk's PairHMM replaced GATK's, so on
 * machines where GATK uses its AVX PairHMM (Linux x86) the count was always 0.
 */
public final class ScantkEngineContext {

    /** Haplotypes (reference included) of the region's read likelihoods; 0 if none were computed. */
    private int haplotypeCount;
    /** Order-independent fingerprint of their bases (as NativePairHMM's debug fingerprint). */
    private long haplotypeFingerprint;

    /** ScantkAssemblyScreen: reads local assembly may use (null: all), reads left out of genotyping after assembly. */
    public Predicate<GATKRead> screenKeep, screenDrop;
    /** ScantkHaplotypeReuse (scantk combine): record sink, replayed region, observe sink and whether to list events. */
    public List<ScantkHaplotypeReuse.Region> reuseRecord, reuseObserve;
    public ScantkHaplotypeReuse.Region reuseReplay;
    public boolean reuseObserveEvents;

    /** ScantkIReads: per region, read key -> XI flags and -> indel events (null: not recording). */
    public java.util.Map<String, Integer> iReadFlags;
    public java.util.Map<String, java.util.TreeSet<String>> iReadEvents;

    /** The context attached to `engine` (null if none). */
    /** ScantkLowMq: the current region's lower-MAPQ state (begin to finish/clear). */
    ScantkLowMq.State lowMq;
    /** ScantkPairs: the last variant record's best alleles per sample (for ScantkLowMq's union counts). */
    java.util.Map<String, java.util.List<ScantkPairs.Fr>> pairsHigh;

    public static ScantkEngineContext of(final HaplotypeCallerEngine engine) {
        return engine.defaultGenotypingEngine == null ? null : engine.defaultGenotypingEngine.scantk;
    }

    /** ScantkRefConf: the Rust reads source `engine`'s reference model may use (null: GATK's model only). */
    public static void setRefConfReads(final HaplotypeCallerEngine engine, final io.github.jluquette.scantk.hc.RustReads rr) {
        if (engine.referenceConfidenceModel != null) {
            engine.referenceConfidenceModel.scantkRr = rr;
        }
    }

    /** Attach to every genotyping engine of `engine` (call after the engine is built). */
    public static ScantkEngineContext attach(final HaplotypeCallerEngine engine) {
        final ScantkEngineContext c = new ScantkEngineContext();
        if (engine.defaultGenotypingEngine != null) {
            engine.defaultGenotypingEngine.scantk = c;
        }
        for (final HaplotypeCallerGenotypingEngine g : engine.ploidyToGenotyperMap.values()) {
            g.scantk = c;
        }
        if (engine.assemblyEngine != null) {
            engine.assemblyEngine.scantk = c;
        }
        warmCaches(engine);
        return c;
    }

    /**
     * GATK's two run-wide caches that grow on demand without full locking (GenotypesCache,
     * ReferenceConfidenceModel's indel PLs), filled here, on the thread that builds the engines,
     * so that engines on other threads only read them.
     */
    private static synchronized void warmCaches(final HaplotypeCallerEngine engine) {
        final int ploidy = engine.hcArgs.standardArgs.genotypeArgs.samplePloidy;
        for (final int p : new int[] {1, 2, ploidy}) {
            org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypesCache.get(p,
                    org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypesCache.MAX_CACHE_SIZE - 1);
        }
        if (engine.referenceConfidenceModel != null) {
            engine.referenceConfidenceModel.getIndelPLs(ploidy, 0);
        }
    }

    /** Before each region. */
    public void beginRegion() {
        haplotypeCount = 0;
        haplotypeFingerprint = 0;
    }

    /** The haplotypes genotyping receives (the read likelihoods' alleles). */
    void haplotypes(final List<Haplotype> hs) {
        long fp = 0;
        for (final Haplotype h : hs) {
            fp += (java.util.Arrays.hashCode(h.getBases()) * 0x9E3779B97F4A7C15L) ^ h.getBases().length;
        }
        haplotypeFingerprint = fp;
        haplotypeCount = hs.size();
    }

    public int haplotypeCount() {
        return haplotypeCount;
    }

    public long haplotypeFingerprint() {
        return haplotypeFingerprint;
    }
}
