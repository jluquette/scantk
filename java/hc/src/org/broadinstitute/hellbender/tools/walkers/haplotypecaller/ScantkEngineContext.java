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

    /** The context attached to `engine` (null if none). */
    public static ScantkEngineContext of(final HaplotypeCallerEngine engine) {
        return engine.defaultGenotypingEngine == null ? null : engine.defaultGenotypingEngine.scantk;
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
        return c;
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
