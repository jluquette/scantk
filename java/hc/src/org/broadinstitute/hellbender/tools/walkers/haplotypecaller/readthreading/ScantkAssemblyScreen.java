package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;

import java.util.List;
import java.util.function.Predicate;
import java.util.stream.Collectors;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ScantkEngineContext;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * scantk hc (E4b): which reads local assembly may use. scantk sets a screen on the engine's
 * ScantkEngineContext around each engine call; genotyping still sees every read of the region.
 * A null context (an engine scantk did not attach to) means no screen.
 */
public final class ScantkAssemblyScreen {

    private ScantkAssemblyScreen() {
    }

    /** Reads to leave out of genotyping (after they have fed assembly). */
    public static void setGenotypingDrop(final ScantkEngineContext c, final Predicate<GATKRead> drop) {
        c.screenDrop = drop;
    }

    static Predicate<GATKRead> genotypingDrop(final ScantkEngineContext c) {
        return c == null ? null : c.screenDrop;
    }

    public static void set(final ScantkEngineContext c, final Predicate<GATKRead> keep) {
        c.screenKeep = keep;
    }

    public static void clear(final ScantkEngineContext c) {
        c.screenKeep = null;
        c.screenDrop = null;
    }

    static List<GATKRead> filter(final ScantkEngineContext c, final List<GATKRead> reads) {
        final Predicate<GATKRead> keep = c == null ? null : c.screenKeep;
        return keep == null ? reads : reads.stream().filter(keep).collect(Collectors.toList());
    }
}
