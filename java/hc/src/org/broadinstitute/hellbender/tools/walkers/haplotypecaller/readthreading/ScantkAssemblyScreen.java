package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;

import java.util.List;
import java.util.function.Predicate;
import java.util.stream.Collectors;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * scantk hc (E4b): which reads local assembly may use. scantk hc sets a screen
 * around each engine call; genotyping still sees every read of the region.
 */
public final class ScantkAssemblyScreen {
    private static final ThreadLocal<Predicate<GATKRead>> KEEP = new ThreadLocal<>();
    private static final ThreadLocal<Predicate<GATKRead>> DROP = new ThreadLocal<>();

    /** Reads to leave out of genotyping (after they have fed assembly). */
    public static void setGenotypingDrop(final Predicate<GATKRead> drop) {
        DROP.set(drop);
    }

    static Predicate<GATKRead> genotypingDrop() {
        return DROP.get();
    }

    private ScantkAssemblyScreen() {
    }

    public static void set(final Predicate<GATKRead> keep) {
        KEEP.set(keep);
    }

    public static void clear() {
        KEEP.remove();
        DROP.remove();
    }

    static List<GATKRead> filter(final List<GATKRead> reads) {
        final Predicate<GATKRead> keep = KEEP.get();
        return keep == null ? reads : reads.stream().filter(keep).collect(Collectors.toList());
    }
}
