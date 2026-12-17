package org.broadinstitute.hellbender.engine;

import java.util.List;

import org.broadinstitute.hellbender.utils.SimpleInterval;

/**
 * Read access to GATKTool fields that are package-private in GATK 4.7.0.0.
 *
 * scantk hc runs its own traversal and needs the same reads, reference and
 * user intervals that GATK's AssemblyRegionWalker uses, and to mark regions
 * active under --force-active as AssemblyRegionWalker does. This class lives
 * in GATK's package (allowed on the classpath: the GATK jar is not sealed).
 */
public final class ScantkEngineAccess {

    private ScantkEngineAccess() { }

    public static ReadsDataSource reads(final GATKTool tool) {
        return tool.reads;
    }

    public static ReferenceDataSource reference(final GATKTool tool) {
        return tool.reference;
    }

    public static List<SimpleInterval> userIntervals(final GATKTool tool) {
        return tool.userIntervals;
    }

    public static void setIsActive(final AssemblyRegion region, final boolean active) {
        region.setIsActive(active);
    }
}
