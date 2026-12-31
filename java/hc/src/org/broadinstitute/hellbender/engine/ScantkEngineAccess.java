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

    /** The tool's -I inputs as local paths (scantk.rustReads). */
    public static List<String> readPathStrings(final GATKTool tool) {
        final List<String> out = new java.util.ArrayList<>();
        for (final java.nio.file.Path p : tool.readArguments.getReadPaths()) {
            out.add(p.toString());
        }
        return out;
    }

    /** The tool's -R as a local path, or null (scantk.rustReads). */
    public static String referencePathString(final GATKTool tool) {
        return tool.referenceArguments.getReferencePath() == null ? null
                : tool.referenceArguments.getReferenceSpecifier().toPath().toString();
    }

    /** A second, independent reads source over the tool's inputs (one per traversal thread), as GATKTool makes its own. */
    public static ReadsDataSource newReads(final GATKTool tool) {
        return new ReadsPathDataSource(tool.readArguments.getReadPaths(), tool.readArguments.getReadIndexPaths(),
                tool.makeSamReaderFactory(), tool.cloudPrefetchBuffer,
                tool.cloudIndexPrefetchBuffer < 0 ? tool.cloudPrefetchBuffer : tool.cloudIndexPrefetchBuffer);
    }

    /** A second reference source (one per traversal thread). */
    public static ReferenceDataSource newReference(final GATKTool tool) {
        return ReferenceDataSource.of(tool.referenceArguments.getReferencePath());
    }

    /** A second feature manager over the tool's feature inputs (one per traversal thread); null if it has none. */
    public static FeatureManager newFeatures(final GATKTool tool) {
        if (tool.features == null) {
            return null;
        }
        return new FeatureManager(tool, FeatureDataSource.DEFAULT_QUERY_LOOKAHEAD_BASES, tool.cloudPrefetchBuffer,
                tool.cloudIndexPrefetchBuffer, tool.getGenomicsDBOptions());
    }

    public static void setIsActive(final AssemblyRegion region, final boolean active) {
        region.setIsActive(active);
    }
}
