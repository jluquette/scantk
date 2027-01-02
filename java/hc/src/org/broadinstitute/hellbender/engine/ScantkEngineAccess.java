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

    /**
     * Bases each feature query reads ahead on a cache miss (-Dscantk.featureLookahead, for tests; GATK's own
     * default is 1000). Queries return the same records either way. At 1 kb, 15% of dbSNP's rsID lookups
     * missed the cache, and each miss re-inflated a BGZF block and decoded every line from the chunk start
     * (~1 ms; ~3 s of CPU per 10 Mb of PTA); at 50 kb, under 1% miss. The cache then holds ~50 kb of
     * records per feature input per worker (about 1 MB for dbSNP common). docs/notes/rust-hc.md.
     */
    public static final int FEATURE_LOOKAHEAD = Integer.getInteger("scantk.featureLookahead", 50_000);

    /** The tool's own feature manager again, with FEATURE_LOOKAHEAD (nothing to do at GATK's default). */
    public static void setFeatureLookahead(final GATKTool tool) {
        if (tool.features == null || FEATURE_LOOKAHEAD == FeatureDataSource.DEFAULT_QUERY_LOOKAHEAD_BASES) {
            return;
        }
        tool.features.close();
        tool.features = new FeatureManager(tool, FEATURE_LOOKAHEAD, tool.cloudPrefetchBuffer,
                tool.cloudIndexPrefetchBuffer, tool.getGenomicsDBOptions());
    }

    /** A second feature manager over the tool's feature inputs (one per traversal thread); null if it has none. */
    public static FeatureManager newFeatures(final GATKTool tool) {
        if (tool.features == null) {
            return null;
        }
        return new FeatureManager(tool, FEATURE_LOOKAHEAD, tool.cloudPrefetchBuffer,
                tool.cloudIndexPrefetchBuffer, tool.getGenomicsDBOptions());
    }

    public static void setIsActive(final AssemblyRegion region, final boolean active) {
        region.setIsActive(active);
    }
}
