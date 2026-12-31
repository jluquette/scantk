package io.github.jluquette.scantk.hc;

import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.utils.downsampling.PositionalDownsampler;

/**
 * How scantk downsamples reads at each alignment start (docs/notes/hc-threading.md, 4 and 6.4).
 *
 * GATK's ReservoirDownsampler normally replaces reads using a draw from GATK's process-wide random
 * generator, so which reads it keeps depends on every draw made before (earlier positions, other
 * contigs, other engines in the process). Its non-random mode, which scantk uses, picks the slot from
 * the read name's hash instead: the reads kept at an alignment start then depend only on the reads
 * there, in input order. Output is then independent of processing order, thread count and how the
 * input is split, which threaded hc needs.
 *
 * -Dscantk.downsampling=random restores GATK's random draws. It exists only for tests that compare
 * scantk with stock GATK HaplotypeCaller, which has no non-random mode; it is not a user option.
 */
public final class Downsampling {

    private static final String PROPERTY = "scantk.downsampling";

    /** true (the default): GATK's non-random reservoir replacement (read-name hash). */
    public static final boolean NON_RANDOM = parse(System.getProperty(PROPERTY, "nonrandom"));

    private Downsampling() { }

    private static boolean parse(final String value) {
        switch (value) {
            case "nonrandom": return true;
            case "random": return false;
            default: throw new IllegalArgumentException("-D" + PROPERTY + " must be nonrandom or random, not " + value);
        }
    }

    /** A positional downsampler in scantk's mode. */
    public static PositionalDownsampler positional(final int maxReadsPerAlignmentStart, final SAMFileHeader header) {
        return new PositionalDownsampler(maxReadsPerAlignmentStart, header, NON_RANDOM);
    }
}
