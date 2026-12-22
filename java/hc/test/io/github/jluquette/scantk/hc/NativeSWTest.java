package io.github.jluquette.scantk.hc;

import java.util.Random;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignment;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

/**
 * The native Smith-Waterman gives GATK's Java aligner's CIGAR and offset: random and related
 * sequences (substrings with substitutions, insertions, deletions and overhangs; repeats; length 1),
 * every overhang strategy, GATK's four parameter sets; the NEON fill and the scalar loop.
 */
final class NativeSWTest {
    private static final byte[] BASES = {'A', 'C', 'G', 'T'};

    static void run() {
        TestMain.check(NativePairHMM.load(), "native library not loaded");
        final SWParameters[] params = {SmithWatermanAlignmentConstants.ORIGINAL_DEFAULT,
                SmithWatermanAlignmentConstants.STANDARD_NGS, SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS,
                SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS};
        final SmithWatermanJavaAligner aligner = SmithWatermanJavaAligner.getInstance();
        final Random rng = new Random(20261221);
        int cases = 0;
        final boolean[] scalarModes = NativeSW.neon() ? new boolean[] {false, true} : new boolean[] {true};
        try {
          for (final boolean scalar : scalarModes) {
            NativeSW.setScalar(scalar);
            for (int t = 0; t < 4000; t++) {
                final byte[] ref = random(rng, 1 + rng.nextInt(t % 10 == 0 ? 8 : 400), t % 7 == 0);
                final byte[] alt = t % 5 == 0 ? random(rng, 1 + rng.nextInt(300), t % 7 == 0) : related(rng, ref);
                for (final SWParameters p : params) {
                    for (final SWOverhangStrategy s : SWOverhangStrategy.values()) {
                        NativeSW.setModeForTest(NativeSW.OFF);
                        final SmithWatermanAlignment j = aligner.align(ref, alt, p, s);
                        NativeSW.setModeForTest(NativeSW.NATIVE);
                        final SmithWatermanAlignment n = aligner.align(ref, alt, p, s);
                        TestMain.check(j.getCigar().equals(n.getCigar()) && j.getAlignmentOffset() == n.getAlignmentOffset(),
                                "java " + j.getCigar() + " @" + j.getAlignmentOffset() + " native " + n.getCigar() + " @"
                                + n.getAlignmentOffset() + " ref " + new String(ref) + " alt " + new String(alt) + " " + p + " " + s);
                        cases++;
                    }
                }
            }
          }
        } finally {
            NativeSW.setModeForTest(null);
            NativeSW.setScalar(System.getenv("SCANTK_SW_SCALAR") != null);
        }
        System.out.println("native-sw: " + cases + " alignments identical");
    }

    /** Random bases; repetitive draws from a 2-base alphabet. */
    private static byte[] random(final Random rng, final int n, final boolean repeat) {
        final byte[] b = new byte[n];
        for (int i = 0; i < n; i++) {
            b[i] = repeat ? BASES[rng.nextInt(2) * 2] : BASES[rng.nextInt(4)];
        }
        return b;
    }

    /** A piece of ref with a few edits, sometimes with random overhangs on either side. */
    private static byte[] related(final Random rng, final byte[] ref) {
        final int a = rng.nextInt(ref.length), b = a + 1 + rng.nextInt(ref.length - a);
        final StringBuilder sb = new StringBuilder();
        if (rng.nextInt(4) == 0) sb.append(new String(random(rng, 1 + rng.nextInt(20), false)));
        for (int i = a; i < b; i++) {
            final int r = rng.nextInt(100);
            if (r < 3) continue;                                             // deletion
            if (r < 6) sb.append(new String(random(rng, 1 + rng.nextInt(6), false)));  // insertion
            sb.append(r < 9 ? (char) BASES[rng.nextInt(4)] : (char) ref[i]); // substitution or copy
        }
        if (rng.nextInt(4) == 0) sb.append(new String(random(rng, 1 + rng.nextInt(20), false)));
        if (sb.length() == 0) sb.append('A');
        return sb.toString().getBytes();
    }
}
