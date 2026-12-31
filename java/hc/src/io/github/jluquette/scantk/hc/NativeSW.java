package io.github.jluquette.scantk.hc;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

/**
 * Bridge to scantk's native Smith-Waterman (java/hc/native/sw.c), used by scantk's copy of GATK's
 * SmithWatermanJavaAligner. Results are identical to GATK's Java aligner.
 *
 * SCANTK_SW (environment): "native" (default; GATK's Java code if the library cannot be loaded),
 * "java" (GATK's Java code), or "check" (both on every call; a difference is an error).
 */
public final class NativeSW {
    private static final Logger logger = LogManager.getLogger(NativeSW.class);

    public static final int OFF = 0, NATIVE = 1, CHECK = 2;
    private static Integer mode;
    /** Totals since start, for the log (thread-safe). */
    public static final java.util.concurrent.atomic.LongAdder calls = new java.util.concurrent.atomic.LongAdder(),
            checked = new java.util.concurrent.atomic.LongAdder();

    private NativeSW() {}

    /** OFF, NATIVE or CHECK; logs the choice once. */
    public static synchronized int mode() {
        if (mode == null) {
            final String v = System.getenv().getOrDefault("SCANTK_SW", "native");
            if (!v.equals("native") && !v.equals("java") && !v.equals("check")) {
                throw new IllegalArgumentException("SCANTK_SW must be native, java or check, not " + v);
            }
            if (v.equals("java")) {
                mode = OFF;
            } else if (!NativePairHMM.load()) {
                mode = OFF;
            } else {
                mode = v.equals("check") ? CHECK : NATIVE;
            }
            logger.info("scantk: Smith-Waterman: " + (mode == OFF ? "GATK's Java aligner"
                    : mode == CHECK ? "native, checked against GATK's Java aligner on every call"
                    : "scantk's native aligner (identical results to GATK's Java aligner)")
                    + (mode == OFF ? "" : neon() && System.getenv("SCANTK_SW_SCALAR") == null ? "; NEON" : "; scalar"));
        }
        return mode;
    }

    /** For tests: OFF, NATIVE or CHECK regardless of SCANTK_SW (null: back to SCANTK_SW). */
    static synchronized void setModeForTest(final Integer m) {
        mode = m;
    }

    /** One log line: native calls and, in check mode, calls checked against Java. */
    public static String stats() {
        return "native Smith-Waterman calls " + calls + (mode != null && mode == CHECK ? ", all " + checked
                + " checked against GATK's Java aligner: identical" : "");
    }

    /**
     * out: [offset, op0, len0, op1, len1, ...], ops 0 M, 1 I, 2 D, 3 S, in CIGAR order. strategy: 0
     * SOFTCLIP, 1 INDEL, 2 LEADING_INDEL, 3 IGNORE. Returns the element count, -1 if out is too small,
     * -2 if memory runs out.
     */
    /** For tests: the scalar loop even where NEON is available. */
    static native void setScalar(boolean on);

    /** Whether this build fills the matrix with NEON. */
    static native boolean neon();

    public static native int align(byte[] ref, byte[] alt, int match, int mismatch, int open, int extend,
                                   int strategy, int[] out);
}
