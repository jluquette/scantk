package io.github.jluquette.scantk.hc;

/**
 * Flush-to-zero (FTZ) state of the calling thread (java/hc/native/fpu.c), so
 * that scantk hc's worker threads run GKL's PairHMM with the same FTZ state as
 * the main thread, where GKL's initNative turned it on. Not part of any PairHMM;
 * it only shares scantk's native library, which NativePairHMM.load() loads.
 */
public final class Fpu {

    private Fpu() {
    }

    /** 1 (on), 0 (off), or -1 where not supported. */
    private static native int ftz();

    /** Sets the calling thread's flush-to-zero state. */
    static native void setFtz(boolean on);

    /** The calling thread's flush-to-zero state, or -1 if the native library is missing or does not support it. */
    public static int threadFtz() {
        return NativePairHMM.load() ? ftz() : -1;
    }
}
