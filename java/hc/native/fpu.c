/*
 * Flush-to-zero (FTZ) state of the calling thread, for scantk hc --threads.
 *
 * Not part of any PairHMM. GKL's AVX PairHMM turns FTZ on in its initNative,
 * which runs on the thread that builds the engine (scantk's main thread). FTZ
 * is a per-thread CPU setting (the MXCSR register on x86), so worker threads
 * that later call GKL's kernel would compute denormal floats at full cost,
 * several times slower, with the same results at GVCF precision. ScantkHC reads
 * the main thread's state with ftz() and gives each worker the same state with
 * setFtz(), so workers run exactly as the main thread does.
 *
 * ftz() returns 1 (on), 0 (off), or -1 where not supported (non-x86).
 */
#include <jni.h>

#if defined(__x86_64__) || defined(__i386__)
#include <xmmintrin.h>

JNIEXPORT jint JNICALL Java_io_github_jluquette_scantk_hc_Fpu_ftz(JNIEnv *env, jclass cls)
{
    (void) env;
    (void) cls;
    return (_mm_getcsr() & _MM_FLUSH_ZERO_MASK) == _MM_FLUSH_ZERO_ON ? 1 : 0;
}

JNIEXPORT void JNICALL Java_io_github_jluquette_scantk_hc_Fpu_setFtz(JNIEnv *env, jclass cls, jboolean on)
{
    (void) env;
    (void) cls;
    _MM_SET_FLUSH_ZERO_MODE(on ? _MM_FLUSH_ZERO_ON : _MM_FLUSH_ZERO_OFF);
}

#else

JNIEXPORT jint JNICALL Java_io_github_jluquette_scantk_hc_Fpu_ftz(JNIEnv *env, jclass cls)
{
    (void) env;
    (void) cls;
    return -1;
}

JNIEXPORT void JNICALL Java_io_github_jluquette_scantk_hc_Fpu_setFtz(JNIEnv *env, jclass cls, jboolean on)
{
    (void) env;
    (void) cls;
    (void) on;
}

#endif
