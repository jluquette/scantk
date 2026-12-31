/*
 * scantk native PairHMM: bit-identical to GATK 4.7.0.0's Java LoglessPairHMM.
 *
 * Java does everything except the dynamic-programming grid: transition
 * probabilities, per-base match/mismatch priors, the initial deletion row and
 * the final log10. This file fills the grid and returns, per haplotype, the
 * sum over the last row of (match + insertion), exactly as
 * LoglessPairHMM.subComputeReadLikelihoodGivenHaplotypeLog10 computes it:
 *
 *   M[i][j] = prior[i][j] * ((M[i-1][j-1]*t0 + I[i-1][j-1]*t1) + D[i-1][j-1]*t1)
 *   I[i][j] = M[i-1][j]*t2 + I[i-1][j]*t3
 *   D[i][j] = M[i][j-1]*t4 + D[i][j-1]*t5
 *   sum     = sum over j = 1..H, left to right, of (M[R][j] + I[R][j])
 *
 * with row 0: M = I = 0, D = d0; column 0: M = I = D = 0. Every value is the
 * same IEEE double, computed by the same operations in the same order: build
 * with -ffp-contract=off (no fused multiply-add, which Java never uses) and
 * without fast-math. Subnormals are kept (the default floating-point mode, as
 * in Java).
 *
 * On AArch64 (NEON) four haplotypes are computed at once, in two independent
 * two-lane streams, so that the serial deletion chain along each row does not
 * leave the vector unit idle. Elsewhere a scalar loop does the same arithmetic.
 */
#include <jni.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#define SCANTK_NEON 1
#define LANES 4
#else
#define LANES 1
#endif

#if defined(__FAST_MATH__)
#error "pairhmm.c must not be built with fast-math: results must match Java bit for bit"
#endif

#define N_BASE ((jbyte) 'N')

/* One haplotype, scalar. buf holds 6 * (H + 1) doubles. */
static double sum_scalar(const jbyte *read, int R, const double *pm, const double *px,
                         const double *trans, const jbyte *hap, int H, double d0, double *buf)
{
    const int W = H + 1;
    double *pM = buf, *pI = buf + W, *pD = buf + 2 * W;
    double *cM = buf + 3 * W, *cI = buf + 4 * W, *cD = buf + 5 * W;
    for (int j = 0; j < W; j++) {
        pM[j] = 0.0;
        pI[j] = 0.0;
        pD[j] = d0;
    }
    for (int i = 1; i <= R; i++) {
        const double *t = trans + 6 * (i - 1);
        const double t0 = t[0], t1 = t[1], t2 = t[2], t3 = t[3], t4 = t[4], t5 = t[5];
        const jbyte rb = read[i - 1];
        const double m = pm[i - 1], x = px[i - 1];
        cM[0] = 0.0;
        cI[0] = 0.0;
        cD[0] = 0.0;
        for (int j = 1; j < W; j++) {
            const jbyte hb = hap[j - 1];
            const double prior = (rb == hb || rb == N_BASE || hb == N_BASE) ? m : x;
            cM[j] = prior * ((pM[j - 1] * t0 + pI[j - 1] * t1) + pD[j - 1] * t1);
            cI[j] = pM[j] * t2 + pI[j] * t3;
            cD[j] = cM[j - 1] * t4 + cD[j - 1] * t5;
        }
        double *s;
        s = pM; pM = cM; cM = s;
        s = pI; pI = cI; cI = s;
        s = pD; pD = cD; cD = s;
    }
    double sum = 0.0;
    for (int j = 1; j < W; j++) {
        sum += pM[j] + pI[j];
    }
    return sum;
}

#ifdef SCANTK_NEON
/*
 * Four haplotypes at once. Lane k of every array is haplotype k; arrays are
 * interleaved by lane (index 4*j + k). Lanes beyond a haplotype's length are
 * computed (from 'N' bases) but never read into that haplotype's sum, and
 * column j depends only on columns <= j, so they cannot affect it.
 * hb holds the haplotype bases as int64, 4 per column. buf holds 6 * 4 * W
 * doubles.
 */
static void sum_neon4(const jbyte *read, int R, const double *pm, const double *px,
                      const double *trans, const int64_t *hb, int L, const double d0[4],
                      const int len[4], double *buf, double out[4])
{
    const int W = L + 1;
    double *pM = buf, *pI = buf + 4 * W, *pD = buf + 8 * W;
    double *cM = buf + 12 * W, *cI = buf + 16 * W, *cD = buf + 20 * W;
    const float64x2_t zero = vdupq_n_f64(0.0);
    const float64x2_t d0a = vld1q_f64(d0), d0b = vld1q_f64(d0 + 2);
    for (int j = 0; j < W; j++) {
        vst1q_f64(pM + 4 * j, zero);
        vst1q_f64(pM + 4 * j + 2, zero);
        vst1q_f64(pI + 4 * j, zero);
        vst1q_f64(pI + 4 * j + 2, zero);
        vst1q_f64(pD + 4 * j, d0a);
        vst1q_f64(pD + 4 * j + 2, d0b);
    }
    const int64x2_t nvec = vdupq_n_s64(N_BASE);
    for (int i = 1; i <= R; i++) {
        const double *t = trans + 6 * (i - 1);
        const float64x2_t t0 = vdupq_n_f64(t[0]), t1 = vdupq_n_f64(t[1]), t2 = vdupq_n_f64(t[2]);
        const float64x2_t t3 = vdupq_n_f64(t[3]), t4 = vdupq_n_f64(t[4]), t5 = vdupq_n_f64(t[5]);
        const float64x2_t m = vdupq_n_f64(pm[i - 1]), x = vdupq_n_f64(px[i - 1]);
        const jbyte rbyte = read[i - 1];
        const int64x2_t rb = vdupq_n_s64(rbyte);
        const uint64x2_t readIsN = vdupq_n_u64(rbyte == N_BASE ? UINT64_MAX : 0);

        float64x2_t mLeftA = zero, mLeftB = zero;  /* M[i][j-1] */
        float64x2_t dLeftA = zero, dLeftB = zero;  /* D[i][j-1] */
        vst1q_f64(cM, zero);
        vst1q_f64(cM + 2, zero);
        vst1q_f64(cI, zero);
        vst1q_f64(cI + 2, zero);
        vst1q_f64(cD, zero);
        vst1q_f64(cD + 2, zero);
        for (int j = 1; j < W; j++) {
            const int64x2_t hA = vld1q_s64(hb + 4 * (j - 1));
            const int64x2_t hB = vld1q_s64(hb + 4 * (j - 1) + 2);
            const uint64x2_t eqA = vorrq_u64(vorrq_u64(vceqq_s64(hA, rb), vceqq_s64(hA, nvec)), readIsN);
            const uint64x2_t eqB = vorrq_u64(vorrq_u64(vceqq_s64(hB, rb), vceqq_s64(hB, nvec)), readIsN);
            const float64x2_t priorA = vbslq_f64(eqA, m, x);
            const float64x2_t priorB = vbslq_f64(eqB, m, x);

            const int dg = 4 * (j - 1), up = 4 * j;
            /* M: prior * ((M[i-1][j-1]*t0 + I[i-1][j-1]*t1) + D[i-1][j-1]*t1) */
            const float64x2_t mA = vmulq_f64(priorA,
                vaddq_f64(vaddq_f64(vmulq_f64(vld1q_f64(pM + dg), t0), vmulq_f64(vld1q_f64(pI + dg), t1)),
                          vmulq_f64(vld1q_f64(pD + dg), t1)));
            const float64x2_t mB = vmulq_f64(priorB,
                vaddq_f64(vaddq_f64(vmulq_f64(vld1q_f64(pM + dg + 2), t0), vmulq_f64(vld1q_f64(pI + dg + 2), t1)),
                          vmulq_f64(vld1q_f64(pD + dg + 2), t1)));
            /* I: M[i-1][j]*t2 + I[i-1][j]*t3 */
            const float64x2_t iA = vaddq_f64(vmulq_f64(vld1q_f64(pM + up), t2), vmulq_f64(vld1q_f64(pI + up), t3));
            const float64x2_t iB = vaddq_f64(vmulq_f64(vld1q_f64(pM + up + 2), t2), vmulq_f64(vld1q_f64(pI + up + 2), t3));
            /* D: M[i][j-1]*t4 + D[i][j-1]*t5 */
            const float64x2_t dA = vaddq_f64(vmulq_f64(mLeftA, t4), vmulq_f64(dLeftA, t5));
            const float64x2_t dB = vaddq_f64(vmulq_f64(mLeftB, t4), vmulq_f64(dLeftB, t5));

            vst1q_f64(cM + up, mA);
            vst1q_f64(cM + up + 2, mB);
            vst1q_f64(cI + up, iA);
            vst1q_f64(cI + up + 2, iB);
            vst1q_f64(cD + up, dA);
            vst1q_f64(cD + up + 2, dB);
            mLeftA = mA;
            mLeftB = mB;
            dLeftA = dA;
            dLeftB = dB;
        }
        double *s;
        s = pM; pM = cM; cM = s;
        s = pI; pI = cI; cI = s;
        s = pD; pD = cD; cD = s;
    }
    for (int k = 0; k < 4; k++) {
        double sum = 0.0;
        for (int j = 1; j <= len[k]; j++) {
            sum += pM[4 * j + k] + pI[4 * j + k];
        }
        out[k] = sum;
    }
}
#endif

/*
 * NativePairHMM.sums(read, pm, px, trans, haps, hapStarts, hapLens, d0, out):
 * for each haplotype h (bases haps[hapStarts[h] .. + hapLens[h]]), out[h] =
 * the final sum above. trans is row-major, 6 per read base.
 */
JNIEXPORT void JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_sums(
    JNIEnv *env, jclass cls, jbyteArray jread, jdoubleArray jpm, jdoubleArray jpx,
    jdoubleArray jtrans, jbyteArray jhaps, jintArray jstarts, jintArray jlens,
    jdoubleArray jd0, jdoubleArray jout)
{
    (void) cls;
    const int R = (*env)->GetArrayLength(env, jread);
    const int nH = (*env)->GetArrayLength(env, jlens);
    if (nH == 0) {
        return;
    }
    int *lens = malloc(sizeof(int) * (size_t) nH);
    int *starts = malloc(sizeof(int) * (size_t) nH);
    if (lens == NULL || starts == NULL) {
        free(lens);
        free(starts);
        (*env)->ThrowNew(env, (*env)->FindClass(env, "java/lang/OutOfMemoryError"), "scantk PairHMM");
        return;
    }
    (*env)->GetIntArrayRegion(env, jlens, 0, nH, lens);
    (*env)->GetIntArrayRegion(env, jstarts, 0, nH, starts);
    int L = 0;
    for (int h = 0; h < nH; h++) {
        if (lens[h] > L) {
            L = lens[h];
        }
    }
    const size_t W = (size_t) L + 1;
    double *buf = malloc(sizeof(double) * 6 * LANES * W);
#ifdef SCANTK_NEON
    int64_t *hb = malloc(sizeof(int64_t) * 4 * (W > 1 ? W - 1 : 1));
#endif
    if (buf == NULL
#ifdef SCANTK_NEON
        || hb == NULL
#endif
    ) {
        free(lens);
        free(starts);
        free(buf);
#ifdef SCANTK_NEON
        free(hb);
#endif
        (*env)->ThrowNew(env, (*env)->FindClass(env, "java/lang/OutOfMemoryError"), "scantk PairHMM");
        return;
    }

    jbyte *read = (*env)->GetPrimitiveArrayCritical(env, jread, NULL);
    double *pm = (*env)->GetPrimitiveArrayCritical(env, jpm, NULL);
    double *px = (*env)->GetPrimitiveArrayCritical(env, jpx, NULL);
    double *trans = (*env)->GetPrimitiveArrayCritical(env, jtrans, NULL);
    jbyte *haps = (*env)->GetPrimitiveArrayCritical(env, jhaps, NULL);
    double *d0 = (*env)->GetPrimitiveArrayCritical(env, jd0, NULL);
    double *out = (*env)->GetPrimitiveArrayCritical(env, jout, NULL);

#ifdef SCANTK_NEON
    for (int h0 = 0; h0 < nH; h0 += 4) {
        const int n = nH - h0 < 4 ? nH - h0 : 4;
        int len[4];
        double d0g[4];
        int Lg = 0;
        for (int k = 0; k < 4; k++) {
            const int h = h0 + (k < n ? k : 0);  /* spare lanes repeat the group's first haplotype */
            len[k] = lens[h];
            d0g[k] = d0[h];
            if (len[k] > Lg) {
                Lg = len[k];
            }
        }
        for (int j = 0; j < Lg; j++) {
            for (int k = 0; k < 4; k++) {
                const int h = h0 + (k < n ? k : 0);
                hb[4 * j + k] = j < lens[h] ? haps[starts[h] + j] : N_BASE;
            }
        }
        double o[4];
        sum_neon4(read, R, pm, px, trans, hb, Lg, d0g, len, buf, o);
        for (int k = 0; k < n; k++) {
            out[h0 + k] = o[k];
        }
    }
#else
    for (int h = 0; h < nH; h++) {
        out[h] = sum_scalar(read, R, pm, px, trans, haps + starts[h], lens[h], d0[h], buf);
    }
#endif

    (*env)->ReleasePrimitiveArrayCritical(env, jout, out, 0);
    (*env)->ReleasePrimitiveArrayCritical(env, jd0, d0, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jhaps, haps, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jtrans, trans, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jpx, px, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jpm, pm, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jread, read, JNI_ABORT);
    free(buf);
#ifdef SCANTK_NEON
    free(hb);
#endif
    free(lens);
    free(starts);
}

/* Haplotypes computed at once: 4 with NEON, 1 for the scalar build. */
JNIEXPORT jint JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_lanes(JNIEnv *env, jclass cls)
{
    (void) env;
    (void) cls;
    return LANES;
}

/* The scalar loop, callable on any build, for tests. */
JNIEXPORT jdouble JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_scalarSum(
    JNIEnv *env, jclass cls, jbyteArray jread, jdoubleArray jpm, jdoubleArray jpx,
    jdoubleArray jtrans, jbyteArray jhap, jdouble d0)
{
    (void) cls;
    const int R = (*env)->GetArrayLength(env, jread);
    const int H = (*env)->GetArrayLength(env, jhap);
    double *buf = malloc(sizeof(double) * 6 * ((size_t) H + 1));
    if (buf == NULL) {
        (*env)->ThrowNew(env, (*env)->FindClass(env, "java/lang/OutOfMemoryError"), "scantk PairHMM");
        return 0.0;
    }
    jbyte *read = (*env)->GetPrimitiveArrayCritical(env, jread, NULL);
    double *pm = (*env)->GetPrimitiveArrayCritical(env, jpm, NULL);
    double *px = (*env)->GetPrimitiveArrayCritical(env, jpx, NULL);
    double *trans = (*env)->GetPrimitiveArrayCritical(env, jtrans, NULL);
    jbyte *hap = (*env)->GetPrimitiveArrayCritical(env, jhap, NULL);
    const double s = sum_scalar(read, R, pm, px, trans, hap, H, d0, buf);
    (*env)->ReleasePrimitiveArrayCritical(env, jhap, hap, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jtrans, trans, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jpx, px, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jpm, pm, JNI_ABORT);
    (*env)->ReleasePrimitiveArrayCritical(env, jread, read, JNI_ABORT);
    free(buf);
    return s;
}

/*
 * Flush-to-zero (FTZ) state of the calling thread. GKL's AVX PairHMM turns FTZ
 * on in initNative, which runs on the thread that built the engine; MXCSR is per
 * thread, so other threads that call the kernel compute denormals at full cost
 * (several times slower). ftz() returns 1/0 (or -1 where not supported);
 * setFtz copies a state to the calling thread.
 */
#if defined(__x86_64__) || defined(__i386__)
#include <xmmintrin.h>
JNIEXPORT jint JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_ftz(JNIEnv *env, jclass cls)
{
    (void) env;
    (void) cls;
    return (_mm_getcsr() & _MM_FLUSH_ZERO_MASK) == _MM_FLUSH_ZERO_ON ? 1 : 0;
}
JNIEXPORT void JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_setFtz(JNIEnv *env, jclass cls, jboolean on)
{
    (void) env;
    (void) cls;
    _MM_SET_FLUSH_ZERO_MODE(on ? _MM_FLUSH_ZERO_ON : _MM_FLUSH_ZERO_OFF);
}
#else
JNIEXPORT jint JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_ftz(JNIEnv *env, jclass cls)
{
    (void) env;
    (void) cls;
    return -1;
}
JNIEXPORT void JNICALL Java_io_github_jluquette_scantk_hc_NativePairHMM_setFtz(JNIEnv *env, jclass cls, jboolean on)
{
    (void) env;
    (void) cls;
    (void) on;
}
#endif
