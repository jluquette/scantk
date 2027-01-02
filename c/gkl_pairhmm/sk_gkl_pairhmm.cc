/*
 * scantk: C entry points to GKL 0.9.1's PairHMM kernels (third_party/gkl, built in build/gkl), doing what
 * IntelPairHmm.cc's initNative and computeLikelihoodsNative do for GATK (single precision first, double
 * when the result is below MIN_ACCEPTED; results log10 minus log10 of the initial constant). Compiled
 * without AVX flags and linked before the kernels, as IntelPairHmm.cc is in GKL's library, so the
 * contexts' tables are filled by the same (non-FMA) code. FTZ is not touched: the calling thread's
 * MXCSR applies, as it does for GKL called from that thread.
 */
#include <math.h>
#include <avx.h>
#include "pairhmm_common.h"
#include "avx_impl.h"
#include "avx512_impl.h"
#include "Context.h"

Context<float> g_ctxf;
Context<double> g_ctxd;

static float (*sk_fp_float)(testcase *tc);
static double (*sk_fp_double)(testcase *tc);

/* 2: AVX-512, 1: AVX, 0: neither (not usable). */
extern "C" int sk_gkl_ph_init(void) {
    ConvertChar::init();
    if (is_avx512_supported()) {
        sk_fp_float = compute_fp_avx512s;
        sk_fp_double = compute_fp_avx512d;
        return 2;
    }
    if (is_avx_supported()) {
        sk_fp_float = compute_fp_avxs;
        sk_fp_double = compute_fp_avxd;
        return 1;
    }
    return 0;
}

/* n testcases (read-major, as GKL's JavaData builds them) into out[n]. */
extern "C" void sk_gkl_ph_compute(testcase *tcs, int n, double *out) {
    for (int i = 0; i < n; i++) {
        double result_final = 0;
        float result_float = sk_fp_float(&tcs[i]);
        if (result_float < MIN_ACCEPTED) {
            double result_double = sk_fp_double(&tcs[i]);
            result_final = log10(result_double) - g_ctxd.LOG10_INITIAL_CONSTANT;
        } else {
            result_final = (double)(log10f(result_float) - g_ctxf.LOG10_INITIAL_CONSTANT);
        }
        out[i] = result_final;
    }
}
