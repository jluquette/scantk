/* scantk-tools libscantk-check: checks that libscantk, R's dbinom (libRmath) and BLAS/LAPACK are
 * linked and give r-scan2's numbers. The mutation-model p-values must equal r-scan2's bit for bit
 * (expected values from r-scan2's compute_pvs_and_betas(), R 4.5.3, one set per platform: the libm
 * differs); the AB model's log
 * likelihood depends on the BLAS, so it is checked to a tolerance. */
#define MATHLIB_STANDALONE
#include <Rmath.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "scantk/scantk.h"
#include "../rough/gh128.h"
#include "tools.h"

static double r_dbinom(double x, double n, double p, int give_log)
{
    return dbinom(x, n, p, give_log);
}

int libscantk_check_main(int argc, char **argv)
{
    (void) argc; (void) argv;
    int bad = 0;
    sk_err e;
    memset(&e, 0, sizeof e);

    /* Mutation models: five sites, columns abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta. */
    const double alt[5] = {3, 0, 12, 1, 7}, dp[5] = {20, 15, 25, 30, 9};
    const double mu[5] = {0.2, -1.5, 0.9, 3, -0.4}, sd[5] = {0.5, 1.2, 0.3, 0.8, 2};
    const int todo[5] = {1, 1, 1, 1, 1};
#if defined(__APPLE__) && defined(__aarch64__)
    /* r-scan2 on macOS, Apple silicon (where gh128.h was made). */
    static const double want[25] = {
        0x1.977afcd9ac04fp-7, 0x1.a8910be930ad6p-1, 0x1.5cdf4398b60dfp-5, 0x1.008373a6b0b5dp-29,
        0x1.f36ffcbc7d614p-3,
        0x1.0bb6d8eb7574dp-1, 0x1p+0, 0x1.60d1279490b23p-4, 0x1.86ccd5b050454p-1,
        0x1.080f543c5377fp-6,
        0x1.d7a16b6baa99cp-1, 0x1p+0, 0x1.f75504e937535p-1, 0x1.fffffffe6244cp-1,
        0x1.0e010b2778131p-2,
        0x1.7fe92388b2b31p-1, 0x1.ffffffffffffdp-1, 0x1.4a445da30d3cdp-12, 0x1.55dcae7c4f8ffp-1,
        0x1.cd66830025ed3p-13,
        0x1.fee2ebb0eb706p-1, 0x1p+0, 0x1.f75504e67c747p-1, 0x1.fffffffe6244cp-1,
        0x1.0e010b2778131p-2,
    };
#elif defined(__linux__) && defined(__x86_64__)
    /* Linux x86_64 (glibc; O2): r-scan2's compute_pvs_and_betas_r() (R 4.5.3) with its ghd replaced by
     * gh128.h's nodes in the session (r-scan2 computes its nodes at load time with LAPACK, which differs
     * between machines in the last bits; scantk always uses gh128.h). */
    static const double want[25] = {
        0x1.977afcd9ac04ep-7, 0x1.a8910be930ad5p-1, 0x1.5cdf4398b60dep-5, 0x1.008373a6b0b61p-29,
        0x1.f36ffcbc7d616p-3,
        0x1.0bb6d8eb7574ep-1, 0x1.ffffffffffffep-1, 0x1.60d1279490b22p-4, 0x1.86ccd5b050456p-1,
        0x1.080f543c5377fp-6,
        0x1.d7a16b6baa99ep-1, 0x1.fffffffffffffp-1, 0x1.f75504e937534p-1, 0x1.fffffffe6244fp-1,
        0x1.0e010b2778131p-2,
        0x1.7fe92388b2b31p-1, 0x1.fffffffffffffp-1, 0x1.4a445da30d3ccp-12, 0x1.55dcae7c4f8ffp-1,
        0x1.cd66830025ed3p-13,
        0x1.fee2ebb0eb708p-1, 0x1.fffffffffffffp-1, 0x1.f75504e67c746p-1, 0x1.fffffffe6244fp-1,
        0x1.0e010b2778131p-2,
    };
#else
#define SK_NO_WANT 1
    static const double want[25] = {0};
#endif
    double out[25];
    int redo[5];
    if (sk_mut_model_pvs(alt, dp, mu, sd, todo, 5, gh128_x, gh128_w, GH128_N, 2, r_dbinom, out, redo, &e)) {
        printf("mutation models: error: %s\n", e.msg);
        return 1;
    }
    int same = 0;
    for (int k = 0; k < 25; k++) same += memcmp(&out[k], &want[k], sizeof(double)) == 0;
#ifdef SK_NO_WANT
    printf("mutation models (R's dbinom): no r-scan2 values for this platform (macOS arm64 and Linux x86_64 only); got:\n");
    for (int k = 0; k < 25; k++) printf("  %a\n", out[k]);
    bad = 1;
#else
    printf("mutation models (R's dbinom): %d of 25 values identical to r-scan2\n", same);
    for (int k = 0; k < 25; k++)
        if (memcmp(&out[k], &want[k], sizeof(double))) printf("  value %d: %a, r-scan2 %a\n", k, out[k], want[k]);
    bad |= same != 25;
#endif

    /* AB model: log q at one parameter point, Kalman likelihood, Matern 5/2. */
    const double x[6] = {100, 900, 2000, 3500, 5200, 8000}, y[6] = {5, 7, 2, 9, 4, 6};
    const double d[6] = {10, 12, 9, 15, 8, 11};
    const int seg[6] = {1, 0, 0, 0, 0, 0};
    const double params[4] = {-2, 1e3, -3, 1e4};
    double logq;
    if (sk_ab_logq(x, y, d, seg, 6, SK_AB_KALMAN, SK_AB_MATERN52, params, 1, 1, &logq, &e)) {
        printf("AB model: error: %s\n", e.msg);
        return 1;
    }
    const double logq_want = -45.866884;   /* r-scan2 / libscantk smoke test, to 6 decimals */
    int ab_ok = fabs(logq - logq_want) < 1e-5;
    printf("AB model (BLAS/LAPACK): log q %.6f (%s)\n", logq, ab_ok ? "as expected" : "WRONG");
    bad |= !ab_ok;
    return bad;
}
