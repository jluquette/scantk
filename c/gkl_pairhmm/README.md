# GKL PairHMM kernels (vendored)

Unmodified copies of the PairHMM sources of the Intel Genomics Kernel Library (GKL) 0.9.1
(src/main/native/pairhmm and common/avx.h, common/debug.h; MIT License, LICENSE here), the version
GATK 4.7.0.0 uses through VectorLoglessPairHMM. scantk's addition: sk_gkl_pairhmm.cc (C entry points
doing what IntelPairHmm.cc does: float first, double below MIN_ACCEPTED). Compiled with GKL's flags
(-O3 -fwrapv -fno-strict-overflow -fno-delete-null-pointer-checks; -mavx for avx_impl.cc, -mavx
-mavx2 -mavx512f -mavx512dq -mavx512vl for avx512_impl.cc), sk_gkl_pairhmm.cc first and without AVX
flags as IntelPairHmm.cc is in GKL's library. See the Makefile. Used by rust/hc/src/lik.rs.

Why vendored: GKL ships only as a Java jar whose native libraries export JNI entry points that take a JNIEnv
and Java arrays (the tables are set up in initNative); there is no C API or system package to link against
without a JVM.
