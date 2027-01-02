# scantk's entry points into GKL's PairHMM kernels

The kernels are Intel GKL 0.9.1's (src/main/native/pairhmm and common/; MIT License), the version GATK 4.7.0.0
uses through VectorLoglessPairHMM. GKL is the git submodule third_party/gkl (tag 0.9.1); the Makefile copies
its sources to build/gkl, applies patches/gkl/*.patch (none touch PairHMM) and compiles them with GKL's flags
(-O3 -fwrapv -fno-strict-overflow -fno-delete-null-pointer-checks; -mavx for avx_impl.cc, -mavx -mavx2
-mavx512f -mavx512dq -mavx512vl for avx512_impl.cc).

Here: sk_gkl_pairhmm.cc, C entry points doing what GKL's IntelPairHmm.cc does (float first, double below
MIN_ACCEPTED), compiled without AVX flags and linked first, as IntelPairHmm.cc is in GKL's library. Used by
rust/hc/src/lik.rs.

Why GKL's sources and not its library: GKL ships only as a Java jar whose native libraries export JNI entry
points taking a JNIEnv and Java arrays (the tables are set up in initNative); there is no C API or system
package to link against without a JVM.
