# scantk's entry points into GKL's Smith-Waterman kernel

The kernel is Intel GKL 0.9.1's (src/main/native/smithwaterman; MIT License), the version GATK 4.7.0.0 uses
through `SmithWatermanIntelAligner`, so the Rust assembler's haplotype cigars (rust/hc/src/asm/sw.rs) match
GATK's by construction. GKL is the git submodule third_party/gkl (tag 0.9.1); the Makefile copies its sources to
build/gkl, applies patches/gkl/*.patch and compiles them with GKL's flags (-O3 -fwrapv -fno-strict-overflow
-fno-delete-null-pointer-checks).

Here: sk_gkl_sw_avx512.cc and sk_gkl_sw_avx2.cc, C entry points to the AVX-512 and AVX2 kernels.

Patch: 0001-PairWiseSW-static-inline.patch (smithWatermanBackTrack and getCIGAR `static inline`: linked into one
binary, the plain-inline copies were merged and CPUs without AVX-512 died with SIGILL). Otherwise unchanged.

Why GKL's sources and not its library: GKL ships only as a Java jar whose native libraries export JNI entry
points (Java_com_intel_gkl_..._initNative, ...Native) taking a JNIEnv and Java arrays; there is no C API or
system package to link against without a JVM.
