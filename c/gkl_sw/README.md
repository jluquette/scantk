# GKL Smith-Waterman kernel (vendored)

Copies of the Smith-Waterman sources of the Intel Genomics Kernel Library (GKL) 0.9.1
(src/main/native/smithwaterman; MIT License, LICENSE here), the version GATK 4.7.0.0 uses. The Rust
assembler (rust/hc/src/asm/sw.rs) calls the same AVX-512 (or AVX2) kernel GATK reaches through
`SmithWatermanIntelAligner`, so haplotype cigars match GATK's by construction. scantk's additions:
sk_gkl_sw_avx512.cc and sk_gkl_sw_avx2.cc (C entry points). Compiled with GKL's own flags (-O3 -fwrapv
-fno-strict-overflow -fno-delete-null-pointer-checks), see the Makefile.

One change (2027-01-02, commit f83a074): in PairWiseSW.h, smithWatermanBackTrack and getCIGAR are `static
inline` instead of `inline`. GKL builds the AVX2 and AVX-512 kernels as separate libraries; linked into one
binary, the plain-inline copies were merged and the AVX-512 one kept, so CPUs without AVX-512 died with SIGILL.
The code is otherwise unchanged.

Why vendored: GKL ships only as a Java jar whose native libraries export JNI entry points
(Java_com_intel_gkl_..._initNative, ...Native) that take a JNIEnv and Java arrays; there is no C API or
system package to link against without a JVM.
