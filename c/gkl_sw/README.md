# GKL Smith-Waterman kernel (vendored)

Unmodified copies of the Smith-Waterman sources of the Intel Genomics Kernel Library (GKL) 0.9.1
(src/main/native/smithwaterman; MIT License, LICENSE here), the version GATK 4.7.0.0 uses. The Rust
assembler (rust/hc/src/asm/sw.rs) calls the same AVX-512 (or AVX2) kernel GATK reaches through
`SmithWatermanIntelAligner`, so haplotype cigars match GATK's by construction. scantk's additions:
sk_gkl_sw_avx512.cc and sk_gkl_sw_avx2.cc (C entry points). Compiled with GKL's own flags (-O3 -fwrapv
-fno-strict-overflow -fno-delete-null-pointer-checks), see the Makefile.
