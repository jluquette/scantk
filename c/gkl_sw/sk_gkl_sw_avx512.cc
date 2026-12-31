// scantk: GKL 0.9.1's Smith-Waterman kernel (avx512), callable from C/Rust (rust/hc/src/asm/sw.rs).
#include "avx512-smithwaterman.h"
extern "C" int32_t sk_gkl_sw_avx512(int32_t match, int32_t mismatch, int32_t open, int32_t extend, uint8_t *seq1, uint8_t *seq2,
                                 int16_t len1, int16_t len2, int8_t strategy, char *cigar, int32_t cigarLen, uint32_t *count,
                                 int32_t *offset) {
    return runSWOnePairBT_avx512(match, mismatch, open, extend, seq1, seq2, len1, len2, strategy, cigar, cigarLen, count, offset);
}
