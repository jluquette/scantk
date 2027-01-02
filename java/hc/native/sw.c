/*
 * scantk native Smith-Waterman: identical results to GATK 4.7.0.0's SmithWatermanJavaAligner
 * (calculateMatrix + calculateCigar), for the cases where GATK runs the full alignment (Java keeps
 * the exact-substring shortcut).
 *
 * Integer scores, the same recurrences, the same tie-breaking (diagonal, then right, then down; the
 * end point chosen by the same scans), the same MATRIX_MIN_CUTOFF clamp and the same traceback, so
 * the CIGAR elements and the alignment offset are the same. Differences from the Java code, none of
 * which changes a result:
 *  - the score matrix is kept as two rows plus its last column (all calculateCigar reads of it);
 *    only the backtrack matrix is kept whole;
 *  - buffers are reused between calls (one set per thread);
 *  - the horizontal-gap state of row i (Java's best_gap_h[i], gap_size_h[i]) is two locals, since
 *    only row i uses it.
 * On AArch64 the matrix is filled by anti-diagonals, four cells at once (NEON): every cell of an
 * anti-diagonal depends only on the two before it, and each cell's own state (scores, the open vertical
 * gap of its column, the open horizontal gap of its row) is carried along the diagonals indexed by row,
 * so each cell does exactly the scalar loop's operations, in 32-bit lanes. The backtrack matrix is then
 * stored by diagonal. SCANTK_SW_SCALAR set (environment) or NativeSW.setScalar(true) uses the scalar loop.
 * Built with -fwrapv: Java's int arithmetic wraps; the values here never come near the limits, but
 * C must not assume otherwise.
 */
#include <jni.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#if defined(__aarch64__)
#include <arm_neon.h>
#define SW_NEON 1
#else
#define SW_NEON 0
#endif

#define MATRIX_MIN_CUTOFF (-100000000)          /* (int) -1.0e8 */
#define LOW_INIT (INT32_MIN / 2)

enum { S_SOFTCLIP = 0, S_INDEL = 1, S_LEADING_INDEL = 2, S_IGNORE = 3 };
enum { OP_M = 0, OP_I = 1, OP_D = 2, OP_S = 3 };

typedef struct {
    int32_t *bt; size_t bt_cap;
    int32_t *rows; size_t rows_cap;     /* prev, cur, best_gap_v, gap_size_v: 4 * (m + 1) */
    int32_t *lastcol; size_t lastcol_cap;
    int32_t *lce; size_t lce_cap;       /* (op, len) pairs in the order Java adds them */
    int32_t *dg; size_t dg_cap;         /* NEON: 10 diagonal arrays of n + 8, bottom row, diagonal offsets */
    int8_t *seq; size_t seq_cap;        /* NEON: padded reference and reversed alternate */
} sw_buf;

static int force_scalar = -1;          /* -1: read SCANTK_SW_SCALAR once */

static _Thread_local sw_buf B;

#if SW_NEON  /* only the NEON path uses it; unused elsewhere (an error under -Werror with GCC) */
static int grow8(int8_t **p, size_t *cap, size_t need) {
    if (*cap >= need) return 1;
    size_t c = *cap ? *cap : 1024;
    while (c < need) c *= 2;
    int8_t *q = realloc(*p, c);
    if (!q) return 0;
    *p = q; *cap = c;
    return 1;
}
#endif

static int grow(int32_t **p, size_t *cap, size_t need) {
    if (*cap >= need) return 1;
    size_t c = *cap ? *cap : 1024;
    while (c < need) c *= 2;
    int32_t *q = realloc(*p, c * sizeof(int32_t));
    if (!q) return 0;
    *p = q; *cap = c;
    return 1;
}

static int sw_cigar(int n, int m, const int32_t *lastcol, const int32_t *bottom, const int32_t *bt,
                    const int32_t *doff, const int32_t *dlo, int strategy, int32_t *out, int cap, int32_t *offset);
#if SW_NEON
static int sw_align_neon(const int8_t *ref, int nref, const int8_t *alt, int nalt, int w_match, int w_mismatch,
                         int w_open, int w_extend, int strategy, int32_t *out, int cap, int32_t *offset);
#endif

/*
 * Returns the number of CIGAR elements written to out as (op, len) pairs in CIGAR order, with the
 * alignment offset in *offset; -1 if out (cap pairs) is too small, -2 if memory runs out.
 */
static int sw_align(const int8_t *ref, int nref, const int8_t *alt, int nalt,
                    int w_match, int w_mismatch, int w_open, int w_extend, int strategy,
                    int32_t *out, int cap, int32_t *offset) {
    const int n = nref + 1, m = nalt + 1;     /* rows (reference), columns (alternate) */
    if (!grow(&B.bt, &B.bt_cap, (size_t) n * m) || !grow(&B.rows, &B.rows_cap, 4 * ((size_t) m + 1))
        || !grow(&B.lastcol, &B.lastcol_cap, (size_t) n)) {
        return -2;
    }
#if SW_NEON
    if (force_scalar < 0) force_scalar = getenv("SCANTK_SW_SCALAR") != NULL;
    if (!force_scalar) {
        return sw_align_neon(ref, nref, alt, nalt, w_match, w_mismatch, w_open, w_extend, strategy, out, cap, offset);
    }
#endif
    int32_t *bt = B.bt;
    int32_t *last = B.rows, *cur = B.rows + (m + 1);
    int32_t *best_gap_v = B.rows + 2 * (m + 1), *gap_size_v = B.rows + 3 * (m + 1);
    int32_t *lastcol = B.lastcol;
    const int indelEdges = strategy == S_INDEL || strategy == S_LEADING_INDEL;

    for (int j = 0; j <= m; j++) { best_gap_v[j] = LOW_INIT; gap_size_v[j] = 0; }
    /* row 0 */
    last[0] = 0;
    if (indelEdges) {
        if (m > 1) {
            int v = w_open;
            last[1] = v;
            for (int j = 2; j < m; j++) { v += w_extend; last[j] = v; }
        }
    } else {
        for (int j = 1; j < m; j++) last[j] = 0;
    }
    lastcol[0] = last[m - 1];
    int col0 = w_open;   /* sw[i][0] with indel edges: open, open + extend, ... */

    for (int i = 1; i < n; i++) {
        const int8_t a = ref[i - 1];
        int32_t *btr = bt + (size_t) i * m;
        if (indelEdges) {
            cur[0] = col0;
            col0 += w_extend;
        } else {
            cur[0] = 0;
        }
        int32_t bgh = LOW_INIT, gsh = 0;
        for (int j = 1; j < m; j++) {
            const int32_t step_diag = last[j - 1] + (a == alt[j - 1] ? w_match : w_mismatch);
            int32_t prev_gap = last[j] + w_open;
            best_gap_v[j] += w_extend;
            if (prev_gap > best_gap_v[j]) { best_gap_v[j] = prev_gap; gap_size_v[j] = 1; }
            else { gap_size_v[j]++; }
            const int32_t step_down = best_gap_v[j];
            const int32_t kd = gap_size_v[j];

            prev_gap = cur[j - 1] + w_open;
            bgh += w_extend;
            if (prev_gap > bgh) { bgh = prev_gap; gsh = 1; }
            else { gsh++; }
            const int32_t step_right = bgh;
            const int32_t ki = gsh;

            if (step_diag >= step_down && step_diag >= step_right) {
                cur[j] = step_diag > MATRIX_MIN_CUTOFF ? step_diag : MATRIX_MIN_CUTOFF;
                btr[j] = 0;
            } else if (step_right >= step_down) {
                cur[j] = step_right > MATRIX_MIN_CUTOFF ? step_right : MATRIX_MIN_CUTOFF;
                btr[j] = -ki;
            } else {
                cur[j] = step_down > MATRIX_MIN_CUTOFF ? step_down : MATRIX_MIN_CUTOFF;
                btr[j] = kd;
            }
        }
        lastcol[i] = cur[m - 1];
        int32_t *t = last; last = cur; cur = t;
    }
    /* last now holds row n - 1 (the bottom row) */
    return sw_cigar(n, m, lastcol, last, bt, NULL, NULL, strategy, out, cap, offset);
}

/*
 * calculateCigar. bt: by row (bt[i * m + j]) when doff is NULL, else by anti-diagonal d = i + j
 * (bt[doff[d] + i - dlo[d]]).
 */
static int sw_cigar(const int n, const int m, const int32_t *lastcol, const int32_t *bottom, const int32_t *bt,
                    const int32_t *doff, const int32_t *dlo, const int strategy, int32_t *out, const int cap,
                    int32_t *offset) {
    int p1 = 0, p2 = 0;
    const int refLength = n - 1, altLength = m - 1;
    int32_t maxscore = INT32_MIN;
    int segment_length = 0;
    if (strategy == S_INDEL) {
        p1 = refLength;
        p2 = altLength;
    } else {
        p2 = altLength;
        for (int i = 1; i < n; i++) {
            const int32_t s = lastcol[i];
            if (s >= maxscore) { p1 = i; maxscore = s; }
        }
        if (strategy != S_LEADING_INDEL) {
            for (int j = 1; j < m; j++) {
                const int32_t s = bottom[j];
                if (s > maxscore || (s == maxscore && abs(refLength - j) < abs(p1 - p2))) {
                    p1 = refLength;
                    p2 = j;
                    maxscore = s;
                    segment_length = altLength - j;
                }
            }
        }
    }
    if (!grow(&B.lce, &B.lce_cap, 2 * ((size_t) n + m + 4))) return -2;
    int32_t *lce = B.lce;
    int k = 0;
#define ADD(op, len) do { lce[2 * k] = (op); lce[2 * k + 1] = (len); k++; } while (0)
    if (segment_length > 0 && strategy == S_SOFTCLIP) {
        ADD(OP_S, segment_length);
        segment_length = 0;
    }
    int state = OP_M;
    do {
        const int32_t b = doff ? bt[(size_t) doff[p1 + p2] + p1 - dlo[p1 + p2]] : bt[(size_t) p1 * m + p2];
        int new_state, step = 1;
        if (b > 0) { new_state = OP_D; step = b; }
        else if (b < 0) { new_state = OP_I; step = -b; }
        else new_state = OP_M;
        switch (new_state) {
            case OP_M: p1--; p2--; break;
            case OP_I: p2 -= step; break;
            default: p1 -= step; break;
        }
        if (new_state == state) segment_length += step;
        else {
            if (segment_length > 0) ADD(state, segment_length);
            segment_length = step;
            state = new_state;
        }
    } while (p1 > 0 && p2 > 0);

    if (strategy == S_SOFTCLIP) {
        ADD(state, segment_length);
        if (p2 > 0) ADD(OP_S, p2);
        *offset = p1;
    } else if (strategy == S_IGNORE) {
        ADD(state, segment_length + p2);
        *offset = p1 - p2;
    } else {
        ADD(state, segment_length);
        if (p1 > 0) ADD(OP_D, p1);
        else if (p2 > 0) ADD(OP_I, p2);
        *offset = 0;
    }
#undef ADD
    if (k > cap) return -1;
    for (int e = 0; e < k; e++) {       /* Java reverses the list */
        out[2 * e] = lce[2 * (k - 1 - e)];
        out[2 * e + 1] = lce[2 * (k - 1 - e) + 1];
    }
    return k;
}


#if SW_NEON
/*
 * The same matrix as the scalar loop, by anti-diagonals d = i + j (d = 2 .. nref + nalt), rows
 * i = lo(d) .. hi(d), four rows at a time. For diagonal d, arrays indexed by row i hold, for cell
 * (i, d - i): its score H, the best open vertical gap of its column with its length (V, VS), and the best
 * open horizontal gap of its row with its length (G, GS). Slot 0 of a diagonal is the row-0 cell (0, d)
 * and slot d the column-0 cell (d, 0): boundary scores, and gap states that have never opened (LOW_INIT,
 * 0), as in the scalar loop. Cell (i, j) reads (i-1, j-1) from diagonal d-2 and (i-1, j), (i, j-1) from
 * diagonal d-1.
 */
static int sw_align_neon(const int8_t *ref, int nref, const int8_t *alt, int nalt, int w_match, int w_mismatch,
                         int w_open, int w_extend, int strategy, int32_t *out, int cap, int32_t *offset) {
    const int n = nref + 1, m = nalt + 1, last_d = nref + nalt;
    const size_t L = (size_t) n + 8;                     /* one diagonal array, room for 3 lanes past the end */
    const size_t cells = (size_t) nref * nalt + 8;
    if (!grow(&B.bt, &B.bt_cap, cells) || !grow(&B.dg, &B.dg_cap, 11 * L + (size_t) m + 2 * ((size_t) last_d + 1))
        || !grow(&B.lastcol, &B.lastcol_cap, (size_t) n) || !grow8(&B.seq, &B.seq_cap, (size_t) n + m + 64)) {
        return -2;
    }
    int32_t *H[3] = {B.dg, B.dg + L, B.dg + 2 * L};
    int32_t *V[2] = {B.dg + 3 * L, B.dg + 4 * L}, *VS[2] = {B.dg + 5 * L, B.dg + 6 * L};
    int32_t *G[2] = {B.dg + 7 * L, B.dg + 8 * L}, *GS[2] = {B.dg + 9 * L, B.dg + 10 * L};
    int32_t *bottom = B.dg + 11 * L, *doff = bottom + m, *dlo = doff + last_d + 1;
    int32_t *lastcol = B.lastcol, *bt = B.bt;
    /* rp[i] = ref[i-1] (i = 1 .. nref); ap[nalt - d + i] = alt[d - i - 1] (the alternate reversed) */
    int8_t *rp = B.seq, *ap = B.seq + n + 24;
    rp[0] = 0;
    memcpy(rp + 1, ref, nref);
    memset(rp + n, 0, 16);
    for (int k = 0; k < nalt; k++) ap[k] = alt[nalt - 1 - k];
    memset(ap + nalt, 1, 16);
    const int indelEdges = strategy == S_INDEL || strategy == S_LEADING_INDEL;
#define EDGE(k) (indelEdges && (k) > 0 ? w_open + ((k) - 1) * w_extend : 0)

    /* diagonals 0 and 1 */
    H[0][0] = 0;
    H[1][0] = EDGE(1); V[1][0] = LOW_INIT; VS[1][0] = 0;
    H[1][1] = EDGE(1); G[1][1] = LOW_INIT; GS[1][1] = 0;

    const int32x4_t vext = vdupq_n_s32(w_extend), vopen = vdupq_n_s32(w_open), vmatch = vdupq_n_s32(w_match);
    const int32x4_t vmis = vdupq_n_s32(w_mismatch), vcut = vdupq_n_s32(MATRIX_MIN_CUTOFF), one = vdupq_n_s32(1);
    const int32x4_t zero = vdupq_n_s32(0);
    size_t off = 0;
    for (int d = 2; d <= last_d; d++) {
        const int c = d % 3, q = d & 1;
        const int32_t *h2 = H[(d - 2) % 3], *h1 = H[(d - 1) % 3];
        int32_t *h = H[c];
        const int32_t *vp = V[q ^ 1], *vsp = VS[q ^ 1], *gp = G[q ^ 1], *gsp = GS[q ^ 1];
        int32_t *vc = V[q], *vsc = VS[q], *gc = G[q], *gsc = GS[q];
        const int lo = d - nalt > 1 ? d - nalt : 1, hi = nref < d - 1 ? nref : d - 1;
        doff[d] = (int32_t) off;
        dlo[d] = lo;
        int32_t *btd = bt + off - lo;
        const int8_t *ad = ap + nalt - d;
        for (int i = lo; i <= hi; i += 4) {
            const int32x4_t up = vld1q_s32(h1 + i - 1), lf = vld1q_s32(h1 + i);
            int32x4_t bv = vaddq_s32(vld1q_s32(vp + i - 1), vext), sv = vld1q_s32(vsp + i - 1);
            const int32x4_t pv = vaddq_s32(up, vopen);
            const uint32x4_t mv = vcgtq_s32(pv, bv);
            bv = vbslq_s32(mv, pv, bv);
            sv = vbslq_s32(mv, one, vaddq_s32(sv, one));
            int32x4_t bh = vaddq_s32(vld1q_s32(gp + i), vext), sh = vld1q_s32(gsp + i);
            const int32x4_t ph = vaddq_s32(lf, vopen);
            const uint32x4_t mh = vcgtq_s32(ph, bh);
            bh = vbslq_s32(mh, ph, bh);
            sh = vbslq_s32(mh, one, vaddq_s32(sh, one));
            const uint8x8_t eq8 = vceq_s8(vld1_s8(rp + i), vld1_s8(ad + i));
            const int32x4_t eq = vmovl_s16(vget_low_s16(vmovl_s8(vreinterpret_s8_u8(eq8))));
            const int32x4_t dg = vaddq_s32(vld1q_s32(h2 + i - 1),
                                           vbslq_s32(vreinterpretq_u32_s32(eq), vmatch, vmis));
            const uint32x4_t c1 = vandq_u32(vcgeq_s32(dg, bv), vcgeq_s32(dg, bh));
            const uint32x4_t c2 = vcgeq_s32(bh, bv);
            const int32x4_t best = vbslq_s32(c1, dg, vbslq_s32(c2, bh, bv));
            const int32x4_t back = vbslq_s32(c1, zero, vbslq_s32(c2, vnegq_s32(sh), sv));
            vst1q_s32(h + i, vmaxq_s32(vcut, best));
            vst1q_s32(vc + i, bv);
            vst1q_s32(vsc + i, sv);
            vst1q_s32(gc + i, bh);
            vst1q_s32(gsc + i, sh);
            vst1q_s32(btd + i, back);
        }
        off += (size_t) (hi - lo + 1);
        /* boundary cells of this diagonal (after the loop: the last lanes may have written past hi) */
        if (d <= nalt) { h[0] = EDGE(d); vc[0] = LOW_INIT; vsc[0] = 0; }
        if (d <= nref) { h[d] = EDGE(d); gc[d] = LOW_INIT; gsc[d] = 0; }
        if (d - nalt >= lo && d - nalt <= hi) lastcol[d - nalt] = h[d - nalt];
        if (nref >= lo && nref <= hi) bottom[d - nref] = h[nref];
    }
#undef EDGE
    return sw_cigar(n, m, lastcol, bottom, bt, doff, dlo, strategy, out, cap, offset);
}
#endif

JNIEXPORT void JNICALL Java_io_github_jluquette_scantk_hc_NativeSW_setScalar(JNIEnv *env, jclass cls, jboolean on) {
    (void) env; (void) cls;
    force_scalar = on ? 1 : 0;
}

JNIEXPORT jboolean JNICALL Java_io_github_jluquette_scantk_hc_NativeSW_neon(JNIEnv *env, jclass cls) {
    (void) env; (void) cls;
    return SW_NEON ? JNI_TRUE : JNI_FALSE;
}

/* out: [offset, op0, len0, op1, len1, ...]; returns the element count (see sw_align). */
JNIEXPORT jint JNICALL Java_io_github_jluquette_scantk_hc_NativeSW_align(
        JNIEnv *env, jclass cls, jbyteArray jref, jbyteArray jalt, jint match, jint mismatch, jint open,
        jint extend, jint strategy, jintArray jout) {
    (void) cls;
    const jsize nref = (*env)->GetArrayLength(env, jref), nalt = (*env)->GetArrayLength(env, jalt);
    const jsize nout = (*env)->GetArrayLength(env, jout);
    jbyte *ref = (*env)->GetPrimitiveArrayCritical(env, jref, NULL);
    jbyte *alt = (*env)->GetPrimitiveArrayCritical(env, jalt, NULL);
    jint *out = (*env)->GetPrimitiveArrayCritical(env, jout, NULL);
    int32_t offset = 0;
    int k = -2;
    if (ref && alt && out) {
        k = sw_align((const int8_t *) ref, nref, (const int8_t *) alt, nalt, match, mismatch, open, extend,
                     strategy, (int32_t *) out + 1, (nout - 1) / 2, &offset);
        if (k >= 0) out[0] = offset;
    }
    if (out) (*env)->ReleasePrimitiveArrayCritical(env, jout, out, 0);
    if (alt) (*env)->ReleasePrimitiveArrayCritical(env, jalt, alt, JNI_ABORT);
    if (ref) (*env)->ReleasePrimitiveArrayCritical(env, jref, ref, JNI_ABORT);
    return k;
}
