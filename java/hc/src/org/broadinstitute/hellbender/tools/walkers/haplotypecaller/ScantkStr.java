package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

/**
 * SCANTK: ReadLikelihoodCalculationEngine.findTandemRepeatUnits without allocation: the same repeat counts
 * as GATKVariantContextUtils.findNumberOfRepetitions over the same subarrays, in the same order.
 */
final class ScantkStr {
    static final boolean CHECK = Boolean.getBoolean("scantk.strCheck");
    private static final int MAX_STR_UNIT_LENGTH = 8, MAX_REPEAT_LENGTH = 20;

    private ScantkStr() { }

    /** Repeats of b[u, u+ul) at the start (leading) or end of b[t, t+tl): findNumberOfRepetitions. */
    private static int reps(final byte[] b, final int u, final int ul, final int t, final int tl, final boolean leading) {
        if (tl == 0) {
            return 0;
        }
        final int d = tl - ul;
        int n = 0;
        if (leading) {
            for (int start = 0; start <= d; start += ul) {
                if (!eq(b, t + start, u, ul)) return n;
                n++;
            }
        } else {
            for (int start = d; start >= 0; start -= ul) {
                if (!eq(b, t + start, u, ul)) return n;
                n++;
            }
        }
        return n;
    }

    private static boolean eq(final byte[] b, final int x, final int y, final int len) {
        for (int i = 0; i < len; i++) {
            if (b[x + i] != b[y + i]) return false;
        }
        return true;
    }

    /**
     * Per read (the last read this thread asked about; GATK asks offset by offset for one read): for each unit
     * length L in 1..8, back[L][i] = number of consecutive j = i, i-1, ... with b[j] == b[j + L], and
     * fwd[L][i] = number of consecutive j = i, i+1, ... with j + L < length and b[j] == b[j + L]. A block of L
     * bases equals the L bases after it exactly when b[j] == b[j + L] across the block, so repeat counts are
     * whole blocks of these runs.
     */
    private static final class Runs {
        byte[] b;
        int[][] back = new int[MAX_STR_UNIT_LENGTH + 1][], fwd = new int[MAX_STR_UNIT_LENGTH + 1][];
        void set(final byte[] x) {
            b = x;
            final int n = x.length;
            for (int L = 1; L <= MAX_STR_UNIT_LENGTH; L++) {
                if (back[L] == null || back[L].length < n) {
                    back[L] = new int[Math.max(n, 256)];
                    fwd[L] = new int[Math.max(n, 256)];
                }
                final int[] bk = back[L], fw = fwd[L];
                for (int j = 0; j < n; j++) {
                    bk[j] = j + L < n && x[j] == x[j + L] ? (j > 0 ? bk[j - 1] : 0) + 1 : 0;
                }
                for (int j = n - 1; j >= 0; j--) {
                    fw[j] = j + L < n && x[j] == x[j + L] ? (j + 1 < n ? fw[j + 1] : 0) + 1 : 0;
                }
            }
        }
    }

    private static final ThreadLocal<Runs> RUNS = ThreadLocal.withInitial(Runs::new);

    /** (maxRL << 32) | (unit length << 16) | unit start: findTandemRepeatUnits(readBases, offset). */
    static long find(final byte[] b, final int offset) {
        final Runs r = RUNS.get();
        if (r.b != b) {
            r.set(b);
        }
        // backward: the unit b[offset - str + 1, offset] and whole blocks before it
        int maxBW = 0;
        int bwStart = offset, bwLen = 1;
        for (int str = 1; str <= MAX_STR_UNIT_LENGTH; str++) {
            if (offset + 1 - str < 0) {
                break;
            }
            final int j = offset - str;
            maxBW = 1 + (j >= 0 ? r.back[str][j] / str : 0);
            if (maxBW > 1) {
                bwStart = offset - str + 1;
                bwLen = str;
                break;
            }
        }
        int unitStart = bwStart, unitLen = bwLen;
        int maxRL = maxBW;
        if (offset < b.length - 1) {
            final int fwStart = offset + 1;
            int fwLen = 1;
            int maxFW = 0;
            for (int str = 1; str <= MAX_STR_UNIT_LENGTH; str++) {
                if (offset + str + 1 > b.length) {
                    break;
                }
                // the unit b[offset + 1, offset + str] and whole blocks after it
                maxFW = 1 + r.fwd[str][offset + 1] / str;
                if (maxFW > 1) {
                    fwLen = str;
                    break;
                }
            }
            if (fwLen == bwLen && eq(b, fwStart, bwStart, fwLen)) {
                maxRL = maxBW + maxFW;
            } else {
                // GATK: findNumberOfRepetitions(bestFWRepeatUnit, readBases[0, offset + 1), false): whole blocks
                // ending at offset equal to the unit after them
                maxBW = r.back[fwLen][offset] / fwLen;
                maxRL = maxFW + maxBW;
            }
            unitStart = fwStart;
            unitLen = fwLen;
        }
        if (maxRL > MAX_REPEAT_LENGTH) {
            maxRL = MAX_REPEAT_LENGTH;
        }
        return ((long) maxRL << 32) | ((long) unitLen << 16) | unitStart;
    }
}
