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

    /** (maxRL << 32) | (unit length << 16) | unit start: findTandemRepeatUnits(readBases, offset). */
    static long find(final byte[] b, final int offset) {
        int maxBW = 0;
        int bwStart = offset, bwLen = 1;
        for (int str = 1; str <= MAX_STR_UNIT_LENGTH; str++) {
            if (offset + 1 - str < 0) {
                break;
            }
            maxBW = reps(b, offset - str + 1, str, 0, offset + 1, false);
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
                maxFW = reps(b, offset + 1, str, offset + 1, b.length - offset - 1, true);
                if (maxFW > 1) {
                    fwLen = str;
                    break;
                }
            }
            if (fwLen == bwLen && eq(b, fwStart, bwStart, fwLen)) {
                maxRL = maxBW + maxFW;
            } else {
                // GATK: findNumberOfRepetitions(bestFWRepeatUnit, readBases[0, offset + 1), false)
                maxBW = reps(b, fwStart, fwLen, 0, offset + 1, false);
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
