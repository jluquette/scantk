package io.github.jluquette.scantk.hc;

import java.lang.reflect.Field;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;

import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.IndexedAlleleList;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.pairhmm.LoglessPairHMM;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMM;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMMInputScoreImputation;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMMInputScoreImputator;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * NativePairHMM against GATK's LoglessPairHMM: the same reads and haplotypes
 * through the public computeLog10Likelihoods, and every log10 likelihood must
 * have the same bits (or both calls must fail with the same error).
 *
 * Inputs are random but cover what matters for exactness: base qualities from
 * 0 (where GATK's quality-to-probability tables are at their edges) to 60;
 * read and haplotype 'N' bases (always a match); read bases outside ACGTN;
 * haplotypes of different lengths in one call (the NEON kernel computes four
 * at once, padding the shorter ones), and 1 to 9 of them (groups of four and
 * remainders); long reads with low qualities, whose sums fall to subnormal
 * numbers or to zero (GATK accepts log10(0) = -infinity); GATK's no-tristate mode;
 * and one PairHMM object of each kind reused across calls, so GATK's matrices
 * are reused and regrown as they are in a run.
 *
 * Each call also checks, inside NativePairHMM.log10, that the scalar C loop
 * (used where NEON is absent) gives the same bits as the vector one.
 */
final class NativePairHMMTest {

    private static final byte[] HAP_BASES = {'A', 'C', 'G', 'T', 'N'};
    private static final byte[] READ_BASES = {'A', 'C', 'G', 'T', 'N', 'a', 'X'};

    /** Below this log10 likelihood, the final sum (scaled by 2^1020) is a subnormal double. */
    private static final double SUBNORMAL_SUM = Math.log10(Double.MIN_NORMAL) - Math.log10(Math.pow(2, 1020));

    static void run() throws Exception {
        TestMain.check(NativePairHMM.load(), "native library not loaded (scantk.native.lib="
                + System.getProperty(NativePairHMM.LIBRARY_PROPERTY) + ")");
        if ("aarch64".equals(System.getProperty("os.arch"))) {
            TestMain.check(NativePairHMM.lanes() == 4, "built without NEON on arm64 (lanes = " + NativePairHMM.lanes() + ")");
        }
        final Random rng = new Random(20261217);
        final LoglessPairHMM gatk = new LoglessPairHMM();
        final NativePairHMM ours = new NativePairHMM();
        int compared = 0;
        int failures = 0;
        int subnormal = 0;
        int zeroSums = 0;
        for (int trial = 0; trial < 3000; trial++) {
            final boolean tristate = rng.nextInt(10) != 0;
            setTristate(gatk, tristate);
            setTristate(ours, tristate);
            final Case c = randomCase(rng, trial);

            final LikelihoodMatrix<GATKRead, Haplotype> mg = c.matrix();
            final LikelihoodMatrix<GATKRead, Haplotype> mo = c.matrix();
            final String eg = call(gatk, mg, c);
            final String eo = call(ours, mo, c);
            TestMain.check(eg.equals(eo), "trial " + trial + ": GATK " + (eg.isEmpty() ? "succeeded" : "failed: " + eg)
                    + " but scantk " + (eo.isEmpty() ? "succeeded" : "failed: " + eo));
            if (!eg.isEmpty()) {
                failures++;
                continue;
            }
            for (int r = 0; r < c.reads.size(); r++) {
                for (int a = 0; a < c.haps.size(); a++) {
                    final double g = mg.get(a, r);
                    final double o = mo.get(a, r);
                    TestMain.check(Double.doubleToRawLongBits(g) == Double.doubleToRawLongBits(o),
                            "trial " + trial + " read " + r + " haplotype " + a + ": GATK " + g + " scantk " + o);
                    compared++;
                }
            }
            // The scalar C loop against the vector one (checked inside log10), and the sums'
            // range: count reads whose likelihood needs a subnormal sum.
            for (final GATKRead read : c.reads) {
                final PairHMMInputScoreImputation imp = c.imputator.impute(read);
                final List<byte[]> bases = new ArrayList<>();
                for (final Haplotype h : c.haps) {
                    bases.add(h.getBases());
                }
                final double[] lk = NativePairHMM.log10(read.getBases(), read.getBaseQualities(),
                        imp.insOpenPenalties(), imp.delOpenPenalties(), imp.gapContinuationPenalties(), bases, tristate);
                for (final double v : lk) {
                    if (v == Double.NEGATIVE_INFINITY) {
                        zeroSums++;
                    } else if (v < SUBNORMAL_SUM) {
                        subnormal++;
                    }
                }
            }
        }
        TestMain.check(compared > 80_000, "too few likelihoods compared: " + compared);
        TestMain.check(zeroSums > 0, "no likelihood had a zero sum (log10 = -infinity); the test misses that case");
        TestMain.check(subnormal > 0, "no likelihood had a subnormal sum; the test misses that case");
        System.out.println("    " + compared + " likelihoods identical; among them " + zeroSums
                + " zero sums and " + subnormal + " subnormal sums; " + failures + " trials rejected identically");
    }

    /** Runs computeLog10Likelihoods; returns "" or the exception's class and message. */
    private static String call(final PairHMM hmm, final LikelihoodMatrix<GATKRead, Haplotype> m, final Case c) {
        try {
            hmm.computeLog10Likelihoods(m, c.reads, c.imputator);
            return "";
        } catch (final RuntimeException e) {
            return e.getClass().getName() + ": " + e.getMessage();
        }
    }

    private static void setTristate(final PairHMM hmm, final boolean tristate) throws ReflectiveOperationException {
        final Field f = PairHMM.class.getDeclaredField("doNotUseTristateCorrection");
        f.setAccessible(true);
        f.setBoolean(hmm, !tristate);
    }

    private record Case(List<GATKRead> reads, List<Haplotype> haps, PairHMMInputScoreImputator imputator) {
        LikelihoodMatrix<GATKRead, Haplotype> matrix() {
            final Map<String, List<GATKRead>> bySample = new LinkedHashMap<>();
            bySample.put("s", reads);
            return new AlleleLikelihoods<>(new IndexedSampleList("s"), new IndexedAlleleList<>(haps), bySample)
                    .sampleMatrix(0);
        }
    }

    private static Case randomCase(final Random rng, final int trial) {
        if (trial % 20 == 5) {
            return extremeCase(rng, true);
        }
        if (trial % 20 == 15) {
            return extremeCase(rng, false);
        }
        // Every 50th trial is large (long reads, long haplotypes) so the
        // reused PairHMMs regrow; some trials use low qualities throughout.
        final boolean big = trial % 50 == 49;
        final boolean low = rng.nextInt(8) == 0;
        final int hapLen = big ? 300 + rng.nextInt(400) : 1 + rng.nextInt(rng.nextBoolean() ? 20 : 160);
        final byte[] base = randomBases(rng, hapLen, HAP_BASES, 0.01);
        final int nHaps = 1 + rng.nextInt(9);
        final List<Haplotype> haps = new ArrayList<>();
        final Set<String> seen = new HashSet<>();
        for (int a = 0; haps.size() < nHaps && a < 100; a++) {
            final byte[] h = mutate(rng, base);
            if (h.length > 0 && seen.add(new String(h))) {
                haps.add(new Haplotype(h, haps.isEmpty()));
            }
        }
        final int nReads = 1 + rng.nextInt(big ? 4 : 12);
        final List<GATKRead> reads = new ArrayList<>();
        final Map<GATKRead, PairHMMInputScoreImputation> imputations = new HashMap<>();
        for (int r = 0; r < nReads; r++) {
            final int len = big ? 200 + rng.nextInt(400) : 1 + rng.nextInt(rng.nextBoolean() ? 30 : 160);
            final byte[] bases = readFrom(rng, haps.get(rng.nextInt(haps.size())).getBases(), len);
            final byte[] quals = quals(rng, len, low ? 0 : 2, low ? 8 : 60);
            final GATKRead read = ArtificialReadUtils.createArtificialRead(bases, quals, len + "M");
            reads.add(read);
            final byte[] ins = quals(rng, len, low ? 0 : 10, low ? 10 : 60);
            final byte[] del = quals(rng, len, low ? 0 : 10, low ? 10 : 60);
            final byte[] gcp = rng.nextBoolean() ? constant(len, (byte) 10) : quals(rng, len, 0, 40);
            imputations.put(read, new PairHMMInputScoreImputation() {
                @Override public byte[] delOpenPenalties() { return del; }
                @Override public byte[] insOpenPenalties() { return ins; }
                @Override public byte[] gapContinuationPenalties() { return gcp; }
            });
        }
        return new Case(reads, haps, imputations::get);
    }

    /**
     * Sums at the bottom of the double range. zero: poly-A reads at base
     * quality 0 against poly-A haplotypes, so every base matches with
     * probability 0 and every sum is exactly 0 (log10 = -infinity, which GATK accepts).
     * Otherwise: poly-A reads of 560-700 bases against haplotypes without A,
     * so every base mismatches, and sums fall to subnormal numbers or to 0.
     */
    private static Case extremeCase(final Random rng, final boolean zero) {
        final List<Haplotype> haps = new ArrayList<>();
        final Set<Integer> lengths = new HashSet<>();
        final int nHaps = 1 + rng.nextInt(9);
        while (haps.size() < nHaps) {
            final int len = zero ? 1 + rng.nextInt(120) : 100 + rng.nextInt(200);
            final byte[] h = new byte[len];
            for (int j = 0; j < len; j++) {
                h[j] = zero ? (byte) 'A' : HAP_BASES[1 + rng.nextInt(3)];
            }
            if (!zero || lengths.add(len)) {
                haps.add(new Haplotype(h, haps.isEmpty()));
            }
        }
        final List<GATKRead> reads = new ArrayList<>();
        final Map<GATKRead, PairHMMInputScoreImputation> imputations = new HashMap<>();
        final int nReads = 1 + rng.nextInt(4);
        for (int r = 0; r < nReads; r++) {
            final int len = zero ? 1 + rng.nextInt(100) : 560 + rng.nextInt(141);
            final byte[] bases = constant(len, (byte) 'A');
            final GATKRead read = ArtificialReadUtils.createArtificialRead(bases,
                    zero ? constant(len, (byte) 0) : quals(rng, len, 25, 40), len + "M");
            reads.add(read);
            final byte[] ins = quals(rng, len, 30, 50);
            final byte[] del = quals(rng, len, 30, 50);
            final byte[] gcp = constant(len, (byte) 10);
            imputations.put(read, new PairHMMInputScoreImputation() {
                @Override public byte[] delOpenPenalties() { return del; }
                @Override public byte[] insOpenPenalties() { return ins; }
                @Override public byte[] gapContinuationPenalties() { return gcp; }
            });
        }
        return new Case(reads, haps, imputations::get);
    }

    /** A copy of base with a few substitutions, insertions and deletions. */
    private static byte[] mutate(final Random rng, final byte[] base) {
        final List<Byte> out = new ArrayList<>();
        for (final byte b : base) {
            final int e = rng.nextInt(60);
            if (e == 0) {
                continue;                                        // deletion
            }
            out.add(e == 1 ? HAP_BASES[rng.nextInt(4)] : b);     // substitution
            if (e == 2) {
                out.add(HAP_BASES[rng.nextInt(4)]);              // insertion
            }
        }
        final byte[] h = new byte[out.size()];
        for (int i = 0; i < h.length; i++) {
            h[i] = out.get(i);
        }
        return h;
    }

    /** A read of length len: mostly a stretch of the haplotype with errors, sometimes random. */
    private static byte[] readFrom(final Random rng, final byte[] hap, final int len) {
        final byte[] r = randomBases(rng, len, READ_BASES, 0.02);
        if (rng.nextInt(5) != 0) {
            final int start = hap.length > 0 ? rng.nextInt(hap.length) : 0;
            for (int i = 0; i < len && start + i < hap.length; i++) {
                if (rng.nextInt(40) != 0) {
                    r[i] = hap[start + i];
                }
            }
        }
        return r;
    }

    private static byte[] randomBases(final Random rng, final int n, final byte[] alphabet, final double rare) {
        final byte[] b = new byte[n];
        for (int i = 0; i < n; i++) {
            b[i] = rng.nextDouble() < rare ? alphabet[4 + rng.nextInt(alphabet.length - 4)] : alphabet[rng.nextInt(4)];
        }
        return b;
    }

    private static byte[] quals(final Random rng, final int n, final int lo, final int hi) {
        final byte[] q = new byte[n];
        for (int i = 0; i < n; i++) {
            q[i] = (byte) (lo + rng.nextInt(hi - lo + 1));
        }
        return q;
    }

    private static byte[] constant(final int n, final byte v) {
        final byte[] q = new byte[n];
        java.util.Arrays.fill(q, v);
        return q;
    }
}
