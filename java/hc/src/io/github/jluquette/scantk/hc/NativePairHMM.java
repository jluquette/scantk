package io.github.jluquette.scantk.hc;

import java.lang.reflect.Field;
import java.util.List;

import htsjdk.variant.variantcontext.Allele;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine;
import org.broadinstitute.hellbender.utils.MathUtils;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.pairhmm.LoglessPairHMM;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMM;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMMInputScoreImputation;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMMInputScoreImputator;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMMModel;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * GATK's Java LoglessPairHMM with its dynamic-programming grid computed in C
 * (java/hc/native/pairhmm.c; NEON on Apple silicon), giving bit-identical
 * log10 likelihoods.
 *
 * Java still computes everything outside the grid, with GATK's own code:
 * transition probabilities (PairHMMModel.qualToTransProbs), the per-base
 * match and mismatch priors (QualityUtils, with the tristate correction), the
 * initial deletion row (2^1020 / haplotype length) and the final log10. C does
 * only multiplications and additions, in Java's order and without fused
 * multiply-add, so every intermediate value is the same double.
 *
 * Read and haplotype loops, argument checks, result checks and outputs are as
 * in PairHMM.computeLog10Likelihoods and computeReadLikelihoodGivenHaplotypeLog10.
 * GATK's haplotype-prefix cache is not used: GATK 4.7.0.0 passes
 * recacheReadValues = true for every haplotype, so it never takes effect.
 */
public final class NativePairHMM extends LoglessPairHMM {

    private static final Logger logger = LogManager.getLogger(NativePairHMM.class);

    /** System property naming the native library; bin/scantk sets it. */
    static final String LIBRARY_PROPERTY = "scantk.native.lib";

    private static final double INITIAL_CONDITION = loglessConstant("INITIAL_CONDITION");
    private static final double INITIAL_CONDITION_LOG10 = loglessConstant("INITIAL_CONDITION_LOG10");

    private static Boolean loaded;

    /** Loads the native library once; false (with a warning) if it cannot. */
    static synchronized boolean load() {
        if (loaded == null) {
            final String path = System.getProperty(LIBRARY_PROPERTY);
            if (path == null) {
                logger.warn("scantk hc: " + LIBRARY_PROPERTY + " is not set; using GATK's PairHMM");
                loaded = false;
            } else {
                try {
                    System.load(path);
                    loaded = true;
                } catch (final UnsatisfiedLinkError e) {
                    logger.warn("scantk hc: cannot load the native PairHMM (" + path + "): " + e.getMessage()
                            + "; using GATK's PairHMM");
                    loaded = false;
                }
            }
        }
        return loaded;
    }

    /** For each haplotype h, the final sum (see pairhmm.c). */
    static native void sums(byte[] read, double[] pm, double[] px, double[] trans,
                            byte[] haps, int[] hapStarts, int[] hapLens, double[] d0, double[] out);

    /** Haplotypes computed at once: 4 with NEON, 1 for the scalar build. */
    static native int lanes();

    /** The scalar loop on one haplotype, for tests on any build. */
    static native double scalarSum(byte[] read, double[] pm, double[] px, double[] trans, byte[] hap, double d0);

    /** System property: "gatk" keeps GATK's PairHMM even where this one could be used. */
    static final String CHOICE_PROPERTY = "scantk.pairhmm";

    /**
     * Puts a NativePairHMM in place of the engine's PairHMM, but only where
     * GATK chose its Java LoglessPairHMM (as on Apple silicon): where GATK
     * found its AVX PairHMM, that one is kept, since scantk must match GATK on
     * the machine it runs on. Returns whether it replaced it.
     */
    static boolean install(final HaplotypeCallerEngine engine) {
        if ("gatk".equals(System.getProperty(CHOICE_PROPERTY))) {
            logger.info("scantk hc: " + CHOICE_PROPERTY + "=gatk; using GATK's PairHMM");
            return false;
        }
        try {
            final Field engineField = HaplotypeCallerEngine.class.getDeclaredField("likelihoodCalculationEngine");
            engineField.setAccessible(true);
            final Object likelihoods = engineField.get(engine);
            if (likelihoods == null || likelihoods.getClass() != PairHMMLikelihoodCalculationEngine.class) {
                return false;
            }
            final Field hmmField = PairHMMLikelihoodCalculationEngine.class.getDeclaredField("pairHMM");
            hmmField.setAccessible(true);
            final PairHMM gatk = (PairHMM) hmmField.get(likelihoods);
            if (gatk.getClass() != LoglessPairHMM.class) {
                logger.info("scantk hc: GATK chose " + gatk.getClass().getSimpleName() + "; keeping it");
                return false;
            }
            if (!load()) {
                return false;
            }
            final NativePairHMM hmm = new NativePairHMM();
            for (final String name : new String[] {"debugOutputStream", "doNotUseTristateCorrection"}) {
                final Field f = PairHMM.class.getDeclaredField(name);
                f.setAccessible(true);
                f.set(hmm, f.get(gatk));
            }
            hmmField.set(likelihoods, hmm);
            logger.info("scantk hc: using scantk's native PairHMM in place of GATK's Java LoglessPairHMM ("
                    + (lanes() == 4 ? "NEON, 4 haplotypes at once" : "scalar") + "; identical results)");
            return true;
        } catch (final ReflectiveOperationException e) {
            throw new IllegalStateException("scantk hc: cannot reach GATK's PairHMM", e);
        }
    }

    private static double loglessConstant(final String name) {
        try {
            final Field f = LoglessPairHMM.class.getDeclaredField(name);
            f.setAccessible(true);
            return f.getDouble(null);
        } catch (final ReflectiveOperationException e) {
            throw new IllegalStateException("cannot read LoglessPairHMM." + name, e);
        }
    }

    /**
     * Same bookkeeping as PairHMM.initialize, without N2MemoryPairHMM's
     * matrices: the grid lives in C.
     */
    @Override
    public void initialize(final int readMaxLength, final int haplotypeMaxLength) {
        Utils.validateArg(haplotypeMaxLength > 0, () -> "haplotypeMaxLength must be > 0 but got " + haplotypeMaxLength);
        maxHaplotypeLength = haplotypeMaxLength;
        maxReadLength = readMaxLength;
        paddedMaxReadLength = readMaxLength + 1;
        paddedMaxHaplotypeLength = haplotypeMaxLength + 1;
        previousHaplotypeBases = null;
        constantsAreInitialized = false;
        initialized = true;
    }

    /**
     * Debug (--region-log): an order-independent fingerprint of the haplotypes
     * scored since the last reset, and how many; every sample of a region is
     * scored against the same haplotypes, so this names the region's set.
     */
    static long haplotypeFingerprint = 0;

    /**
     * Approximation (off by default): a haplotype whose difference from the reference haplotype lies
     * outside a read's aligned span (by more than SKIP_MARGIN bases) is not scored against that read;
     * its likelihood is the reference haplotype's, adjusted for the haplotype's length (PairHMM's
     * initial condition is 1 / haplotype length).
     */
    static volatile boolean skipIdentical = false;
    static final int SKIP_MARGIN = 10;
    static final java.util.concurrent.atomic.AtomicLong pairsScored = new java.util.concurrent.atomic.AtomicLong(),
            pairsSkipped = new java.util.concurrent.atomic.AtomicLong();

    public static void setSkipIdentical(final boolean on) {
        skipIdentical = on;
    }

    public static String skipStats() {
        final long a = pairsScored.get(), b = pairsSkipped.get();
        return String.format("read-haplotype pairs scored %d, skipped as identical to the reference %d (%.1f%%)",
                a, b, 100.0 * b / Math.max(1, a + b));
    }
    static int haplotypeCount = 0;

    // Debugging (figures): SCANTK_DUMP_PREFIX and SCANTK_DUMP_POS set -> every pair-HMM call whose reference
    // haplotype spans POS appends to PREFIX.haplotypes.tsv and PREFIX.likelihoods.tsv (log10 per read x haplotype).
    private static final String DUMP_PREFIX = System.getenv("SCANTK_DUMP_PREFIX");
    // SCANTK_DUMP_POS: one position, a comma-separated list, or @FILE (one position per line)
    private static final int[] DUMP_POS = dumpPositions(System.getenv("SCANTK_DUMP_POS"));

    private static int[] dumpPositions(final String v) {
        if (v == null) {
            return new int[0];
        }
        try {
            final List<String> items = v.startsWith("@") ? java.nio.file.Files.readAllLines(java.nio.file.Paths.get(v.substring(1)))
                    : java.util.Arrays.asList(v.split(","));
            return items.stream().map(String::trim).filter(x -> !x.isEmpty()).mapToInt(Integer::parseInt).sorted().toArray();
        } catch (final java.io.IOException ex) {
            throw new RuntimeException(ex);
        }
    }
    private static int dumpCall = 0;
    private static long dumpLastFingerprint = 0;

    private static synchronized void dump(final LikelihoodMatrix<GATKRead, Haplotype> lk, final List<Haplotype> alleles) {
        if (DUMP_PREFIX == null || DUMP_POS.length == 0) {
            return;
        }
        Haplotype ref = null;
        for (final Haplotype h : alleles) {
            if (h.isReference()) {
                ref = h;
            }
        }
        if (ref == null || ref.getGenomeLocation() == null) {
            return;
        }
        final int lo = ref.getGenomeLocation().getStart(), hi = ref.getGenomeLocation().getEnd();
        int k = java.util.Arrays.binarySearch(DUMP_POS, lo);
        k = k >= 0 ? k : -k - 1;
        if (k >= DUMP_POS.length || DUMP_POS[k] > hi) {
            return;
        }
        final int matched = DUMP_POS[k];
        final int call = ++dumpCall;
        // the assembly graph GATK wrote for this region (--graph-output, overwritten per region): keep a copy per haplotype set
        final String graph = System.getenv("SCANTK_DUMP_GRAPH");
        if (graph != null && haplotypeFingerprint != dumpLastFingerprint && new java.io.File(graph).exists()) {
            try {
                java.nio.file.Files.copy(java.nio.file.Paths.get(graph), java.nio.file.Paths.get(DUMP_PREFIX + ".graph." + call + ".dot"),
                        java.nio.file.StandardCopyOption.REPLACE_EXISTING);
            } catch (final java.io.IOException ex) {
                throw new RuntimeException(ex);
            }
        }
        final boolean newSet = haplotypeFingerprint != dumpLastFingerprint;
        dumpLastFingerprint = haplotypeFingerprint;
        try (java.io.PrintWriter cw = new java.io.PrintWriter(new java.io.FileWriter(DUMP_PREFIX + ".calls.tsv", true))) {
            cw.println(call + "\t" + matched + "\t" + ref.getGenomeLocation() + "\t" + alleles.size() + "\t" + lk.evidenceCount()
                    + "\t" + Long.toHexString(haplotypeFingerprint) + "\t" + (newSet ? 1 : 0));
        } catch (final java.io.IOException ex) {
            throw new RuntimeException(ex);
        }
        try (java.io.PrintWriter hw = new java.io.PrintWriter(new java.io.FileWriter(DUMP_PREFIX + ".haplotypes.tsv", true));
             java.io.PrintWriter lw = new java.io.PrintWriter(new java.io.FileWriter(DUMP_PREFIX + ".likelihoods.tsv", true))) {
            for (int a = 0; a < alleles.size(); a++) {
                final Haplotype h = alleles.get(a);
                hw.println(call + "\t" + a + "\t" + h.isReference() + "\t" + h.getGenomeLocation() + "\t" + h.getAlignmentStartHapwrtRef()
                        + "\t" + h.getCigar() + "\t" + h.getScore() + "\t" + h.getBaseString());
            }
            for (int r = 0; r < lk.evidenceCount(); r++) {
                final GATKRead read = lk.evidence().get(r);
                final StringBuilder b = new StringBuilder().append(call).append('\t').append(read.getReadGroup()).append('\t')
                        .append(read.getName()).append('\t').append(read.isFirstOfPair() ? 1 : 2).append('\t')
                        .append(read.isUnmapped() ? -1 : read.getStart()).append('\t').append(read.getCigar()).append('\t')
                        .append(read.getMappingQuality());
                for (int a = 0; a < alleles.size(); a++) {
                    b.append('\t').append(String.format("%.4f", lk.get(a, r)));
                }
                lw.println(b);
            }
        } catch (final java.io.IOException ex) {
            throw new RuntimeException(ex);
        }
    }

    static void resetHaplotypes() {
        haplotypeFingerprint = 0;
        haplotypeCount = 0;
    }

    @Override
    public void computeLog10Likelihoods(final LikelihoodMatrix<GATKRead, Haplotype> logLikelihoods,
                                        final List<GATKRead> processedReads,
                                        final PairHMMInputScoreImputator inputScoreImputator) {
        long fp = 0;
        for (final Haplotype h : logLikelihoods.alleles()) {
            fp += (java.util.Arrays.hashCode(h.getBases()) * 0x9E3779B97F4A7C15L) ^ h.getBases().length;
        }
        haplotypeFingerprint = fp;
        haplotypeCount = logLikelihoods.alleles().size();
        if (processedReads.isEmpty()) {
            return;
        }
        if (doProfiling) {
            startTime = System.nanoTime();
        }
        int readMaxLength = 0;
        for (final GATKRead read : processedReads) {
            readMaxLength = Math.max(readMaxLength, read.getLength());
        }
        final List<Haplotype> alleles = logLikelihoods.alleles();
        int haplotypeMaxLength = 0;
        for (final Allele allele : alleles) {
            haplotypeMaxLength = Math.max(haplotypeMaxLength, allele.length());
        }
        if (!initialized || readMaxLength > maxReadLength || haplotypeMaxLength > maxHaplotypeLength) {
            initialize(readMaxLength, haplotypeMaxLength);
        }

        // The haplotypes, packed once for every read.
        final int alleleCount = alleles.size();
        final byte[][] hapBases = new byte[alleleCount][];
        final int[] hapStarts = new int[alleleCount];
        final int[] hapLens = new int[alleleCount];
        final double[] d0 = new double[alleleCount];
        int total = 0;
        for (int a = 0; a < alleleCount; a++) {
            hapBases[a] = alleles.get(a).getBases();
            Utils.nonNull(hapBases[a], "haplotypeBases may not be null");
            final int len = hapBases[a].length;
            Utils.validateArg(len <= maxHaplotypeLength,
                    () -> "Haplotype bases is too long, got " + len + " but max is " + maxHaplotypeLength);
            hapStarts[a] = total;
            hapLens[a] = len;
            d0[a] = INITIAL_CONDITION / len;
            total += len;
        }
        final byte[] haps = new byte[total];
        for (int a = 0; a < alleleCount; a++) {
            System.arraycopy(hapBases[a], 0, haps, hapStarts[a], hapLens[a]);
        }

        // skipIdentical: where each haplotype differs from the reference haplotype, in reference coordinates
        int refIdx = -1;
        for (int a = 0; a < alleleCount; a++) {
            if (alleles.get(a).isReference()) {
                refIdx = a;
            }
        }
        final boolean skip = skipIdentical && refIdx >= 0 && alleles.get(refIdx).getGenomeLocation() != null;
        final int[] diffLo = new int[alleleCount], diffHi = new int[alleleCount];
        if (skip) {
            final byte[] ref = hapBases[refIdx];
            final int refStart = alleles.get(refIdx).getGenomeLocation().getStart();
            for (int a = 0; a < alleleCount; a++) {
                final byte[] h = hapBases[a];
                final int m = Math.min(h.length, ref.length);
                int p = 0;
                while (p < m && h[p] == ref[p]) {
                    p++;
                }
                int q = 0;
                while (q < m - p && h[h.length - 1 - q] == ref[ref.length - 1 - q]) {
                    q++;
                }
                diffLo[a] = refStart + p;
                diffHi[a] = refStart + ref.length - 1 - q;
            }
        }
        final byte[] subHaps = skip ? new byte[total] : null;
        final int[] subStarts = new int[alleleCount], subLens = new int[alleleCount], subIdx = new int[alleleCount];
        final double[] subD0 = new double[alleleCount], subSums = new double[alleleCount];

        mLogLikelihoodArray = new double[processedReads.size() * alleleCount];
        final double[] sums = new double[alleleCount];
        final double[] row = new double[6];
        int idx = 0;
        int readIndex = 0;
        for (final GATKRead read : processedReads) {
            final PairHMMInputScoreImputation imputation = inputScoreImputator.impute(read);
            final byte[] readBases = read.getBases();
            final byte[] readQuals = read.getBaseQualities();
            final byte[] insQuals = imputation.insOpenPenalties();
            final byte[] delQuals = imputation.delOpenPenalties();
            final byte[] gcps = imputation.gapContinuationPenalties();
            checkRead(readBases, readQuals, insQuals, delQuals, gcps);

            final int R = readBases.length;
            final double[] trans = new double[6 * R];
            final double[] pm = new double[R];
            final double[] px = new double[R];
            final double mismatchDivisor = doNotUseTristateCorrection ? 1.0 : 3.0;
            for (int i = 0; i < R; i++) {
                PairHMMModel.qualToTransProbs(row, insQuals[i], delQuals[i], gcps[i]);
                System.arraycopy(row, 0, trans, 6 * i, 6);
                pm[i] = QualityUtils.qualToProb(readQuals[i]);
                px[i] = QualityUtils.qualToErrorProb(readQuals[i]) / mismatchDivisor;
            }
            boolean same = false;
            if (skip) {
                final GATKRead aligned = logLikelihoods.evidence().get(readIndex);  // processed reads carry no alignment
                final int rs = aligned.isUnmapped() ? Integer.MAX_VALUE : aligned.getStart();
                final int re = aligned.isUnmapped() ? Integer.MAX_VALUE : aligned.getEnd();
                int n = 0, off = 0;
                for (int a = 0; a < alleleCount; a++) {
                    final boolean identical = a != refIdx && hapLens[a] > 0
                            && (diffLo[a] > diffHi[a] + 1 ? false
                                : re < Math.min(diffLo[a], diffHi[a]) - SKIP_MARGIN || rs > Math.max(diffLo[a], diffHi[a]) + SKIP_MARGIN);
                    if (identical) {
                        same = true;
                        continue;
                    }
                    subIdx[n] = a;
                    subStarts[n] = off;
                    subLens[n] = hapLens[a];
                    subD0[n] = d0[a];
                    System.arraycopy(haps, hapStarts[a], subHaps, off, hapLens[a]);
                    off += hapLens[a];
                    n++;
                }
                if (same) {
                    sums(readBases, pm, px, trans, java.util.Arrays.copyOf(subHaps, off), java.util.Arrays.copyOf(subStarts, n),
                            java.util.Arrays.copyOf(subLens, n), java.util.Arrays.copyOf(subD0, n), subSums);
                    double refSum = 0;
                    for (int k = 0; k < n; k++) {
                        sums[subIdx[k]] = subSums[k];
                        if (subIdx[k] == refIdx) {
                            refSum = subSums[k];
                        }
                    }
                    final boolean[] scored = new boolean[alleleCount];
                    for (int k = 0; k < n; k++) {
                        scored[subIdx[k]] = true;
                    }
                    for (int a = 0; a < alleleCount; a++) {
                        if (!scored[a]) {
                            sums[a] = refSum * ((double) hapLens[refIdx] / hapLens[a]);  // ratio first: sums are near 2^1020
                        }
                    }
                    pairsScored.addAndGet(n);
                    pairsSkipped.addAndGet(alleleCount - n);
                }
            }
            if (!same) {
                sums(readBases, pm, px, trans, haps, hapStarts, hapLens, d0, sums);
                if (skip) {
                    pairsScored.addAndGet(alleleCount);
                }
            }

            for (int a = 0; a < alleleCount; a++) {
                final double lk = Math.log10(sums[a]) - INITIAL_CONDITION_LOG10;
                checkResult(lk, hapBases[a], readBases);
                logLikelihoods.set(a, readIndex, lk);
                mLogLikelihoodArray[idx++] = lk;
                writeToResultsFileIfApplicable(readBases, readQuals, insQuals, delQuals, gcps, hapBases[a], lk);
            }
            readIndex++;
        }
        dump(logLikelihoods, alleles);
        if (doProfiling) {
            threadLocalPairHMMComputeTimeDiff = System.nanoTime() - startTime;
            pairHMMComputeTime += threadLocalPairHMMComputeTimeDiff;
        }
    }

    /** PairHMM.computeReadLikelihoodGivenHaplotypeLog10's read checks. */
    private void checkRead(final byte[] readBases, final byte[] readQuals, final byte[] insertionGOP,
                           final byte[] deletionGOP, final byte[] overallGCP) {
        Utils.nonNull(readBases);
        Utils.validateArg(readBases.length <= maxReadLength,
                () -> "readBases is too long, got " + readBases.length + " but max is " + maxReadLength);
        Utils.validateArg(readQuals.length == readBases.length,
                () -> "Read bases and read quals aren't the same size: " + readBases.length + " vs " + readQuals.length);
        Utils.validateArg(insertionGOP.length == readBases.length,
                () -> "Read bases and read insertion quals aren't the same size: " + readBases.length + " vs " + insertionGOP.length);
        Utils.validateArg(deletionGOP.length == readBases.length,
                () -> "Read bases and read deletion quals aren't the same size: " + readBases.length + " vs " + deletionGOP.length);
        Utils.validateArg(overallGCP.length == readBases.length,
                () -> "Read bases and overall GCP aren't the same size: " + readBases.length + " vs " + overallGCP.length);
    }

    /** PairHMM.computeReadLikelihoodGivenHaplotypeLog10's result checks. */
    private static void checkResult(final double result, final byte[] haplotypeBases, final byte[] readBases) {
        Utils.validate(result <= 0.0, () -> "PairHMM Log Probability cannot be greater than 0: "
                + String.format("haplotype: %s, read: %s, result: %f, PairHMM: %s",
                        new String(haplotypeBases), new String(readBases), result, "LoglessPairHMM"));
        Utils.validate(MathUtils.isValidLog10Probability(result), () -> "Invalid Log Probability: " + result);
    }

    /** The log10 likelihoods of one read against several haplotypes, without result checks (for tests). */
    static double[] log10(final byte[] readBases, final byte[] readQuals, final byte[] insQuals,
                          final byte[] delQuals, final byte[] gcps, final List<byte[]> haplotypes,
                          final boolean tristate) {
        final int R = readBases.length;
        final double[] trans = new double[6 * R];
        final double[] pm = new double[R];
        final double[] px = new double[R];
        final double[] row = new double[6];
        for (int i = 0; i < R; i++) {
            PairHMMModel.qualToTransProbs(row, insQuals[i], delQuals[i], gcps[i]);
            System.arraycopy(row, 0, trans, 6 * i, 6);
            pm[i] = QualityUtils.qualToProb(readQuals[i]);
            px[i] = QualityUtils.qualToErrorProb(readQuals[i]) / (tristate ? 3.0 : 1.0);
        }
        final int n = haplotypes.size();
        final int[] starts = new int[n];
        final int[] lens = new int[n];
        final double[] d0 = new double[n];
        int total = 0;
        for (int a = 0; a < n; a++) {
            starts[a] = total;
            lens[a] = haplotypes.get(a).length;
            d0[a] = INITIAL_CONDITION / lens[a];
            total += lens[a];
        }
        final byte[] haps = new byte[total];
        for (int a = 0; a < n; a++) {
            System.arraycopy(haplotypes.get(a), 0, haps, starts[a], lens[a]);
        }
        final double[] sums = new double[n];
        sums(readBases, pm, px, trans, haps, starts, lens, d0, sums);
        final double[] out = new double[n];
        for (int a = 0; a < n; a++) {
            out[a] = Math.log10(sums[a]) - INITIAL_CONDITION_LOG10;
        }
        // Also check the scalar loop (the build used where NEON is absent).
        for (int a = 0; a < n; a++) {
            final double s = scalarSum(readBases, pm, px, trans, haplotypes.get(a), d0[a]);
            if (Double.doubleToLongBits(s) != Double.doubleToLongBits(sums[a])) {
                throw new AssertionError("scalar and vector sums differ for haplotype " + a + ": " + s + " vs " + sums[a]);
            }
        }
        return out;
    }
}
