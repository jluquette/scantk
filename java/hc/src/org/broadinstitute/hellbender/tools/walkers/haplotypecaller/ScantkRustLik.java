package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.util.Arrays;
import java.util.List;
import java.util.concurrent.atomic.AtomicLong;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import io.github.jluquette.scantk.hc.RustReads;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

/**
 * SCANTK (stage 3, piece A): one sample's read likelihoods from Rust (rust/hc/src/lik.rs): GATK's
 * modifyReadQualities and VectorLoglessPairHMM's GKL kernels (when GATK would hard-clip soft-clipped bases
 * first, a region with any goes to GATK). -Dscantk.rustLik=use|check (check: GATK's
 * likelihoods and HMM qualities are computed too and must be equal bit for bit).
 */
public final class ScantkRustLik {
    public static final int CHECK = 1, USE = 2;
    public static final int MODE;
    public static final AtomicLong CALLS = new AtomicLong(), CELLS = new AtomicLong(), SKIPPED = new AtomicLong(),
            CHECKED = new AtomicLong(), NANOS = new AtomicLong();
    static {
        final String m = System.getProperty("scantk.rustLik", "");
        MODE = m.equals("use") ? USE : m.equals("check") ? CHECK : 0;
        if (MODE != 0) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_LIK mode=" + m
                    + " calls=" + CALLS + " skipped=" + SKIPPED + " cells=" + CELLS + " checked=" + CHECKED
                    + " rust_s=" + String.format("%.2f", NANOS.get() / 1e9))));
        }
    }

    private static volatile int kernel;   // 0: not initialized; < 0: unusable

    private ScantkRustLik() { }

    /** Once per process (every engine has the same settings). */
    static boolean init(final byte[] pcrCache, final byte baseQualThreshold, final byte gcp, final boolean disableCapToMapq) {
        int k = kernel;
        if (k == 0) {
            synchronized (ScantkRustLik.class) {
                if (kernel == 0) {
                    kernel = RustReads.likInit(new int[] {baseQualThreshold, gcp, disableCapToMapq ? 0 : 1, pcrCache != null ? 1 : 0},
                            pcrCache != null ? pcrCache : new byte[0]);
                    if (kernel < 0) {
                        System.err.println("scantk.rustLik: no usable PairHMM kernel; GATK's likelihoods are used");
                    }
                }
                k = kernel;
            }
        }
        return k > 0;
    }

    /** Rust's likelihoods (haplotype-major) and HMM qualities for one sample matrix. */
    static final class Result {
        final double[] lik;
        final byte[] quals;
        final int[] off;
        final int nr, nh;

        Result(final double[] lik, final byte[] quals, final int[] off, final int nr, final int nh) {
            this.lik = lik;
            this.quals = quals;
            this.off = off;
            this.nr = nr;
            this.nh = nh;
        }

        /** As computeReadLikelihoods leaves things: the matrix filled, each read's HMM qualities attached. */
        void apply(final LikelihoodMatrix<GATKRead, Haplotype> m) {
            final List<GATKRead> reads = m.evidence();
            for (int r = 0; r < nr; r++) {
                reads.get(r).setTransientAttribute(PairHMMLikelihoodCalculationEngine.HMM_BASE_QUALITIES_TAG,
                        Arrays.copyOfRange(quals, off[r], off[r + 1]));
            }
            for (int h = 0; h < nh; h++) {
                for (int r = 0; r < nr; r++) {
                    m.set(h, r, lik[h * nr + r]);
                }
            }
        }

        /** Check mode, after GATK filled m. */
        void check(final LikelihoodMatrix<GATKRead, Haplotype> m) {
            final List<GATKRead> reads = m.evidence();
            for (int r = 0; r < nr; r++) {
                final byte[] q = reads.get(r).getTransientAttribute(PairHMMLikelihoodCalculationEngine.HMM_BASE_QUALITIES_TAG) instanceof byte[]
                        ? (byte[]) reads.get(r).getTransientAttribute(PairHMMLikelihoodCalculationEngine.HMM_BASE_QUALITIES_TAG) : null;
                if (q == null || !Arrays.equals(q, 0, q.length, quals, off[r], off[r + 1])) {
                    throw new IllegalStateException("scantk.rustLik: HMM qualities differ for " + reads.get(r).getName());
                }
                for (int h = 0; h < nh; h++) {
                    final double g = m.get(h, r), x = lik[h * nr + r];
                    if (Double.doubleToRawLongBits(g) != Double.doubleToRawLongBits(x)) {
                        throw new IllegalStateException("scantk.rustLik: likelihood differs for read " + reads.get(r).getName()
                                + " haplotype " + h + ": GATK " + g + " Rust " + x);
                    }
                }
            }
            CHECKED.addAndGet((long) nr * nh);
        }
    }

    /**
     * Rust's result for m's reads and haplotypes. clipsSoft: GATK would hard-clip soft-clipped bases first
     * (null then if a read has any: GATK's path).
     */
    static Result compute(final LikelihoodMatrix<GATKRead, Haplotype> m, final boolean clipsSoft) {
        final long t0 = System.nanoTime();
        final List<GATKRead> reads = m.evidence();
        final int nr = reads.size();
        final List<Haplotype> haps = m.alleles();
        final int nh = haps.size();
        final int[] ints = new int[4 * nr];
        final int[] off = new int[nr + 1];
        int nb = 0, nbi = 0, nbd = 0;
        final byte[][] bis = new byte[nr][], bds = new byte[nr][];
        for (int r = 0; r < nr; r++) {
            final GATKRead read = reads.get(r);
            for (final CigarElement e : clipsSoft ? read.getCigarElements() : java.util.Collections.<CigarElement>emptyList()) {
                if (e.getOperator() == CigarOperator.S) {
                    SKIPPED.incrementAndGet();
                    return null;
                }
            }
            final int n = read.getLength();
            if (read.getBaseQualityCount() != n) {
                SKIPPED.incrementAndGet();
                return null;
            }
            bis[r] = ReadUtils.getExistingBaseInsertionQualities(read);
            bds[r] = ReadUtils.getExistingBaseDeletionQualities(read);
            if ((bis[r] != null && bis[r].length != n) || (bds[r] != null && bds[r].length != n)) {
                SKIPPED.incrementAndGet();
                return null;
            }
            ints[4 * r] = n;
            ints[4 * r + 1] = read.getMappingQuality();
            ints[4 * r + 2] = bis[r] != null ? 1 : 0;
            ints[4 * r + 3] = bds[r] != null ? 1 : 0;
            off[r] = nb;
            nb += n;
            nbi += bis[r] != null ? n : 0;
            nbd += bds[r] != null ? n : 0;
        }
        off[nr] = nb;
        final byte[] bases = new byte[nb], quals = new byte[nb], bi = new byte[nbi], bd = new byte[nbd];
        int bo = 0, io = 0, dO = 0;
        for (int r = 0; r < nr; r++) {
            final GATKRead read = reads.get(r);
            final byte[] b = read.getBasesNoCopy(), q = read.getBaseQualitiesNoCopy();
            System.arraycopy(b, 0, bases, bo, b.length);
            System.arraycopy(q, 0, quals, bo, q.length);
            bo += b.length;
            if (bis[r] != null) {
                System.arraycopy(bis[r], 0, bi, io, bis[r].length);
                io += bis[r].length;
            }
            if (bds[r] != null) {
                System.arraycopy(bds[r], 0, bd, dO, bds[r].length);
                dO += bds[r].length;
            }
        }
        final int[] hlens = new int[nh];
        int nhb = 0;
        for (int h = 0; h < nh; h++) {
            hlens[h] = haps.get(h).getBases().length;
            nhb += hlens[h];
        }
        final byte[] hb = new byte[nhb];
        int ho = 0;
        for (int h = 0; h < nh; h++) {
            final byte[] x = haps.get(h).getBases();
            System.arraycopy(x, 0, hb, ho, x.length);
            ho += x.length;
        }
        final double[] out = new double[nr * nh];
        final byte[] qout = new byte[nb];
        RustReads.lik(ints, bases, quals, bi, bd, hlens, hb, out, qout);
        CALLS.incrementAndGet();
        CELLS.addAndGet((long) nr * nh);
        NANOS.addAndGet(System.nanoTime() - t0);
        return new Result(out, qout, off, nr, nh);
    }
}
