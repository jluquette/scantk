package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.atomic.AtomicLong;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import io.github.jluquette.scantk.hc.RustReads;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadCoordinateComparator;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

/**
 * SCANTK: ReferenceConfidenceModel.calculateRefConfidence's reference records from Rust's reference model
 * (rust/hc/src/refconf.rs ref_confidence, the code the lean inactive path uses), for the reads GATK's own
 * pileups would use (readLikelihoods' reads: realigned genotyping reads in an active region's variant
 * window, finalized region reads elsewhere), in GATK's order (ReadCoordinateComparator).
 * -Dscantk.rustRefConf=use|check (check: GATK's records are built too and every reference record is compared).
 */
public final class ScantkRefConf {
    public static final int CHECK = 1, USE = 2;
    public static final int MODE;
    public static final AtomicLong CALLS = new AtomicLong(), RECORDS = new AtomicLong(), CHECKED = new AtomicLong(),
            NANOS = new AtomicLong();
    static {
        final String m = System.getProperty("scantk.rustRefConf", "");
        MODE = m.equals("use") ? USE : m.equals("check") ? CHECK : 0;
        if (MODE != 0) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_REFCONF mode="
                    + m + " calls=" + CALLS + " records=" + RECORDS + " checked=" + CHECKED + " rust_s="
                    + String.format("%.2f", NANOS.get() / 1e9))));
        }
    }

    /** Rust's numbers for one call: 7 ints per span position (AD ref, AD non-ref, DP, GQ, PL x3). */
    public static final class Rust {
        final int[] o;
        Rust(final int[] o) { this.o = o; }
    }

    private ScantkRefConf() { }

    public static Rust compute(final RustReads rr, final SAMFileHeader header, final AssemblyRegion region,
                               final byte[] ref, final AlleleLikelihoods<GATKRead, Haplotype> likelihoods) {
        final long t0 = System.nanoTime();
        final List<GATKRead> reads = new ArrayList<>(likelihoods.sampleEvidence(0));
        reads.sort(new ReadCoordinateComparator(header));
        final int n = reads.size();
        final int[] ints = new int[6 * n];
        int ncig = 0, nb = 0;
        for (final GATKRead r : reads) {
            ncig += r.numCigarElements();
            nb += r.getLength();
        }
        final int[] cig = new int[ncig];
        final byte[] bases = new byte[nb];
        final byte[] quals = new byte[nb];
        int ci = 0, bi = 0;
        for (int i = 0; i < n; i++) {
            final GATKRead r = reads.get(i);
            final boolean unmapped = r.isUnmapped();
            final boolean paired = r.isPaired();
            final boolean mateUnmapped = paired && r.mateIsUnmapped();
            int flag = 0;
            if (paired) flag |= 0x1;
            if (unmapped) flag |= 0x4;
            if (mateUnmapped) flag |= 0x8;
            if (r.isReverseStrand()) flag |= 0x10;
            if (paired && !mateUnmapped && r.mateIsReverseStrand()) flag |= 0x20;
            final List<CigarElement> ce = r.getCigarElements();
            final int j = 6 * i;
            ints[j] = unmapped ? 0 : r.getStart();
            ints[j + 1] = flag;
            ints[j + 2] = r.getMappingQuality();
            ints[j + 3] = paired && !mateUnmapped ? r.getMateStart() : 0;
            ints[j + 4] = r.getFragmentLength();
            ints[j + 5] = ce.size();
            for (final CigarElement e : ce) {
                cig[ci++] = (e.getLength() << 4) | CigarOperator.enumToBinary(e.getOperator());
            }
            final byte[] b = r.getBasesNoCopy();
            final byte[] q = r.getBaseQualitiesNoCopy();
            System.arraycopy(b, 0, bases, bi, b.length);
            if (q.length == b.length) {
                System.arraycopy(q, 0, quals, bi, q.length);
            } else if (q.length != 0) {
                throw new IllegalStateException("scantk.rustRefConf: " + r.getName() + " has " + b.length + " bases, " + q.length + " quals");
            }
            bi += b.length;
        }
        final SimpleInterval span = region.getSpan();
        final int[] out = rr.refConfGiven(ints, cig, bases, quals, span.getStart(), span.getEnd(),
                region.getPaddedSpan().getStart(), ref);
        CALLS.incrementAndGet();
        NANOS.addAndGet(System.nanoTime() - t0);
        return new Rust(out);
    }

    /** calculateRefConfidence's result list from Rust's numbers (as makeReferenceConfidenceVariantContext builds records). */
    public static List<VariantContext> records(final Rust rust, final AssemblyRegion region, final byte[] ref,
                                               final String sample, final List<VariantContext> calls) {
        final SimpleInterval span = region.getSpan();
        final int n = span.size();
        final int global = span.getStart() - region.getPaddedSpan().getStart();
        final List<VariantContext> out = new ArrayList<>(n);
        final String contig = span.getContig();
        final int[] o = rust.o;
        for (int i = 0; i < n; i++) {
            final int pos = span.getStart() + i;
            final VariantContext site = calls.isEmpty() ? null
                    : GATKVariantContextUtils.getOverlappingVariantContext(new SimpleInterval(contig, pos, pos), calls);
            if (site != null && site.getStart() == pos) {
                out.add(site);
                continue;
            }
            final Allele refAllele = Allele.create(ref[i + global], true);
            final VariantContextBuilder vcb = new VariantContextBuilder("HC", contig, pos, pos,
                    Arrays.asList(refAllele, Allele.NON_REF_ALLELE));
            final GenotypeBuilder gb = new GenotypeBuilder(sample, GATKVariantContextUtils.homozygousAlleleList(refAllele, 2));
            final int j = 7 * i;
            gb.AD(new int[] {o[j], o[j + 1]});
            gb.DP(o[j + 2]);
            gb.PL(new int[] {o[j + 4], o[j + 5], o[j + 6]});
            gb.GQ(o[j + 3]);
            out.add(vcb.genotypes(gb.make()).make());
        }
        RECORDS.addAndGet(n);
        return out;
    }

    /** Check mode: GATK's records against Rust's numbers (reference records only; calls are GATK's either way). */
    public static void check(final Rust rust, final AssemblyRegion region, final List<VariantContext> results,
                             final List<VariantContext> calls) {
        final SimpleInterval span = region.getSpan();
        final int n = span.size();
        if (results.size() != n) {
            throw new IllegalStateException("scantk.rustRefConf check: " + span + " has " + results.size() + " records, not " + n);
        }
        final int[] o = rust.o;
        for (int i = 0; i < n; i++) {
            final VariantContext vc = results.get(i);
            if (calls.contains(vc)) {
                continue;
            }
            final Genotype g = vc.getGenotype(0);
            final int[] ad = g.getAD();
            final int[] pl = g.getPL();
            final int j = 7 * i;
            final boolean ok = vc.getStart() == span.getStart() + i && ad != null && pl != null && pl.length == 3
                    && ad[0] == o[j] && ad[1] == o[j + 1] && g.getDP() == o[j + 2] && g.getGQ() == o[j + 3]
                    && pl[0] == o[j + 4] && pl[1] == o[j + 5] && pl[2] == o[j + 6];
            if (!ok) {
                throw new IllegalStateException("scantk.rustRefConf mismatch at " + vc.getContig() + ":" + vc.getStart()
                        + " (span " + span + ", padded " + region.getPaddedSpan() + "): GATK AD " + Arrays.toString(ad)
                        + " DP " + g.getDP() + " GQ " + g.getGQ() + " PL " + Arrays.toString(pl) + "; Rust AD [" + o[j]
                        + ", " + o[j + 1] + "] DP " + o[j + 2] + " GQ " + o[j + 3] + " PL [" + o[j + 4] + ", " + o[j + 5]
                        + ", " + o[j + 6] + "]");
            }
            CHECKED.incrementAndGet();
        }
        RECORDS.addAndGet(n);
    }
}
