package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.atomic.AtomicLong;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.util.Locatable;
import io.github.jluquette.scantk.hc.RustReads;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;

/**
 * SCANTK (stage 3, piece C): realignReadsToTheirBestHaplotype's per-read work
 * (AlignmentUtils.createReadAlignedToRef) in Rust (rust/hc/src/realign.rs). Java keeps the choice of
 * best haplotype, the read copy and the HC tag; Rust gives each read's new start and CIGAR, or says to
 * keep the original (Smith-Waterman failure) or to run GATK's code for that read (unusual clips, and
 * every case where GATK would throw). -Dscantk.rustRealign=use|check (check: GATK's result is computed
 * for every read too, compared, and used).
 */
public final class ScantkRustRealign {
    public static final int CHECK = 1, USE = 2;
    public static final int MODE;
    public static final AtomicLong CALLS = new AtomicLong(), READS = new AtomicLong(), GATK = new AtomicLong(),
            ORIGINAL = new AtomicLong(), MISMATCH = new AtomicLong(), NANOS = new AtomicLong();
    static {
        final String m = System.getProperty("scantk.rustRealign", "");
        MODE = m.equals("use") ? USE : m.equals("check") ? CHECK : 0;
        if (MODE != 0) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_REALIGN mode=" + m
                    + " calls=" + CALLS + " reads=" + READS + " gatk=" + GATK + " original=" + ORIGINAL
                    + " mismatch=" + MISMATCH + " java_s=" + String.format("%.2f", NANOS.get() / 1e9))));
        }
    }

    private static final int REALIGNED = 0, KEEP = 1, USE_GATK = 2;

    private ScantkRustRealign() { }

    private static void cigar(final Cigar c, final List<Integer> out) {
        out.add(c.numCigarElements());
        for (final CigarElement e : c.getCigarElements()) {
            out.add((e.getLength() << 4) | CigarOperator.enumToBinary(e.getOperator()));
        }
    }

    /** As GATK's loop: original read -> realigned read (or the original itself). */
    static Map<GATKRead, GATKRead> realign(final AlleleLikelihoods<GATKRead, Haplotype> likelihoods,
                                           final Collection<AlleleLikelihoods<GATKRead, Haplotype>.BestAllele> best,
                                           final Haplotype refHaplotype, final Locatable paddedReferenceLoc,
                                           final SmithWatermanAligner aligner, final SWParameters sw) {
        final long t0 = System.nanoTime();
        final int referenceStart = paddedReferenceLoc.getStart();
        final List<Haplotype> haps = likelihoods.alleles();
        final Map<Haplotype, Integer> hapIndex = new IdentityHashMap<>();
        final List<Integer> ints = new ArrayList<>();
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        final byte[] refBases = refHaplotype.getBases();
        ints.add(haps.size());
        ints.add(best.size());
        ints.add(referenceStart);
        ints.add(sw.getMatchValue());
        ints.add(sw.getMismatchPenalty());
        ints.add(sw.getGapOpenPenalty());
        ints.add(sw.getGapExtendPenalty());
        ints.add(refBases.length);
        bytes.writeBytes(refBases);
        for (int h = 0; h < haps.size(); h++) {
            final Haplotype hap = haps.get(h);
            hapIndex.put(hap, h);
            final byte[] b = hap.getBases();
            ints.add(b.length);
            ints.add(hap.getAlignmentStartHapwrtRef());
            if (hap.getCigar() == null) {
                ints.add(0);   // Rust answers "use GATK", which throws as GATK does
            } else {
                cigar(hap.getCigar(), ints);
            }
            bytes.writeBytes(b);
        }
        final List<AlleleLikelihoods<GATKRead, Haplotype>.BestAllele> list = new ArrayList<>(best);
        for (final AlleleLikelihoods<GATKRead, Haplotype>.BestAllele ba : list) {
            final byte[] b = ba.evidence.getBases();
            ints.add(hapIndex.get(ba.allele));
            ints.add(b.length);
            cigar(ba.evidence.getCigar(), ints);
            bytes.writeBytes(b);
        }
        final int[] iv = new int[ints.size()];
        for (int i = 0; i < iv.length; i++) {
            iv[i] = ints.get(i);
        }
        final int[] out = RustReads.realign(iv, bytes.toByteArray());
        final Map<GATKRead, GATKRead> result = new HashMap<>(list.size());
        final int[] hapHash = new int[haps.size()];
        final boolean[] hashed = new boolean[haps.size()];
        int o = 0;
        long gatk = 0, kept = 0, mismatch = 0;
        for (final AlleleLikelihoods<GATKRead, Haplotype>.BestAllele ba : list) {
            final GATKRead read = ba.evidence;
            final Haplotype hap = ba.allele;
            final int status = out[o++];
            GATKRead mine = null;
            if (status == REALIGNED) {
                final int start = out[o++];
                final int nc = out[o++];
                final List<CigarElement> el = new ArrayList<>(nc);
                for (int i = 0; i < nc; i++, o++) {
                    el.add(new CigarElement(out[o] >>> 4, CigarOperator.binaryToEnum(out[o] & 0xf)));
                }
                mine = read.copy();
                if (ba.isInformative()) {
                    final int h = hapIndex.get(hap);
                    if (!hashed[h]) {
                        hapHash[h] = hap.hashCode();
                        hashed[h] = true;
                    }
                    mine.setAttribute(AlignmentUtils.HAPLOTYPE_TAG, hapHash[h]);
                }
                mine.setPosition(mine.getContig(), start);
                mine.setCigar(new Cigar(el));
            } else if (status == KEEP) {
                mine = read;
                kept++;
            } else {
                gatk++;
            }
            GATKRead use = mine;
            if (mine == null || MODE == CHECK) {
                final GATKRead g = AlignmentUtils.createReadAlignedToRef(read, hap, refHaplotype, referenceStart, ba.isInformative(), aligner, sw);
                if (mine != null && !same(mine, g, read)) {
                    mismatch++;
                    if (MISMATCH.get() + mismatch <= 10) {
                        System.err.println("scantk.rustRealign mismatch: " + read.getName() + " " + read.getContig() + ":" + read.getStart()
                                + " " + read.getCigar() + " -> GATK " + (g == read ? "original" : g.getStart() + " " + g.getCigar())
                                + ", Rust " + (mine == read ? "original" : mine.getStart() + " " + mine.getCigar()));
                    }
                }
                use = g;
            }
            result.put(read, use);
        }
        CALLS.incrementAndGet();
        READS.addAndGet(list.size());
        GATK.addAndGet(gatk);
        ORIGINAL.addAndGet(kept);
        MISMATCH.addAndGet(mismatch);
        NANOS.addAndGet(System.nanoTime() - t0);
        return result;
    }

    private static boolean same(final GATKRead a, final GATKRead b, final GATKRead orig) {
        if ((a == orig) != (b == orig)) {
            return false;
        }
        return a == orig || (a.getStart() == b.getStart() && a.getCigar().equals(b.getCigar())
                && java.util.Objects.equals(a.getAttributeAsInteger(AlignmentUtils.HAPLOTYPE_TAG),
                        b.getAttributeAsInteger(AlignmentUtils.HAPLOTYPE_TAG)));
    }
}
