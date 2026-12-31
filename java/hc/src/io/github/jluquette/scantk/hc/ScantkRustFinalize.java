package io.github.jluquette.scantk.hc;

import java.util.Arrays;
import java.util.List;
import java.util.TreeMap;
import java.util.concurrent.atomic.AtomicLong;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

/**
 * Stage 3 piece B (docs/notes/rust-hc.md): an active region's finalizeRegion (AssemblyBasedCallerUtils) in
 * Rust, in lean mode. -Dscantk.rustFinalize=check runs GATK's and compares every read; =use hands the engine
 * Rust's reads with the region marked finalized, so GATK's finalizeRegion returns at once. Rust skips the
 * hard-clipped pileup reads GATK also makes (used only by pileup detection, which is off).
 */
public final class ScantkRustFinalize {
    static final AtomicLong REGIONS = new AtomicLong();
    static final AtomicLong READS = new AtomicLong();
    static final AtomicLong FALLBACK = new AtomicLong();
    static final AtomicLong BAD = new AtomicLong();
    /** 0 off, 1 check, 2 use. */
    public static final int MODE;
    static {
        final String m = System.getProperty("scantk.rustFinalize", "");
        MODE = m.equals("use") ? 2 : m.equals("check") ? 1 : 0;
        if (MODE != 0) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println(
                    "SCANTK_RUST_FINALIZE mode=" + (MODE == 2 ? "use" : "check") + " regions=" + REGIONS.get()
                    + " reads=" + READS.get() + " javaFallback=" + FALLBACK.get() + " mismatchRegions=" + BAD.get())));
        }
    }

    private ScantkRustFinalize() {
    }

    /** Before the engine call on an active lean region: fin is Rust's finalized reads (null: none). */
    static void apply(final AssemblyRegion region, final List<GATKRead> fin, final HaplotypeCallerArgumentCollection a,
                      final SAMFileHeader header) {
        if (fin == null || (fin.isEmpty() && region.size() > 0)) {
            // (an empty finalized region would change callRegion's region.size() == 0 test)
            FALLBACK.incrementAndGet();
            return;
        }
        REGIONS.incrementAndGet();
        READS.addAndGet(fin.size());
        if (MODE == 1) {
            final AssemblyRegion copy = new AssemblyRegion(region.getSpan(), region.getPaddedSpan(), true, header);
            for (final GATKRead r : region.getReads()) {
                copy.add(r.copy());
            }
            AssemblyBasedCallerUtils.finalizeRegion(copy, a.assemblerArgs.errorCorrectReads, a.dontUseSoftClippedBases,
                    (byte) (a.minBaseQualityScore - 1), header,
                    new IndexedSampleList(ReadUtils.getSamplesFromHeader(header)),
                    !a.doNotCorrectOverlappingBaseQualities, a.softClipLowQualityEnds, a.overrideSoftclipFragmentCheck,
                    false);
            compare(region, copy.getReads(), fin, header);
            return;
        }
        region.clearReads();
        region.addAll(fin);
        region.setFinalized(true);
    }

    private static void compare(final AssemblyRegion region, final List<GATKRead> gatk, final List<GATKRead> rust,
                                final SAMFileHeader header) {
        String why = null;
        if (gatk.size() != rust.size()) {
            why = "count gatk=" + gatk.size() + " rust=" + rust.size();
        } else {
            for (int i = 0; i < gatk.size() && why == null; i++) {
                final String g = key(gatk.get(i).convertToSAMRecord(header));
                final String r = key(rust.get(i).convertToSAMRecord(header));
                if (!g.equals(r)) {
                    why = "read " + i + "\n  gatk " + g + "\n  rust " + r;
                }
            }
        }
        if (why != null && BAD.incrementAndGet() <= 10) {
            System.err.println("SCANTK_RUST_FINALIZE mismatch " + region.getPaddedSpan() + ": " + why);
        }
    }

    private static String key(final SAMRecord r) {
        final TreeMap<String, String> att = new TreeMap<>();
        for (final SAMRecord.SAMTagAndValue t : r.getAttributes()) {
            final Object v = t.value;
            att.put(t.tag, v instanceof byte[] ? Arrays.toString((byte[]) v) : v instanceof short[] ? Arrays.toString((short[]) v)
                    : v instanceof int[] ? Arrays.toString((int[]) v) : v instanceof float[] ? Arrays.toString((float[]) v)
                    : String.valueOf(v));
        }
        return r.getReadName() + " " + r.getFlags() + " " + r.getReferenceIndex() + ":" + r.getAlignmentStart() + " "
                + r.getCigarString() + " mq=" + r.getMappingQuality() + " mate=" + r.getMateReferenceIndex() + ":"
                + r.getMateAlignmentStart() + " isize=" + r.getInferredInsertSize() + " " + r.getReadString() + " "
                + Arrays.toString(r.getBaseQualities()) + " " + att;
    }
}
