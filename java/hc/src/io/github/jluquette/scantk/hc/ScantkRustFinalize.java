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
    static final AtomicLong TRIMS = new AtomicLong();
    static final AtomicLong TRIM_READS = new AtomicLong();
    static final AtomicLong TRIM_FALLBACK = new AtomicLong();
    static final AtomicLong TRIM_BAD = new AtomicLong();
    /** Trim (-Dscantk.rustTrim=check|use, with rustFinalize=use): 0 off, 1 check, 2 use. */
    public static final int TRIM;
    /** 0 off, 1 check, 2 use. */
    public static final int MODE;
    static {
        final String m = System.getProperty("scantk.rustFinalize", "");
        MODE = m.equals("use") ? 2 : m.equals("check") ? 1 : 0;
        final String t = System.getProperty("scantk.rustTrim", "");
        TRIM = MODE != 2 ? 0 : t.equals("use") ? 2 : t.equals("check") ? 1 : 0;
        if (MODE != 0) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println(
                    "SCANTK_RUST_FINALIZE mode=" + (MODE == 2 ? "use" : "check") + " regions=" + REGIONS.get()
                    + " reads=" + READS.get() + " javaFallback=" + FALLBACK.get() + " mismatchRegions=" + BAD.get()
                    + (TRIM == 0 ? "" : " trim=" + (TRIM == 2 ? "use" : "check") + " trims=" + TRIMS.get()
                    + " trimReads=" + TRIM_READS.get() + " trimFallback=" + TRIM_FALLBACK.get()
                    + " trimMismatch=" + TRIM_BAD.get()))));
        }
    }

    private ScantkRustFinalize() {
    }

    /** The lean region this thread finalized in Rust last (stage 4 uses Rust's own copy of its reads). */
    public static final class Lean {
        public final AssemblyRegion region;
        public final RustReads rr;
        public final long token;
        Lean(final AssemblyRegion region, final RustReads rr, final long token) {
            this.region = region;
            this.rr = rr;
            this.token = token;
        }
    }
    public static final ThreadLocal<Lean> LEAN = new ThreadLocal<>();

    /** Before the engine call on an active lean region: fin is Rust's finalized reads (null: none). */
    static void apply(final AssemblyRegion region, final RustReads.Final f, final RustReads rr,
                      final HaplotypeCallerArgumentCollection a, final SAMFileHeader header) {
        final List<GATKRead> fin = f == null ? null : f.reads;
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
        LEAN.set(new Lean(region, rr, f.token));
        if (TRIM != 0) {
            final long token = f.token;
            region.scantkTrimmer = (orig, padded, gatk) -> {
                // Rust trims the reads it finalized: only while the region still holds exactly those
                final List<GATKRead> now = orig.getReads();
                boolean same = now.size() == fin.size();
                for (int i = 0; same && i < now.size(); i++) {
                    same = now.get(i) == fin.get(i);
                }
                final List<GATKRead> rust = same ? rr.leanTrim(token, fin, padded.getStart(), padded.getEnd()) : null;
                if (rust == null) {
                    TRIM_FALLBACK.incrementAndGet();
                    return gatk.get();
                }
                TRIMS.incrementAndGet();
                TRIM_READS.addAndGet(rust.size());
                if (TRIM == 1) {
                    final List<GATKRead> g = gatk.get();
                    if (!same(g, rust, header) && TRIM_BAD.incrementAndGet() <= 10) {
                        System.err.println("SCANTK_RUST_TRIM mismatch " + padded + " gatk=" + g.size() + " rust=" + rust.size());
                    }
                    return g;
                }
                return rust;
            };
        }
    }

    private static boolean same(final List<GATKRead> gatk, final List<GATKRead> rust, final SAMFileHeader header) {
        if (gatk.size() != rust.size()) {
            return false;
        }
        for (int i = 0; i < gatk.size(); i++) {
            if (!key(gatk.get(i).convertToSAMRecord(header)).equals(key(rust.get(i).convertToSAMRecord(header)))) {
                System.err.println("SCANTK_RUST_TRIM read " + i + "\n  gatk " + key(gatk.get(i).convertToSAMRecord(header))
                        + "\n  rust " + key(rust.get(i).convertToSAMRecord(header)));
                return false;
            }
        }
        return true;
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
