package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.atomic.AtomicLong;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.util.Locatable;
import io.github.jluquette.scantk.hc.RustReads;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;

/**
 * SCANTK stage 4 (docs/notes/rust-hc.md, "Stage 4 plan"): checks of rust/hc/src/geno.rs against GATK in
 * the running JVM. -Dscantk.rustEvents=check: after EventMap.buildEventMapsForHaplotypes, every
 * haplotype's event map (start, ref, alt in start order) must equal Rust's. -Dscantk.rustTrim4b=check (stage 4b):
 * callRegion's variation events (haplotypes' events plus the given alleles) and AssemblyRegionTrimmer's variant
 * and padded spans must equal Rust's, computed from the untrimmed haplotypes.
 */
public final class ScantkRustGeno {
    public static final boolean EVENTS_CHECK = "check".equals(System.getProperty("scantk.rustEvents", ""));
    public static final AtomicLong CALLS = new AtomicLong(), HAPS = new AtomicLong(), EVENTS = new AtomicLong(),
            MISMATCH = new AtomicLong();
    public static final boolean TRIM_CHECK = "check".equals(System.getProperty("scantk.rustTrim4b", ""));
    public static final AtomicLong TRIM_CALLS = new AtomicLong(), TRIM_EVENTS = new AtomicLong(),
            TRIM_GIVEN = new AtomicLong(), TRIM_NOVAR = new AtomicLong(), TRIM_STR = new AtomicLong(),
            TRIM_MISMATCH = new AtomicLong();
    static {
        if (TRIM_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_TRIM4B mode=check calls="
                    + TRIM_CALLS + " events=" + TRIM_EVENTS + " given=" + TRIM_GIVEN + " no_variation=" + TRIM_NOVAR
                    + " padded_beyond_indel=" + TRIM_STR + " mismatch=" + TRIM_MISMATCH)));
        }
        if (EVENTS_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_EVENTS mode=check calls="
                    + CALLS + " haplotypes=" + HAPS + " events=" + EVENTS + " mismatch=" + MISMATCH)));
        }
    }

    private ScantkRustGeno() { }

    /** Haplotypes (bases, CIGAR, alignment start) after the given prefix. */
    static void haplotypes(final List<Haplotype> haps, final List<Integer> ints, final java.io.ByteArrayOutputStream bytes) {
        for (final Haplotype h : haps) {
            final byte[] b = h.getBases();
            ints.add(b.length);
            ints.add(h.getAlignmentStartHapwrtRef());
            ints.add(h.getCigar().numCigarElements());
            for (final CigarElement e : h.getCigar().getCigarElements()) {
                ints.add((e.getLength() << 4) | CigarOperator.enumToBinary(e.getOperator()));
            }
            bytes.writeBytes(b);
        }
    }

    static int[] toArray(final List<Integer> l) {
        final int[] a = new int[l.size()];
        for (int i = 0; i < a.length; i++) {
            a[i] = l.get(i);
        }
        return a;
    }

    /** -Dscantk.rustEvents=check: each haplotype's event map against Rust's. */
    static void checkEvents(final List<Haplotype> haps, final byte[] ref, final Locatable refLoc, final int maxMnpDistance) {
        final List<Integer> ints = new ArrayList<>();
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        ints.add(haps.size());
        ints.add(refLoc.getStart());
        ints.add(maxMnpDistance);
        ints.add(ref.length);
        bytes.writeBytes(ref);
        haplotypes(haps, ints, bytes);
        final int[] out = RustReads.events(toArray(ints), bytes.toByteArray());
        int o = 0;
        long ev = 0, bad = 0;
        for (final Haplotype h : haps) {
            final int n = out[o++];
            final List<Event> mine = new ArrayList<>();
            final List<String> rust = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                final int start = out[o], rl = out[o + 1], al = out[o + 2];
                o += 3;
                final byte[] r = new byte[rl], a = new byte[al];
                for (int j = 0; j < rl; j++) {
                    r[j] = (byte) out[o++];
                }
                for (int j = 0; j < al; j++) {
                    a[j] = (byte) out[o++];
                }
                rust.add(start + " " + new String(r) + " " + new String(a));
            }
            final List<String> gatk = new ArrayList<>();
            for (final Event e : h.getEventMap().getEvents()) {
                gatk.add(e.getStart() + " " + new String(e.refAllele().getBases()) + " " + new String(e.altAllele().getBases()));
            }
            ev += gatk.size();
            if (n < 0 || !gatk.equals(rust)) {
                bad++;
                if (MISMATCH.get() + bad <= 10) {
                    System.err.println("scantk.rustEvents mismatch at " + refLoc + " haplotype " + h.getCigar() + " start "
                            + h.getAlignmentStartHapwrtRef() + ": GATK " + gatk + ", Rust " + (n < 0 ? "error" : rust));
                }
            }
        }
        CALLS.incrementAndGet();
        HAPS.addAndGet(haps.size());
        EVENTS.addAndGet(ev);
        MISMATCH.addAndGet(bad);
    }

    private static String ev(final Event e) {
        return e.getStart() + " " + new String(e.refAllele().getBases()) + " " + new String(e.altAllele().getBases());
    }

    /** Rust's rs_trim output: events, spans, and (with variation) the final haplotypes and their events. */
    private static final class TrimOut {
        boolean error;
        final List<String> events = new ArrayList<>(), haps = new ArrayList<>(), finalEvents = new ArrayList<>();
        String spans;
    }

    private static int readEvents(final int[] out, int o, final List<String> into) {
        final int n = out[o++];
        for (int i = 0; i < n; i++) {
            final int start = out[o], rl = out[o + 1], al = out[o + 2];
            o += 3;
            final StringBuilder r = new StringBuilder(), a = new StringBuilder();
            for (int j = 0; j < rl; j++) {
                r.append((char) out[o++]);
            }
            for (int j = 0; j < al; j++) {
                a.append((char) out[o++]);
            }
            into.add(start + " " + r + " " + a);
        }
        return o;
    }

    private static String hap(final Haplotype h) {
        return (h.isReference() ? "R " : "A ") + h.getAlignmentStartHapwrtRef() + " " + h.getCigar() + " " + new String(h.getBases());
    }

    /** rs_trim on callRegion's inputs (see geno.rs, trim). */
    private static TrimOut runTrim(final org.broadinstitute.hellbender.engine.AssemblyRegion region, final AssemblyResultSet untrimmed,
                                   final List<Event> given, final org.broadinstitute.hellbender.engine.ReferenceContext refCtx,
                                   final org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection args, final int maxMnp,
                                   final org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters sw) {
        final List<Haplotype> haps = untrimmed.getHaplotypeList();
        final byte[] full = untrimmed.getFullReferenceWithPadding();
        final byte[] ctx = refCtx.getBases();
        final List<Integer> ints = new ArrayList<>();
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        ints.addAll(Arrays.asList(haps.size(), untrimmed.getPaddedReferenceLoc().getStart(), maxMnp, full.length,
                region.getSpan().getStart(), region.getSpan().getEnd(), region.getPaddedSpan().getStart(),
                region.getPaddedSpan().getEnd(), refCtx.getWindow().getStart(), ctx.length, args.snpPaddingForGenotyping,
                args.indelPaddingForGenotyping, args.strPaddingForGenotyping, given.size(), sw.getMatchValue(),
                sw.getMismatchPenalty(), sw.getGapOpenPenalty(), sw.getGapExtendPenalty()));
        bytes.writeBytes(full);
        bytes.writeBytes(ctx);
        for (final Event e : given) {
            final byte[] r = e.refAllele().getBases(), a = e.altAllele().getBases();
            ints.add(e.getStart());
            ints.add(r.length);
            ints.add(a.length);
            bytes.writeBytes(r);
            bytes.writeBytes(a);
        }
        for (final Haplotype h : haps) {
            final long bits = Double.doubleToLongBits(h.getScore());
            ints.add(h.isReference() ? 1 : 0);
            ints.add(h.getGenomeLocation().getStart());
            ints.add(h.getGenomeLocation().getEnd());
            ints.add((int) (bits >>> 32));
            ints.add((int) bits);
            haplotypes(java.util.Collections.singletonList(h), ints, bytes);
        }
        final int[] out = RustReads.trim(toArray(ints), bytes.toByteArray());
        final TrimOut t = new TrimOut();
        if (out[0] < 0) {
            t.error = true;
            t.spans = "error";
            return t;
        }
        int o = readEvents(out, 0, t.events);
        t.spans = out[o] == 0 ? "none" : out[o + 1] + "-" + out[o + 2] + " " + out[o + 3] + "-" + out[o + 4];
        o += 5;
        if (out[o - 5] == 0) {
            return t;
        }
        if (out[o] < 0) {
            t.error = true;
            return t;
        }
        final int nh = out[o++];
        for (int k = 0; k < nh; k++) {
            final boolean isRef = out[o] != 0;
            final int st = out[o + 1], len = out[o + 2], nc = out[o + 3];
            o += 4;
            final List<CigarElement> ce = new ArrayList<>();
            for (int j = 0; j < nc; j++) {
                ce.add(new CigarElement(out[o] >>> 4, CigarOperator.binaryToEnum(out[o] & 0xf)));
                o++;
            }
            final byte[] b = new byte[len];
            for (int j = 0; j < len; j++) {
                b[j] = (byte) out[o++];
            }
            t.haps.add((isRef ? "R " : "A ") + st + " " + new htsjdk.samtools.Cigar(ce) + " " + new String(b));
        }
        readEvents(out, o, t.finalEvents);
        return t;
    }

    /** -Dscantk.rustTrim4b=check: callRegion's variation events and the trimmer's spans against Rust's. */
    static void checkTrim(final org.broadinstitute.hellbender.engine.AssemblyRegion region, final AssemblyResultSet untrimmed,
                          final List<Event> given, final java.util.SortedSet<Event> all, final AssemblyRegionTrimmer.Result res,
                          final org.broadinstitute.hellbender.engine.ReferenceContext refCtx,
                          final org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection args, final int maxMnp,
                          final org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters sw) {
        final TrimOut t = runTrim(region, untrimmed, given, refCtx, args, maxMnp, sw);
        final List<String> gatk = new ArrayList<>();
        for (final Event e : all) {
            gatk.add(ev(e));
        }
        final String gSpans = res.variantSpan == null ? "none"
                : res.variantSpan.getStart() + "-" + res.variantSpan.getEnd() + " " + res.paddedSpan.getStart() + "-" + res.paddedSpan.getEnd();
        TRIM_CALLS.incrementAndGet();
        TRIM_EVENTS.addAndGet(all.size());
        TRIM_GIVEN.addAndGet(given.size());
        if (res.variantSpan == null) {
            TRIM_NOVAR.incrementAndGet();
        } else if (res.paddedSpan.getEnd() - res.variantSpan.getEnd() > args.indelPaddingForGenotyping
                || res.variantSpan.getStart() - res.paddedSpan.getStart() > args.indelPaddingForGenotyping) {
            TRIM_STR.incrementAndGet();
        }
        if (!gatk.equals(t.events) || !gSpans.equals(t.spans)) {
            if (TRIM_MISMATCH.incrementAndGet() <= 10) {
                System.err.println("scantk.rustTrim4b mismatch at " + region.getSpan() + ": GATK " + gSpans + " " + gatk
                        + ", Rust " + t.spans + " " + t.events);
            }
        }
    }

    public static final AtomicLong HAPS_CALLS = new AtomicLong(), HAPS_IN = new AtomicLong(), HAPS_OUT = new AtomicLong(),
            HAPS_INJECTED = new AtomicLong(), HAPS_MISMATCH = new AtomicLong();
    static {
        if (TRIM_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_TRIMHAPS mode=check calls="
                    + HAPS_CALLS + " untrimmed=" + HAPS_IN + " final=" + HAPS_OUT + " injected=" + HAPS_INJECTED
                    + " mismatch=" + HAPS_MISMATCH)));
        }
    }

    /** -Dscantk.rustTrim4b=check: the haplotypes after trimTo and addGivenAlleles, and their events, against Rust's. */
    static void checkHaps(final org.broadinstitute.hellbender.engine.AssemblyRegion region, final AssemblyResultSet untrimmed,
                          final List<Event> given, final AssemblyResultSet fin,
                          final org.broadinstitute.hellbender.engine.ReferenceContext refCtx,
                          final org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection args, final int maxMnp,
                          final org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters sw) {
        final TrimOut t = runTrim(region, untrimmed, given, refCtx, args, maxMnp, sw);
        final List<String> gHaps = new ArrayList<>();
        int injected = 0;
        for (final Haplotype h : fin.getHaplotypeList()) {
            gHaps.add(hap(h));
            injected += Double.isNaN(h.getScore()) && !h.isReference() ? 1 : 0;
        }
        final List<String> gEv = new ArrayList<>();
        for (final Event e : fin.getVariationEvents(maxMnp)) {
            gEv.add(ev(e));
        }
        HAPS_CALLS.incrementAndGet();
        HAPS_IN.addAndGet(untrimmed.getHaplotypeList().size());
        HAPS_OUT.addAndGet(gHaps.size());
        HAPS_INJECTED.addAndGet(injected);
        if (t.error || !gHaps.equals(t.haps) || !gEv.equals(t.finalEvents)) {
            if (HAPS_MISMATCH.incrementAndGet() <= 10) {
                System.err.println("scantk.rustTrim4b haplotype mismatch at " + region.getSpan() + (t.error ? " (Rust error)" : "")
                        + ": GATK " + gHaps + " " + gEv + ", Rust " + t.haps + " " + t.finalEvents);
            }
        }
    }
}
