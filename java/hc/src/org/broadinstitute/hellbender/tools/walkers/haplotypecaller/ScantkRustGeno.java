package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.atomic.AtomicLong;

import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;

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

    // ---- 4c: reads for genotyping ----
    public static final boolean READS_CHECK = "check".equals(System.getProperty("scantk.rustGenoReads", ""));
    public static final AtomicLong GR_CALLS = new AtomicLong(), GR_READS = new AtomicLong(), GR_STUBS = new AtomicLong(),
            GR_FILTERED = new AtomicLong(), GR_SKIPPED = new AtomicLong(), GR_MISMATCH = new AtomicLong();
    static {
        if (READS_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_GENO_READS mode=check calls="
                    + GR_CALLS + " kept=" + GR_READS + " stubs=" + GR_STUBS + " filtered=" + GR_FILTERED + " skipped="
                    + GR_SKIPPED + " mismatch=" + GR_MISMATCH)));
        }
    }
    private static final java.util.Map<io.github.jluquette.scantk.hc.RustReads, Boolean> SAMPLES_SET =
            java.util.Collections.synchronizedMap(new java.util.WeakHashMap<>());

    private static String readKey(final org.broadinstitute.hellbender.utils.read.GATKRead r, final htsjdk.samtools.SAMFileHeader h) {
        return r.getName() + " " + r.convertToSAMRecord(h).getFlags() + " "
                + (r.isUnmapped() ? 0 : r.getStart()) + " " + r.getMappingQuality() + " " + r.getCigar();
    }

    private static String firstDiff(final List<String> a, final List<String> b) {
        for (int i = 0; i < Math.max(a.size(), b.size()); i++) {
            final String x = i < a.size() ? a.get(i) : "-", y = i < b.size() ? b.get(i) : "-";
            if (!x.equals(y)) {
                final boolean inB = b.contains(x);
                return "at " + i + ": GATK " + x + " | Rust " + y + (inB ? " (GATK's read is elsewhere in Rust's list)" : " (GATK's read absent in Rust)");
            }
        }
        return "";
    }

    /** -Dscantk.rustGenoReads=check: callRegion's read stubs, filtered reads and per-sample reads against Rust's. */
    static void checkGenoReads(final org.broadinstitute.hellbender.engine.AssemblyRegion region,
                               final org.broadinstitute.hellbender.engine.AssemblyRegion forGenotyping,
                               final List<org.broadinstitute.hellbender.utils.read.GATKRead> stubs,
                               final java.util.Collection<org.broadinstitute.hellbender.utils.read.GATKRead> filtered,
                               final java.util.Map<String, List<org.broadinstitute.hellbender.utils.read.GATKRead>> reads,
                               final org.broadinstitute.hellbender.utils.genotyper.SampleList samples,
                               final htsjdk.samtools.SAMFileHeader header, final int minMq, final boolean keepRG) {
        final io.github.jluquette.scantk.hc.ScantkRustFinalize.Lean lean = io.github.jluquette.scantk.hc.ScantkRustFinalize.LEAN.get();
        if (lean == null || lean.region != region || keepRG) {
            GR_SKIPPED.incrementAndGet();
            return;
        }
        if (SAMPLES_SET.putIfAbsent(lean.rr, Boolean.TRUE) == null) {
            final java.io.ByteArrayOutputStream ids = new java.io.ByteArrayOutputStream();
            final List<Integer> idx = new ArrayList<>();
            for (final htsjdk.samtools.SAMReadGroupRecord rg : header.getReadGroups()) {
                final int k = samples.indexOfSample(rg.getSample());
                if (k >= 0) {
                    ids.writeBytes(rg.getId().getBytes(java.nio.charset.StandardCharsets.UTF_8));
                    ids.write(0);
                    idx.add(k);
                }
            }
            lean.rr.setSamples(ids.toByteArray(), toArray(idx));
        }
        final int[] out = lean.rr.leanGeno(lean.token, forGenotyping.getPaddedSpan().getStart(),
                forGenotyping.getPaddedSpan().getEnd(), minMq);
        if (out == null) {
            GR_SKIPPED.incrementAndGet();
            return;
        }
        final List<String> rStubs = new ArrayList<>(), rFilt = new ArrayList<>();
        final List<List<String>> rKept = new ArrayList<>();
        for (int k = 0; k < samples.numberOfSamples(); k++) {
            rKept.add(new ArrayList<>());
        }
        int o = 0;
        while (o < out.length) {
            final int cls = out[o], smp = out[o + 1], start = out[o + 2], flag = out[o + 3], mq = out[o + 4], nc = out[o + 5];
            o += 6;
            final List<CigarElement> ce = new ArrayList<>();
            for (int j = 0; j < nc; j++) {
                ce.add(new CigarElement(out[o] >>> 4, CigarOperator.binaryToEnum(out[o] & 0xf)));
                o++;
            }
            final int nl = out[o++];
            final StringBuilder name = new StringBuilder();
            for (int j = 0; j < nl; j++) {
                name.append((char) out[o++]);
            }
            final String key = name + " " + flag + " " + start + " " + mq + " " + new htsjdk.samtools.Cigar(ce);
            (cls == 0 ? rStubs : cls == 1 ? rFilt : rKept.get(smp)).add(key);
        }
        final List<String> gStubs = new ArrayList<>(), gFilt = new ArrayList<>();
        for (final org.broadinstitute.hellbender.utils.read.GATKRead r : stubs) {
            gStubs.add(readKey(r, header));
        }
        for (final org.broadinstitute.hellbender.utils.read.GATKRead r : filtered) {
            gFilt.add(readKey(r, header));
        }
        boolean same = gStubs.equals(rStubs) && gFilt.equals(rFilt);
        String where = same ? null : "stubs/filtered GATK " + gStubs.size() + "/" + gFilt.size() + " Rust " + rStubs.size() + "/" + rFilt.size()
                + " " + firstDiff(gStubs, rStubs) + " " + firstDiff(gFilt, rFilt);
        long kept = 0;
        for (int k = 0; k < samples.numberOfSamples() && same; k++) {
            final List<String> g = new ArrayList<>();
            for (final org.broadinstitute.hellbender.utils.read.GATKRead r : reads.get(samples.getSample(k))) {
                g.add(readKey(r, header));
            }
            kept += g.size();
            if (!g.equals(rKept.get(k))) {
                same = false;
                where = "sample " + samples.getSample(k) + " GATK " + g.size() + " Rust " + rKept.get(k).size()
                        + " " + firstDiff(g, rKept.get(k));
            }
        }
        GR_CALLS.incrementAndGet();
        GR_READS.addAndGet(kept);
        GR_STUBS.addAndGet(gStubs.size());
        GR_FILTERED.addAndGet(gFilt.size());
        if (!same && GR_MISMATCH.incrementAndGet() <= 10) {
            System.err.println("scantk.rustGenoReads mismatch at " + region.getSpan() + ": " + where);
        }
    }

    // ---- 4d (i): merged alleles and allele -> haplotype maps ----
    public static final boolean SITES_CHECK = "check".equals(System.getProperty("scantk.rustSites", ""));
    public static final AtomicLong S_REGIONS = new AtomicLong(), S_SITES = new AtomicLong(), S_SPANDEL = new AtomicLong(),
            S_MULTI = new AtomicLong(), S_MISMATCH = new AtomicLong();
    static {
        if (SITES_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_SITES mode=check regions="
                    + S_REGIONS + " sites=" + S_SITES + " with_span_del=" + S_SPANDEL + " multiallelic=" + S_MULTI
                    + " mismatch=" + S_MISMATCH)));
        }
    }

    /** One region's sites: Rust's (computed up front) and GATK's (added per site). */
    public static final class Sites {
        final List<String> rust = new ArrayList<>(), gatk = new ArrayList<>();
        final java.util.IdentityHashMap<Haplotype, Integer> index = new java.util.IdentityHashMap<>();
        final Locatable where;
        Sites(final Locatable where) {
            this.where = where;
        }
    }

    private static int readBytes(final int[] out, int o, final StringBuilder sb) {
        final int n = out[o++];
        for (int j = 0; j < n; j++) {
            sb.append((char) out[o++]);
        }
        return o;
    }

    static Sites sitesBegin(final List<Haplotype> haps, final byte[] ref, final Locatable refLoc, final Locatable win, final int maxMnp) {
        final Sites st = new Sites(win);
        for (int i = 0; i < haps.size(); i++) {
            st.index.put(haps.get(i), i);
        }
        final List<Integer> ints = new ArrayList<>(Arrays.asList(haps.size(), refLoc.getStart(), maxMnp, ref.length,
                win.getStart(), win.getEnd()));
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        bytes.writeBytes(ref);
        haplotypes(haps, ints, bytes);
        final int[] out = RustReads.sites(toArray(ints), bytes.toByteArray());
        if (out.length > 0 && out[0] < 0) {
            st.rust.add("error");
            return st;
        }
        int o = 0;
        while (o < out.length) {
            final StringBuilder sb = new StringBuilder();
            sb.append(out[o++]).append(' ');
            final int na = out[o++];
            o = readBytes(out, o, sb);
            for (int a = 0; a < na; a++) {
                sb.append(',');
                o = readBytes(out, o, sb);
            }
            sb.append(" |");
            final int nm = out[o++];
            for (int k = 0; k < nm; k++) {
                sb.append(' ');
                o = readBytes(out, o, sb);
                sb.append(':');
                final int nh = out[o++];
                for (int j = 0; j < nh; j++) {
                    sb.append(j == 0 ? "" : ",").append(out[o++]);
                }
            }
            st.rust.add(sb.toString());
        }
        return st;
    }

    static void sitesAdd(final Sites st, final int loc, final htsjdk.variant.variantcontext.VariantContext merged,
                         final java.util.Map<htsjdk.variant.variantcontext.Allele, List<Haplotype>> mapper) {
        final StringBuilder sb = new StringBuilder();
        sb.append(loc).append(' ');
        boolean first = true;
        for (final htsjdk.variant.variantcontext.Allele a : merged.getAlleles()) {
            sb.append(first ? "" : ",").append(new String(a.getBases()));
            first = false;
        }
        sb.append(" |");
        boolean span = false;
        for (final java.util.Map.Entry<htsjdk.variant.variantcontext.Allele, List<Haplotype>> e : mapper.entrySet()) {
            sb.append(' ').append(new String(e.getKey().getBases())).append(':');
            span |= e.getKey().equals(htsjdk.variant.variantcontext.Allele.SPAN_DEL);
            boolean f = true;
            for (final Haplotype h : e.getValue()) {
                sb.append(f ? "" : ",").append(st.index.get(h));
                f = false;
            }
        }
        st.gatk.add(sb.toString());
        S_SITES.incrementAndGet();
        S_SPANDEL.addAndGet(span ? 1 : 0);
        S_MULTI.addAndGet(merged.getAlleles().size() > 2 ? 1 : 0);
    }

    static void sitesEnd(final Sites st) {
        S_REGIONS.incrementAndGet();
        if (!st.gatk.equals(st.rust) && S_MISMATCH.incrementAndGet() <= 10) {
            System.err.println("scantk.rustSites mismatch at " + st.where + ": " + firstDiff(st.gatk, st.rust));
        }
    }

    // ---- 4d (ii)-(iii): per-site PLs ----
    public static final boolean GLS_CHECK = "check".equals(System.getProperty("scantk.rustGls", ""));
    public static final AtomicLong G_REGIONS = new AtomicLong(), G_SITES = new AtomicLong(), G_GENOTYPES = new AtomicLong(),
            G_SKIPPED = new AtomicLong(), G_MISMATCH = new AtomicLong();
    static {
        if (GLS_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_GLS mode=check regions="
                    + G_REGIONS + " sites=" + G_SITES + " genotypes=" + G_GENOTYPES + " skipped=" + G_SKIPPED
                    + " mismatch=" + G_MISMATCH)));
        }
    }

    // ---- 4d (iv): calculateGenotypes ----
    public static final boolean CALL_CHECK = "check".equals(System.getProperty("scantk.rustCall", ""));
    public static final AtomicLong C_SITES = new AtomicLong(), C_CALLS = new AtomicLong(), C_SKIPPED = new AtomicLong(),
            C_MISMATCH = new AtomicLong(), C_RUST_ERROR = new AtomicLong(), C_QUAL_EXACT = new AtomicLong(),
            C_QUAL_CLOSE = new AtomicLong();
    static double cMaxRel = 0;
    static {
        if (CALL_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_CALL mode=check sites="
                    + C_SITES + " calls=" + C_CALLS + " skipped=" + C_SKIPPED + " rustErrors=" + C_RUST_ERROR
                    + " mismatch=" + C_MISMATCH + " qualExact=" + C_QUAL_EXACT + " qualClose=" + C_QUAL_CLOSE
                    + " maxRelQualDiff=" + cMaxRel)));
        }
    }

    /** Settings for Rust's calculateGenotypes (appended to the gls call when CALL_CHECK). */
    public static final class CallArgs {
        final int contig;
        final org.broadinstitute.hellbender.tools.walkers.genotyper.StandardCallerArgumentCollection sc;
        final boolean refConf;
        final List<org.broadinstitute.hellbender.utils.haplotype.Event> given;
        public CallArgs(final int contig, final org.broadinstitute.hellbender.tools.walkers.genotyper.StandardCallerArgumentCollection sc,
                        final boolean refConf, final List<org.broadinstitute.hellbender.utils.haplotype.Event> given) {
            this.contig = contig;
            this.sc = sc;
            this.refConf = refConf;
            this.given = given;
        }
    }

    static void bits(final List<Integer> ints, final double x) {
        final long b = Double.doubleToRawLongBits(x);
        ints.add((int) (b >>> 32));
        ints.add((int) b);
    }

    static double dbl(final int[] out, final int o) {
        return Double.longBitsToDouble(((long) out[o] << 32) | (out[o + 1] & 0xffffffffL));
    }

    /** Rust's call at one site ("error", "null", or a call: allele indices into the merged site's alleles and
     * the rest of the discrete fields), and QUAL/-10. */
    static final class RustCall {
        final String s;
        final int[] idx;
        final double log10Err;
        RustCall(final String s, final int[] idx, final double log10Err) {
            this.s = s;
            this.idx = idx;
            this.log10Err = log10Err;
        }
        String str(final htsjdk.variant.variantcontext.VariantContext merged) {
            if (idx == null) {
                return s;
            }
            final List<String> a = new ArrayList<>();
            for (final int i : idx) {
                a.add(i < merged.getNAlleles() ? merged.getAlleles().get(i).getDisplayString() : "?" + i);
            }
            return String.join(",", a) + s;
        }
    }

    static String callString(final List<String> alleles, final String filters, final List<String> gts, final String keys,
                             final List<Integer> mleac, final List<Double> mleaf) {
        return (alleles == null ? "" : String.join(",", alleles)) + " F=" + filters + " " + gts + " " + keys + " MLEAC=" + mleac + " MLEAF=" + mleaf;
    }

    static String gatkCall(final htsjdk.variant.variantcontext.VariantContext call) {
        if (call == null) {
            return "null";
        }
        final List<htsjdk.variant.variantcontext.Allele> al = call.getAlleles();
        final List<String> alleles = new ArrayList<>();
        for (final htsjdk.variant.variantcontext.Allele a : al) {
            alleles.add(a.getDisplayString());
        }
        final List<String> gts = new ArrayList<>();
        for (final htsjdk.variant.variantcontext.Genotype g : call.getGenotypes()) {
            final StringBuilder sb = new StringBuilder();
            for (final htsjdk.variant.variantcontext.Allele a : g.getAlleles()) {
                sb.append(sb.length() == 0 ? "" : "/").append(a.isNoCall() ? -1 : al.indexOf(a));
            }
            sb.append(':').append(g.hasGQ() ? g.getGQ() : -1).append(':');
            final int[] pl = g.getPL();
            for (int k = 0; pl != null && k < pl.length; k++) {
                sb.append(k == 0 ? "" : ",").append(pl[k]);
            }
            gts.add(sb.toString());
        }
        @SuppressWarnings("unchecked")
        final List<Integer> mleac = (List<Integer>) call.getAttribute(org.broadinstitute.hellbender.utils.variant.GATKVCFConstants.MLE_ALLELE_COUNT_KEY);
        @SuppressWarnings("unchecked")
        final List<Double> mleaf = (List<Double>) call.getAttribute(org.broadinstitute.hellbender.utils.variant.GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY);
        return callString(alleles, String.join(",", new java.util.TreeSet<>(call.getFilters())), gts,
                String.join(",", new java.util.TreeSet<>(call.getAttributes().keySet())), mleac, mleaf);
    }

    /** 4d (iv) check after calculateGenotypes (ScantkPanel.call) at one site. */
    static void callSite(final Gls g, final int loc, final htsjdk.variant.variantcontext.VariantContext merged,
                         final htsjdk.variant.variantcontext.VariantContext call) {
        if (!CALL_CHECK) {
            return;
        }
        C_SITES.incrementAndGet();
        if (!ScantkPanel.SAMPLES.isEmpty()) {
            C_SKIPPED.incrementAndGet();
            return;
        }
        if (call != null) {
            C_CALLS.incrementAndGet();
        }
        final String gatk = gatkCall(call);
        final RustCall rc = g.error ? null : g.calls.get(loc);
        String rust = rc == null ? "missing" : rc.str(merged);
        if (rc != null && rc.s.equals("error")) {
            C_RUST_ERROR.incrementAndGet();
        }
        if (rc != null && rc.idx != null && call != null) {
            final double a = call.getLog10PError(), b = rc.log10Err;
            if (Double.doubleToRawLongBits(a) == Double.doubleToRawLongBits(b)) {
                C_QUAL_EXACT.incrementAndGet();
            } else {
                final double rel = Math.abs(a - b) / Math.max(Math.abs(a), Math.abs(b));
                synchronized (C_QUAL_CLOSE) {
                    cMaxRel = Math.max(cMaxRel, rel);
                }
                // libm vs HotSpot pow/log10: 1e-9 relative, or 1e-12 absolute (QUAL 1e-11, printed as 0.00)
                if (rel <= 1e-9 || Math.abs(a - b) <= 1e-12) {
                    C_QUAL_CLOSE.incrementAndGet();
                } else {
                    rust += " QUAL " + (-10 * b) + " vs GATK " + (-10 * a);
                }
            }
        }
        if (!gatk.equals(rust) && C_MISMATCH.incrementAndGet() <= 10) {
            System.err.println("scantk.rustCall mismatch at " + g.where.getContig() + ":" + loc + ": GATK " + gatk + ", Rust " + rust);
        }
    }

    /** 4f (ii): Rust's records for the current region (set by glsBegin on Rust's own reads; one use). */
    static final ThreadLocal<List<String>> RECS = new ThreadLocal<>();
    /** 4g (ii): Rust's own flow for each lean active region (-Dscantk.rustFlow=check). */
    public static final boolean FLOW_CHECK = "check".equals(System.getProperty("scantk.rustFlow", ""));
    static final ThreadLocal<String> FLOW = new ThreadLocal<>();
    public static final AtomicLong F_REGIONS = new AtomicLong(), F_INACTIVE = new AtomicLong(), F_SKIPPED = new AtomicLong(), F_LINES = new AtomicLong(),
            F_MISMATCH = new AtomicLong();
    static {
        if (FLOW_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_FLOW mode=check regions="
                    + F_REGIONS + " inactive=" + F_INACTIVE + " skipped=" + F_SKIPPED + " lines=" + F_LINES + " mismatch=" + F_MISMATCH)));
        }
    }

    /** 4g (ii): right after Rust finalized an active region: Rust runs callRegion on its own (text kept). */
    public static void flowBegin(final org.broadinstitute.hellbender.engine.AssemblyRegion region, final htsjdk.samtools.SAMFileHeader header) {
        FLOW.remove();
        final io.github.jluquette.scantk.hc.ScantkRustFinalize.Lean lean = io.github.jluquette.scantk.hc.ScantkRustFinalize.LEAN.get();
        if (lean == null || lean.region != region) {
            return;
        }
        ensureSamples(lean.rr, new org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList(
                org.broadinstitute.hellbender.utils.read.ReadUtils.getSamplesFromHeader(header)), header);
        final byte[] t = lean.rr.flow(lean.token);
        F_REGIONS.incrementAndGet();
        if (t == null) {
            if (F_SKIPPED.incrementAndGet() <= 20) {
                System.err.println("scantk.rustFlow skipped " + region.getContig() + ":" + region.getStart() + "-" + region.getEnd());
            }
            return;
        }
        FLOW.set(new String(t, java.nio.charset.StandardCharsets.US_ASCII));
    }

    /** 4g (iii) check: an inactive region's text from rs_lean_next (rs_flow with token -1). */
    public static void flowInactive(final io.github.jluquette.scantk.hc.RustReads rr) {
        FLOW.remove();
        final byte[] t = rr.flow(-1);
        F_REGIONS.incrementAndGet();
        F_INACTIVE.incrementAndGet();
        if (t == null) {
            F_SKIPPED.incrementAndGet();
            return;
        }
        FLOW.set(new String(t, java.nio.charset.StandardCharsets.US_ASCII));
    }

    /** 4g (ii) check at the output: the region's records as the writer encodes them against Rust's own flow. */
    public static void flowCheck(final Locatable region, final List<htsjdk.variant.variantcontext.VariantContext> recs,
                                 final htsjdk.variant.vcf.VCFEncoder enc) {
        final String rust = FLOW.get();
        FLOW.remove();
        if (!FLOW_CHECK || rust == null) {
            return;
        }
        final String[] r = rust.isEmpty() ? new String[0] : rust.split("\n", -1);
        final int nr = r.length > 0 && r[r.length - 1].isEmpty() ? r.length - 1 : r.length;
        int bad = 0;
        final StringBuilder d = new StringBuilder();
        for (int i = 0; i < Math.max(nr, recs.size()); i++) {
            final String g = i < recs.size() ? enc.encode(recs.get(i)) : "(none)";
            final String x = i < nr ? r[i] : "(none)";
            F_LINES.incrementAndGet();
            if (!g.equals(x) && bad++ < 2) {
                d.append("\n  GATK ").append(g).append("\n  Rust ").append(x);
            }
        }
        if (bad > 0 && F_MISMATCH.incrementAndGet() <= 20) {
            System.err.println("scantk.rustFlow mismatch in " + region.getContig() + ":" + region.getStart() + "-" + region.getEnd()
                    + " (" + recs.size() + " vs " + nr + ", " + bad + " lines)" + d);
        }
    }

    /** rs_set_samples once per reader: read group ids to the engine's sample indices. */
    static void ensureSamples(final io.github.jluquette.scantk.hc.RustReads rr,
                              final org.broadinstitute.hellbender.utils.genotyper.SampleList samples,
                              final htsjdk.samtools.SAMFileHeader header) {
        if (SAMPLES_SET.putIfAbsent(rr, Boolean.TRUE) == null) {
            final java.io.ByteArrayOutputStream ids = new java.io.ByteArrayOutputStream();
            final List<Integer> idx = new ArrayList<>();
            for (final htsjdk.samtools.SAMReadGroupRecord rg : header.getReadGroups()) {
                final int k = samples.indexOfSample(rg.getSample());
                if (k >= 0) {
                    ids.writeBytes(rg.getId().getBytes(java.nio.charset.StandardCharsets.UTF_8));
                    ids.write(0);
                    idx.add(k);
                }
            }
            rr.setSamples(ids.toByteArray(), toArray(idx));
        }
    }

    /** 4g: Rust's VCF text for the last region it genotyped (one line per record). */
    static final ThreadLocal<String> LINES = new ThreadLocal<>();
    public static final AtomicLong L_REGIONS = new AtomicLong(), L_LINES = new AtomicLong(), L_MISMATCH = new AtomicLong();
    static {
        if (CALL_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_LINES mode=check regions="
                    + L_REGIONS + " lines=" + L_LINES + " mismatch=" + L_MISMATCH)));
        }
    }

    /** 4g check at the output: the region's records as the writer encodes them against Rust's text. */
    public static void linesCheck(final Locatable region, final List<htsjdk.variant.variantcontext.VariantContext> recs,
                                  final htsjdk.variant.vcf.VCFEncoder enc) {
        final String rust = LINES.get();
        LINES.remove();
        if (!CALL_CHECK || rust == null) {
            return;
        }
        L_REGIONS.incrementAndGet();
        final String[] r = rust.isEmpty() ? new String[0] : rust.split("\n", -1);
        final int nr = r.length > 0 && r[r.length - 1].isEmpty() ? r.length - 1 : r.length;
        int bad = 0;
        final StringBuilder d = new StringBuilder();
        for (int i = 0; i < Math.max(nr, recs.size()); i++) {
            final String g = i < recs.size() ? enc.encode(recs.get(i)) : "(none)";
            final String x = i < nr ? r[i] : "(none)";
            L_LINES.incrementAndGet();
            if (!g.equals(x)) {
                if (bad++ < 2) {
                    d.append("\n  GATK ").append(g).append("\n  Rust ").append(x);
                }
            }
        }
        if (bad > 0 && L_MISMATCH.incrementAndGet() <= 20) {
            System.err.println("scantk.rustLines mismatch in " + region.getContig() + ":" + region.getStart() + "-" + region.getEnd()
                    + " (" + recs.size() + " vs " + nr + ", " + bad + " lines)" + d);
        }
    }
    public static final AtomicLong K_REGIONS = new AtomicLong(), K_RECORDS = new AtomicLong(), K_MISMATCH = new AtomicLong();
    static {
        if (CALL_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_RECORDS mode=check regions="
                    + K_REGIONS + " records=" + K_RECORDS + " mismatch=" + K_MISMATCH)));
        }
    }

    /** 4f (ii) check after ScantkLowMq.finish: the region's records (calls by position; reference records'
     * AD, DP, GQ, PL and AD_MMQn/DP_MMQn) against Rust's. */
    public static void recordsCheck(final Locatable region, final List<htsjdk.variant.variantcontext.VariantContext> calls) {
        final List<String> rust = RECS.get();
        RECS.remove();
        if (!CALL_CHECK || rust == null) {
            return;
        }
        K_REGIONS.incrementAndGet();
        final List<String> gatk = new ArrayList<>(calls.size());
        for (final htsjdk.variant.variantcontext.VariantContext vc : calls) {
            boolean ref = !vc.getAlternateAlleles().isEmpty();
            for (final htsjdk.variant.variantcontext.Allele a : vc.getAlternateAlleles()) {
                ref &= a.equals(htsjdk.variant.variantcontext.Allele.NON_REF_ALLELE);
            }
            if (!ref) {
                gatk.add(vc.getStart() + " C");
                continue;
            }
            final htsjdk.variant.variantcontext.Genotype g = vc.getGenotype(0);
            final int[] ad = g.getAD(), pl = g.getPL();
            String rec = vc.getStart() + " R " + attrString(ad) + " " + g.getDP() + " " + g.getGQ() + " " + attrString(pl);
            for (final String k : new java.util.TreeSet<>(g.getExtendedAttributes().keySet())) {
                if (k.startsWith("AD_MMQ")) {
                    rec += " MM=" + attrString(g.getExtendedAttribute(k)) + ";" + attrString(g.getExtendedAttribute("DP_MMQ" + k.substring(6)));
                }
            }
            gatk.add(rec);
        }
        K_RECORDS.addAndGet(gatk.size());
        if (!gatk.equals(rust)) {
            final long m = K_MISMATCH.incrementAndGet();
            if (m <= 10) {
                final StringBuilder sb = new StringBuilder();
                for (int i = 0; i < Math.max(gatk.size(), rust.size()); i++) {
                    final String a = i < gatk.size() ? gatk.get(i) : "-", b = i < rust.size() ? rust.get(i) : "-";
                    if (!a.equals(b)) {
                        sb.append(" [GATK ").append(a).append(" | Rust ").append(b).append(']');
                        if (sb.length() > 2000) {
                            break;
                        }
                    }
                }
                System.err.println("scantk.rustRecords mismatch in " + region.getContig() + ":" + region.getStart() + "-" + region.getEnd()
                        + " (" + gatk.size() + " vs " + rust.size() + "):" + sb);
            }
        }
    }

    public static final AtomicLong A_CALLS = new AtomicLong(), A_CHECKED = new AtomicLong(), A_MISMATCH = new AtomicLong();
    static {
        if (CALL_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_ANNOT mode=check calls="
                    + A_CALLS + " checked=" + A_CHECKED + " mismatch=" + A_MISMATCH)));
        }
    }

    static String attrString(final Object v) {
        if (v == null) {
            return "-";
        } else if (v instanceof int[]) {
            final StringBuilder sb = new StringBuilder();
            for (final int x : (int[]) v) {
                sb.append(sb.length() == 0 ? "" : ",").append(x);
            }
            return sb.toString();
        } else if (v instanceof List) {
            final StringBuilder sb = new StringBuilder();
            for (final Object x : (List<?>) v) {
                sb.append(sb.length() == 0 ? "" : ",").append(x);
            }
            return sb.toString();
        }
        return String.valueOf(v);
    }

    /** 4e/4f check after makeAnnotatedCall, ScantkPairs and ScantkLowMq: INFO annotations (less MLEAC/MLEAF from the call
     * and DB) and per-sample AD, DP and SB, when Rust genotyped on its own reads. */
    static void annotSite(final Gls g, final int loc, final htsjdk.variant.variantcontext.VariantContext ac,
                          final org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods<org.broadinstitute.hellbender.utils.read.GATKRead, htsjdk.variant.variantcontext.Allele> lk) {
        if (!CALL_CHECK || g == null || !ScantkPanel.SAMPLES.isEmpty()) {
            return;
        }
        A_CALLS.incrementAndGet();
        final String rust = g.error ? null : g.annots.get(loc);
        if (rust == null) {
            return;
        }
        A_CHECKED.incrementAndGet();
        final StringBuilder sb = new StringBuilder();
        // 4e: ID and DB (dbSNP)
        sb.append("ID=").append(ac.hasID() ? ac.getID() : ".").append(" DB=").append(ac.hasAttribute("DB") ? 1 : 0).append('#');
        final int info0 = sb.length();
        for (final String k : new java.util.TreeSet<>(ac.getAttributes().keySet())) {
            if (k.equals("MLEAC") || k.equals("MLEAF") || k.equals("DB") || k.equals("SCANTK_HC_NHAP")) {
                continue;
            }
            sb.append(sb.length() == info0 ? "" : ";").append(k).append('=').append(attrString(ac.getAttribute(k)));
        }
        for (final htsjdk.variant.variantcontext.Genotype gt : ac.getGenotypes()) {
            sb.append("|AD=").append(gt.hasAD() ? attrString(gt.getAD()) : "-")
              .append(" DP=").append(gt.hasDP() ? String.valueOf(gt.getDP()) : "-")
              .append(" SB=").append(attrString(gt.getExtendedAttribute("SB")));
            for (final String k : new java.util.TreeSet<>(gt.getExtendedAttributes().keySet())) {
                if (k.startsWith("AD_MMQ")) {   // 4f: ScantkLowMq
                    sb.append(" MM=").append(attrString(gt.getExtendedAttribute(k))).append(';')
                      .append(attrString(gt.getExtendedAttribute("DP_MMQ" + k.substring(6))));
                }
            }
        }
        final String gatk = sb.toString();
        if (!gatk.equals(rust) && A_MISMATCH.incrementAndGet() <= 20) {
            System.err.println("scantk.rustAnnot mismatch at " + g.where.getContig() + ":" + loc + ": GATK " + gatk + ", Rust " + rust);
            if (Boolean.getBoolean("scantk.rustAnnotDebug")) {
                for (int s = 0; s < lk.numberOfSamples(); s++) {
                    final StringBuilder d = new StringBuilder();
                    for (final org.broadinstitute.hellbender.utils.read.GATKRead r : lk.sampleEvidence(s)) {
                        d.append(' ').append(r.getName()).append(':').append(r.getStart()).append('-').append(r.getEnd())
                         .append(':').append(r.getFlags()).append(':').append(r.getCigar());
                    }
                    System.err.println("scantk.rustAnnot evidence " + s + ":" + d);
                }
            }
        }
    }

    public static final AtomicLong P_CALLS = new AtomicLong(), P_PHASED = new AtomicLong(), P_MISMATCH = new AtomicLong();
    static {
        if (CALL_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_PHASE mode=check calls="
                    + P_CALLS + " phased=" + P_PHASED + " mismatch=" + P_MISMATCH)));
        }
    }

    /** 4d (v) check: the region's emitted calls after reverse trimming and phasing. */
    static void phaseCheck(final Gls g, final List<htsjdk.variant.variantcontext.VariantContext> calls) {
        if (!CALL_CHECK || !ScantkPanel.SAMPLES.isEmpty()) {
            return;
        }
        final List<String> gatk = new ArrayList<>();
        for (final htsjdk.variant.variantcontext.VariantContext vc : calls) {
            final List<String> al = new ArrayList<>();
            for (final htsjdk.variant.variantcontext.Allele a : vc.getAlleles()) {
                al.add(a.getDisplayString());
            }
            final List<String> gts = new ArrayList<>();
            boolean any = false;
            for (final htsjdk.variant.variantcontext.Genotype gt : vc.getGenotypes()) {
                final List<htsjdk.variant.variantcontext.Allele> ga = gt.getAlleles();
                final java.util.function.Function<htsjdk.variant.variantcontext.Allele, Integer> ix = a -> a.isNoCall() ? -1 : vc.getAlleles().indexOf(a);
                final Object pid = gt.getExtendedAttribute("PID"), pgt = gt.getExtendedAttribute("PGT"), ps = gt.getExtendedAttribute("PS");
                any |= gt.isPhased();
                gts.add(ix.apply(ga.get(0)) + (gt.isPhased() ? "|" : "/") + ix.apply(ga.get(1)) + ":" + (pid == null ? "-" : pid)
                        + ":" + (pgt == null ? "-" : pgt) + ":" + (ps == null ? "-" : ps));
            }
            P_CALLS.incrementAndGet();
            if (any) {
                P_PHASED.incrementAndGet();
            }
            gatk.add(vc.getStart() + " " + String.join(",", al) + " " + gts);
        }
        if (!gatk.equals(g.phased) && P_MISMATCH.incrementAndGet() <= 10) {
            System.err.println("scantk.rustCall phasing mismatch in " + g.where + ": " + firstDiff(gatk, g.phased));
        }
    }

    // ---- 4d (vi): the genotyping engine's inputs from Rust's own reads ----
    public static final boolean REGION_CHECK = "check".equals(System.getProperty("scantk.rustRegion", ""));
    /** The lean token whose genotyping reads Rust holds (rs_lean_geno ran for it), -1 for none. */
    static final ThreadLocal<Long> REGION_READY = ThreadLocal.withInitial(() -> -1L);
    public static final AtomicLong R_REGIONS = new AtomicLong(), R_READS = new AtomicLong(), R_FILTERED = new AtomicLong(),
            R_SKIPPED = new AtomicLong(), R_MISMATCH = new AtomicLong();
    static {
        if (REGION_CHECK) {
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println("SCANTK_RUST_REGION mode=check regions="
                    + R_REGIONS + " reads=" + R_READS + " filtered=" + R_FILTERED + " skipped=" + R_SKIPPED
                    + " mismatch=" + R_MISMATCH)));
        }
    }

    /** callRegion, after the genotyping reads: have Rust hold its own (rs_lean_geno) for this region. */
    static void regionReads(final org.broadinstitute.hellbender.engine.AssemblyRegion region,
                            final org.broadinstitute.hellbender.engine.AssemblyRegion forGenotyping,
                            final org.broadinstitute.hellbender.utils.genotyper.SampleList samples,
                            final htsjdk.samtools.SAMFileHeader header, final int minMq, final boolean keepRG) {
        REGION_READY.set(-1L);
        RECS.remove();
        LINES.remove();
        final io.github.jluquette.scantk.hc.ScantkRustFinalize.Lean lean = io.github.jluquette.scantk.hc.ScantkRustFinalize.LEAN.get();
        if (lean == null || lean.region != region || keepRG) {
            return;
        }
        if (SAMPLES_SET.putIfAbsent(lean.rr, Boolean.TRUE) == null) {
            final java.io.ByteArrayOutputStream ids = new java.io.ByteArrayOutputStream();
            final List<Integer> idx = new ArrayList<>();
            for (final htsjdk.samtools.SAMReadGroupRecord rg : header.getReadGroups()) {
                final int k = samples.indexOfSample(rg.getSample());
                if (k >= 0) {
                    ids.writeBytes(rg.getId().getBytes(java.nio.charset.StandardCharsets.UTF_8));
                    ids.write(0);
                    idx.add(k);
                }
            }
            lean.rr.setSamples(ids.toByteArray(), toArray(idx));
        }
        if (lean.rr.leanGeno(lean.token, forGenotyping.getPaddedSpan().getStart(), forGenotyping.getPaddedSpan().getEnd(), minMq) != null) {
            REGION_READY.set(lean.token);
        }
    }

    /** The region header for rs_lean_region (see rust/hc/src/source.rs). */
    static int[] regionHeader(final double log10Mismap, final boolean symmetric, final double errRate, final boolean dynamic,
                              final SWParameters sw, final ScantkEngineContext ctx, final List<Haplotype> haps) {
        final List<Integer> h = new ArrayList<>();
        bits(h, log10Mismap);
        h.add(symmetric ? 1 : 0);
        bits(h, errRate);
        h.add(dynamic ? 1 : 0);
        h.addAll(Arrays.asList(sw.getMatchValue(), sw.getMismatchPenalty(), sw.getGapOpenPenalty(), sw.getGapExtendPenalty()));
        // 4f: ScantkLowMq's scoring minimum (-1: none) and its trim's padded span (the reference haplotype's)
        final ScantkLowMq.State low = ctx == null ? null : ctx.lowMq;
        Locatable refLoc = null;
        for (final Haplotype hap : haps) {
            if (hap.isReference()) {
                refLoc = hap.getGenomeLocation();
            }
        }
        h.add(low == null ? -1 : low.cfg.scoringMin);
        h.add(refLoc == null ? 0 : refLoc.getStart());
        h.add(refLoc == null ? 0 : refLoc.getEnd());
        return toArray(h);
    }

    private static String cigarString(final int[] out, final int o, final int n) {
        final StringBuilder sb = new StringBuilder();
        for (int k = 0; k < n; k++) {
            sb.append(out[o + k] >>> 4).append((char) htsjdk.samtools.CigarOperator.enumToCharacter(htsjdk.samtools.CigarOperator.binaryToEnum(out[o + k] & 0xf)));
        }
        return sb.toString();
    }

    /** Compares Rust's reads, likelihoods and filtered reads with the engine's; returns the offset after. */
    static int regionCompare(final Gls g, final int[] out,
                             final org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods<org.broadinstitute.hellbender.utils.read.GATKRead, Haplotype> lk) {
        R_REGIONS.incrementAndGet();
        int o = 0;
        final int ns = out[o++];
        final int nh = lk.numberOfAlleles();
        String diff = null;
        for (int s = 0; s < ns; s++) {
            final List<org.broadinstitute.hellbender.utils.read.GATKRead> ev = lk.sampleEvidence(s);
            final int nk = out[o++];
            R_READS.addAndGet(nk);
            if (nk != ev.size() && diff == null) {
                diff = "sample " + s + ": " + nk + " reads in Rust, " + ev.size() + " in GATK";
            }
            for (int r = 0; r < nk; r++) {
                final int nl = out[o++];
                final StringBuilder name = new StringBuilder();
                for (int k = 0; k < nl; k++) {
                    name.append((char) out[o++]);
                }
                final int start = out[o], end = out[o + 1], nc = out[o + 2];
                final String rust = name + " " + start + "-" + end + " " + cigarString(out, o + 3, nc);
                o += 3 + nc;
                final org.broadinstitute.hellbender.utils.read.GATKRead gr = r < ev.size() ? ev.get(r) : null;
                final String gatk = gr == null ? "-" : gr.getName() + " " + gr.getStart() + "-" + gr.getEnd() + " " + gr.getCigar();
                if (!rust.equals(gatk) && diff == null) {
                    diff = "read " + r + ": Rust " + rust + ", GATK " + gatk;
                }
                for (int h = 0; h < nh; h++) {
                    final double x = dbl(out, o);
                    o += 2;
                    if (gr != null && diff == null && Double.doubleToRawLongBits(x) != Double.doubleToRawLongBits(lk.sampleMatrix(s).get(h, r))) {
                        diff = "read " + gr.getName() + " haplotype " + h + ": Rust " + x + ", GATK " + lk.sampleMatrix(s).get(h, r);
                    }
                }
            }
            final int nf = out[o++];
            R_FILTERED.addAndGet(nf);
            final List<String> rf = new ArrayList<>(), gf = new ArrayList<>();
            for (int r = 0; r < nf; r++) {
                final int nl = out[o++];
                final StringBuilder name = new StringBuilder();
                for (int k = 0; k < nl; k++) {
                    name.append((char) out[o++]);
                }
                rf.add(name.toString());
            }
            for (final org.broadinstitute.hellbender.utils.read.GATKRead fr : lk.filteredSampleEvidence(s)) {
                gf.add(fr.getName());
            }
            if (!rf.equals(gf) && diff == null) {
                diff = "filtered reads: Rust " + rf + ", GATK " + gf;
            }
        }
        if (diff != null && R_MISMATCH.incrementAndGet() <= 10) {
            System.err.println("scantk.rustRegion mismatch in " + g.where + ": " + diff);
        }
        return o;
    }

    /** Rust's per-site results for one region: loc -> per sample "kept PL,PL,...". */
    public static final class Gls {
        final java.util.Map<Integer, List<String>> rust = new java.util.HashMap<>();
        final java.util.Map<Integer, RustCall> calls = new java.util.HashMap<>();
        final java.util.Map<Integer, String> annots = new java.util.HashMap<>();
        final List<String> phased = new ArrayList<>();
        final Locatable where;
        boolean error;
        Gls(final Locatable where) {
            this.where = where;
        }
    }

    static Gls glsBegin(final List<Haplotype> haps,
                        final org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods<org.broadinstitute.hellbender.utils.read.GATKRead, Haplotype> lk,
                        final byte[] ref, final Locatable refLoc, final Locatable win, final int maxMnp, final int margin,
                        final int contigLen, final boolean nonRef, final CallArgs ca) {
        return glsBegin(haps, lk, ref, refLoc, win, maxMnp, margin, contigLen, nonRef, ca, null);
    }

    static Gls glsBegin(final List<Haplotype> haps,
                        final org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods<org.broadinstitute.hellbender.utils.read.GATKRead, Haplotype> lk,
                        final byte[] ref, final Locatable refLoc, final Locatable win, final int maxMnp, final int margin,
                        final int contigLen, final boolean nonRef, final CallArgs ca, final int[] regionHeader) {
        if (!haps.equals(lk.alleles())) {
            G_SKIPPED.incrementAndGet();
            return null;
        }
        final io.github.jluquette.scantk.hc.ScantkRustFinalize.Lean lean = regionHeader == null ? null
                : io.github.jluquette.scantk.hc.ScantkRustFinalize.LEAN.get();
        final boolean region = lean != null && ca != null && REGION_READY.get() == lean.token;
        if (regionHeader != null && !region) {
            R_SKIPPED.incrementAndGet();
        }
        REGION_READY.set(-1L);   // one use per region
        final Gls g = new Gls(win);
        final int ns = lk.numberOfSamples();
        final List<Integer> ints = new ArrayList<>(Arrays.asList(haps.size(), refLoc.getStart(), maxMnp, ref.length,
                win.getStart(), win.getEnd(), margin, contigLen, nonRef ? 1 : 0, ns));
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        bytes.writeBytes(ref);
        haplotypes(haps, ints, bytes);
        int nd = 0;
        for (int s = 0; s < ns && !region; s++) {
            nd += lk.sampleEvidenceCount(s) * haps.size();
        }
        final java.nio.ByteBuffer bb = java.nio.ByteBuffer.allocate(8 * nd).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        for (int s = 0; s < ns; s++) {
            if (region) {   // 4d (vi): Rust uses its own reads and likelihoods
                ints.add(0);
                continue;
            }
            final List<org.broadinstitute.hellbender.utils.read.GATKRead> ev = lk.sampleEvidence(s);
            ints.add(ev.size());
            for (final org.broadinstitute.hellbender.utils.read.GATKRead r : ev) {
                ints.add(r.getStart());
                ints.add(r.getEnd());
            }
            final org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix<org.broadinstitute.hellbender.utils.read.GATKRead, Haplotype> m = lk.sampleMatrix(s);
            for (int h = 0; h < haps.size(); h++) {
                for (int r = 0; r < ev.size(); r++) {
                    bb.putDouble(m.get(h, r));
                }
            }
        }
        bytes.writeBytes(bb.array());
        if (ca != null) {
            final org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection ga = ca.sc.genotypeArgs;
            ints.addAll(Arrays.asList(ca.contig, ca.sc.annotateAllSitesWithPLs ? 1 : 0,
                    ca.sc.outputMode == org.broadinstitute.hellbender.tools.walkers.genotyper.OutputMode.EMIT_ALL_ACTIVE_SITES ? 1 : 0,
                    ca.sc.outputMode == org.broadinstitute.hellbender.tools.walkers.genotyper.OutputMode.EMIT_ALL_CONFIDENT_SITES ? 1 : 0,
                    ca.refConf ? 1 : 0, ga.maxAlternateAlleles));
            bits(ints, ga.snpHeterozygosity);
            bits(ints, ga.indelHeterozygosity);
            bits(ints, ga.heterozygosityStandardDeviation);
            bits(ints, ga.standardConfidenceForCalling);
            ints.add(ca.given.size());
            for (final org.broadinstitute.hellbender.utils.haplotype.Event e : ca.given) {
                final byte[] r = e.refAllele().getBases(), a = e.altAllele().getBases();
                ints.add(r.length);
                ints.add(a.length);
                bytes.writeBytes(r);
                bytes.writeBytes(a);
            }
            for (final Haplotype h : haps) {
                ints.add(h.isReference() ? 1 : 0);
            }
            ints.add(ScantkPairs.ON ? 1 : 0);   // 4e: --count-pairs-once
        }
        final int[] out;
        if (region) {
            final int[] hi = toArray(ints);
            final int[] all = new int[regionHeader.length + hi.length];
            System.arraycopy(regionHeader, 0, all, 0, regionHeader.length);
            System.arraycopy(hi, 0, all, regionHeader.length, hi.length);
            out = lean.rr.leanRegion(lean.token, all, bytes.toByteArray());
            if (out.length > 0 && out[0] == -3) {   // not possible in Rust: the other checks run on GATK's data
                R_SKIPPED.incrementAndGet();
                return glsBegin(haps, lk, ref, refLoc, win, maxMnp, margin, contigLen, nonRef, ca, null);
            }
        } else {
            out = RustReads.gls(toArray(ints), bytes.toByteArray());
        }
        if (out.length > 0 && out[0] < 0) {
            g.error = true;
            return g;
        }
        int o = 0;
        if (region) {
            o = regionCompare(g, out, lk);
        }
        if (ca != null) {   // 4f (ii): Rust's records for the whole region (-1: none)
            final int nrec = out[o++];
            if (nrec >= 0) {
                final List<String> recs = new ArrayList<>(nrec);
                for (int k = 0; k < nrec; k++) {
                    final int pos = out[o++];
                    if (out[o++] == 1) {
                        recs.add(pos + " C");
                        continue;
                    }
                    final String rec = pos + " R " + out[o] + "," + out[o + 1] + " " + out[o + 2] + " " + out[o + 3] + " "
                            + out[o + 4] + "," + out[o + 5] + "," + out[o + 6];
                    final int l0 = out[o + 7], l1 = out[o + 8];
                    recs.add(l0 == Integer.MIN_VALUE ? rec : rec + " MM=" + (out[o] + l0) + "," + (out[o + 1] + l1) + ";" + (out[o + 2] + l0 + l1));
                    o += 9;
                }
                // 4g: the region's VCF lines
                final int tl = out[o++];
                final char[] text = new char[tl];
                for (int k = 0; k < tl; k++) {
                    text[k] = (char) out[o++];
                }
                if (region) {
                    RECS.set(recs);
                    LINES.set(new String(text));
                }
            }
        }
        if (ca != null) {   // 4d (v): Rust's emitted calls after trimming and phasing
            final int nc = out[o++];
            final List<String> ids = new ArrayList<>();
            for (int c = 0; c < nc; c++) {
                final int start = out[o++];
                final int na = out[o++];
                final List<String> al = new ArrayList<>();
                for (int k = 0; k < na; k++) {
                    final int len = out[o++];
                    final StringBuilder sb = new StringBuilder();
                    for (int b = 0; b < len; b++) {
                        sb.append((char) out[o++]);
                    }
                    al.add(sb.toString());
                }
                final boolean ph = out[o++] != 0;
                final String pgt = out[o++] != 0 ? "0|1" : "1|0";
                final int ps = out[o++];
                final int first = out[o++];
                ids.add(start + "_" + al.get(0) + "_" + al.get(1));
                final String pid = ph ? ids.get(first) : "-";
                final List<String> gts = new ArrayList<>();
                for (int s = 0; s < ns; s++) {
                    gts.add(out[o] + (ph ? "|" : "/") + out[o + 1] + ":" + pid + ":" + (ph ? pgt : "-") + ":" + (ph ? ps : "-"));
                    o += 2;
                }
                g.phased.add(start + " " + String.join(",", al) + " " + gts);
            }
        }
        while (o < out.length) {
            final int loc = out[o++];
            final List<String> per = new ArrayList<>();
            for (int s = 0; s < ns; s++) {
                final StringBuilder sb = new StringBuilder();
                sb.append(out[o++]).append(' ');
                final int np = out[o++];
                for (int k = 0; k < np; k++) {
                    sb.append(k == 0 ? "" : ",").append(out[o++]);
                }
                per.add(sb.toString());
            }
            g.rust.put(loc, per);
            if (ca != null) {
                final int flag = out[o++];
                if (flag == -2) {
                    g.calls.put(loc, new RustCall("error", null, Double.NaN));
                } else if (flag == 0) {
                    g.calls.put(loc, new RustCall("null", null, Double.NaN));
                } else {
                    final int na = out[o++];
                    final int[] idx = new int[na];
                    for (int k = 0; k < na; k++) {
                        idx[k] = out[o++];
                    }
                    final double q = dbl(out, o);
                    o += 2;
                    final boolean lq = out[o++] != 0;
                    final List<String> gts = new ArrayList<>();
                    for (int s = 0; s < ns; s++) {
                        final StringBuilder sb = new StringBuilder();
                        sb.append(out[o]).append('/').append(out[o + 1]).append(':').append(out[o + 2]).append(':');
                        final int np = out[o + 3];
                        o += 4;
                        for (int k = 0; k < np; k++) {
                            sb.append(k == 0 ? "" : ",").append(out[o++]);
                        }
                        gts.add(sb.toString());
                    }
                    final int nm = out[o++];
                    final List<Integer> mleac = new ArrayList<>();
                    final List<Double> mleaf = new ArrayList<>();
                    for (int k = 0; k < nm; k++) {
                        mleac.add(out[o++]);
                        mleaf.add(dbl(out, o));
                        o += 2;
                    }
                    final int alen = out[o++];
                    if (alen > 0) {
                        final StringBuilder sb = new StringBuilder(alen);
                        for (int k = 0; k < alen; k++) {
                            sb.append((char) out[o++]);
                        }
                        g.annots.put(loc, sb.toString());
                    }
                    g.calls.put(loc, new RustCall(callString(null, lq ? "LowQual" : "", gts,
                            nm > 0 ? "MLEAC,MLEAF" : "", nm > 0 ? mleac : null, nm > 0 ? mleaf : null), idx, q));
                }
            }
        }
        return g;
    }

    static void glsSite(final Gls g, final int loc,
                        final org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods<org.broadinstitute.hellbender.utils.read.GATKRead, htsjdk.variant.variantcontext.Allele> ra,
                        final htsjdk.variant.variantcontext.GenotypesContext gts) {
        G_SITES.incrementAndGet();
        final List<String> gatk = new ArrayList<>();
        for (int s = 0; s < gts.size(); s++) {
            final int[] pl = gts.get(s).getPL();
            final StringBuilder sb = new StringBuilder();
            sb.append(ra.sampleEvidenceCount(s)).append(' ');
            for (int k = 0; pl != null && k < pl.length; k++) {
                sb.append(k == 0 ? "" : ",").append(pl[k]);
            }
            gatk.add(sb.toString());
        }
        G_GENOTYPES.addAndGet(gts.size());
        final List<String> rust = g.error ? null : g.rust.get(loc);
        if (!gatk.equals(rust) && G_MISMATCH.incrementAndGet() <= 10) {
            System.err.println("scantk.rustGls mismatch at " + g.where.getContig() + ":" + loc + ": GATK " + gatk + ", Rust "
                    + (g.error ? "error" : rust));
        }
    }
}
