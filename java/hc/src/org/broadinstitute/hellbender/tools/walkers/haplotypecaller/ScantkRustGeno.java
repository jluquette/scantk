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
}
