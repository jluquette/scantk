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
 * haplotype's event map (start, ref, alt in start order) must equal Rust's.
 */
public final class ScantkRustGeno {
    public static final boolean EVENTS_CHECK = "check".equals(System.getProperty("scantk.rustEvents", ""));
    public static final AtomicLong CALLS = new AtomicLong(), HAPS = new AtomicLong(), EVENTS = new AtomicLong(),
            MISMATCH = new AtomicLong();
    static {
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
}
