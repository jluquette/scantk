package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;

import htsjdk.samtools.SAMFileHeader;
import io.github.jluquette.scantk.hc.RustReads;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

import java.io.FileOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.atomic.AtomicLong;

/**
 * SCANTK: stage 2 of the Rust hc (docs/notes/rust-hc.md). With -Dscantk.rustAsm=check, every region's local assembly
 * is repeated by the Rust assembler (rust/hc/src/asm, through RustReads' natives; the scantk-hc-rs launcher only) and
 * the haplotype lists compared: bases, reference flag, cigar, score, kmer size and order. Differences are logged to
 * stderr; with -Dscantk.rustAsmDump=FILE the Rust graph dumps of each differing region are appended to FILE.
 */
public final class ScantkRustAsm {
    public static final boolean CHECK = "check".equals(System.getProperty("scantk.rustAsm", ""));
    private static final String DUMP = System.getProperty("scantk.rustAsmDump");
    private static final int LOG10_TABLE = 1 << 17;
    private static volatile boolean inited = false;
    private static final AtomicLong regions = new AtomicLong(), same = new AtomicLong(), differ = new AtomicLong(),
            errors = new AtomicLong(), skipped = new AtomicLong(), nanos = new AtomicLong(), haps = new AtomicLong(),
            multi = new AtomicLong();

    private ScantkRustAsm() { }

    private static synchronized boolean init(final int[] params) {
        if (!inited) {
            final double[] l = new double[LOG10_TABLE];
            for (int i = 0; i < l.length; i++) l[i] = Math.log10(i);
            if (RustReads.asmInit(params, l) != 0) throw new IllegalStateException("rs_asm_init failed");
            Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println(summary())));
            inited = true;
        }
        return true;
    }

    public static String summary() {
        return String.format("SCANTK_RUST_ASM regions %d same %d differ %d errors %d skipped %d haplotypes %d multi %d rust_s %.2f",
                regions.get(), same.get(), differ.get(), errors.get(), skipped.get(), haps.get(), multi.get(), nanos.get() / 1e9);
    }

    /** A haplotype as text (the fields compared). */
    private static String hapString(final boolean isRef, final int kmer, final double score, final byte[] bases, final String cigar) {
        return (isRef ? "R" : "A") + " k" + kmer + " s" + Double.doubleToRawLongBits(score) + "(" + score + ") " + cigar + " "
                + new String(bases, StandardCharsets.US_ASCII);
    }

    static void check(final ReadThreadingAssembler a, final List<GATKRead> reads, final Haplotype refHaplotype,
                      final SAMFileHeader header, final SWParameters dangling, final SWParameters hap,
                      final List<Haplotype> javaHaps, final SimpleInterval refLoc) {
        final int[] params = a.scantkRustAsmParams(dangling, hap);
        if (params == null) { skipped.incrementAndGet(); return; }
        init(params);
        regions.incrementAndGet();
        int tot = 0;
        for (final GATKRead r : reads) tot += r.getLength();
        final byte[] bases = new byte[tot], quals = new byte[tot];
        final int[] lens = new int[reads.size()], samples = new int[reads.size()];
        final Map<String, Integer> ids = new HashMap<>();
        int off = 0;
        for (int i = 0; i < reads.size(); i++) {
            final GATKRead r = reads.get(i);
            final byte[] b = r.getBasesNoCopy(), q = r.getBaseQualitiesNoCopy();
            System.arraycopy(b, 0, bases, off, b.length);
            System.arraycopy(q, 0, quals, off, q.length);
            lens[i] = b.length;
            final String s = ReadUtils.getSampleName(r, header);
            samples[i] = ids.computeIfAbsent(s == null ? "" : s, x -> ids.size());
            off += b.length;
        }
        final List<String> java = new ArrayList<>();
        for (final Haplotype h : javaHaps) {
            java.add(hapString(h.isReference(), h.getKmerSize(), h.getScore(), h.getBases(), h.getCigar().toString()));
        }
        final byte[] ref = refHaplotype.getBases();
        List<String> rust;
        String dumps = "";
        try {
            final long t0 = System.nanoTime();
            final byte[] out = RustReads.asm(ref, bases, quals, lens, samples, false);
            nanos.addAndGet(System.nanoTime() - t0);
            rust = decode(out, null);
        } catch (final IllegalStateException e) {
            errors.incrementAndGet();
            rust = List.of("ERROR " + e.getMessage());
        }
        haps.addAndGet(java.size());
        if (java.size() > 1) multi.incrementAndGet();
        if (rust.equals(java)) { same.incrementAndGet(); return; }
        differ.incrementAndGet();
        final StringBuilder sb = new StringBuilder("SCANTK_RUST_ASM differ " + refLoc + " reads " + reads.size() + "\n");
        for (final String s : java) sb.append("  java ").append(s.length() > 400 ? s.substring(0, 400) : s).append('\n');
        for (final String s : rust) sb.append("  rust ").append(s.length() > 400 ? s.substring(0, 400) : s).append('\n');
        System.err.print(sb);
        if (DUMP != null) {
            final StringBuilder d = new StringBuilder();
            try {
                decode(RustReads.asm(ref, bases, quals, lens, samples, true), d);
            } catch (final IllegalStateException e) {
                d.append("ERROR ").append(e.getMessage()).append('\n');
            }
            synchronized (ScantkRustAsm.class) {
                try (PrintStream p = new PrintStream(new FileOutputStream(DUMP, true))) {
                    p.print("### " + refLoc + "\n" + sb + d);
                } catch (final IOException e) {
                    throw new IllegalStateException(e);
                }
            }
        }
    }

    private static byte[] bytes(final ByteBuffer b) {
        final byte[] x = new byte[b.getInt()];
        b.get(x);
        return x;
    }

    /** rs_asm's result as hapString lines; the dumps into d (when not null). */
    private static List<String> decode(final byte[] out, final StringBuilder d) {
        final ByteBuffer b = ByteBuffer.wrap(out).order(ByteOrder.LITTLE_ENDIAN);
        final int n = b.getInt();
        final List<String> r = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            final boolean isRef = b.get() != 0;
            final int kmer = b.getInt();
            final double score = b.getDouble();
            final byte[] bases = bytes(b);
            r.add(hapString(isRef, kmer, score, bases, new String(bytes(b), StandardCharsets.US_ASCII)));
        }
        final int nd = b.getInt();
        for (int i = 0; i < nd; i++) {
            final int k = b.getInt();
            final String stage = new String(bytes(b), StandardCharsets.US_ASCII);
            final String text = new String(bytes(b), StandardCharsets.US_ASCII);
            if (d != null) d.append("k").append(k).append(' ').append(stage).append(' ').append(text).append('\n');
        }
        return r;
    }
}
