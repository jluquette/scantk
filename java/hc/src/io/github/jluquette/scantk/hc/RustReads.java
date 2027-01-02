package io.github.jluquette.scantk.hc;

import java.io.ByteArrayInputStream;
import java.util.ArrayDeque;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;

import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import org.broadinstitute.hellbender.engine.ReadsDataSource;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

/**
 * Reads from native code (htslib, through the Rust launcher scantk-hc-rs) instead of htsjdk: piece A of
 * the Rust hc (docs/notes/rust-hc.md). The launcher registers the natives; -Dscantk.rustReads=true makes
 * every hc worker use this source. A test switch, not a user option.
 */
public final class RustReads implements ReadsDataSource {

    public static final boolean ON = Boolean.getBoolean("scantk.rustReads");

    private static native long nOpen(String path, String ref);
    private static native void nConfigure(long h, int[] min, int[] max, int target);
    private static native int[] nKept(long h, int branch, int from);
    private static native void nSetConsts(long h, double[] d, int nj, int[] b);
    private static native int nActivity(long h, int branch, int pos, byte ref, double[] out);
    private static native int nQueryMulti(long h, String[] regions);
    private static native byte[] nNext(long h);
    private static native void nSetRegionArgs(long h, int[] b, double threshold, double[] kernel);
    private static native int nShard(long h, String contig, long[] ivs, long[] forced);
    private static native int[] nNextRegion(long h, int k);
    private static native int[] nLeanNext(long h, int k, int low);
    private static native byte[] nLeanReads(long h);
    private static native byte[] nLeanFinal(long h);
    private static native byte[] nLeanTrim(long h, long token, int start, int end);
    private static native void nSetSamples(long h, byte[] ids, int[] idx);
    private static native int[] nLeanGeno(long h, long token, int start, int end, int minMq);
    private static native int[] nLeanRegion(long h, long token, int[] ints, byte[] bytes);
    private static native long[] nReach(long h, boolean set, long a, long b);
    private static native void nSetRcConsts(long h, double[] d, int[] b, byte[] t);
    private static native int nSetDbsnp(long h, String path);
    private static native void nSetFlow(long h, int[] ints, String alleles);
    private static native byte[] nFlow(long h, long token);
    private static native int nLikInit(int[] ints, byte[] cache);
    private static native int nLik(int[] ints, byte[] bases, byte[] quals, byte[] bi, byte[] bd, int[] hlens, byte[] haps,
                                   double[] out, byte[] qualsOut);

    /** Stage 3: read likelihoods' settings (rust/hc/src/lik.rs rs_lik_init); the kernel (2 AVX-512, 1 AVX) or < 0. */
    public static int likInit(final int[] ints, final byte[] cache) {
        return nLikInit(ints, cache);
    }

    private static native int[] nRealign(int[] ints, byte[] bytes);
    private static native int[] nEvents(int[] ints, byte[] bytes);

    /** Stage 4a: haplotype event maps (rust/hc/src/geno.rs). */
    public static int[] events(final int[] ints, final byte[] bytes) {
        return nEvents(ints, bytes);
    }

    private static native int[] nTrim(int[] ints, byte[] bytes);
    private static native int[] nSites(int[] ints, byte[] bytes);
    private static native int[] nGls(int[] ints, byte[] bytes);

    /** Stage 4d (ii)-(iii): per-site, per-sample reads kept and PLs (rust/hc/src/geno.rs). */
    public static int[] gls(final int[] ints, final byte[] bytes) {
        return nGls(ints, bytes);
    }

    /** Stage 4d (i): merged alleles and allele -> haplotype maps per event start (rust/hc/src/geno.rs). */
    public static int[] sites(final int[] ints, final byte[] bytes) {
        return nSites(ints, bytes);
    }

    /** Stage 4b: variation events and AssemblyRegionTrimmer's spans (rust/hc/src/geno.rs). */
    public static int[] trim(final int[] ints, final byte[] bytes) {
        return nTrim(ints, bytes);
    }


    /** Stage 3, piece C: reads realigned to their best haplotypes (rust/hc/src/realign.rs). */
    public static int[] realign(final int[] ints, final byte[] bytes) {
        return nRealign(ints, bytes);
    }

    /** Stage 3: one sample's read likelihoods (rust/hc/src/lik.rs likelihoods). */
    public static void lik(final int[] ints, final byte[] bases, final byte[] quals, final byte[] bi, final byte[] bd,
                           final int[] hlens, final byte[] haps, final double[] out, final byte[] qualsOut) {
        nLik(ints, bases, quals, bi, bd, hlens, haps, out, qualsOut);
    }

    private static native int nRefConfGiven(long h, int[] ints, int[] cig, byte[] bases, byte[] quals, int spanStart,
                                            int spanEnd, int padStart, byte[] ref, int[] out);
    private static native int nRefConf(long h, int[] hi, int[] lo, int spanStart, int spanEnd, int padStart, int padEnd,
                                       byte[] ref, int[] out);
    private static native void nClose(long h);
    private static native int nAsmInit(int[] ints, double[] log10);
    private static native byte[] nAsm(byte[] ref, byte[] bases, byte[] quals, int[] lens, int[] samples, boolean trace);

    /** Stage 2: the Rust assembler's settings (rust/hc/src/asm/mod.rs, rs_asm_init); 0 or <0. */
    public static int asmInit(final int[] ints, final double[] log10) { return nAsmInit(ints, log10); }

    /** Stage 2: one region's assembly by the Rust assembler (encoded as rs_asm describes). */
    public static byte[] asm(final byte[] ref, final byte[] bases, final byte[] quals, final int[] lens, final int[] samples,
                             final boolean trace) {
        return nAsm(ref, bases, quals, lens, samples, trace);
    }

    private final SAMFileHeader header;
    private volatile long handle;
    private long generation;   // the current query; an iterator of an earlier query is over (the native side moved on)

    public RustReads(final List<String> paths, final String ref, final SAMFileHeader header) {
        if (paths.size() != 1) {
            throw new IllegalArgumentException("scantk.rustReads: exactly one -I, not " + paths.size());
        }
        this.header = header;
        this.handle = nOpen(paths.get(0), ref);
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: htslib cannot open " + paths.get(0) + " (with its index)");
        }
    }

    private List<SimpleInterval> bounds;   // setTraversalBounds, for iterator()

    @Override
    public Iterator<GATKRead> query(final SimpleInterval iv) {
        return query(java.util.Collections.singletonList(iv));
    }

    /** Reads overlapping any of the intervals, each once, in coordinate order (as htsjdk's multi-interval query). */
    private Iterator<GATKRead> query(final List<SimpleInterval> ivs) {
        final String[] regs = new String[ivs.size()];
        for (int i = 0; i < regs.length; i++) {
            final SimpleInterval iv = ivs.get(i);
            final String c = iv.getContig();
            regs[i] = (c.indexOf(':') >= 0 ? "{" + c + "}" : c) + ":" + iv.getStart() + "-" + iv.getEnd();
        }
        final int rc = nQueryMulti(h(), regs);
        if (rc != 0) {
            throw new IllegalStateException("scantk.rustReads: query " + ivs + " failed (" + rc + ")");
        }
        final long gen = ++generation;
        return new Iterator<GATKRead>() {
            private final ArrayDeque<GATKRead> q = new ArrayDeque<>();
            private boolean end;
            private int index;

            private void fill() {
                while (q.isEmpty() && !end) {
                    if (gen != generation) {
                        throw new IllegalStateException("scantk.rustReads: an iterator used after a newer query");
                    }
                    final byte[] b = nextBatch();
                    if (b == null) {
                        end = true;
                        return;
                    }
                    for (final GATKRead r : decode(b, 0)) {
                        r.setTransientAttribute(INDEX, index++);
                        q.add(r);
                    }
                }
            }

            @Override public boolean hasNext() { fill(); return !q.isEmpty(); }

            @Override public GATKRead next() {
                fill();
                if (q.isEmpty()) {
                    throw new NoSuchElementException();
                }
                return q.poll();
            }
        };
    }

    /** The transient attribute holding a read's index in its query (for the branch checks). */
    private static final String INDEX = "scantk.rustReads.index";

    /** Branch k: reads with min[k] <= MAPQ < max[k] that pass HaplotypeCaller's standard filters; target: reads per start (0: all). */
    public void configure(final int[] min, final int[] max, final int target) {
        nConfigure(h(), min, max, target);
    }

    /** Piece B: checks that `it` (branch k after GATK's filters and downsampling) yields the reads Rust kept, in order. */
    public Iterator<GATKRead> check(final Iterator<GATKRead> it, final int k, final String label) {
        final long gen = generation;
        return new Iterator<GATKRead>() {
            private int pos;           // reads compared so far
            private int[] have = new int[0];
            private int haveFrom;      // have[0] is Rust's entry haveFrom

            private int expected(final int i) {
                if (i - haveFrom >= have.length) {
                    haveFrom = i;
                    have = kept(k, i);
                }
                return i - haveFrom < have.length ? have[i - haveFrom] : -1;
            }

            @Override public boolean hasNext() {
                final boolean h = it.hasNext();
                if (!h && gen == generation && expected(pos) >= 0) {
                    throw new IllegalStateException("scantk.rustReads check, " + label + ": Rust kept more reads than GATK ("
                            + pos + " compared; Rust's next is read " + expected(pos) + ")");
                }
                return h;
            }

            @Override public GATKRead next() {
                final GATKRead r = it.next();
                if (gen == generation) {
                    final Object x = r.getTransientAttribute(INDEX);
                    final int got = x == null ? -2 : (Integer) x;
                    final int want = expected(pos);
                    if (got != want) {
                        throw new IllegalStateException("scantk.rustReads check, " + label + ": read " + pos + " of the branch is "
                                + r.getName() + " " + r.getContig() + ":" + r.getStart() + " MAPQ " + r.getMappingQuality()
                                + " (query index " + got + "), Rust's is query index " + want);
                    }
                    pos++;
                    CHECKED.incrementAndGet();
                }
                return r;
            }
        };
    }

    private synchronized byte[] nextBatch() {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: read after close");
        }
        return nNext(h());
    }

    private synchronized int[] kept(final int k, final int from) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: check after close");
        }
        return nKept(h(), k, from);
    }

    /** isActive's constants, from GATK (see rust/hc/src/activity.rs Consts). */
    public void setConsts(final double[] d, final int nj, final int[] b) {
        nSetConsts(h(), d, nj, b);
    }

    private final double[] act = new double[3];

    /** Piece C: Rust's isActive state for branch k at pos ([prob, type, value]; the array is reused). */
    public synchronized double[] activity(final int k, final int pos, final byte ref) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: activity after close (thread " + Thread.currentThread().getName() + ")");
        }
        if (nActivity(h(), k, pos, ref, act) != 0) {
            throw new IllegalStateException("scantk.rustReads: activity without constants");
        }
        return act;
    }

    /** Piece E: region settings (padding, min, max, max propagation, filter size), threshold, band-pass kernel. */
    public synchronized void setRegionArgs(final int[] b, final double threshold, final double[] kernel) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: setRegionArgs after close");
        }
        nSetRegionArgs(h(), b, threshold, kernel);
    }

    /** Piece E: the current query's traversal intervals and forced-allele spans (start, end pairs; one contig). */
    public synchronized void shard(final String contig, final long[] ivs, final long[] forced) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: shard after close");
        }
        if (nShard(h(), contig, ivs, forced) != 0) {
            throw new IllegalStateException("scantk.rustReads: shard on " + contig + " failed (unknown contig or no reference index)");
        }
    }

    /** Piece E: branch k's next region: [1, start, end, active, padded start, padded end, n, read indices...] or [0]. */
    public synchronized int[] nextRegion(final int k) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: nextRegion after close");
        }
        return nNextRegion(h(), k);
    }

    /** Lean mode (scantk.rustLean, tests): Rust reads, builds regions and computes inactive regions' records. */
    public static final boolean LEAN = ON && Boolean.getBoolean("scantk.rustLean");

    /** Lean mode: branch k's next region (see rust/hc/src/source.rs rs_lean_next); low: -1 for none. */
    public synchronized int[] leanNext(final int k, final int low) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: leanNext after close");
        }
        return nLeanNext(h(), k, low);
    }

    /** Lean mode: the last active region's reads then its lower-MAPQ reads (nHi + nLo records). */
    public synchronized List<GATKRead> leanReads() {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: leanReads after close");
        }
        return decode(nLeanReads(h()), 0);
    }

    /** Stage 4c: read-group ids (each NUL-terminated) and their sample indices. */
    public synchronized void setSamples(final byte[] ids, final int[] idx) {
        nSetSamples(h(), ids, idx);
    }

    /** Stage 4c: rs_lean_geno's classes of the reads trimmed to [start, end]; null: another token or sample. */
    public synchronized int[] leanGeno(final long token, final int start, final int end, final int minMq) {
        return nLeanGeno(h(), token, start, end, minMq);
    }

    /** Stage 4d (vi): the genotyping engine on Rust's own reads (rs_lean_region in rust/hc/src/source.rs). */
    public synchronized int[] leanRegion(final long token, final int[] ints, final byte[] bytes) {
        return nLeanRegion(h(), token, ints, bytes);
    }

    /** rs_lean_final's result: the finalized reads and the token rs_lean_trim needs. */
    public static final class Final {
        public final List<GATKRead> reads;
        public final long token;
        Final(final List<GATKRead> reads, final long token) {
            this.reads = reads;
            this.token = token;
        }
    }

    /**
     * BAM records from b[from..]. Stops when the bytes run out rather than at decode()'s null: htsjdk reaches
     * that through an EOF exception with a formatted message (~3% of Java samples, three lists a region).
     */
    private List<GATKRead> decode(final byte[] b, final int from) {
        final List<GATKRead> out = new java.util.ArrayList<>();
        final BAMRecordCodec codec = new BAMRecordCodec(header);
        final ByteArrayInputStream in = new ByteArrayInputStream(b, from, b.length - from);
        codec.setInputStream(in);
        while (in.available() > 0) {
            final SAMRecord r = codec.decode();
            if (r == null) {
                break;
            }
            r.setValidationStringency(ValidationStringency.SILENT);
            out.add(new SAMRecordToGATKReadAdapter(r));
        }
        return out;
    }

    /** Lean mode: the last active region's reads after GATK's finalizeRegion; null: finalize in Java. */
    public synchronized Final leanFinal() {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: leanFinal after close");
        }
        final byte[] b = nLeanFinal(h());
        if (b == null) {
            return null;
        }
        final long token = java.nio.ByteBuffer.wrap(b, 0, 8).order(java.nio.ByteOrder.LITTLE_ENDIAN).getLong();
        return new Final(decode(b, 8), token);
    }

    /**
     * Lean mode: AssemblyRegion.trim's reads for leanFinal's reads (token, fin), clipped to [start, end]: fin's
     * own objects where hardClipToRegion leaves a read as it is (as GATK), new records where it clips;
     * null: trim in Java.
     */
    public synchronized List<GATKRead> leanTrim(final long token, final List<GATKRead> fin, final int start, final int end) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: leanTrim after close");
        }
        final byte[] b = nLeanTrim(h(), token, start, end);
        if (b == null) {
            return null;
        }
        final java.nio.ByteBuffer bb = java.nio.ByteBuffer.wrap(b).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        final int n = bb.getInt();
        final int[] ix = new int[n];
        for (int i = 0; i < n; i++) {
            ix[i] = bb.getInt();
        }
        final List<GATKRead> clipped = decode(b, 4 + 4 * n);
        final List<GATKRead> out = new java.util.ArrayList<>(n);
        for (final int i : ix) {
            out.add(i >= 0 ? fin.get(i) : clipped.get(-i - 1));
        }
        return out;
    }

    /** Unit cut bookkeeping in Rust: set the unit's and the next unit's padStart (0: none). */
    public synchronized void setReach(final int padStart, final int nextPadStart) {
        nReach(h(), true, padStart, nextPadStart);
    }

    /** [reach, next reach] over the raw reads Rust has read so far. */
    public synchronized long[] reach() {
        return nReach(h(), false, 0, 0);
    }

    /** Piece E checks: regions compared (all equal, or the run stops). */
    public static final java.util.concurrent.atomic.AtomicLong REGIONS = new java.util.concurrent.atomic.AtomicLong();

    /** 4g (ii): the settings of Rust's own active-region flow (rust/hc/src/source.rs rs_set_flow). */
    public synchronized void setFlow(final int[] ints, final String alleles) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: setFlow after close");
        }
        nSetFlow(h(), ints, alleles);
    }

    /** 4g (ii): the last active region through Rust's own flow, as VCF text; null where Java's path is needed. */
    public synchronized byte[] flow(final long token) {
        return nFlow(h(), token);
    }

    /** 4e: the --dbsnp VCF, for rsIDs on Rust's variant records (rust/hc/src/dbsnp.rs). */
    public synchronized void setDbsnp(final String path) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: setDbsnp after close");
        }
        if (nSetDbsnp(h(), path) != 0) {
            throw new IllegalStateException("scantk.rustReads: cannot open the dbSNP VCF " + path);
        }
    }

    /** Piece D: the reference model's constants (see rust/hc/src/source.rs rs_set_rc_consts). */
    public synchronized void setRcConsts(final double[] d, final int[] b, final byte[] t) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: setRcConsts after close");
        }
        nSetRcConsts(h(), d, b, t);
    }

    /**
     * Piece D: Rust's reference records for an inactive region, 9 ints per span position (AD ref, AD non-ref,
     * DP, GQ, PL x3, lower-MAPQ AD ref and non-ref). hi/lo: query indices (lo null: no lower-MAPQ reads).
     */
    public synchronized int[] refConf(final int[] hi, final int[] lo, final int spanStart, final int spanEnd,
                                      final int padStart, final int padEnd, final byte[] ref) {
        if (handle == 0) {
            throw new IllegalStateException("scantk.rustReads: refConf after close");
        }
        final int[] out = new int[9 * (spanEnd - spanStart + 1)];
        final int rc = nRefConf(h(), hi, lo, spanStart, spanEnd, padStart, padEnd, ref, out);
        if (rc != 0) {
            throw new IllegalStateException("scantk.rustReads: refConf failed (" + rc + ")");
        }
        return out;
    }

    /**
     * ScantkRefConf: Rust's reference records for given reads (in GATK's pileup order), 7 ints per span position
     * (AD ref, AD non-ref, DP, GQ, PL x3). ints: 6 per read (start, flags, MAPQ, mate start, fragment length,
     * cigar elements); cig: length << 4 | BAM op; bases and quals concatenated; ref: the padded span's.
     */
    public synchronized int[] refConfGiven(final int[] ints, final int[] cig, final byte[] bases, final byte[] quals,
                                           final int spanStart, final int spanEnd, final int padStart, final byte[] ref) {
        final int[] out = new int[7 * (spanEnd - spanStart + 1)];
        final int rc = nRefConfGiven(h(), ints, cig, bases, quals, spanStart, spanEnd, padStart, ref, out);
        if (rc != 0) {
            throw new IllegalStateException("scantk.rustRefConf: refConfGiven failed (" + rc + ")");
        }
        return out;
    }

    /** A read's index in its query (-1: not from this source). */
    public static int index(final GATKRead r) {
        final Object x = r.getTransientAttribute(INDEX);
        return x == null ? -1 : (Integer) x;
    }

    /** Piece D checks: regions and reference records compared (all equal, or the run stops). */
    public static final java.util.concurrent.atomic.AtomicLong REF_REGIONS = new java.util.concurrent.atomic.AtomicLong(),
            REF_RECORDS = new java.util.concurrent.atomic.AtomicLong();

    /** Activity checks: positions compared, equal bit for bit, within 1e-12 (relative), forced (not compared). */
    public static final java.util.concurrent.atomic.AtomicLong ACT_N = new java.util.concurrent.atomic.AtomicLong(),
            ACT_EXACT = new java.util.concurrent.atomic.AtomicLong(), ACT_ULP = new java.util.concurrent.atomic.AtomicLong(),
            ACT_FORCED = new java.util.concurrent.atomic.AtomicLong();

    /** Reads checked so far (all branches). */
    public static final java.util.concurrent.atomic.AtomicLong CHECKED = new java.util.concurrent.atomic.AtomicLong();

    @Override public Iterator<GATKRead> iterator() {
        if (bounds == null || bounds.isEmpty()) {
            throw new UnsupportedOperationException("scantk.rustReads: bounded traversals only");
        }
        return query(bounds);
    }
    @Override public void setTraversalBounds(final List<SimpleInterval> intervals, final boolean traverseUnmapped) {
        if (traverseUnmapped) {
            throw new UnsupportedOperationException("scantk.rustReads: no unmapped reads");
        }
        bounds = intervals == null ? null : new java.util.ArrayList<>(intervals);
    }
    @Override public boolean traversalIsBounded() { return bounds != null && !bounds.isEmpty(); }
    @Override public boolean isQueryableByInterval() { return true; }
    @Override public Iterator<GATKRead> queryUnmapped() {
        throw new UnsupportedOperationException("scantk.rustReads: no unmapped reads");
    }
    @Override public SAMFileHeader getHeader() { return header; }
    @Override public boolean supportsSerialIteration() { return false; }

    /** The native handle; an error (not a crash in native code) once closed, e.g. by a failing run's cleanup. */
    private long h() {
        final long x = handle;
        if (x == 0) {
            throw new IllegalStateException("scantk.rustReads: the native reader is closed");
        }
        return x;
    }

    @Override
    public synchronized void close() {
        if (handle != 0) {
            nClose(handle);
            handle = 0;
        }
    }
}
