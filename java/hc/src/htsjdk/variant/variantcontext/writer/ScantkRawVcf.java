package htsjdk.variant.variantcontext.writer;

import htsjdk.samtools.util.LocationAware;
import htsjdk.tribble.SimpleFeature;
import htsjdk.tribble.index.IndexCreator;
import htsjdk.variant.vcf.VCFEncoder;
import java.io.IOException;
import java.io.OutputStream;

/**
 * scantk hc --threads: records encoded on worker threads, written here in order with the bytes and index
 * entries VCFWriter.add would give (index entry at the record's start, then the encoded line). Lives in
 * htsjdk's package for IndexingVariantContextWriter's stream; the index creator and location source are
 * private there (htsjdk 5.0.0), read once by reflection. Only after the header is written.
 */
public final class ScantkRawVcf {
    private final VCFWriter writer;
    private final OutputStream out;
    private final IndexCreator indexer;
    private final LocationAware location;
    private final boolean allowMissing, trailingFormat;

    public ScantkRawVcf(final VariantContextWriter w) {
        if (!(w instanceof VCFWriter)) {
            throw new IllegalArgumentException("scantk: --threads needs a plain VCF writer, got " + w.getClass().getName());
        }
        writer = (VCFWriter) w;
        try {
            final java.lang.reflect.Field fi = IndexingVariantContextWriter.class.getDeclaredField("indexer");
            fi.setAccessible(true);
            indexer = (IndexCreator) fi.get(writer);
            final java.lang.reflect.Field fl = IndexingVariantContextWriter.class.getDeclaredField("locationSource");
            fl.setAccessible(true);
            location = (LocationAware) fl.get(writer);
            final java.lang.reflect.Field fe = VCFWriter.class.getDeclaredField("vcfEncoder");
            fe.setAccessible(true);
            final VCFEncoder e = (VCFEncoder) fe.get(writer);
            final java.lang.reflect.Field fa = VCFEncoder.class.getDeclaredField("allowMissingFieldsInHeader");
            fa.setAccessible(true);
            allowMissing = fa.getBoolean(e);
            final java.lang.reflect.Field ft = VCFEncoder.class.getDeclaredField("outputTrailingFormatFields");
            ft.setAccessible(true);
            trailingFormat = ft.getBoolean(e);
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("scantk: htsjdk VCFWriter internals changed", ex);
        }
        out = writer.getOutputStream();
        if (out instanceof htsjdk.samtools.util.BlockCompressedOutputStream) {
            bgzf = (htsjdk.samtools.util.BlockCompressedOutputStream) out;
            try {
                final Class<?> c = htsjdk.samtools.util.BlockCompressedOutputStream.class;
                bgzfAddress = c.getDeclaredField("mBlockAddress");
                bgzfAddress.setAccessible(true);
                bgzfPending = c.getDeclaredField("numUncompressedBytes");
                bgzfPending.setAccessible(true);
                final java.lang.reflect.Field fc = c.getDeclaredField("codec");
                fc.setAccessible(true);
                bgzfCodec = (htsjdk.samtools.util.BinaryCodec) fc.get(bgzf);
            } catch (final ReflectiveOperationException ex) {
                throw new IllegalStateException("scantk: htsjdk BlockCompressedOutputStream internals changed", ex);
            }
        } else {
            bgzf = null;
        }
        if (indexer != null && location == null) {
            throw new IllegalStateException("scantk: indexing VCF writer without a location source");
        }
    }

    /** BGZF output: the stream and its internals (for addBlocks); null for plain VCF. */
    private final htsjdk.samtools.util.BlockCompressedOutputStream bgzf;
    private java.lang.reflect.Field bgzfAddress, bgzfPending;
    private htsjdk.samtools.util.BinaryCodec bgzfCodec;
    private boolean bgzfFlushed;

    /** Whether the output is BGZF (workers may then compress their records themselves: addBlocks). */
    public boolean isBgzf() {
        return bgzf != null;
    }

    /**
     * Whole BGZF blocks compressed on a worker (Bgzf), written as they are: n records at contig:start-stop,
     * with virtual offsets `rel` relative to the first block (block offset << 16 | offset in block). The
     * index gets each record's offset in the file, as add would give for the same bytes compressed here.
     */
    public void addBlocks(final String contig, final int n, final int[] start, final int[] stop, final long[] rel,
                          final byte[] blocks, final int len) {
        try {
            if (!bgzfFlushed || bgzfPending.getInt(bgzf) != 0) {
                bgzf.flush();   // the header's partial block (and anything else add wrote), so blocks start here
                bgzfFlushed = true;
            }
            final long base = bgzfAddress.getLong(bgzf);
            if (indexer != null) {
                for (int i = 0; i < n; i++) {
                    indexer.addFeature(new SimpleFeature(contig, start[i], stop[i]),
                            ((base + (rel[i] >>> 16)) << 16) | (rel[i] & 0xffff));
                }
            }
            bgzfCodec.writeBytes(blocks, 0, len);
            bgzfAddress.setLong(bgzf, base + len);
        } catch (final IOException ex) {
            throw new htsjdk.samtools.util.RuntimeIOException("scantk: cannot write the VCF", ex);
        } catch (final IllegalAccessException ex) {
            throw new IllegalStateException("scantk: htsjdk BlockCompressedOutputStream internals changed", ex);
        }
    }

    /** An encoder like the writer's (one per thread). */
    public VCFEncoder newEncoder() {
        return new VCFEncoder(new htsjdk.variant.vcf.VCFHeader(writer.mHeader), allowMissing, trailingFormat);   // own header: VCFHeader fills caches lazily
    }

    /** One encoded record (its line and newline) at contig:start-end, as VCFWriter.add writes it. */
    public void add(final String contig, final int start, final int end, final byte[] buf, final int off, final int len) {
        if (indexer != null) {
            indexer.addFeature(new SimpleFeature(contig, start, end), location.getPosition());
        }
        try {
            out.write(buf, off, len);
        } catch (final IOException ex) {
            throw new htsjdk.samtools.util.RuntimeIOException("scantk: cannot write the VCF", ex);
        }
    }
}
