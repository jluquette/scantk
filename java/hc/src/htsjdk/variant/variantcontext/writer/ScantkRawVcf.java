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
        if (indexer != null && location == null) {
            throw new IllegalStateException("scantk: indexing VCF writer without a location source");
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
