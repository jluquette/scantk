package io.github.jluquette.scantk.hc;

import java.io.ByteArrayInputStream;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;

import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SAMTextHeaderCodec;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BufferedLineReader;

/**
 * Java side of the Rust scantk hc (rust/hc), called through an embedded JVM. Stage 1 prototype:
 * the Rust driver reads a region's records with htslib and passes them as BAM-encoded bytes; this
 * class decodes them with htsjdk's BAMRecordCodec. With -Dscantk.rs.compare=true it also reads the
 * region with htsjdk directly and compares every record (SAM text); otherwise it only decodes.
 */
public final class RegionServer {
    private static SAMFileHeader header;
    private static String readsPath, refPath;
    private static final boolean COMPARE = Boolean.getBoolean("scantk.rs.compare");
    private static final ThreadLocal<SamReader> READER = new ThreadLocal<>();

    private RegionServer() {
    }

    public static void init(final byte[] samHeader, final String reads, final String ref) {
        header = new SAMTextHeaderCodec().decode(BufferedLineReader.fromString(new String(samHeader,
                java.nio.charset.StandardCharsets.UTF_8)), "rust");
        readsPath = reads;
        refPath = ref;
    }

    /** Decodes n BAM records; returns n, or -(1 + index of the first record that differs from htsjdk's). */
    public static long region(final String region, final byte[] recs, final int n) {
        final BAMRecordCodec codec = new BAMRecordCodec(header);
        codec.setInputStream(new ByteArrayInputStream(recs));
        final List<SAMRecord> mine = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            final SAMRecord r = codec.decode();
            r.setHeader(header);
            mine.add(r);
        }
        if (!COMPARE) {
            return n;
        }
        SamReader rd = READER.get();
        if (rd == null) {
            rd = SamReaderFactory.makeDefault().referenceSequence(Paths.get(refPath))
                    .validationStringency(ValidationStringency.SILENT).open(Paths.get(readsPath));
            READER.set(rd);
        }
        final String contig = region.substring(0, region.lastIndexOf(':'));
        final String[] se = region.substring(region.lastIndexOf(':') + 1).replace(",", "").split("-");
        int i = 0;
        try (SAMRecordIterator it = rd.queryOverlapping(contig, Integer.parseInt(se[0]), Integer.parseInt(se[1]))) {
            while (it.hasNext()) {
                final SAMRecord theirs = it.next();
                if (i >= n) {
                    System.err.println("RegionServer: " + region + ": htsjdk has more records than htslib (" + n + ")");
                    return -(1 + i);
                }
                final String a = mine.get(i).getSAMString(), b = theirs.getSAMString();
                if (!a.equals(b)) {
                    System.err.println("RegionServer: " + region + " record " + i + " differs\n  htslib: " + a + "  htsjdk: " + b);
                    return -(1 + i);
                }
                i++;
            }
        }
        if (i != n) {
            System.err.println("RegionServer: " + region + ": htsjdk has " + i + " records, htslib " + n);
            return -(1 + i);
        }
        return n;
    }
}
