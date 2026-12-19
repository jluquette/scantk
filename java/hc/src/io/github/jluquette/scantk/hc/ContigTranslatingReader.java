package io.github.jluquette.scantk.hc;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.NoSuchElementException;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordFactory;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.util.zip.InflaterFactory;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.exceptions.UserException;

/**
 * Presents a BAM/CRAM whose sequence dictionary differs in contig order or contig names from the
 * reference as if it had been aligned with the reference's dictionary: the header lists the BAM's
 * contigs in the reference's order under the reference's names, queries are translated back to the
 * file's own contigs, and every record is re-pointed (contig and mate contig) at the new header.
 *
 * Real projects combine BAMs aligned to different builds of one genome version: UCSC hg38.fa sorts
 * contigs chr1, chr10, chr11, ...; the GRCh38 analysis sets run chr1..chr22, X, Y, M; Ensembl names
 * them 1, 2, ..., MT; builds differ in alt, decoy, HLA and EBV contigs. htsjdk's header merger, which
 * reads every cell through one merged source, refuses dictionaries whose common contigs are in
 * different orders. With every BAM in one canonical order (the reference's contigs in its order, then
 * contigs the reference lacks sorted by name) any two dictionaries merge.
 *
 * Each BAM contig is matched to a reference contig by, in order:
 *  1. MD5 (M5 tag), when both sides have one, whatever the names;
 *  2. the same name (a different length is an error: another assembly); equal length but different
 *     MD5s is allowed with a warning, as masked builds (e.g. PAR-masked chrY) differ only in Ns;
 *  3. the same name ignoring a leading "chr" (and MT = M), equal length, when that match is unique.
 * A contig with no match keeps its own name as an extra contig. Output names are always the
 * reference's (-R) names.
 *
 * A BAM already in canonical form (same names, same order) is not wrapped at all.
 * Not translated: contig names inside tags (SA, XA); queryMate is unsupported.
 */
final class ContigTranslatingReader implements SamReader {
    private static final Logger logger = LogManager.getLogger(ContigTranslatingReader.class);
    /** Each file is opened several times (data sources, per-cell rescoring): log about it once. */
    private static final java.util.Set<String> logged = java.util.concurrent.ConcurrentHashMap.newKeySet();

    private static String shortName(final SamReader r) {
        final String d = r.getResourceDescription();
        final java.util.regex.Matcher m = java.util.regex.Pattern.compile("data=[A-Z]+:([^;]+)").matcher(d);
        return m.find() ? new File(m.group(1)).getName() : d;
    }

    private final SamReader inner;
    private final SAMFileHeader header;
    /** file contig name -> canonical name (only for renamed contigs) */
    private final Map<String, String> fileToCanon;
    /** canonical index -> file contig name */
    private final String[] canonToFile;

    private ContigTranslatingReader(final SamReader inner, final SAMFileHeader header, final Map<String, String> fileToCanon,
                                    final String[] canonToFile) {
        this.inner = inner;
        this.header = header;
        this.fileToCanon = fileToCanon;
        this.canonToFile = canonToFile;
    }

    /** A SamReaderFactory that wraps each reader it opens if its dictionary needs translating. */
    static SamReaderFactory factory(final SamReaderFactory inner, final SAMSequenceDictionary reference) {
        return new Factory(inner, reference);
    }

    /**
     * How a file's contigs (a BAM's dictionary, or a VCF's contig header lines) map onto the reference's,
     * by the rules in the class comment: canon is the file's contigs in canonical order under canonical
     * names; fileToCanon holds only the renamed ones.
     */
    static final class Match {
        final List<SAMSequenceRecord> canon;
        final Map<String, String> fileToCanon;
        final Map<String, String> canonToFile = new HashMap<>();
        final List<String> renamed, m5Differ;
        /** same names in the same order: nothing to translate */
        final boolean identity;

        private Match(final List<SAMSequenceRecord> canon, final Map<String, String> fileToCanon, final List<String> renamed,
                      final List<String> m5Differ, final SAMSequenceDictionary file) {
            this.canon = canon;
            this.fileToCanon = fileToCanon;
            this.renamed = renamed;
            this.m5Differ = m5Differ;
            fileToCanon.forEach((x, y) -> canonToFile.put(y, x));
            boolean same = true;
            for (int i = 0; i < canon.size() && same; i++) {
                same = canon.get(i).getSequenceName().equals(file.getSequence(i).getSequenceName());
            }
            identity = same;
        }

        String toCanon(final String fileName) {
            return fileToCanon.getOrDefault(fileName, fileName);
        }

        String toFile(final String canonName) {
            return canonToFile.getOrDefault(canonName, canonName);
        }

        /** null when either dictionary is missing or empty (nothing to match against) */
        static Match of(final SAMSequenceDictionary file, final SAMSequenceDictionary reference, final String desc) {
            if (reference == null || reference.isEmpty() || file == null || file.isEmpty()) {
                return null;
            }
            final Map<String, SAMSequenceRecord> refByM5 = new HashMap<>(), refByName = new HashMap<>();
            final Map<String, List<SAMSequenceRecord>> refByNorm = new HashMap<>();
            for (final SAMSequenceRecord s : reference.getSequences()) {
                final String m5 = m5(s);
                if (m5 != null) {
                    refByM5.putIfAbsent(m5, s);
                }
                refByName.put(s.getSequenceName(), s);
                refByNorm.computeIfAbsent(norm(s.getSequenceName()), k -> new ArrayList<>()).add(s);
            }
            final SAMSequenceRecord[] matchedBy = new SAMSequenceRecord[reference.size()];  // ref index -> BAM record
            final List<SAMSequenceRecord> extras = new ArrayList<>();
            final List<String> renamed = new ArrayList<>(), m5Differ = new ArrayList<>();
            for (final SAMSequenceRecord b : file.getSequences()) {
                SAMSequenceRecord ref = null;
                final String m5 = m5(b);
                if (m5 != null) {
                    ref = refByM5.get(m5);
                }
                if (ref == null) {
                    ref = refByName.get(b.getSequenceName());
                    if (ref != null) {
                        if (!sameLength(ref, b)) {
                            throw new UserException.BadInput(String.format(
                                    "%s: contig %s has length %d, the reference's %s has length %d (another genome version?)",
                                    desc, b.getSequenceName(), b.getSequenceLength(),
                                    ref.getSequenceName(), ref.getSequenceLength()));
                        }
                        if (m5 != null && m5(ref) != null) {
                            m5Differ.add(b.getSequenceName());
                        }
                    }
                }
                if (ref == null) {
                    final List<SAMSequenceRecord> c = refByNorm.get(norm(b.getSequenceName()));
                    if (c != null && c.size() == 1 && sameLength(c.get(0), b)) {
                        ref = c.get(0);
                    }
                }
                if (ref == null) {
                    extras.add(b);
                    continue;
                }
                final int i = ref.getSequenceIndex();
                if (matchedBy[i] != null) {
                    throw new UserException.BadInput(String.format("%s: contigs %s and %s both match the reference's %s",
                            desc, matchedBy[i].getSequenceName(), b.getSequenceName(), ref.getSequenceName()));
                }
                matchedBy[i] = b;
                if (!ref.getSequenceName().equals(b.getSequenceName())) {
                    renamed.add(b.getSequenceName() + "->" + ref.getSequenceName());
                }
            }
            extras.sort((x, y) -> x.getSequenceName().compareTo(y.getSequenceName()));

            final List<SAMSequenceRecord> canon = new ArrayList<>(file.size());
            final Map<String, String> fileToCanon = new HashMap<>();
            for (int i = 0; i < matchedBy.length; i++) {
                if (matchedBy[i] != null) {
                    final String name = reference.getSequence(i).getSequenceName();
                    canon.add(copy(matchedBy[i], name));
                    if (!name.equals(matchedBy[i].getSequenceName())) {
                        fileToCanon.put(matchedBy[i].getSequenceName(), name);
                    }
                }
            }
            for (final SAMSequenceRecord b : extras) {
                if (refByName.containsKey(b.getSequenceName())) {
                    throw new UserException.BadInput(String.format(
                            "%s: contig %s is not the reference's %s, but another contig of this file matched it",
                            desc, b.getSequenceName(), b.getSequenceName()));
                }
                canon.add(copy(b, b.getSequenceName()));
            }
            return new Match(canon, fileToCanon, renamed, m5Differ, file);
        }
    }

    /** The reader itself if it needs no translation, else a translating wrapper. */
    static SamReader wrap(final SamReader r, final SAMSequenceDictionary reference) {
        final Match m = Match.of(r.getFileHeader().getSequenceDictionary(), reference, r.getResourceDescription());
        if (m == null) {
            return r;
        }
        final List<SAMSequenceRecord> canon = m.canon;
        final List<String> renamed = m.renamed, m5Differ = m.m5Differ;
        final Map<String, String> fileToCanon = m.fileToCanon;
        final boolean log = logged.add(r.getResourceDescription());
        if (log && !m5Differ.isEmpty()) {
            logger.warn(String.format("%s: %d contigs have the reference's name and length but another MD5 (masked build?), e.g. %s",
                    shortName(r), m5Differ.size(), m5Differ.get(0)));
        }
        if (m.identity) {
            return r;
        }
        final SAMFileHeader h = r.getFileHeader().clone();
        h.setSequenceDictionary(new SAMSequenceDictionary(canon));
        final String[] canonToFile = new String[canon.size()];
        for (int i = 0; i < canon.size(); i++) {
            canonToFile[i] = m.toFile(canon.get(i).getSequenceName());
        }
        if (log) logger.info(String.format("%s: contigs put in the reference's order%s",
                shortName(r), renamed.isEmpty() ? "" : String.format(" and %d renamed (e.g. %s)",
                        renamed.size(), renamed.get(0))));
        return new ContigTranslatingReader(r, h, fileToCanon, canonToFile);
    }

    private static String m5(final SAMSequenceRecord s) {
        final String m = s.getMd5();
        return m == null ? null : m.trim().toLowerCase(Locale.ROOT).replaceFirst("^0+", "");
    }

    private static String norm(final String name) {
        String n = name.startsWith("chr") ? name.substring(3) : name;
        return n.equals("MT") ? "M" : n;
    }

    private static boolean sameLength(final SAMSequenceRecord a, final SAMSequenceRecord b) {
        return a.getSequenceLength() == b.getSequenceLength()
                || a.getSequenceLength() == SAMSequenceRecord.UNKNOWN_SEQUENCE_LENGTH
                || b.getSequenceLength() == SAMSequenceRecord.UNKNOWN_SEQUENCE_LENGTH;
    }

    private static SAMSequenceRecord copy(final SAMSequenceRecord s, final String name) {
        final SAMSequenceRecord c = new SAMSequenceRecord(name, s.getSequenceLength());
        for (final Map.Entry<String, String> e : s.getAttributes()) {
            if (!e.getKey().equals(SAMSequenceRecord.SEQUENCE_NAME_TAG) && !e.getKey().equals(SAMSequenceRecord.SEQUENCE_LENGTH_TAG)) {
                c.setAttribute(e.getKey(), e.getValue());
            }
        }
        return c;
    }

    private String toFile(final String canon) {
        final int i = header.getSequenceIndex(canon);
        return i < 0 ? canon : canonToFile[i];
    }

    private SAMRecord remap(final SAMRecord rec) {
        final String ref = rec.getReferenceName(), mate = rec.getMateReferenceName();
        rec.setHeader(null);
        rec.setReferenceName(fileToCanon.getOrDefault(ref, ref));
        rec.setMateReferenceName(fileToCanon.getOrDefault(mate, mate));
        rec.setHeaderStrict(header);
        return rec;
    }

    /** Runs one file-level query per canonical contig, in canonical order, one open iterator at a time. */
    private final class Chain implements SAMRecordIterator {
        private final List<java.util.function.Supplier<SAMRecordIterator>> parts;
        private int next = 0;
        private SAMRecordIterator cur = null;

        Chain(final List<java.util.function.Supplier<SAMRecordIterator>> parts) {
            this.parts = parts;
        }

        @Override
        public boolean hasNext() {
            while (cur == null || !cur.hasNext()) {
                if (cur != null) {
                    cur.close();
                    cur = null;
                }
                if (next >= parts.size()) {
                    return false;
                }
                cur = parts.get(next++).get();
            }
            return true;
        }

        @Override
        public SAMRecord next() {
            if (!hasNext()) {
                throw new NoSuchElementException();
            }
            return remap(cur.next());
        }

        @Override
        public void close() {
            if (cur != null) {
                cur.close();
                cur = null;
            }
            next = parts.size();
        }

        @Override
        public SAMRecordIterator assertSorted(final SAMFileHeader.SortOrder order) {
            return this;
        }
    }

    private SAMRecordIterator one(final java.util.function.Supplier<SAMRecordIterator> q) {
        final List<java.util.function.Supplier<SAMRecordIterator>> l = new ArrayList<>();
        l.add(q);
        return new Chain(l);
    }

    @Override
    public SAMFileHeader getFileHeader() {
        return header;
    }

    @Override
    public Type type() {
        return inner.type();
    }

    @Override
    public String getResourceDescription() {
        return inner.getResourceDescription();
    }

    @Override
    public boolean hasIndex() {
        return inner.hasIndex();
    }

    @Override
    public Indexing indexing() {
        return inner.indexing();
    }

    @Override
    public SAMRecordIterator iterator() {
        if (!inner.hasIndex()) {
            throw new UserException.BadInput(getResourceDescription()
                    + ": its contigs differ in order or name from the reference's, so it must be indexed");
        }
        final List<java.util.function.Supplier<SAMRecordIterator>> parts = new ArrayList<>();
        for (final String f : canonToFile) {
            parts.add(() -> inner.queryOverlapping(f, 1, Integer.MAX_VALUE));
        }
        parts.add(inner::queryUnmapped);
        return new Chain(parts);
    }

    @Override
    public SAMRecordIterator query(final String sequence, final int start, final int end, final boolean contained) {
        return one(() -> inner.query(toFile(sequence), start, end, contained));
    }

    @Override
    public SAMRecordIterator queryOverlapping(final String sequence, final int start, final int end) {
        return query(sequence, start, end, false);
    }

    @Override
    public SAMRecordIterator queryContained(final String sequence, final int start, final int end) {
        return query(sequence, start, end, true);
    }

    @Override
    public SAMRecordIterator query(final QueryInterval[] intervals, final boolean contained) {
        final QueryInterval[] sorted = QueryInterval.optimizeIntervals(intervals.clone());
        final List<java.util.function.Supplier<SAMRecordIterator>> parts = new ArrayList<>();
        final SAMSequenceDictionary fd = inner.getFileHeader().getSequenceDictionary();
        int i = 0;
        while (i < sorted.length) {
            final int idx = sorted[i].referenceIndex;
            final int fileIdx = fd.getSequenceIndex(canonToFile[idx]);
            final List<QueryInterval> group = new ArrayList<>();
            for (; i < sorted.length && sorted[i].referenceIndex == idx; i++) {
                group.add(new QueryInterval(fileIdx, sorted[i].start, sorted[i].end));
            }
            final QueryInterval[] g = group.toArray(new QueryInterval[0]);
            parts.add(() -> inner.query(g, contained));
        }
        return new Chain(parts);
    }

    @Override
    public SAMRecordIterator queryOverlapping(final QueryInterval[] intervals) {
        return query(intervals, false);
    }

    @Override
    public SAMRecordIterator queryContained(final QueryInterval[] intervals) {
        return query(intervals, true);
    }

    @Override
    public SAMRecordIterator queryUnmapped() {
        return one(inner::queryUnmapped);
    }

    @Override
    public SAMRecordIterator queryAlignmentStart(final String sequence, final int start) {
        return one(() -> inner.queryAlignmentStart(toFile(sequence), start));
    }

    @Override
    public SAMRecord queryMate(final SAMRecord rec) {
        throw new UnsupportedOperationException("queryMate on a contig-translated reader");
    }

    @Override
    public void close() throws IOException {
        inner.close();
    }

    /** Delegates to a SamReaderFactory and wraps what it opens. */
    private static final class Factory extends SamReaderFactory {
        private final SamReaderFactory inner;
        private final SAMSequenceDictionary reference;

        Factory(final SamReaderFactory inner, final SAMSequenceDictionary reference) {
            this.inner = inner;
            this.reference = reference;
        }

        @Override
        public SamReader open(final File file) {
            return wrap(inner.open(file), reference);
        }

        @Override
        public SamReader open(final SamInputResource resource) {
            return wrap(inner.open(resource), reference);
        }

        @Override
        public ValidationStringency validationStringency() {
            return inner.validationStringency();
        }

        @Override
        public CRAMReferenceSource referenceSource() {
            return inner.referenceSource();
        }

        @Override
        public SamReaderFactory samRecordFactory(final SAMRecordFactory f) {
            return new Factory(inner.samRecordFactory(f), reference);
        }

        @Override
        public SamReaderFactory inflaterFactory(final InflaterFactory f) {
            return new Factory(inner.inflaterFactory(f), reference);
        }

        @Override
        public SamReaderFactory enable(final Option... options) {
            return new Factory(inner.enable(options), reference);
        }

        @Override
        public SamReaderFactory disable(final Option... options) {
            return new Factory(inner.disable(options), reference);
        }

        @Override
        public SamReaderFactory setOption(final Option option, final boolean value) {
            return new Factory(inner.setOption(option, value), reference);
        }

        @Override
        public SamReaderFactory referenceSequence(final File f) {
            return new Factory(inner.referenceSequence(f), reference);
        }

        @Override
        public SamReaderFactory referenceSequence(final java.nio.file.Path p) {
            return new Factory(inner.referenceSequence(p), reference);
        }

        @Override
        public SamReaderFactory referenceSource(final CRAMReferenceSource s) {
            return new Factory(inner.referenceSource(s), reference);
        }

        @Override
        public SAMFileHeader getFileHeader(final File f) {
            return inner.getFileHeader(f);
        }

        @Override
        public SAMFileHeader getFileHeader(final java.nio.file.Path p) {
            return inner.getFileHeader(p);
        }

        @Override
        public void reapplyOptions(final SamReader reader) {
            inner.reapplyOptions(reader instanceof ContigTranslatingReader ? ((ContigTranslatingReader) reader).inner : reader);
        }

        @Override
        public SamReaderFactory validationStringency(final ValidationStringency v) {
            return new Factory(inner.validationStringency(v), reference);
        }

        @Override
        public SamReaderFactory setUseAsyncIo(final boolean async) {
            return new Factory(inner.setUseAsyncIo(async), reference);
        }
    }
}
