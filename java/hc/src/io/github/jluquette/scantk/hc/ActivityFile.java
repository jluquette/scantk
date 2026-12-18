package io.github.jluquette.scantk.hc;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.Closeable;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.EOFException;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/**
 * Experiment E1: one sample's activity inputs at each position, as a
 * HaplotypeCaller run on that sample alone computes them.
 *
 * Two files per run and mapping-quality threshold:
 *  - PREFIX.mmqN.e1.gz: everything, for checking. Per record: contig index,
 *    position, number of pileup elements, a hash of the pileup, the three
 *    log10 likelihoods as doubles, the soft-clip observations.
 *  - PREFIX.mmqN.pl.gz: what an exact joint step needs, compactly. Per record:
 *    position delta, the three integer PLs (what isActive combines), the
 *    soft-clip observations. Written to measure its size.
 *
 * Files are gzipped and hold one sample.
 */
final class ActivityFile {

    private static final String MAGIC = "SCANTK-E1-ACTIVITY-1";

    private ActivityFile() { }

    /** One sample's activity inputs at one position. */
    static final class Record {
        int contig;
        int pos;
        int depth;
        long hash;
        final double[] gl = new double[3];
        int[] softClips;
    }

    static final class Writer implements Closeable {
        private final DataOutputStream full;
        private final DataOutputStream compact;
        private int lastContig = -1;
        private int lastPos = 0;

        Writer(final String prefix, final String sample) {
            try {
                full = open(prefix + ".e1.gz");
                compact = open(prefix + ".pl.gz");
                full.writeUTF(MAGIC);
                full.writeUTF(sample);
                compact.writeUTF(MAGIC);
                compact.writeUTF(sample);
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        private static DataOutputStream open(final String path) throws IOException {
            return new DataOutputStream(new BufferedOutputStream(
                    new GZIPOutputStream(new FileOutputStream(path), 1 << 16), 1 << 16));
        }

        void write(final Record r, final int[] pl) {
            try {
                full.writeInt(r.contig);
                full.writeInt(r.pos);
                full.writeInt(r.depth);
                full.writeLong(r.hash);
                for (final double d : r.gl) {
                    full.writeDouble(d);
                }
                full.writeInt(r.softClips.length);
                for (final int c : r.softClips) {
                    full.writeInt(c);
                }

                if (r.contig != lastContig) {
                    compact.writeByte(0);           // contig change marker
                    writeVarint(compact, r.contig);
                    lastContig = r.contig;
                    lastPos = 0;
                }
                writeVarint(compact, r.pos - lastPos);   // always >= 1
                lastPos = r.pos;
                for (final int p : pl) {
                    writeVarint(compact, p);
                }
                writeVarint(compact, r.softClips.length);
                for (final int c : r.softClips) {
                    writeVarint(compact, c);
                }
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        private static void writeVarint(final DataOutputStream out, int v) throws IOException {
            while ((v & ~0x7f) != 0) {
                out.writeByte((v & 0x7f) | 0x80);
                v >>>= 7;
            }
            out.writeByte(v);
        }

        @Override
        public void close() {
            try {
                full.close();
                compact.close();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }
    }

    /**
     * Reads a compact (.pl.gz) file in order: the sample's integer PLs and
     * soft-clip observations at each position where its pileup is non-empty.
     */
    static final class CompactReader implements Closeable {
        private final DataInputStream in;
        final String sample;
        private int contig = -1;
        private int curContig;
        private int curPos;
        private ActivityCombiner.Part curPart;   // null at end of file
        private long records;

        CompactReader(final String path) {
            try {
                in = new DataInputStream(new BufferedInputStream(
                        new GZIPInputStream(new FileInputStream(path), 1 << 16), 1 << 16));
                if (!MAGIC.equals(in.readUTF())) {
                    throw new IOException(path + ": not a scantk activity file");
                }
                sample = in.readUTF();
                advance();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        private int readVarint() throws IOException {
            int v = 0;
            int shift = 0;
            while (true) {
                final int b = in.readUnsignedByte();
                v |= (b & 0x7f) << shift;
                if ((b & 0x80) == 0) {
                    return v;
                }
                shift += 7;
            }
        }

        private void advance() throws IOException {
            int delta;
            try {
                delta = readVarint();
            } catch (final EOFException end) {
                curPart = null;
                return;
            }
            if (delta == 0) {
                contig = readVarint();
                curPos = 0;
                delta = readVarint();
            }
            curContig = contig;
            curPos += delta;
            final int[] pl = {readVarint(), readVarint(), readVarint()};
            final int[] sc = new int[readVarint()];
            for (int i = 0; i < sc.length; i++) {
                sc[i] = readVarint();
            }
            curPart = new ActivityCombiner.Part(pl, sc);
            records++;
        }

        private void skipBefore(final int c, final int pos) {
            try {
                while (curPart != null && (curContig < c || (curContig == c && curPos < pos))) {
                    advance();
                }
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        /** The sample's part at (c, pos), or null; positions must not go backwards. */
        ActivityCombiner.Part at(final int c, final int pos) {
            skipBefore(c, pos);
            return curPart != null && curContig == c && curPos == pos ? curPart : null;
        }

        /** The first position at or after pos on contig c with a record, or -1. */
        int nextAtOrAfter(final int c, final int pos) {
            skipBefore(c, pos);
            return curPart != null && curContig == c ? curPos : -1;
        }

        long records() {
            return records;
        }

        @Override
        public void close() {
            try {
                in.close();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }
    }

    /** Reads a full (.e1.gz) file in order, for lookups at increasing positions. */
    static final class Reader implements Closeable {
        private final DataInputStream in;
        final String sample;
        private Record current;

        Reader(final String path) {
            try {
                in = new DataInputStream(new BufferedInputStream(
                        new GZIPInputStream(new FileInputStream(path), 1 << 16), 1 << 16));
                if (!MAGIC.equals(in.readUTF())) {
                    throw new IOException(path + ": not a scantk E1 activity file");
                }
                sample = in.readUTF();
                current = next();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }

        private Record next() throws IOException {
            final Record r = new Record();
            try {
                r.contig = in.readInt();
            } catch (final EOFException end) {
                return null;
            }
            r.pos = in.readInt();
            r.depth = in.readInt();
            r.hash = in.readLong();
            for (int i = 0; i < 3; i++) {
                r.gl[i] = in.readDouble();
            }
            r.softClips = new int[in.readInt()];
            for (int i = 0; i < r.softClips.length; i++) {
                r.softClips[i] = in.readInt();
            }
            return r;
        }

        /** The record at (contig, pos), or null; positions must be asked for in increasing order. */
        Record lookup(final int contig, final int pos) {
            try {
                while (current != null && (current.contig < contig
                        || (current.contig == contig && current.pos < pos))) {
                    current = next();
                }
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
            return current != null && current.contig == contig && current.pos == pos ? current : null;
        }

        @Override
        public void close() {
            try {
                in.close();
            } catch (final IOException ex) {
                throw new UncheckedIOException(ex);
            }
        }
    }
}
