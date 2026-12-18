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
