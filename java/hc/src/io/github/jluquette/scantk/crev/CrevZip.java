package io.github.jluquette.scantk.crev;

import java.io.EOFException;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.NoSuchFileException;

/**
 * Finds a member of a CREV file: a ZIP archive whose members are all stored
 * uncompressed, so each member is one contiguous byte range of the file.
 * The same logic as c/crev/zipmember.c, ZIP64 included.
 */
final class CrevZip {
    private CrevZip() {}

    /** A member's data: its first byte in the file and its length. */
    record Member(long offset, long size) {}

    private static final int SIG_LOCAL = 0x04034b50;
    private static final int SIG_CENTRAL = 0x02014b50;
    private static final int SIG_EOCD = 0x06054b50;
    private static final int SIG_Z64_LOC = 0x07064b50;
    private static final int SIG_Z64_EOCD = 0x06064b50;

    private static ByteBuffer read(FileChannel ch, long pos, int n) throws IOException {
        ByteBuffer b = ByteBuffer.allocate(n).order(ByteOrder.LITTLE_ENDIAN);
        while (b.hasRemaining()) {
            int r = ch.read(b, pos + b.position());
            if (r < 0) throw new EOFException("truncated CREV (ZIP) file");
        }
        return b.flip();
    }

    static Member find(FileChannel ch, String file, String name) throws IOException {
        long fsize = ch.size();
        if (fsize < 22) throw new IOException(file + " is not a CREV (ZIP) file");
        int tail = (int) Math.min(fsize, 22 + 65535);
        ByteBuffer t = read(ch, fsize - tail, tail);
        int at = -1;
        for (int i = tail - 22; i >= 0; i--) {
            if (t.getInt(i) == SIG_EOCD && i + 22 + Short.toUnsignedInt(t.getShort(i + 20)) == tail) {
                at = i;
                break;
            }
        }
        if (at < 0) throw new IOException(file + " is not a CREV (ZIP) file");
        long entries = Short.toUnsignedLong(t.getShort(at + 10));
        long cdSize = Integer.toUnsignedLong(t.getInt(at + 12));
        long cdOff = Integer.toUnsignedLong(t.getInt(at + 16));
        if (entries == 0xffffL || cdSize == 0xffffffffL || cdOff == 0xffffffffL) {
            long eocdPos = fsize - tail + at;
            ByteBuffer loc = read(ch, eocdPos - 20, 20);
            if (loc.getInt(0) != SIG_Z64_LOC) throw new IOException(file + ": bad ZIP64 locator");
            ByteBuffer z = read(ch, loc.getLong(8), 56);
            if (z.getInt(0) != SIG_Z64_EOCD) throw new IOException(file + ": bad ZIP64 end record");
            entries = z.getLong(32);
            cdSize = z.getLong(40);
            cdOff = z.getLong(48);
        }
        if (cdSize > (1 << 30)) throw new IOException(file + ": central directory too large");
        ByteBuffer cd = read(ch, cdOff, (int) cdSize);
        byte[] want = name.getBytes(StandardCharsets.UTF_8);
        int p = 0;
        for (long i = 0; i < entries; i++) {
            if (p + 46 > cdSize || cd.getInt(p) != SIG_CENTRAL) break;
            int method = Short.toUnsignedInt(cd.getShort(p + 10));
            long csize = Integer.toUnsignedLong(cd.getInt(p + 20));
            long size = Integer.toUnsignedLong(cd.getInt(p + 24));
            int nlen = Short.toUnsignedInt(cd.getShort(p + 28));
            int xlen = Short.toUnsignedInt(cd.getShort(p + 30));
            int clen = Short.toUnsignedInt(cd.getShort(p + 32));
            long local = Integer.toUnsignedLong(cd.getInt(p + 42));
            if (p + 46 + nlen + xlen + clen > cdSize) break;
            boolean match = nlen == want.length;
            for (int k = 0; match && k < nlen; k++) match = cd.get(p + 46 + k) == want[k];
            if (match) {
                int x = p + 46 + nlen, xend = x + xlen;
                while (x + 4 <= xend) {
                    int id = Short.toUnsignedInt(cd.getShort(x));
                    int len = Short.toUnsignedInt(cd.getShort(x + 2));
                    int v = x + 4, vend = v + len;
                    if (vend > xend) break;
                    if (id == 0x0001) {
                        if (size == 0xffffffffL && v + 8 <= vend) { size = cd.getLong(v); v += 8; }
                        if (csize == 0xffffffffL && v + 8 <= vend) { csize = cd.getLong(v); v += 8; }
                        if (local == 0xffffffffL && v + 8 <= vend) { local = cd.getLong(v); v += 8; }
                    }
                    x = vend;
                }
                if (method != 0 || csize != size)
                    throw new IOException(file + ": member " + name + " is compressed; CREV members must be stored");
                ByteBuffer lh = read(ch, local, 30);
                if (lh.getInt(0) != SIG_LOCAL) throw new IOException(file + ": bad local header for " + name);
                long data = local + 30 + Short.toUnsignedInt(lh.getShort(26)) + Short.toUnsignedInt(lh.getShort(28));
                return new Member(data, size);
            }
            p += 46 + nlen + xlen + clen;
        }
        throw new NoSuchFileException("crev:" + file + "!/" + name, null, "no such member in the CREV file");
    }
}
