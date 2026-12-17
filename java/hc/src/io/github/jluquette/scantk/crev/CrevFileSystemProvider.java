package io.github.jluquette.scantk.crev;

import java.io.IOException;
import java.net.URI;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.channels.NonWritableChannelException;
import java.nio.channels.SeekableByteChannel;
import java.nio.file.AccessDeniedException;
import java.nio.file.AccessMode;
import java.nio.file.CopyOption;
import java.nio.file.DirectoryStream;
import java.nio.file.FileStore;
import java.nio.file.FileSystem;
import java.nio.file.LinkOption;
import java.nio.file.OpenOption;
import java.nio.file.Path;
import java.nio.file.ProviderMismatchException;
import java.nio.file.ReadOnlyFileSystemException;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.nio.file.attribute.FileAttribute;
import java.nio.file.attribute.FileAttributeView;
import java.nio.file.attribute.FileTime;
import java.nio.file.spi.FileSystemProvider;
import java.util.Map;
import java.util.Set;

/**
 * Java NIO access to members of CREV files, so GATK and htsjdk read them by
 * URI: {@code -I crev:/data/cell1.crev!/reads.cram}. htsjdk finds the CRAM
 * index as the sibling member reads.cram.crai. Read-only; registered through
 * META-INF/services, so it is active whenever scantk's jar is on the class path.
 */
public final class CrevFileSystemProvider extends FileSystemProvider {
    private final CrevFileSystem fs = new CrevFileSystem(this);

    @Override public String getScheme() { return "crev"; }

    @Override public FileSystem newFileSystem(URI uri, Map<String, ?> env) { return fs; }
    @Override public FileSystem getFileSystem(URI uri) { return fs; }

    @Override public Path getPath(URI uri) {
        if (!"crev".equals(uri.getScheme())) throw new IllegalArgumentException("not a crev: URI: " + uri);
        String ssp = uri.getSchemeSpecificPart();   // decoded
        return CrevPath.parse(fs, "crev:" + ssp);
    }

    private static CrevPath crev(Path p) {
        if (!(p instanceof CrevPath c)) throw new ProviderMismatchException();
        if (c.file == null) throw new IllegalArgumentException("relative crev path " + c.member);
        return c;
    }

    @Override
    public SeekableByteChannel newByteChannel(Path path, Set<? extends OpenOption> options,
                                              FileAttribute<?>... attrs) throws IOException {
        for (OpenOption o : options)
            if (o != StandardOpenOption.READ) throw new ReadOnlyFileSystemException();
        CrevPath c = crev(path);
        FileChannel ch = FileChannel.open(c.file, StandardOpenOption.READ);
        try {
            CrevZip.Member m = CrevZip.find(ch, c.file.toString(), c.member);
            return new Window(ch, m.offset(), m.size());
        } catch (IOException | RuntimeException e) {
            ch.close();
            throw e;
        }
    }

    /** A read-only, seekable view of one byte range of a file. */
    private static final class Window implements SeekableByteChannel {
        private final FileChannel ch;
        private final long start, size;
        private long pos;

        Window(FileChannel ch, long start, long size) {
            this.ch = ch;
            this.start = start;
            this.size = size;
        }

        @Override public int read(ByteBuffer dst) throws IOException {
            if (pos >= size) return -1;
            long left = size - pos;
            int n;
            if (dst.remaining() > left) {
                ByteBuffer d = dst.duplicate();
                d.limit(d.position() + (int) left);
                n = ch.read(d, start + pos);
                if (n > 0) dst.position(dst.position() + n);
            } else {
                n = ch.read(dst, start + pos);
            }
            if (n > 0) pos += n;
            return n;
        }

        @Override public int write(ByteBuffer src) { throw new NonWritableChannelException(); }
        @Override public long position() { return pos; }

        @Override public SeekableByteChannel position(long newPosition) {
            if (newPosition < 0) throw new IllegalArgumentException("negative position");
            pos = newPosition;
            return this;
        }

        @Override public long size() { return size; }
        @Override public SeekableByteChannel truncate(long s) { throw new NonWritableChannelException(); }
        @Override public boolean isOpen() { return ch.isOpen(); }
        @Override public void close() throws IOException { ch.close(); }
    }

    private static final class Attributes implements BasicFileAttributes {
        private final long size;
        private final FileTime time;

        Attributes(long size, FileTime time) {
            this.size = size;
            this.time = time;
        }

        @Override public FileTime lastModifiedTime() { return time; }
        @Override public FileTime lastAccessTime() { return time; }
        @Override public FileTime creationTime() { return time; }
        @Override public boolean isRegularFile() { return true; }
        @Override public boolean isDirectory() { return false; }
        @Override public boolean isSymbolicLink() { return false; }
        @Override public boolean isOther() { return false; }
        @Override public long size() { return size; }
        @Override public Object fileKey() { return null; }
    }

    private Attributes attributes(CrevPath c) throws IOException {
        try (FileChannel ch = FileChannel.open(c.file, StandardOpenOption.READ)) {
            CrevZip.Member m = CrevZip.find(ch, c.file.toString(), c.member);
            FileTime t = java.nio.file.Files.getLastModifiedTime(c.file);
            return new Attributes(m.size(), t);
        }
    }

    @Override public void checkAccess(Path path, AccessMode... modes) throws IOException {
        for (AccessMode m : modes)
            if (m != AccessMode.READ) throw new AccessDeniedException(path.toString(), null, "CREV files are read-only");
        attributes(crev(path));   // throws NoSuchFileException if the member is missing
    }

    @Override
    @SuppressWarnings("unchecked")
    public <A extends BasicFileAttributes> A readAttributes(Path path, Class<A> type, LinkOption... options)
            throws IOException {
        if (type != BasicFileAttributes.class) throw new UnsupportedOperationException(type.getName());
        return (A) attributes(crev(path));
    }

    @Override
    public Map<String, Object> readAttributes(Path path, String attributes, LinkOption... options) throws IOException {
        Attributes a = attributes(crev(path));
        return Map.of("size", a.size(), "isRegularFile", true, "isDirectory", false,
                      "isSymbolicLink", false, "isOther", false, "lastModifiedTime", a.lastModifiedTime());
    }

    @Override public <V extends FileAttributeView> V getFileAttributeView(Path p, Class<V> t, LinkOption... o) { return null; }
    @Override public boolean isSameFile(Path a, Path b) { return a.equals(b); }
    @Override public boolean isHidden(Path path) { return false; }
    @Override public FileStore getFileStore(Path path) { throw new UnsupportedOperationException(); }

    @Override public DirectoryStream<Path> newDirectoryStream(Path dir, DirectoryStream.Filter<? super Path> f) {
        throw new UnsupportedOperationException();
    }

    @Override public void createDirectory(Path dir, FileAttribute<?>... attrs) { throw new ReadOnlyFileSystemException(); }
    @Override public void delete(Path path) { throw new ReadOnlyFileSystemException(); }
    @Override public void copy(Path s, Path t, CopyOption... o) { throw new ReadOnlyFileSystemException(); }
    @Override public void move(Path s, Path t, CopyOption... o) { throw new ReadOnlyFileSystemException(); }
    @Override public void setAttribute(Path p, String a, Object v, LinkOption... o) { throw new ReadOnlyFileSystemException(); }
}
