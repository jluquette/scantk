package io.github.jluquette.scantk.crev;

import java.io.IOException;
import java.net.URI;
import java.nio.file.FileSystem;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.WatchEvent;
import java.nio.file.WatchKey;
import java.nio.file.WatchService;
import java.util.Objects;

/**
 * A member of a CREV file, "crev:FILE!/MEMBER", or (with no file) a bare
 * member name, which is what {@link #getFileName()} returns. Only what
 * htsjdk and GATK use to open reads and their index is supported.
 */
final class CrevPath implements Path {
    private final CrevFileSystem fs;
    final Path file;      // absolute path of the CREV file; null for a bare member name
    final String member;

    CrevPath(CrevFileSystem fs, Path file, String member) {
        this.fs = fs;
        this.file = file;
        this.member = member;
    }

    /** Parses "crev:FILE!/MEMBER" (FILE absolute or relative to the working directory). */
    static CrevPath parse(CrevFileSystem fs, String s) {
        if (!s.startsWith("crev:")) throw new IllegalArgumentException("not a crev: path: " + s);
        String rest = s.substring(5);
        int bang = rest.indexOf("!/");
        if (bang <= 0 || bang + 2 >= rest.length())
            throw new IllegalArgumentException("expected crev:FILE!/MEMBER, got " + s);
        Path file = Path.of(rest.substring(0, bang)).toAbsolutePath().normalize();
        return new CrevPath(fs, file, rest.substring(bang + 2));
    }

    @Override public FileSystem getFileSystem() { return fs; }
    @Override public boolean isAbsolute() { return file != null; }
    @Override public Path getRoot() { return null; }
    @Override public Path getFileName() { return new CrevPath(fs, null, member); }
    @Override public Path getParent() { return null; }
    @Override public int getNameCount() { return 1; }

    @Override public Path getName(int index) {
        if (index != 0) throw new IllegalArgumentException("index " + index);
        return getFileName();
    }

    @Override public Path subpath(int beginIndex, int endIndex) {
        if (beginIndex != 0 || endIndex != 1) throw new IllegalArgumentException();
        return getFileName();
    }

    @Override public boolean startsWith(Path other) { return equals(other); }

    @Override public boolean endsWith(Path other) {
        return other instanceof CrevPath o && (o.file == null ? member.equals(o.member) : equals(o));
    }

    @Override public Path normalize() { return this; }

    @Override public Path resolve(Path other) {
        if (other instanceof CrevPath o && o.file != null) return o;
        throw new UnsupportedOperationException("crev paths have no children");
    }

    /** Another member of the same CREV file: how htsjdk finds reads.cram.crai. */
    @Override public Path resolveSibling(String other) {
        return new CrevPath(fs, file, other);
    }

    @Override public Path resolveSibling(Path other) {
        if (other instanceof CrevPath o) return o.file != null ? o : new CrevPath(fs, file, o.member);
        return resolveSibling(other.toString());
    }

    @Override public Path relativize(Path other) { throw new UnsupportedOperationException(); }

    @Override public URI toUri() {
        if (file == null) throw new IllegalStateException("relative crev path " + member);
        return URI.create("crev:" + file.toUri().getRawPath() + "!/" + member);
    }

    @Override public Path toAbsolutePath() {
        if (file == null) throw new IllegalStateException("relative crev path " + member);
        return this;
    }

    @Override public Path toRealPath(LinkOption... options) throws IOException {
        return new CrevPath(fs, file.toRealPath(options), member);
    }

    @Override public WatchKey register(WatchService watcher, WatchEvent.Kind<?>[] events,
                                       WatchEvent.Modifier... modifiers) {
        throw new UnsupportedOperationException();
    }

    @Override public int compareTo(Path other) { return toString().compareTo(other.toString()); }

    @Override public boolean equals(Object o) {
        return o instanceof CrevPath p && Objects.equals(file, p.file) && member.equals(p.member);
    }

    @Override public int hashCode() { return Objects.hash(file, member); }

    @Override public String toString() { return file == null ? member : "crev:" + file + "!/" + member; }
}
