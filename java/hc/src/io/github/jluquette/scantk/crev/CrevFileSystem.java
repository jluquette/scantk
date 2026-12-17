package io.github.jluquette.scantk.crev;

import java.nio.file.FileStore;
import java.nio.file.FileSystem;
import java.nio.file.Path;
import java.nio.file.PathMatcher;
import java.nio.file.WatchService;
import java.nio.file.attribute.UserPrincipalLookupService;
import java.nio.file.spi.FileSystemProvider;
import java.util.List;
import java.util.Set;

/** The one, read-only file system behind every crev: path. It holds no state. */
final class CrevFileSystem extends FileSystem {
    private final CrevFileSystemProvider provider;

    CrevFileSystem(CrevFileSystemProvider provider) { this.provider = provider; }

    @Override public FileSystemProvider provider() { return provider; }
    @Override public void close() { throw new UnsupportedOperationException("the crev file system stays open"); }
    @Override public boolean isOpen() { return true; }
    @Override public boolean isReadOnly() { return true; }
    @Override public String getSeparator() { return "/"; }
    @Override public Iterable<Path> getRootDirectories() { return List.of(); }
    @Override public Iterable<FileStore> getFileStores() { return List.of(); }
    @Override public Set<String> supportedFileAttributeViews() { return Set.of("basic"); }

    @Override public Path getPath(String first, String... more) {
        if (more.length > 0) throw new IllegalArgumentException("crev paths are one string: crev:FILE!/MEMBER");
        return CrevPath.parse(this, first);
    }

    @Override public PathMatcher getPathMatcher(String syntaxAndPattern) { throw new UnsupportedOperationException(); }
    @Override public UserPrincipalLookupService getUserPrincipalLookupService() { throw new UnsupportedOperationException(); }
    @Override public WatchService newWatchService() { throw new UnsupportedOperationException(); }
}
