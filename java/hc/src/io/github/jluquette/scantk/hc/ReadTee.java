package io.github.jluquette.scantk.hc;

import java.util.ArrayDeque;
import java.util.Iterator;
import java.util.NoSuchElementException;

import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * Splits one stream of reads into several independent iterators.
 *
 * Each read is pulled from the source once. Branch 0 receives the original
 * object and every other branch a copy, so a branch's transformers and engine
 * can never change another branch's reads. A read stays buffered only until
 * the slowest branch has taken it.
 */
final class ReadTee {

    private final Iterator<GATKRead> source;
    private final ArrayDeque<GATKRead>[] buffers;
    private final java.util.function.Predicate<GATKRead>[] keep;
    private final boolean[] dropped;

    @SuppressWarnings("unchecked")
    ReadTee(final Iterator<GATKRead> source, final int branches) {
        this.source = source;
        this.buffers = new ArrayDeque[branches];
        this.keep = new java.util.function.Predicate[branches];
        this.dropped = new boolean[branches];
        for (int i = 0; i < branches; i++) {
            buffers[i] = new ArrayDeque<>();
        }
    }

    /** Branch k (not 0) receives only the reads this keeps, so it copies only those. */
    void keepOnly(final int k, final java.util.function.Predicate<GATKRead> p) {
        if (k == 0) {
            throw new IllegalArgumentException("branch 0 takes every read");
        }
        keep[k] = p;
    }

    /** Branch k takes no more reads (it stopped early): nothing more is buffered for it. */
    void drop(final int k) {
        buffers[k].clear();
        dropped[k] = true;
    }

    Iterator<GATKRead> branch(final int k) {
        return new Iterator<GATKRead>() {
            @Override
            public boolean hasNext() {
                // a filtered branch may receive nothing from a pull
                while (buffers[k].isEmpty()) {
                    if (!pull()) {
                        return false;
                    }
                }
                return true;
            }

            @Override
            public GATKRead next() {
                if (!hasNext()) {
                    throw new NoSuchElementException();
                }
                return buffers[k].poll();
            }
        };
    }

    /** Reads one source read into every branch's buffer; false at the end. */
    private boolean pull() {
        if (!source.hasNext()) {
            return false;
        }
        final GATKRead read = source.next();
        if (!dropped[0]) {
            buffers[0].add(read);
        }
        for (int i = 1; i < buffers.length; i++) {
            if (!dropped[i] && (keep[i] == null || keep[i].test(read))) {
                buffers[i].add(read.copy());
            }
        }
        return true;
    }

    /** Reads held for branches that have not yet taken them (for diagnostics). */
    int buffered() {
        int n = 0;
        for (final ArrayDeque<GATKRead> b : buffers) {
            n += b.size();
        }
        return n;
    }
}
