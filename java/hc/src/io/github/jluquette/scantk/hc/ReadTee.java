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

    @SuppressWarnings("unchecked")
    ReadTee(final Iterator<GATKRead> source, final int branches) {
        this.source = source;
        this.buffers = new ArrayDeque[branches];
        for (int i = 0; i < branches; i++) {
            buffers[i] = new ArrayDeque<>();
        }
    }

    Iterator<GATKRead> branch(final int k) {
        return new Iterator<GATKRead>() {
            @Override
            public boolean hasNext() {
                return !buffers[k].isEmpty() || pull();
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
        buffers[0].add(read);
        for (int i = 1; i < buffers.length; i++) {
            buffers[i].add(read.copy());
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
