package io.github.jluquette.scantk.hc;

import static io.github.jluquette.scantk.hc.TestMain.check;

import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.Random;

import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * ReadTee gives every branch every source read, in order, pulling from the
 * source only on demand. Branch 0 gets the original objects, the other
 * branches independent copies.
 */
final class ReadTeeTest {

    static void run() {
        final SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader();
        final Random rng = new Random(7);
        for (int trial = 0; trial < 200; trial++) {
            final int n = rng.nextInt(50);
            final int branches = 1 + rng.nextInt(4);
            final List<GATKRead> source = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                source.add(ArtificialReadUtils.createArtificialRead(header, "r" + i, 0, 1 + i, 20));
            }
            final int[] pulled = {0};
            final Iterator<GATKRead> counting = new Iterator<>() {
                private final Iterator<GATKRead> it = source.iterator();
                public boolean hasNext() { return it.hasNext(); }
                public GATKRead next() { pulled[0]++; return it.next(); }
            };
            final ReadTee tee = new ReadTee(counting, branches);
            final List<Iterator<GATKRead>> its = new ArrayList<>();
            final List<List<GATKRead>> got = new ArrayList<>();
            for (int k = 0; k < branches; k++) {
                its.add(tee.branch(k));
                got.add(new ArrayList<>());
            }
            // Advance branches in random order, as the walker's lockstep does.
            int done = 0;
            final boolean[] finished = new boolean[branches];
            while (done < branches) {
                final int k = rng.nextInt(branches);
                if (finished[k]) {
                    continue;
                }
                if (its.get(k).hasNext()) {
                    got.get(k).add(its.get(k).next());
                    final int maxSeen = got.stream().mapToInt(List::size).max().orElse(0);
                    check(pulled[0] == maxSeen, "source read ahead of demand: pulled " + pulled[0] + ", needed " + maxSeen);
                } else {
                    finished[k] = true;
                    done++;
                }
            }
            for (int k = 0; k < branches; k++) {
                final List<GATKRead> g = got.get(k);
                check(g.size() == n, "branch " + k + " got " + g.size() + " of " + n + " reads");
                for (int i = 0; i < n; i++) {
                    if (k == 0) {
                        check(g.get(i) == source.get(i), "branch 0 read " + i + " is not the original");
                    } else {
                        check(g.get(i) != source.get(i), "branch " + k + " read " + i + " is not a copy");
                        check(g.get(i).equals(source.get(i)), "branch " + k + " read " + i + " differs from the original");
                    }
                }
            }
            boolean threw = false;
            try {
                its.get(0).next();
            } catch (final NoSuchElementException e) {
                threw = true;
            }
            check(threw, "next() past the end did not throw NoSuchElementException");
        }
    }
}
