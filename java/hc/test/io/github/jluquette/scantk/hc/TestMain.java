package io.github.jluquette.scantk.hc;

import java.util.ArrayList;
import java.util.List;

/**
 * Runs scantk hc's unit tests: plain Java, no test framework.
 *
 *   bin/scantk _test [name ...]     (or: make test)
 *
 * Each test throws on failure. Exits 1 if any test fails.
 */
public final class TestMain {

    interface Test {
        void run() throws Exception;
    }

    private record Named(String name, Test test) { }

    private static final List<Named> TESTS = List.of(
            new Named("sample-split-pileup", SampleSplitPileupTest::run),
            new Named("random-state", RandomStateTest::run),
            new Named("read-tee", ReadTeeTest::run),
            new Named("native-pairhmm", NativePairHMMTest::run),
            new Named("native-sw", NativeSWTest::run)
    );

    public static void main(final String[] args) {
        // args[0] is the dispatcher's tool name; the rest select tests.
        final List<String> wanted = new ArrayList<>();
        for (int i = 1; i < args.length; i++) {
            wanted.add(args[i]);
        }
        int failed = 0;
        int ran = 0;
        for (final Named t : TESTS) {
            if (!wanted.isEmpty() && !wanted.contains(t.name())) {
                continue;
            }
            ran++;
            final long start = System.nanoTime();
            try {
                t.test().run();
                System.out.printf("PASS  %-24s %6.2f s%n", t.name(), (System.nanoTime() - start) / 1e9);
            } catch (final Throwable e) {
                failed++;
                System.out.printf("FAIL  %-24s %s%n", t.name(), e);
                e.printStackTrace(System.out);
            }
        }
        if (ran == 0) {
            System.out.println("no tests matched " + wanted);
            System.exit(2);
        }
        System.out.printf("%d of %d tests passed%n", ran - failed, ran);
        System.exit(failed == 0 ? 0 : 1);
    }

    static void check(final boolean ok, final String message) {
        if (!ok) {
            throw new AssertionError(message);
        }
    }
}
