package io.github.jluquette.scantk.hc;

import static io.github.jluquette.scantk.hc.TestMain.check;

import java.util.Arrays;
import java.util.Random;

import org.apache.commons.math3.random.RandomDataGenerator;
import org.broadinstitute.hellbender.utils.Utils;

/**
 * RandomState must save and restore all of GATK's global random state, so
 * that engines interleaved step by step draw exactly what each would draw
 * running alone.
 */
final class RandomStateTest {

    static void run() {
        Utils.resetRandomGenerator();

        // 1. Restoring a snapshot replays the same draws from both generators,
        //    including the Gaussian each caches between calls.
        final Random r = Utils.getRandomGenerator();
        final RandomDataGenerator rdg = Utils.getRandomDataGenerator();
        r.nextGaussian();  // leave a cached Gaussian in place
        rdg.nextGaussian(0, 1);
        final RandomState snap = RandomState.capture();
        final double[] first = draws(r, rdg);
        snap.restore();
        final double[] again = draws(r, rdg);
        check(Arrays.equals(first, again), "restore did not replay the same draws");

        // 2. Two interleaved "engines", each with its own state, draw exactly
        //    the sequence a single uninterrupted run draws.
        Utils.resetRandomGenerator();
        final double[] solo = new double[40];
        for (int i = 0; i < 20; i++) {
            final double[] d = draws(Utils.getRandomGenerator(), Utils.getRandomDataGenerator());
            solo[2 * i] = d[0];
            solo[2 * i + 1] = d[d.length - 1];
        }
        Utils.resetRandomGenerator();
        RandomState a = RandomState.capture();
        RandomState b = RandomState.capture();
        final double[] engineA = new double[40];
        final double[] engineB = new double[40];
        for (int i = 0; i < 20; i++) {
            a.restore();
            double[] d = draws(Utils.getRandomGenerator(), Utils.getRandomDataGenerator());
            engineA[2 * i] = d[0];
            engineA[2 * i + 1] = d[d.length - 1];
            a = RandomState.capture();

            b.restore();
            d = draws(Utils.getRandomGenerator(), Utils.getRandomDataGenerator());
            engineB[2 * i] = d[0];
            engineB[2 * i + 1] = d[d.length - 1];
            b = RandomState.capture();
        }
        check(Arrays.equals(solo, engineA), "engine A's draws differ from a solo run");
        check(Arrays.equals(solo, engineB), "engine B's draws differ from a solo run");
    }

    private static double[] draws(final Random r, final RandomDataGenerator rdg) {
        return new double[] {
                r.nextInt(1000), r.nextDouble(), r.nextGaussian(), r.nextGaussian(), r.nextLong(),
                rdg.nextUniform(0, 1), rdg.nextGaussian(0, 1), rdg.nextGaussian(0, 1), rdg.nextInt(0, 1000)};
    }
}
