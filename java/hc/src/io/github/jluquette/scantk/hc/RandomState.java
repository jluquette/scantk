package io.github.jluquette.scantk.hc;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.concurrent.atomic.AtomicLong;

import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.random.RandomGenerator;
import org.broadinstitute.hellbender.utils.Utils;

/**
 * A snapshot of GATK's two global random generators.
 *
 * GATK draws from process-wide generators: Utils.getRandomGenerator()
 * (java.util.Random; used by the positional downsampler and by QualByDepth's
 * jitter of very high QD values) and Utils.getRandomDataGenerator()
 * (commons-math Well19937c). When several engines share one process, each must
 * see exactly the sequence of draws it would see running alone. scantk hc
 * therefore keeps one RandomState per engine and swaps it in around every
 * step that engine takes.
 *
 * The generators' fields are private (java.util.Random's are opened to the
 * unnamed module by scantk's launcher, as by GATK's own).
 */
final class RandomState {

    private final List<Object[]> saved = new ArrayList<>();  // {Object target, Field field, Object value}

    private RandomState() { }

    /** The generators' state now. */
    static RandomState capture() {
        final RandomState s = new RandomState();
        for (final Object g : generators()) {
            s.save(g);
        }
        return s;
    }

    /** E2 diagnostics: java.util.Random's seed, as a fingerprint of GATK's main generator. */
    static long seedFingerprint() {
        final Object seed = get(Utils.getRandomGenerator(), "seed");
        return ((AtomicLong) seed).get();
    }

    /** java.util.Random's state for SCANTK_COMBINE_DUMP: seed, haveNextNextGaussian, nextNextGaussian's bits. */
    static String describe() {
        final Random r = Utils.getRandomGenerator();
        final long seed = ((AtomicLong) get(r, "seed")).get();
        final boolean have = (Boolean) get(r, "haveNextNextGaussian");
        final double next = (Double) get(r, "nextNextGaussian");
        return seed + "\t" + have + "\t" + Double.doubleToRawLongBits(next);
    }

    /** Put the generators back in this state. */
    void restore() {
        for (final Object[] e : saved) {
            final Object target = e[0];
            final Field f = (Field) e[1];
            final Object value = e[2];
            try {
                final Object current = f.get(target);
                if (current instanceof AtomicLong) {
                    ((AtomicLong) current).set((Long) value);
                } else if (current instanceof int[]) {
                    final int[] v = (int[]) value;
                    System.arraycopy(v, 0, (int[]) current, 0, v.length);
                } else {
                    f.set(target, value);
                }
            } catch (final IllegalAccessException ex) {
                throw new IllegalStateException("cannot restore random generator field " + f, ex);
            }
        }
    }

    private static List<Object> generators() {
        final List<Object> gs = new ArrayList<>();
        final Random r = Utils.getRandomGenerator();
        gs.add(r);
        final RandomDataGenerator rdg = Utils.getRandomDataGenerator();
        final RandomGenerator inner = (RandomGenerator) get(rdg, "rand");
        if (inner != null) {
            gs.add(inner);
        }
        if (get(rdg, "secRand") != null) {
            throw new IllegalStateException("GATK's secure random generator is in use; scantk hc cannot keep it per engine");
        }
        return gs;
    }

    private void save(final Object target) {
        for (Class<?> c = target.getClass(); c != null && c != Object.class; c = c.getSuperclass()) {
            for (final Field f : c.getDeclaredFields()) {
                final int m = f.getModifiers();
                if (Modifier.isStatic(m)) {
                    continue;
                }
                f.setAccessible(true);
                final Object v;
                try {
                    v = f.get(target);
                } catch (final IllegalAccessException ex) {
                    throw new IllegalStateException("cannot read random generator field " + f, ex);
                }
                if (v instanceof AtomicLong) {
                    saved.add(new Object[] {target, f, ((AtomicLong) v).get()});
                } else if (v instanceof int[]) {
                    saved.add(new Object[] {target, f, ((int[]) v).clone()});
                } else if (Modifier.isFinal(m)) {
                    continue;  // constant tables (e.g. Well19937c's index tables)
                } else if (f.getType().isPrimitive()) {
                    saved.add(new Object[] {target, f, v});
                } else {
                    throw new IllegalStateException("unexpected random generator state field " + f);
                }
            }
        }
    }

    private static Object get(final Object o, final String name) {
        try {
            final Field f = o.getClass().getDeclaredField(name);
            f.setAccessible(true);
            return f.get(o);
        } catch (final ReflectiveOperationException ex) {
            throw new IllegalStateException("cannot read " + o.getClass().getName() + "." + name, ex);
        }
    }
}
