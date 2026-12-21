/*
 * SCANTK (experimental, off unless SCANTK_SP1=1): prunes non-reference assembly-graph chains whose
 * read support has the "samples + 1" profile: reads spread over >= SCANTK_SP1_MIN_SAMPLES samples
 * (default 2), one read per sample except one sample with two, and no read from an exempt sample
 * (SCANTK_SP1_EXEMPT, comma list, e.g. the bulk). Per-sample support of a chain = the most reads that
 * sample puts on any one edge of the chain. Runs in ReadThreadingAssembler next to GATK's chain pruning,
 * i.e. before haplotypes are listed and scored. Chains with edges lacking per-sample data are kept.
 * SCANTK_SP1_RULES (comma list, default "sp1"): sp1 = the samples+1 rule above; one2 = reads from exactly one
 * non-exempt sample, exactly 2 reads.
 */
package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs;

import java.util.*;
import java.util.concurrent.atomic.AtomicLong;

public final class ScantkSamplesPlusOne<V extends BaseVertex, E extends BaseEdge> extends ChainPruner<V, E> {
    private static final boolean ENABLED = "1".equals(System.getenv("SCANTK_SP1"));
    private static final Set<String> EXEMPT = new HashSet<>();
    private static final int MIN_SAMPLES;
    private static final boolean RULE_SP1, RULE_ONE2;
    private static final AtomicLong GRAPHS = new AtomicLong(), CHAINS = new AtomicLong(), PRUNED = new AtomicLong();
    static {
        final String ex = System.getenv("SCANTK_SP1_EXEMPT");
        if (ex != null) for (final String s : ex.split(",")) if (!s.isEmpty()) EXEMPT.add(s);
        final String m = System.getenv("SCANTK_SP1_MIN_SAMPLES");
        MIN_SAMPLES = m == null ? 2 : Integer.parseInt(m);
        final String ru = System.getenv("SCANTK_SP1_RULES");
        final List<String> rules = Arrays.asList((ru == null ? "sp1" : ru).split(","));
        RULE_SP1 = rules.contains("sp1"); RULE_ONE2 = rules.contains("one2");
        if (ENABLED) Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println(
                "SCANTK_SP1: graphs " + GRAPHS + ", non-ref chains with per-sample data " + CHAINS + ", pruned " + PRUNED
                + " (rules sp1=" + RULE_SP1 + " one2=" + RULE_ONE2 + ", exempt " + EXEMPT + ", min samples " + MIN_SAMPLES + ")")));
    }

    public static boolean enabled() { return ENABLED; }

    /** Prune samples+1 chains from the graph if enabled; otherwise do nothing. */
    public static <V extends BaseVertex, E extends BaseEdge> void apply(final BaseGraph<V, E> graph) {
        if (!ENABLED) return;
        GRAPHS.incrementAndGet();
        new ScantkSamplesPlusOne<V, E>().pruneLowWeightChains(graph);
    }

    @Override
    protected Collection<Path<V, E>> chainsToRemove(final List<Path<V, E>> chains) {
        final List<Path<V, E>> out = new ArrayList<>();
        for (final Path<V, E> chain : chains) {
            final Map<String, Integer> best = new HashMap<>();
            boolean usable = true;
            for (final E e : chain.getEdges()) {
                if (e.isRef() || !(e instanceof MultiSampleEdge)) { usable = false; break; }
                final Map<String, Integer> ps = ((MultiSampleEdge) e).scantkPerSample();
                if (ps == null) { usable = false; break; }
                ps.forEach((s, n) -> best.merge(s, n, Math::max));
            }
            if (!usable || best.isEmpty()) continue;
            CHAINS.incrementAndGet();
            int total = 0;
            boolean exempt = false;
            for (final Map.Entry<String, Integer> x : best.entrySet()) {
                total += x.getValue();
                if (EXEMPT.contains(x.getKey())) exempt = true;
            }
            final boolean sp1 = RULE_SP1 && best.size() >= MIN_SAMPLES && total == best.size() + 1;
            final boolean one2 = RULE_ONE2 && best.size() == 1 && total == 2;
            if (!exempt && (sp1 || one2)) { out.add(chain); PRUNED.incrementAndGet(); }
        }
        return out;
    }
}
