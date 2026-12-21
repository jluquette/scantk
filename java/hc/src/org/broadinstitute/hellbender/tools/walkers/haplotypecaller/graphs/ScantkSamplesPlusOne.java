/*
 * SCANTK (experimental, off unless SCANTK_SP1=1): prunes non-reference assembly-graph chains whose
 * read support has the "samples + 1" profile: reads spread over >= SCANTK_SP1_MIN_SAMPLES samples
 * (default 2), one read per sample except one sample with two, and no read from an exempt sample
 * (SCANTK_SP1_EXEMPT, comma list, e.g. the bulk). Per-sample support of a chain = the most reads that
 * sample puts on any one edge of the chain. Runs in ReadThreadingAssembler next to GATK's chain pruning,
 * i.e. before haplotypes are listed and scored. Chains with edges lacking per-sample data are kept.
 * SCANTK_SP1_RULES (comma list, default "sp1"): sp1 = the samples+1 rule above; one2 = reads from exactly one
 * non-exempt sample, exactly 2 reads; vaf = no exempt-sample read and every sample's VAF <= SCANTK_SP1_MAX_VAF
 * (default 0.10), VAF = chain reads / (chain reads + the sample's reads on the competing edges at the chain's start
 * vertex, or at its end vertex when the start has none). Chains without competing per-sample data are kept.
 */
package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs;

import java.util.*;
import java.util.concurrent.atomic.AtomicLong;

public final class ScantkSamplesPlusOne<V extends BaseVertex, E extends BaseEdge> extends ChainPruner<V, E> {
    private static final boolean ENABLED = "1".equals(System.getenv("SCANTK_SP1"));
    private static final Set<String> EXEMPT = new HashSet<>();
    private static final int MIN_SAMPLES;
    private static final boolean RULE_SP1, RULE_ONE2, RULE_VAF;
    private static final double MAX_VAF;
    private static final AtomicLong GRAPHS = new AtomicLong(), CHAINS = new AtomicLong(), PRUNED = new AtomicLong();
    static {
        final String ex = System.getenv("SCANTK_SP1_EXEMPT");
        if (ex != null) for (final String s : ex.split(",")) if (!s.isEmpty()) EXEMPT.add(s);
        final String m = System.getenv("SCANTK_SP1_MIN_SAMPLES");
        MIN_SAMPLES = m == null ? 2 : Integer.parseInt(m);
        final String ru = System.getenv("SCANTK_SP1_RULES");
        final List<String> rules = Arrays.asList((ru == null ? "sp1" : ru).split(","));
        RULE_SP1 = rules.contains("sp1"); RULE_ONE2 = rules.contains("one2"); RULE_VAF = rules.contains("vaf");
        final String mv = System.getenv("SCANTK_SP1_MAX_VAF");
        MAX_VAF = mv == null ? 0.10 : Double.parseDouble(mv);
        if (ENABLED) Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println(
                "SCANTK_SP1: graphs " + GRAPHS + ", non-ref chains with per-sample data " + CHAINS + ", pruned " + PRUNED
                + " (rules sp1=" + RULE_SP1 + " one2=" + RULE_ONE2 + " vaf<=" + (RULE_VAF ? String.valueOf(MAX_VAF) : "off") + ", exempt " + EXEMPT + ", min samples " + MIN_SAMPLES + ")")));
    }

    public static boolean enabled() { return ENABLED; }

    /** Prune samples+1 chains from the graph if enabled; otherwise do nothing. */
    public static <V extends BaseVertex, E extends BaseEdge> void apply(final BaseGraph<V, E> graph) {
        if (!ENABLED) return;
        GRAPHS.incrementAndGet();
        new ScantkSamplesPlusOne<V, E>().pruneLowWeightChains(graph);
    }

    /** Every sample's reads on the chain are <= MAX_VAF of (chain + competing edges at the branch point). */
    private boolean lowVaf(final Path<V, E> chain, final Map<String, Integer> best) {
        final BaseGraph<V, E> g = chain.getGraph();
        final E first = chain.getEdges().get(0), last = chain.getEdges().get(chain.getEdges().size() - 1);
        Map<String, Integer> comp = competitors(g.outgoingEdgesOf(chain.getFirstVertex()), first);
        if (comp == null) comp = competitors(g.incomingEdgesOf(chain.getLastVertex()), last);
        if (comp == null) return false;
        for (final Map.Entry<String, Integer> x : best.entrySet()) {
            final int a = x.getValue(), r = comp.getOrDefault(x.getKey(), 0);
            if (a > MAX_VAF * (a + r)) return false;
        }
        return true;
    }

    private Map<String, Integer> competitors(final Set<E> edges, final E self) {
        Map<String, Integer> c = null;
        for (final E e : edges) {
            if (e == self || !(e instanceof MultiSampleEdge)) continue;
            final Map<String, Integer> ps = ((MultiSampleEdge) e).scantkPerSample();
            if (ps == null) continue;
            if (c == null) c = new HashMap<>();
            for (final Map.Entry<String, Integer> x : ps.entrySet()) c.merge(x.getKey(), x.getValue(), Integer::sum);
        }
        return c;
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
            final boolean vaf = RULE_VAF && !exempt && !sp1 && !one2 && lowVaf(chain, best);
            if (!exempt && (sp1 || one2 || vaf)) { out.add(chain); PRUNED.incrementAndGet(); }
        }
        return out;
    }
}
