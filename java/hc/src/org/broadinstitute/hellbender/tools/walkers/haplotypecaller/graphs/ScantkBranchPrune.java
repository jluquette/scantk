/*
 * SCANTK (off unless SCANTK_PRUNE=1; collate region sets it, with the bulks exempt, for its s presets): prunes non-reference assembly-graph chains whose per-sample read
 * support looks like noise, right after GATK's chain pruning (before haplotypes are listed and scored).
 * Per-sample support of a chain = the most reads that sample puts on any one edge of the chain. A chain with any read
 * from an exempt sample (SCANTK_PRUNE_EXEMPT, comma list, e.g. the bulk) is never pruned. Rules (SCANTK_PRUNE_RULES,
 * comma list; default all three):
 *   scatter  - reads spread over >= SCANTK_PRUNE_MIN_SAMPLES samples (default 2), one per sample plus one extra read
 *              (total = samples + 1)
 *   lonepair - exactly 2 reads, both from one sample
 *   lowvaf   - every sample's VAF <= SCANTK_PRUNE_MAX_VAF (default 0.10); VAF = chain reads / (chain reads + that
 *              sample's reads on the competing edges at the chain's start vertex, or at its end vertex when the start
 *              has none). Chains without competing per-sample data are kept.
 * Chains with edges lacking per-sample data are kept.
 *
 * Diagnostics (SCANTK_PRUNE_LOG_DIR set): one TSV per JVM, DIR/prune_chains.PID.tsv, with a row for every non-reference
 * chain that has per-sample data, pruned or kept, so that what pruning removes can be measured against cell count
 * (over-pruning at scale). The assembly region and k-mer size come from ReadThreadingAssembler (setContext). Each rule
 * is evaluated on its own (would_*), whether or not it is enabled; lowvaf_max is the largest per-sample VAF used by
 * the lowvaf rule (NA without competing per-sample data).
 */
package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs;

import java.util.*;
import java.util.concurrent.atomic.AtomicLong;
import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;

public final class ScantkBranchPrune<V extends BaseVertex, E extends BaseEdge> extends ChainPruner<V, E> {
    private static final boolean ENABLED = "1".equals(System.getenv("SCANTK_PRUNE"));
    private static final Set<String> EXEMPT = new HashSet<>();
    private static final int MIN_SAMPLES;
    private static final boolean RULE_SCATTER, RULE_LONEPAIR, RULE_LOWVAF;
    private static final double MAX_VAF;
    private static final AtomicLong GRAPHS = new AtomicLong(), CHAINS = new AtomicLong(), PRUNED = new AtomicLong();
    private static final String LOG_DIR = System.getenv("SCANTK_PRUNE_LOG_DIR");
    private static BufferedWriter LOG;
    private static final ThreadLocal<String> CONTEXT = ThreadLocal.withInitial(() -> "NA");
    private static final ThreadLocal<Integer> KMER = ThreadLocal.withInitial(() -> -1);
    /** Diagnostics: the assembly region now being assembled on this thread. */
    public static void setContext(final String region) { CONTEXT.set(region); }
    /** Diagnostics: the k-mer size of the graph about to be pruned on this thread. */
    public static void setKmer(final int k) { KMER.set(k); }
    private static synchronized void log(final String row) {
        try {
            if (LOG == null) {
                LOG = new BufferedWriter(new FileWriter(LOG_DIR + "/prune_chains." + ProcessHandle.current().pid() + ".tsv"), 1 << 16);
                LOG.write("region\tkmer\tn_samples\ttotal_reads\tmax_sample_reads\texempt\twould_scatter\twould_lonepair\twould_lowvaf\tlowvaf_max\tpruned\trule\tchain_edges\tseq_len\tseq\tsamples\n");
            }
            LOG.write(row);
        } catch (final IOException e) { throw new RuntimeException("SCANTK_PRUNE_LOG_DIR: " + e.getMessage(), e); }
    }
    static {
        final String ex = System.getenv("SCANTK_PRUNE_EXEMPT");
        if (ex != null) for (final String s : ex.split(",")) if (!s.isEmpty()) EXEMPT.add(s);
        final String m = System.getenv("SCANTK_PRUNE_MIN_SAMPLES");
        MIN_SAMPLES = m == null ? 2 : Integer.parseInt(m);
        final String ru = System.getenv("SCANTK_PRUNE_RULES");
        final List<String> rules = Arrays.asList((ru == null ? "scatter,lonepair,lowvaf" : ru).split(","));
        RULE_SCATTER = rules.contains("scatter"); RULE_LONEPAIR = rules.contains("lonepair"); RULE_LOWVAF = rules.contains("lowvaf");
        for (final String r : rules) if (!Arrays.asList("scatter", "lonepair", "lowvaf").contains(r)) throw new IllegalArgumentException("SCANTK_PRUNE_RULES: unknown rule " + r);
        final String mv = System.getenv("SCANTK_PRUNE_MAX_VAF");
        MAX_VAF = mv == null ? 0.10 : Double.parseDouble(mv);
        if (ENABLED) Runtime.getRuntime().addShutdownHook(new Thread(() -> {
            synchronized (ScantkBranchPrune.class) { if (LOG != null) try { LOG.close(); } catch (final IOException e) { /* ignore */ } }
        }));
        if (ENABLED) Runtime.getRuntime().addShutdownHook(new Thread(() -> System.err.println(
                "SCANTK_PRUNE: graphs " + GRAPHS + ", non-ref chains with per-sample data " + CHAINS + ", pruned " + PRUNED
                + " (scatter=" + RULE_SCATTER + " lonepair=" + RULE_LONEPAIR + " lowvaf<=" + (RULE_LOWVAF ? String.valueOf(MAX_VAF) : "off") + ", exempt " + EXEMPT + ", min samples " + MIN_SAMPLES + ")")));
    }

    public static boolean enabled() { return ENABLED; }

    /** Prune samples+1 chains from the graph if enabled; otherwise do nothing. */
    public static <V extends BaseVertex, E extends BaseEdge> void apply(final BaseGraph<V, E> graph) {
        if (!ENABLED) return;
        GRAPHS.incrementAndGet();
        new ScantkBranchPrune<V, E>().pruneLowWeightChains(graph);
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

    /** Diagnostics: the largest per-sample VAF lowVaf() would compare with MAX_VAF; NaN without competing data. */
    private double lowVafMax(final Path<V, E> chain, final Map<String, Integer> best) {
        final BaseGraph<V, E> g = chain.getGraph();
        final E first = chain.getEdges().get(0), last = chain.getEdges().get(chain.getEdges().size() - 1);
        Map<String, Integer> comp = competitors(g.outgoingEdgesOf(chain.getFirstVertex()), first);
        if (comp == null) comp = competitors(g.incomingEdgesOf(chain.getLastVertex()), last);
        if (comp == null) return Double.NaN;
        double m = 0;
        for (final Map.Entry<String, Integer> x : best.entrySet()) {
            final int a = x.getValue(), r = comp.getOrDefault(x.getKey(), 0);
            m = Math.max(m, a / (double) (a + r));
        }
        return m;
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
            final boolean scatter = RULE_SCATTER && best.size() >= MIN_SAMPLES && total == best.size() + 1;
            final boolean lonepair = RULE_LONEPAIR && best.size() == 1 && total == 2;
            final boolean lowvaf = RULE_LOWVAF && !exempt && !scatter && !lonepair && lowVaf(chain, best);
            final boolean pruned = !exempt && (scatter || lonepair || lowvaf);
            if (pruned) { out.add(chain); PRUNED.incrementAndGet(); }
            if (LOG_DIR != null) {
                int maxs = 0; for (final int v : best.values()) maxs = Math.max(maxs, v);
                final boolean wS = best.size() >= MIN_SAMPLES && total == best.size() + 1, wL = best.size() == 1 && total == 2;
                final double vm = lowVafMax(chain, best);
                final boolean wV = !Double.isNaN(vm) && vm <= MAX_VAF;
                final StringBuilder seq = new StringBuilder();
                { boolean firstV = true; for (final V v : chain.getVertices()) { seq.append(new String(v.getAdditionalSequence(firstV))); firstV = false; } }
                final String sq = seq.length() > 300 ? seq.substring(0, 300) + "..." : seq.toString();
                final List<String> ss = new ArrayList<>();
                best.entrySet().stream().sorted((a, b) -> b.getValue() - a.getValue() != 0 ? b.getValue() - a.getValue() : a.getKey().compareTo(b.getKey()))
                    .limit(30).forEach(x -> ss.add(x.getKey() + ":" + x.getValue()));
                final String rule = !pruned ? "-" : scatter ? "scatter" : lonepair ? "lonepair" : "lowvaf";
                log(CONTEXT.get() + "\t" + KMER.get() + "\t" + best.size() + "\t" + total + "\t" + maxs + "\t" + (exempt ? 1 : 0)
                    + "\t" + (wS ? 1 : 0) + "\t" + (wL ? 1 : 0) + "\t" + (wV ? 1 : 0) + "\t" + (Double.isNaN(vm) ? "NA" : String.format("%.4f", vm))
                    + "\t" + (pruned ? 1 : 0) + "\t" + rule + "\t" + chain.getEdges().size() + "\t" + seq.length() + "\t" + sq
                    + "\t" + String.join(",", ss) + (best.size() > 30 ? ",..." : "") + "\n");
            }
        }
        return out;
    }
}
