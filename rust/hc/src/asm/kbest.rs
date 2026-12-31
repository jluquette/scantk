//! GraphBasedKBestHaplotypeFinder (GATK 4.7.0.0), with java.util.PriorityQueue's exact heap order.
use super::graph::{Graph, E, V};
use std::cmp::Ordering;
use super::fx::{FxMap as HashMap, FxSet as HashSet};

pub struct KBest {
    pub edges: Vec<E>,
    pub first: V,
    pub last: V,
    pub score: f64,
    bases: std::cell::OnceCell<Vec<u8>>,
}

impl KBest {
    pub fn bases(&self, g: &Graph) -> &Vec<u8> {
        self.bases.get_or_init(|| {
            // Path.getBases: the first vertex's sequence, then each edge target's (SeqVertex: whole sequence)
            let mut b = g.seq[self.first as usize].clone();
            for &e in &self.edges { b.extend_from_slice(&g.seq[g.tgt(e) as usize]); }
            b
        })
    }
}

/// Double.compare
pub fn java_double_compare(a: f64, b: f64) -> Ordering {
    if a < b { return Ordering::Less; }
    if a > b { return Ordering::Greater; }
    let bits = |x: f64| -> i64 { if x.is_nan() { 0x7ff8000000000000 } else { x.to_bits() as i64 } };
    bits(a).cmp(&bits(b))
}

/// K_BEST_HAPLOTYPE_COMPARATOR: score descending, then bases in reverse BASES_COMPARATOR order
fn cmp(g: &Graph, a: &KBest, b: &KBest) -> Ordering {
    match java_double_compare(b.score, a.score) {
        Ordering::Equal => {
            let (x, y) = (b.bases(g), a.bases(g));   // BASES_COMPARATOR.reversed(): compare(b, a)
            let n = x.len().min(y.len());
            for i in 0..n {
                let c = (x[i] as i8).cmp(&(y[i] as i8));
                if c != Ordering::Equal { return c; }
            }
            x.len().cmp(&y.len())
        }
        o => o,
    }
}

/// java.util.PriorityQueue (binary heap: siftUp / siftDown as in OpenJDK)
struct Pq { q: Vec<KBest> }
impl Pq {
    fn offer(&mut self, g: &Graph, x: KBest) {
        self.q.push(x);
        let mut k = self.q.len() - 1;
        while k > 0 {
            let parent = (k - 1) >> 1;
            if cmp(g, &self.q[k], &self.q[parent]) != Ordering::Less { break; }
            self.q.swap(k, parent);
            k = parent;
        }
    }
    fn poll(&mut self, g: &Graph) -> Option<KBest> {
        if self.q.is_empty() { return None; }
        let last = self.q.pop().unwrap();
        if self.q.is_empty() { return Some(last); }
        let result = std::mem::replace(&mut self.q[0], last);
        let n = self.q.len();
        let half = n >> 1;
        let mut k = 0;
        while k < half {
            let mut child = 2 * k + 1;
            let right = child + 1;
            if right < n && cmp(g, &self.q[child], &self.q[right]) == Ordering::Greater { child = right; }
            if cmp(g, &self.q[k], &self.q[child]) != Ordering::Greater { break; }
            self.q.swap(k, child);
            k = child;
        }
        Some(result)
    }
}

/// KBestHaplotypeFinder.removeCyclesAndVerticesThatDontLeadToSinks (when the graph has cycles)
fn remove_cycles(g: &Graph, sources: &[V], sinks: &HashSet<V>) -> Result<Graph, String> {
    let mut e_rm: HashSet<E> = HashSet::default();
    let mut v_rm: HashSet<V> = HashSet::default();
    let mut found = false;
    fn guilty(g: &Graph, v: V, sinks: &HashSet<V>, e_rm: &mut HashSet<E>, v_rm: &mut HashSet<V>, parents: &mut HashSet<V>) -> bool {
        if sinks.contains(&v) { return true; }
        parents.insert(v);
        let mut reaches = false;
        for &e in &g.outs[v as usize] {
            let c = g.tgt(e);
            if parents.contains(&c) { e_rm.insert(e); } else {
                let r = guilty(g, c, sinks, e_rm, v_rm, parents);
                reaches = reaches || r;
            }
        }
        if !reaches { v_rm.insert(v); }
        reaches
    }
    for &s in sources {
        let mut parents = HashSet::default();
        found = guilty(g, s, sinks, &mut e_rm, &mut v_rm, &mut parents) || found;
    }
    if !found { return Err("could not find any path from the source vertex to the sink vertex after removing cycles".into()); }
    if e_rm.is_empty() && v_rm.is_empty() { return Err("cannot find a way to remove the cycles".into()); }
    let mut r = g.clone();
    let es: Vec<E> = e_rm.into_iter().collect();
    r.remove_edges(&es);
    let vs: Vec<V> = v_rm.into_iter().collect();
    r.remove_vertices(&vs);
    Ok(r)
}

/// findBestHaplotypes(max) from `source` to `sink`; returns the graph searched (cycles removed) too.
pub fn find_best(g0: &Graph, source: V, sink: V, max: usize, log10: &dyn Fn(i32) -> f64) -> Result<(Graph, Vec<KBest>), String> {
    let sinks: HashSet<V> = [sink].into_iter().collect();
    let g = if g0.has_cycles() { remove_cycles(g0, &[source], &sinks)? } else { g0.clone() };
    let mut result = Vec::new();
    let mut pq = Pq { q: Vec::new() };
    pq.offer(&g, KBest { edges: Vec::new(), first: source, last: source, score: 0.0, bases: Default::default() });
    let mut counts: HashMap<V, usize> = HashMap::default();
    while result.len() < max {
        let Some(p) = pq.poll(&g) else { break };
        let v = p.last;
        if sinks.contains(&v) {
            result.push(p);
        } else {
            let c = counts.entry(v).or_insert(0);
            let before = *c;
            *c += 1;
            if before < max {
                let outs = g.outs[v as usize].clone();
                let total: i32 = outs.iter().map(|&e| g.ed(e).mult).sum();
                for e in outs {
                    let mut edges = p.edges.clone();
                    edges.push(e);
                    let score = p.score + (log10(g.ed(e).mult) - log10(total));
                    pq.offer(&g, KBest { edges, first: p.first, last: g.tgt(e), score, bases: Default::default() });
                }
            }
        }
    }
    Ok((g, result))
}
