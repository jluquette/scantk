//! A directed graph with jgrapht 1.1.0's DefaultDirectedGraph semantics as GATK uses it (BaseGraph):
//! vertices and edges iterate in insertion order (LinkedHashMap); each vertex's incoming and outgoing
//! edges are lists in insertion order (ArrayUnenforcedSet), and removal keeps the others' order; at
//! most one edge per (source, target); loops allowed. Vertices and edges are identified by their ids
//! (GATK's vertices compare by identity), never reused.
use super::fx::FxMap as HashMap;

pub type V = u32;
pub type E = u32;

#[derive(Clone, Debug)]
pub struct EdgeData {
    pub src: V,
    pub tgt: V,
    pub mult: i32,
    pub is_ref: bool,
    /// MultiSampleEdge: the pruning multiplicity (its one-slot queue) and the current sample's count.
    pub prune: i32,
    pub cur: i32,
    /// SCANTK (ScantkBranchPrune only): reads per sample (sample id, count), in first-recorded order; empty
    /// is Java's null map (counts are recorded only when positive)
    pub ps: Vec<(u32, i32)>,
}

impl EdgeData {
    /// MultiSampleEdge(isRef, multiplicity, 1) / BaseEdge(isRef, multiplicity)
    pub fn new(is_ref: bool, mult: i32) -> EdgeData { EdgeData { src: 0, tgt: 0, mult, is_ref, prune: mult, cur: mult, ps: Vec::new() } }
    /// copy(): a new edge with the same multiplicity and ref flag (MultiSampleEdge: queue reset)
    pub fn copy(&self) -> EdgeData { EdgeData::new(self.is_ref, self.mult) }
    pub fn inc(&mut self, n: i32) { self.mult += n; self.cur += n; }
    /// flushSingleSampleMultiplicity with one pruning sample
    pub fn flush(&mut self) { self.prune = self.prune.max(self.cur); self.cur = 0; }
    /// SCANTK: MultiSampleEdge.scantkRecordSample (before the flush)
    pub fn record_sample(&mut self, sample: u32) {
        if self.cur > 0 {
            match self.ps.iter_mut().find(|x| x.0 == sample) { Some(x) => x.1 += self.cur, None => self.ps.push((sample, self.cur)) }
        }
    }
}

#[derive(Clone)]
pub struct Graph {
    pub seq: Vec<Vec<u8>>,       // per vertex id: its sequence (kmer, or SeqVertex sequence)
    alive_v: Vec<bool>,
    order_v: Vec<V>,             // insertion order (dead ones skipped)
    n_v: usize,
    pub ins: Vec<Vec<E>>,
    pub outs: Vec<Vec<E>>,
    pub e: Vec<EdgeData>,
    alive_e: Vec<bool>,
    order_e: Vec<E>,
    n_e: usize,
    pair: HashMap<(V, V), E>,
    pub kmer: usize,
}

impl Graph {
    pub fn new(kmer: usize) -> Graph {
        Graph { seq: Vec::new(), alive_v: Vec::new(), order_v: Vec::new(), n_v: 0, ins: Vec::new(), outs: Vec::new(),
                e: Vec::new(), alive_e: Vec::new(), order_e: Vec::new(), n_e: 0, pair: HashMap::default(), kmer }
    }

    pub fn add_vertex(&mut self, seq: Vec<u8>) -> V {
        let v = self.seq.len() as V;
        self.seq.push(seq);
        self.alive_v.push(true);
        self.order_v.push(v);
        self.ins.push(Vec::new());
        self.outs.push(Vec::new());
        self.n_v += 1;
        if self.order_v.len() > 64 && self.order_v.len() > 2 * self.n_v { self.compact_v(); }
        v
    }

    fn compact_v(&mut self) {
        let a = &self.alive_v;
        self.order_v.retain(|&v| a[v as usize]);
    }
    fn compact_e(&mut self) {
        let a = &self.alive_e;
        self.order_e.retain(|&e| a[e as usize]);
    }

    pub fn has_vertex(&self, v: V) -> bool { (v as usize) < self.alive_v.len() && self.alive_v[v as usize] }
    pub fn has_edge(&self, e: E) -> bool { (e as usize) < self.alive_e.len() && self.alive_e[e as usize] }
    pub fn vertex_count(&self) -> usize { self.n_v }
    pub fn edge_count(&self) -> usize { self.n_e }

    /// vertexSet() in order (a snapshot)
    pub fn vertices(&self) -> Vec<V> { self.order_v.iter().copied().filter(|&v| self.alive_v[v as usize]).collect() }
    /// edgeSet() in order (a snapshot)
    pub fn edges(&self) -> Vec<E> { self.order_e.iter().copied().filter(|&e| self.alive_e[e as usize]).collect() }
    /// The first vertex in order satisfying f (vertexSet().stream().filter(f).findFirst())
    pub fn first_vertex(&self, mut f: impl FnMut(V) -> bool) -> Option<V> {
        self.order_v.iter().copied().find(|&v| self.alive_v[v as usize] && f(v))
    }

    pub fn get_edge(&self, s: V, t: V) -> Option<E> { self.pair.get(&(s, t)).copied() }

    /// addEdge(s, t, e): None (false) if an edge s -> t exists already; panics on a missing vertex (GATK throws).
    pub fn add_edge(&mut self, s: V, t: V, mut d: EdgeData) -> Option<E> {
        assert!(self.has_vertex(s) && self.has_vertex(t), "addEdge: no such vertex in graph");
        if self.pair.contains_key(&(s, t)) { return None; }
        let e = self.e.len() as E;
        d.src = s;
        d.tgt = t;
        self.e.push(d);
        self.alive_e.push(true);
        self.order_e.push(e);
        self.n_e += 1;
        self.pair.insert((s, t), e);
        self.outs[s as usize].push(e);
        self.ins[t as usize].push(e);
        if self.order_e.len() > 64 && self.order_e.len() > 2 * self.n_e { self.compact_e(); }
        Some(e)
    }

    pub fn remove_edge(&mut self, e: E) -> bool {
        if !self.has_edge(e) { return false; }
        let (s, t) = (self.e[e as usize].src, self.e[e as usize].tgt);
        self.alive_e[e as usize] = false;
        self.n_e -= 1;
        self.pair.remove(&(s, t));
        let o = &mut self.outs[s as usize];
        if let Some(i) = o.iter().position(|&x| x == e) { o.remove(i); }
        let n = &mut self.ins[t as usize];
        if let Some(i) = n.iter().position(|&x| x == e) { n.remove(i); }
        true
    }

    pub fn remove_edges(&mut self, es: &[E]) { for &e in es { self.remove_edge(e); } }

    pub fn remove_vertex(&mut self, v: V) -> bool {
        if !self.has_vertex(v) { return false; }
        let touching: Vec<E> = self.ins[v as usize].iter().chain(self.outs[v as usize].iter()).copied().collect();
        for e in touching { self.remove_edge(e); }
        self.alive_v[v as usize] = false;
        self.n_v -= 1;
        true
    }

    pub fn remove_vertices(&mut self, vs: &[V]) { for &v in vs { self.remove_vertex(v); } }

    pub fn src(&self, e: E) -> V { self.e[e as usize].src }
    pub fn tgt(&self, e: E) -> V { self.e[e as usize].tgt }
    pub fn ed(&self, e: E) -> &EdgeData { &self.e[e as usize] }
    pub fn ed_mut(&mut self, e: E) -> &mut EdgeData { &mut self.e[e as usize] }
    pub fn in_degree(&self, v: V) -> usize { self.ins[v as usize].len() }
    pub fn out_degree(&self, v: V) -> usize { self.outs[v as usize].len() }

    /// outgoingVerticesOf / incomingVerticesOf (LinkedHashSet: first occurrence order)
    pub fn out_vertices(&self, v: V) -> Vec<V> { dedup(self.outs[v as usize].iter().map(|&e| self.tgt(e))) }
    pub fn in_vertices(&self, v: V) -> Vec<V> { dedup(self.ins[v as usize].iter().map(|&e| self.src(e))) }

    // --- BaseGraph
    pub fn is_reference_node(&self, v: V) -> bool {
        self.ins[v as usize].iter().chain(self.outs[v as usize].iter()).any(|&e| self.ed(e).is_ref) || self.n_v == 1
    }
    pub fn is_source(&self, v: V) -> bool { self.in_degree(v) == 0 }
    pub fn is_sink(&self, v: V) -> bool { self.out_degree(v) == 0 }
    pub fn is_ref_source(&self, v: V) -> bool {
        if self.ins[v as usize].iter().any(|&e| self.ed(e).is_ref) { return false; }
        if self.outs[v as usize].iter().any(|&e| self.ed(e).is_ref) { return true; }
        self.n_v == 1
    }
    pub fn is_ref_sink(&self, v: V) -> bool {
        if self.outs[v as usize].iter().any(|&e| self.ed(e).is_ref) { return false; }
        if self.ins[v as usize].iter().any(|&e| self.ed(e).is_ref) { return true; }
        self.n_v == 1
    }
    pub fn ref_source(&self) -> Option<V> { self.first_vertex(|v| self.is_ref_source(v)) }
    pub fn ref_sink(&self) -> Option<V> { self.first_vertex(|v| self.is_ref_sink(v)) }
    pub fn sources(&self) -> Vec<V> { self.vertices().into_iter().filter(|&v| self.is_source(v)).collect() }
    pub fn sinks(&self) -> Vec<V> { self.vertices().into_iter().filter(|&v| self.is_sink(v)).collect() }

    /// getNextReferenceVertex(v, allowNonRefPaths, blacklistedEdge)
    pub fn next_ref_vertex(&self, v: Option<V>, allow_non_ref: bool, black: Option<E>) -> Option<V> {
        let v = v?;
        let outs = &self.outs[v as usize];
        if outs.is_empty() { return None; }
        for &e in outs { if self.ed(e).is_ref { return Some(self.tgt(e)); } }
        if !allow_non_ref { return None; }
        let es: Vec<E> = outs.iter().copied().filter(|&e| Some(e) != black).take(2).collect();
        if es.len() == 1 { Some(self.tgt(es[0])) } else { None }
    }
    /// getPrevReferenceVertex
    pub fn prev_ref_vertex(&self, v: V) -> Option<V> {
        self.ins[v as usize].iter().map(|&e| self.src(e)).find(|&u| self.is_reference_node(u))
    }

    /// incomingEdgeOf / outgoingEdgeOf (None if none; panics with several: GATK throws)
    pub fn in_edge(&self, v: V) -> Option<E> {
        let l = &self.ins[v as usize];
        assert!(l.len() <= 1, "Cannot get a single incoming edge for a vertex with multiple incoming edges");
        l.first().copied()
    }
    pub fn out_edge(&self, v: V) -> Option<E> {
        let l = &self.outs[v as usize];
        assert!(l.len() <= 1, "Cannot get a single outgoing edge for a vertex with multiple outgoing edges");
        l.first().copied()
    }

    /// removeSingletonOrphanVertices (BaseGraph's)
    pub fn remove_singleton_orphans(&mut self) {
        let rm: Vec<V> = self.vertices().into_iter()
            .filter(|&v| self.in_degree(v) == 0 && self.out_degree(v) == 0 && !self.is_ref_source(v)).collect();
        self.remove_vertices(&rm);
    }

    /// Vertices reachable from `start` following incoming and/or outgoing edges (BaseGraphIterator), as a mask.
    pub fn reach(&self, start: V, incoming: bool, outgoing: bool) -> Vec<bool> {
        let mut seen = vec![false; self.seq.len()];
        let mut todo = vec![start];
        while let Some(v) = todo.pop() {
            if seen[v as usize] { continue; }
            seen[v as usize] = true;
            if incoming { for &e in &self.ins[v as usize] { todo.push(self.src(e)); } }
            if outgoing { for &e in &self.outs[v as usize] { todo.push(self.tgt(e)); } }
        }
        seen
    }

    /// removeVerticesNotConnectedToRefRegardlessOfEdgeDirection
    pub fn remove_vertices_not_connected_to_ref_any_direction(&mut self) {
        let keep = match self.ref_source() { Some(r) => self.reach(r, true, true), None => vec![false; self.seq.len()] };
        let rm: Vec<V> = self.vertices().into_iter().filter(|&v| !keep[v as usize]).collect();
        self.remove_vertices(&rm);
    }

    /// removePathsNotConnectedToRef; Err: GATK throws
    pub fn remove_paths_not_connected_to_ref(&mut self) -> Result<(), String> {
        let (Some(a), Some(b)) = (self.ref_source(), self.ref_sink()) else {
            return Err("Graph must have ref source and sink vertices".into());
        };
        let from_src = self.reach(a, false, true);
        let from_sink = self.reach(b, true, false);
        let rm: Vec<V> = self.vertices().into_iter().filter(|&v| !(from_src[v as usize] && from_sink[v as usize])).collect();
        self.remove_vertices(&rm);
        if self.sinks().len() > 1 { return Err("Should have eliminated all but the reference sink".into()); }
        if self.sources().len() > 1 { return Err("Should have eliminated all but the reference source".into()); }
        Ok(())
    }

    /// CycleDetector.detectCycles
    pub fn has_cycles(&self) -> bool {
        // iterative DFS with colors: 0 new, 1 on stack, 2 done
        let mut color = vec![0u8; self.seq.len()];
        for s in self.vertices() {
            if color[s as usize] != 0 { continue; }
            let mut stack: Vec<(V, usize)> = vec![(s, 0)];
            color[s as usize] = 1;
            while let Some(&mut (v, ref mut i)) = stack.last_mut() {
                let outs = &self.outs[v as usize];
                if *i < outs.len() {
                    let t = self.tgt(outs[*i]);
                    *i += 1;
                    match color[t as usize] {
                        1 => return true,
                        0 => { color[t as usize] = 1; stack.push((t, 0)); }
                        _ => {}
                    }
                } else {
                    color[v as usize] = 2;
                    stack.pop();
                }
            }
        }
        false
    }

    /// addOrUpdateEdge
    pub fn add_or_update_edge(&mut self, s: V, t: V, d: EdgeData) {
        match self.get_edge(s, t) {
            Some(p) => { let x = &mut self.e[p as usize]; x.mult += d.mult; x.is_ref = x.is_ref || d.is_ref; }
            None => { self.add_edge(s, t, d); }
        }
    }

    /// A canonical text form for shadow checks: vertices in order (sequence), then edges in order
    /// (source and target as positions in the vertex order, multiplicity, ref flag, pruning multiplicity).
    pub fn dump(&self, with_prune: bool) -> String {
        let vs = self.vertices();
        let mut pos = HashMap::default();
        let mut s = String::new();
        for (i, &v) in vs.iter().enumerate() {
            pos.insert(v, i);
            s.push_str(std::str::from_utf8(&self.seq[v as usize]).unwrap_or("?"));
            s.push(';');
        }
        s.push('|');
        for e in self.edges() {
            let d = self.ed(e);
            s.push_str(&format!("{}>{}:{}{}", pos[&d.src], pos[&d.tgt], d.mult, if d.is_ref { "r" } else { "" }));
            if with_prune { s.push_str(&format!("/{}", d.prune)); }
            s.push(';');
        }
        s
    }
}

fn dedup(it: impl Iterator<Item = V>) -> Vec<V> {
    let mut out: Vec<V> = Vec::new();
    for v in it { if !out.contains(&v) { out.push(v); } }
    out
}
