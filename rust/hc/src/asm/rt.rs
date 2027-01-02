//! GATK's ReadThreadingGraph (the HaplotypeCaller's de Bruijn assembly graph, not the junction-tree one):
//! building from the reference and the reads, chain pruning, dangling-end recovery, and conversion to
//! a sequence graph. Port of AbstractReadThreadingGraph / ReadThreadingGraph / ChainPruner (4.7.0.0).
use super::graph::{EdgeData, Graph, E, V};
use super::sw::{self, Cig, Overhang, SwParams};
use super::fx::{FxMap as HashMap, FxSet as HashSet};

/// One sequence to thread (SequenceForKmers): a slice [start, stop) of `seq`.
pub struct SeqForKmers<'a> {
    pub seq: &'a [u8],
    pub start: usize,
    pub stop: usize,
    pub count: i32,
    pub is_ref: bool,
}

pub struct RtGraph {
    pub g: Graph,
    pub k: usize,
    kmer_map: HashMap<Vec<u8>, V>,   // kmerToVertexMap (unique kmers)
    pub non_unique: HashSet<Vec<u8>>,
    ref_source: Option<Vec<u8>>,
    pub min_matching_dangling: i32,
}

fn non_unique_kmers<'a>(s: &SeqForKmers<'a>, k: usize, all: &mut HashSet<&'a [u8]>, out: &mut Vec<&'a [u8]>) {
    // determineNonUniqueKmers: kmers from position 0 (not start) to stop - k; `all` is scratch (cleared here)
    all.clear();
    if s.stop < k { return; }
    for i in 0..=(s.stop - k) {
        let km = &s.seq[i..i + k];
        if !all.insert(km) { out.push(km); }
    }
}

/// ReadThreadingGraph.determineNonUniqueKmers(ref) is non-empty
pub fn ref_has_non_unique_kmers(refb: &[u8], k: usize) -> bool {
    let (mut all, mut out) = (HashSet::default(), Vec::new());
    non_unique_kmers(&SeqForKmers { seq: refb, start: 0, stop: refb.len(), count: 1, is_ref: true }, k, &mut all, &mut out);
    !out.is_empty()
}

impl RtGraph {
    /// Builds the graph from the pending sequences, grouped by sample in first-seen order (the reference
    /// is its own sample, first): buildGraphIfNecessary.
    /// `samples`: (sample id, sequences), the reference first with id u32::MAX; `track`: record per-sample
    /// counts on the edges (ScantkBranchPrune; never for the reference's anonymous sample).
    pub fn build(k: usize, samples: &[(u32, Vec<SeqForKmers>)], min_matching_dangling: i32, track: bool) -> Result<RtGraph, String> {
        let t0 = std::time::Instant::now();
        let mut non_unique: HashSet<Vec<u8>> = HashSet::default();
        let (mut all, mut dup) = (HashSet::default(), Vec::new());
        for s in samples.iter().flat_map(|x| x.1.iter()) {
            dup.clear();
            non_unique_kmers(s, k, &mut all, &mut dup);
            for &km in &dup { if !non_unique.contains(km) { non_unique.insert(km.to_vec()); } }
        }
        super::add_time(11, t0);
        let mut rt = RtGraph { g: Graph::new(k), k, kmer_map: HashMap::default(), non_unique, ref_source: None,
                               min_matching_dangling };
        for (id, sample) in samples {
            for s in sample { rt.thread(s)?; }
            let rec = track && *id != u32::MAX;
            for e in rt.g.edges() {
                let d = rt.g.ed_mut(e);
                if rec { d.record_sample(*id); }
                d.flush();
            }
        }
        Ok(rt)
    }

    fn create_vertex(&mut self, km: &[u8]) -> V {
        let v = self.g.add_vertex(km.to_vec());
        // trackKmer
        if !self.non_unique.contains(km) && !self.kmer_map.contains_key(km) {
            self.kmer_map.insert(km.to_vec(), v);
        }
        v
    }

    fn suffix(&self, v: V) -> u8 { let s = &self.g.seq[v as usize]; s[s.len() - 1] }

    fn thread(&mut self, s: &SeqForKmers) -> Result<(), String> {
        let k = self.k;
        // findStart
        let start = if s.is_ref { Some(0) } else {
            let mut f = None;
            let mut i = s.start;
            while i + k < s.stop {
                if !self.non_unique.contains(&s.seq[i..i + k]) { f = Some(i); break; }
                i += 1;
            }
            f
        };
        let Some(start) = start else { return Ok(()) };
        let km = &s.seq[start..start + k];
        let v0 = match self.kmer_map.get(km) { Some(&v) => v, None => self.create_vertex(km) };
        let orig = self.g.seq[v0 as usize].clone();
        if k >= 2 { self.increase_counts_matched(s.count, v0, &orig, k as i64 - 2); }
        if s.is_ref {
            if self.ref_source.is_some() { return Err("Found two refSources".into()); }
            self.ref_source = Some(s.seq[s.start..s.start + k].to_vec());
        }
        let mut v = v0;
        let mut i = start + 1;
        while i + k <= s.stop {
            v = self.extend_chain_by_one(v, s.seq, i, s.count, s.is_ref)?;
            i += 1;
        }
        Ok(())
    }

    fn increase_counts_matched(&mut self, count: i32, v: V, orig: &[u8], offset: i64) {
        if offset == -1 { return; }
        let ins = self.g.ins[v as usize].clone();
        for e in ins {
            let prev = self.g.src(e);
            if self.suffix(prev) == orig[offset as usize] && self.g.in_degree(v) == 1 {
                self.g.ed_mut(e).inc(count);
                self.increase_counts_matched(count, prev, orig, offset - 1);
            }
        }
    }

    fn extend_chain_by_one(&mut self, prev: V, seq: &[u8], kstart: usize, count: i32, is_ref: bool) -> Result<V, String> {
        let next_base = seq[kstart + self.k - 1];
        for &e in &self.g.outs[prev as usize] {
            let t = self.g.tgt(e);
            if self.suffix(t) == next_base {
                self.g.ed_mut(e).inc(count);
                return Ok(t);
            }
        }
        let km = &seq[kstart..kstart + self.k];
        // getNextKmerVertexForChainExtension: getKmerVertex(kmer, allowRefSource = false)
        let merge = if self.ref_source.as_deref() == Some(km) { None } else { self.kmer_map.get(km).copied() };
        if is_ref && merge.is_some() { return Err("Found a unique vertex to merge into the reference graph".into()); }
        let next = match merge { Some(v) => v, None => self.create_vertex(km) };
        self.g.add_edge(prev, next, EdgeData::new(is_ref, count));
        Ok(next)
    }

    /// isLowQualityGraph
    pub fn is_low_quality(&self) -> bool { self.non_unique.len() * 4 > self.kmer_map.len() }

    /// AbstractReadThreadingGraph.removeVertex: also drops the vertex's kmer from kmerToVertexMap
    fn remove_vertex(&mut self, v: V) {
        if self.g.remove_vertex(v) {
            let km = self.g.seq[v as usize].clone();
            self.kmer_map.remove(&km);
        }
    }

    /// ChainPruner.pruneLowWeightChains with LowWeightChainPruner(pruneFactor), then the read-threading
    /// graph's removeSingletonOrphanVertices (in and out degree 0).
    pub fn prune_low_weight_chains(&mut self, prune_factor: i32) {
        let chains = self.chains();
        let g = &self.g;
        let rm: Vec<E> = chains.iter()
            .filter(|c| c.iter().all(|&e| g.ed(e).prune < prune_factor && !g.ed(e).is_ref))
            .flatten().copied().collect();
        self.remove_chains(&rm);
    }

    /// removeAllEdges, then removeSingletonOrphanVertices (in and out degree 0)
    fn remove_chains(&mut self, rm: &[E]) {
        self.g.remove_edges(rm);
        let orphans: Vec<V> = self.g.vertices().into_iter().filter(|&v| self.g.in_degree(v) == 0 && self.g.out_degree(v) == 0).collect();
        for v in orphans { self.remove_vertex(v); }
    }

    /// SCANTK: ScantkBranchPrune.apply (after the chain pruning): non-reference chains whose per-sample support
    /// looks like noise. Returns (chains with per-sample data, chains pruned).
    pub fn branch_prune(&mut self, bp: &super::BranchPrune) -> (u64, u64) {
        let chains = self.chains();
        let g = &self.g;
        // competitors: the other edges at a branch point, summed per sample (None: none has per-sample data)
        let comp = |edges: &[E], me: E| -> Option<Vec<(u32, i32)>> {
            let mut c: Option<Vec<(u32, i32)>> = None;
            for &e in edges {
                if e == me || g.ed(e).ps.is_empty() { continue; }
                let c = c.get_or_insert_with(Vec::new);
                for &(smp, n) in &g.ed(e).ps {
                    match c.iter_mut().find(|x| x.0 == smp) { Some(x) => x.1 += n, None => c.push((smp, n)) }
                }
            }
            c
        };
        let (mut seen, mut pruned) = (0u64, 0u64);
        let mut rm: Vec<E> = Vec::new();
        for chain in &chains {
            let mut best: Vec<(u32, i32)> = Vec::new();
            let mut usable = true;
            for &e in chain {
                let d = g.ed(e);
                if d.is_ref || d.ps.is_empty() { usable = false; break; }
                for &(smp, n) in &d.ps {
                    match best.iter_mut().find(|x| x.0 == smp) { Some(x) => x.1 = x.1.max(n), None => best.push((smp, n)) }
                }
            }
            if !usable || best.is_empty() { continue; }
            seen += 1;
            let total: i32 = best.iter().map(|x| x.1).sum();
            let exempt = best.iter().any(|x| bp.exempt.contains(&x.0));
            let scatter = bp.scatter && best.len() >= bp.min_samples && total == best.len() as i32 + 1;
            let lonepair = bp.lonepair && best.len() == 1 && total == 2;
            let lowvaf = bp.lowvaf && !exempt && !scatter && !lonepair && {
                let (first, last) = (chain[0], chain[chain.len() - 1]);
                match comp(&g.outs[g.src(first) as usize], first).or_else(|| comp(&g.ins[g.tgt(last) as usize], last)) {
                    None => false,
                    Some(c) => best.iter().all(|&(smp, a)| {
                        let r = c.iter().find(|x| x.0 == smp).map_or(0, |x| x.1);
                        !(a as f64 > bp.max_vaf * (a + r) as f64)
                    }),
                }
            };
            if !exempt && (scatter || lonepair || lowvaf) {
                rm.extend_from_slice(chain);
                pruned += 1;
            }
        }
        self.remove_chains(&rm);
        (seen, pruned)
    }

    /// ChainPruner.findAllChains
    fn chains(&self) -> Vec<Vec<E>> {
        let g = &self.g;
        let mut starts: std::collections::VecDeque<V> = g.sources().into_iter().collect();
        let mut seen: HashSet<V> = starts.iter().copied().collect();
        let mut chains: Vec<Vec<E>> = Vec::new();
        while let Some(cs) = starts.pop_front() {
            for &oe in &g.outs[cs as usize] {
                // findChain
                let mut edges = vec![oe];
                let first = g.src(oe);
                let mut last = g.tgt(oe);
                loop {
                    let outs = &g.outs[last as usize];
                    if outs.len() != 1 || g.in_degree(last) > 1 || last == first { break; }
                    let ne = outs[0];
                    edges.push(ne);
                    last = g.tgt(ne);
                }
                chains.push(edges);
                if seen.insert(last) { starts.push_back(last); }
            }
        }
        chains
    }

    /// removePathsNotConnectedToRef (BaseGraph's, through this graph's removeVertex)
    pub fn remove_paths_not_connected_to_ref(&mut self) -> Result<(), String> {
        let (Some(a), Some(b)) = (self.g.ref_source(), self.g.ref_sink()) else {
            return Err("Graph must have ref source and sink vertices".into());
        };
        let from_src = self.g.reach(a, false, true);
        let from_sink = self.g.reach(b, true, false);
        let rm: Vec<V> = self.g.vertices().into_iter().filter(|&v| !(from_src[v as usize] && from_sink[v as usize])).collect();
        for v in rm { self.remove_vertex(v); }
        if self.g.sinks().len() > 1 { return Err("Should have eliminated all but the reference sink".into()); }
        if self.g.sources().len() > 1 { return Err("Should have eliminated all but the reference source".into()); }
        Ok(())
    }

    /// toSequenceGraph: sources keep their whole kmer, other vertices their last base; edges copied.
    pub fn to_seq_graph(&self) -> Graph {
        let g = &self.g;
        let mut s = Graph::new(self.k);
        let mut map: HashMap<V, V> = HashMap::default();
        for v in g.vertices() {
            let seq = if g.is_source(v) { g.seq[v as usize].clone() } else { vec![self.suffix(v)] };
            map.insert(v, s.add_vertex(seq));
        }
        for e in g.edges() {
            s.add_edge(map[&g.src(e)], map[&g.tgt(e)], g.ed(e).copy());
        }
        s
    }

    // ---- dangling-end recovery

    fn has_incident_ref_edge(&self, v: V) -> bool { self.g.ins[v as usize].iter().any(|&e| self.g.ed(e).is_ref) }

    fn heaviest(&self, es: &[E]) -> E {
        // stream().max(comparingInt(getMultiplicity)): the last of the maxima? Stream.max keeps the first maximum
        // (BinaryOperator.maxBy returns the first argument when not less: (a, b) -> compare(a, b) >= 0 ? a : b)
        let mut best = es[0];
        for &e in &es[1..] {
            if self.g.ed(e).mult > self.g.ed(best).mult { best = e; }
        }
        best
    }
    fn heaviest_incoming(&self, v: V) -> E { self.heaviest(&self.g.ins[v as usize]) }
    fn heaviest_outgoing(&self, v: V) -> E { self.heaviest(&self.g.outs[v as usize]) }

    /// findPath (upwards: incoming edges and sources; downwards: outgoing edges and targets)
    fn find_path(&self, start: V, prune_factor: i32, up: bool, give_up_at_branch: bool) -> Option<Vec<V>> {
        let g = &self.g;
        let done = |v: V| -> bool {
            if up {
                if give_up_at_branch { g.in_degree(v) != 1 || g.out_degree(v) >= 2 }
                else { self.has_incident_ref_edge(v) || g.in_degree(v) == 0 }
            } else if give_up_at_branch { g.is_reference_node(v) || g.out_degree(v) != 1 }
            else { g.is_reference_node(v) || g.out_degree(v) == 0 }
        };
        let ret = |v: V| -> bool {
            if up {
                if give_up_at_branch { g.out_degree(v) > 1 } else { g.out_degree(v) > 1 && self.has_incident_ref_edge(v) }
            } else { g.is_reference_node(v) }
        };
        let mut path: std::collections::VecDeque<V> = std::collections::VecDeque::new();
        let mut visited: HashSet<V> = HashSet::default();
        let mut v = start;
        while !done(v) {
            let e = if up {
                if give_up_at_branch { g.in_edge(v).expect("incomingEdgeOf") } else { self.heaviest_incoming(v) }
            } else if give_up_at_branch { g.out_edge(v).expect("outgoingEdgeOf") } else { self.heaviest_outgoing(v) };
            if g.ed(e).prune < prune_factor {
                visited.extend(path.iter().copied());
                path.clear();
            } else {
                path.push_front(v);
            }
            v = if up { g.src(e) } else { g.tgt(e) };
            if path.contains(&v) || visited.contains(&v) {
                eprintln!("Dangling End recovery killed because of a loop (findPath)");
                return None;
            }
        }
        path.push_front(v);
        if ret(v) { Some(path.into_iter().collect()) } else { None }
    }

    fn reference_path(&self, start: V, down: bool, black: Option<E>) -> Vec<V> {
        let mut path = Vec::new();
        let mut v = Some(start);
        while let Some(x) = v {
            path.push(x);
            v = if down { self.g.next_ref_vertex(Some(x), true, black) } else { self.g.prev_ref_vertex(x) };
        }
        path
    }

    fn bases_for_path(&self, path: &[V], expand_source: bool) -> Vec<u8> {
        let mut b = Vec::new();
        for &v in path {
            if expand_source && self.g.is_source(v) {
                b.extend(self.g.seq[v as usize].iter().rev());
            } else {
                b.push(self.suffix(v));
            }
        }
        b
    }

    /// recoverDanglingTails then recoverDanglingHeads (recoverAll false).
    pub fn recover_dangling_ends(&mut self, prune_factor: i32, min_branch: i32, recover_all: bool, p: &SwParams) -> Result<(), String> {
        // tails: vertexSet() iterated live; recovery only adds edges, so a snapshot is the same
        for v in self.g.vertices() {
            if self.g.out_degree(v) == 0 && !self.g.is_ref_sink(v) {
                self.recover_tail(v, prune_factor, min_branch, recover_all, p)?;
            }
        }
        let heads: Vec<V> = self.g.vertices().into_iter().filter(|&v| self.g.in_degree(v) == 0 && !self.g.is_ref_source(v)).collect();
        for v in heads {
            self.recover_head(v, prune_factor, min_branch, recover_all, p)?;
        }
        Ok(())
    }

    fn recover_tail(&mut self, v: V, prune_factor: i32, min_branch: i32, recover_all: bool, p: &SwParams) -> Result<(), String> {
        if self.g.out_degree(v) != 0 { return Err("dangling tail has out-degree > 0".into()); }
        // generateCigarAgainstDownwardsReferencePath
        let min_tail = 1.max(min_branch) as usize;
        let Some(alt) = self.find_path(v, prune_factor, true, !recover_all) else { return Ok(()) };
        if self.g.is_ref_source(alt[0]) || alt.len() < min_tail + 1 { return Ok(()); }
        let black = if alt.len() > 1 { Some(self.heaviest_incoming(alt[1])) } else { None };
        let refp = self.reference_path(alt[0], true, black);
        let ref_bases = self.bases_for_path(&refp, false);
        let alt_bases = self.bases_for_path(&alt, false);
        let a = sw::align(&ref_bases, &alt_bases, p, Overhang::LeadingIndel);
        let cig = sw::remove_trailing_deletions(&a.cigar);
        if !cigar_ok_to_merge(&cig, false, true) { return Ok(()); }
        // mergeDanglingTail
        let last = *cig.last().unwrap();
        if last.0 != b'M' { return Err("The last Cigar element must be an M".into()); }
        let last_ref_index = sw::ref_len(&cig) as i64 - 1;
        let matching_suffix = (longest_suffix_match(&ref_bases, &alt_bases, last_ref_index)).min(last.1 as i64);
        if if self.min_matching_dangling >= 0 { matching_suffix < self.min_matching_dangling as i64 } else { matching_suffix == 0 } {
            return Ok(());
        }
        let alt_index = (sw::read_len(&cig) as i64 - matching_suffix - 1).max(0);
        let first_del = cig[0].0 == b'D';
        let lead_del = first_del && (cig[0].1 as i64 + matching_suffix == last_ref_index + 1);
        let ref_index = last_ref_index - matching_suffix + 1 + if lead_del { 1 } else { 0 };
        if ref_index == 0 { return Ok(()); }
        self.g.add_edge(alt[alt_index as usize], refp[ref_index as usize], EdgeData::new(false, 1));
        Ok(())
    }

    fn recover_head(&mut self, v: V, prune_factor: i32, min_branch: i32, recover_all: bool, p: &SwParams) -> Result<(), String> {
        if self.g.in_degree(v) != 0 { return Err("dangling head has in-degree > 0".into()); }
        // generateCigarAgainstUpwardsReferencePath
        let Some(mut alt) = self.find_path(v, prune_factor, false, !recover_all) else { return Ok(()) };
        if self.g.is_ref_sink(alt[0]) || alt.len() < min_branch as usize + 1 { return Ok(()); }
        let refp = self.reference_path(alt[0], false, None);
        let ref_bases = self.bases_for_path(&refp, true);
        let alt_bases = self.bases_for_path(&alt, true);
        let a = sw::align(&ref_bases, &alt_bases, p, Overhang::LeadingIndel);
        let cig = sw::remove_trailing_deletions(&a.cigar);
        if !cigar_ok_to_merge(&cig, true, false) { return Ok(()); }
        if cig[0].0 != b'M' { return Err("The first Cigar element must be an M".into()); }
        let (ri, ai) = if self.min_matching_dangling >= 0 {
            // mergeDanglingHead: bestPrefixMatch
            let min = self.min_matching_dangling as i64;
            let mut ref_idx: i64 = sw::ref_len(&cig) as i64 - 1;
            let mut read_idx: i64 = alt_bases.len() as i64 - 1;
            'outer: for &(op, l) in cig.iter().rev() {
                if !(sw::consumes_read(op) && sw::consumes_ref(op)) { break; }
                for _ in 0..l {
                    if ref_bases[ref_idx as usize] != alt_bases[read_idx as usize] { break 'outer; }
                    ref_idx -= 1;
                    read_idx -= 1;
                }
            }
            let matches = alt_bases.len() as i64 - 1 - read_idx;
            if matches < min { (-1, -1) } else { (ref_idx, read_idx) }
        } else {
            // mergeDanglingHeadLegacy: bestPrefixMatchLegacy
            let max_index = cig[0].1 as i64;
            let max_mm = 1.max(max_index / self.k as i64);
            let (mut mm, mut last_good) = (0i64, -1i64);
            let mut bad = false;
            for i in 0..max_index {
                if ref_bases[i as usize] != alt_bases[i as usize] {
                    mm += 1;
                    if mm > max_mm { bad = true; break; }
                    last_good = i;
                }
            }
            let x = if bad { -1 } else { last_good };
            (x, x)
        };
        if self.min_matching_dangling >= 0 {
            if ri <= 0 || ai <= 0 { return Ok(()); }
        } else if ri <= 0 { return Ok(()); }
        if ri >= refp.len() as i64 - 1 { return Ok(()); }
        let ext = (ai - alt.len() as i64 + 2) as usize;
        if ai >= alt.len() as i64 && !self.extend_dangling_path(&mut alt, &refp, ext, &cig) {
            return Ok(());
        }
        self.g.add_edge(refp[ri as usize + 1], alt[ai as usize], EdgeData::new(false, 1));
        Ok(())
    }

    /// extendDanglingPathAgainstReference
    fn extend_dangling_path(&mut self, alt: &mut Vec<V>, refp: &[V], n: usize, cig: &Cig) -> bool {
        let last_i = alt.len() - 1;
        let off: i64 = cig.iter().map(|&(op, l)| (if sw::consumes_ref(op) { l as i64 } else { 0 }) - (if sw::consumes_read(op) { l as i64 } else { 0 })).sum();
        let ref_i = last_i as i64 + off + n as i64;
        if ref_i >= refp.len() as i64 { return false; }
        let src = alt.remove(last_i);
        let ref_src_seq = self.g.seq[refp[ref_i as usize] as usize].clone();
        let mut ext: Vec<u8> = ref_src_seq[..n].to_vec();
        ext.extend_from_slice(&self.g.seq[src as usize]);
        let se = self.heaviest_outgoing(src);
        let se_mult = self.g.ed(se).mult;
        let mut prev = self.g.tgt(se);
        if let Some(e) = self.g.get_edge(src, prev) { self.g.remove_edge(e); }
        for i in (1..=n).rev() {
            let nv = self.g.add_vertex(ext[i..i + self.k].to_vec());
            // addEdge(newV, prevV): the factory's edge (MultiSampleEdge(false, 1, n)), then setMultiplicity
            if let Some(e) = self.g.add_edge(nv, prev, EdgeData::new(false, 1)) { self.g.ed_mut(e).mult = se_mult; }
            alt.push(nv);
            prev = nv;
        }
        true
    }
}

/// cigarIsOkayToMerge
fn cigar_ok_to_merge(c: &Cig, first_m: bool, last_m: bool) -> bool {
    let n = c.len();
    if n == 0 || n > 3 { return false; }
    if first_m && c[0].0 != b'M' { return false; }
    if last_m && c[n - 1].0 != b'M' { return false; }
    true
}

/// longestSuffixMatch(seq, kmer, seqStart)
fn longest_suffix_match(seq: &[u8], kmer: &[u8], seq_start: i64) -> i64 {
    for len in 1..=kmer.len() as i64 {
        let si = seq_start - len + 1;
        let ki = kmer.len() as i64 - len;
        if si < 0 || seq[si as usize] != kmer[ki as usize] { return len - 1; }
    }
    kmer.len() as i64
}
