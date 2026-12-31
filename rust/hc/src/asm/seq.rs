//! GATK's SeqGraph clean-up and simplification (SeqGraph, MergeDiamonds, MergeTails,
//! SplitCommonSuffices / CommonSuffixSplitter, MergeCommonSuffices / SharedSequenceMerger,
//! SharedVertexSequenceSplitter), 4.7.0.0.
use super::graph::{EdgeData, Graph, E, V};
use super::fx::FxSet as HashSet;

/// BaseGraph.cleanNonRefPaths
pub fn clean_non_ref_paths(g: &mut Graph) {
    let (Some(src), Some(_)) = (g.ref_source(), g.ref_sink()) else { return };
    // the non-reference edges reachable backwards from the reference source through non-reference edges
    let mut todo: Vec<E> = g.ins[src as usize].clone();
    let mut seen: HashSet<E> = todo.iter().copied().collect();
    while let Some(e) = todo.pop() {
        if !g.has_edge(e) || g.ed(e).is_ref { continue; }
        let s = g.src(e);
        g.remove_edge(e);
        for &x in &g.ins[s as usize].clone() { if seen.insert(x) { todo.push(x); } }
    }
    let Some(sink) = g.ref_sink() else { g.remove_singleton_orphans(); return };
    let mut todo: Vec<E> = g.outs[sink as usize].clone();
    let mut seen: HashSet<E> = todo.iter().copied().collect();
    while let Some(e) = todo.pop() {
        if !g.has_edge(e) || g.ed(e).is_ref { continue; }
        let t = g.tgt(e);
        g.remove_edge(e);
        for &x in &g.outs[t as usize].clone() { if seen.insert(x) { todo.push(x); } }
    }
    g.remove_singleton_orphans();
}

fn is_linear_chain_start(g: &Graph, v: V) -> bool {
    g.out_degree(v) == 1 && (g.in_degree(v) != 1 || g.out_degree(g.in_vertices(v)[0]) > 1)
}

fn trace_linear_chain(g: &Graph, start: V) -> Vec<V> {
    let mut chain = vec![start];
    let mut last_ref = g.is_reference_node(start);
    let mut last = start;
    loop {
        if g.out_degree(last) != 1 { break; }
        let t = g.tgt(g.out_edge(last).unwrap());
        if g.in_degree(t) != 1 || last == t { break; }
        let t_ref = g.is_reference_node(t);
        if last_ref != t_ref { break; }
        chain.push(t);
        last = t;
        last_ref = t_ref;
    }
    chain
}

/// SeqGraph.zipLinearChains
pub fn zip_linear_chains(g: &mut Graph) -> bool {
    let starts: Vec<V> = g.vertices().into_iter().filter(|&v| is_linear_chain_start(g, v)).collect();
    if starts.is_empty() { return false; }
    let mut merged = false;
    for s in starts {
        let chain = trace_linear_chain(g, s);
        let (first, last) = (chain[0], *chain.last().unwrap());
        if first == last { continue; }
        let mut seq = Vec::new();
        for &v in &chain { seq.extend_from_slice(&g.seq[v as usize]); }
        let nv = g.add_vertex(seq);
        for e in g.outs[last as usize].clone() { let (t, d) = (g.tgt(e), g.ed(e).copy()); g.add_edge(nv, t, d); }
        for e in g.ins[first as usize].clone() { let (s, d) = (g.src(e), g.ed(e).copy()); g.add_edge(s, nv, d); }
        g.remove_vertices(&chain);
        merged = true;
    }
    merged
}

/// SharedVertexSequenceSplitter: common prefix and suffix of the vertices' sequences
fn common_prefix_suffix(g: &Graph, vs: &[V]) -> (Vec<u8>, Vec<u8>) {
    let ks: Vec<&[u8]> = vs.iter().map(|&v| g.seq[v as usize].as_slice()).collect();
    let min = ks.iter().map(|k| k.len()).min().unwrap_or(0);
    let pre = common_prefix_len(&ks);
    let suf = common_suffix_len(&ks, min - pre);
    let k0 = ks[0];
    (k0[..pre].to_vec(), k0[k0.len() - suf..].to_vec())
}

fn common_prefix_len(ks: &[&[u8]]) -> usize {
    let min = ks.iter().map(|k| k.len()).min().unwrap_or(0);
    for i in 0..min {
        let b = ks[0][i];
        if ks[1..].iter().any(|k| k[i] != b) { return i; }
    }
    min
}

fn common_suffix_len(ks: &[&[u8]], min: usize) -> usize {
    for s in 0..min {
        let b = ks[0][ks[0].len() - s - 1];
        if ks[1..].iter().any(|k| k[k.len() - s - 1] != b) { return s; }
    }
    min
}

/// SharedVertexSequenceSplitter.split + updateGraph(top, bottom)
fn split_and_update(g: &mut Graph, to_split: &[V], prefix: Vec<u8>, suffix: Vec<u8>, top: Option<V>, bot: Option<V>) {
    // split(): the split graph lives in g's id space, as fresh vertices and detached edge data
    let pre_empty = prefix.is_empty();
    let suf_empty = suffix.is_empty();
    // split-graph edges: (from, to, data) with from/to: Pre, Suf, or Mid(new vertex)
    #[derive(Clone, Copy, PartialEq)]
    enum N { Pre, Suf, Mid(usize) }
    let mut sg_edges: Vec<(N, N, EdgeData)> = Vec::new();
    let mut new_mids: Vec<Vec<u8>> = Vec::new();
    let mut to_remove: Vec<E> = Vec::new();
    for &mid in to_split {
        let mut process = |e: Option<E>, g: &Graph| -> EdgeData {
            match e { None => EdgeData::new(g.is_reference_node(mid), 0), Some(e) => { to_remove.push(e); g.ed(e).copy() } }
        };
        let to_mid = process(g.in_edge(mid), g);
        let from_mid = process(g.out_edge(mid), g);
        let s = &g.seq[mid as usize];
        let len = s.len() as i64 - suffix.len() as i64 - prefix.len() as i64;
        if len > 0 {
            let rem = s[prefix.len()..prefix.len() + len as usize].to_vec();
            new_mids.push(rem);
            let i = new_mids.len() - 1;
            // splitGraph.addEdge(prefix, remaining, toMid); addEdge(remaining, suffix, fromMid)
            sg_edges.push((N::Pre, N::Mid(i), to_mid));
            sg_edges.push((N::Mid(i), N::Suf, from_mid));
        } else {
            // addOrUpdateEdge(prefix, suffix, toMid.copy().add(fromMid))
            let mut d = to_mid.copy();
            d.mult += from_mid.mult;
            d.is_ref = d.is_ref || from_mid.is_ref;
            match sg_edges.iter_mut().find(|x| x.0 == N::Pre && x.1 == N::Suf) {
                Some(x) => { x.2.mult += d.mult; x.2.is_ref = x.2.is_ref || d.is_ref; }
                None => sg_edges.push((N::Pre, N::Suf, d)),
            }
        }
    }
    // updateGraph(top, bot)
    g.remove_vertices(to_split);
    g.remove_edges(&to_remove);
    let mids: Vec<V> = new_mids.into_iter().map(|s| g.add_vertex(s)).collect();
    let has_ps = sg_edges.iter().any(|x| x.0 == N::Pre && x.1 == N::Suf);
    let pre_out: Vec<usize> = (0..sg_edges.len()).filter(|&i| sg_edges[i].0 == N::Pre).collect();
    let suf_in: Vec<usize> = (0..sg_edges.len()).filter(|&i| sg_edges[i].1 == N::Suf).collect();
    let only_ps = has_ps && pre_out.len() == 1;
    let need_pre = !pre_empty || (top.is_none() && !only_ps);
    let need_suf = !suf_empty || (bot.is_none() && !only_ps);
    let mut pre_v = None;
    let mut suf_v = None;
    if need_pre {
        let p = g.add_vertex(prefix);
        pre_v = Some(p);
        if let Some(t) = top {
            let any_ref = pre_out.iter().any(|&i| sg_edges[i].2.is_ref);
            g.add_edge(t, p, EdgeData::new(any_ref, 1));
        }
    }
    if need_suf {
        let s = g.add_vertex(suffix);
        suf_v = Some(s);
        if let Some(b) = bot {
            let any_ref = suf_in.iter().any(|&i| sg_edges[i].2.is_ref);
            g.add_edge(s, b, EdgeData::new(any_ref, 1));
        }
    }
    let top_c = if need_pre { pre_v } else { top };
    let bot_c = if need_suf { suf_v } else { bot };
    let node = |n: N, pre: Option<V>, suf: Option<V>| -> Option<V> {
        match n { N::Pre => pre, N::Suf => suf, N::Mid(i) => Some(mids[i]) }
    };
    // edges move into the outer graph by identity: an edge already added is not added again
    let mut moved = vec![false; sg_edges.len()];
    if let Some(tc) = top_c {
        for &i in &pre_out {
            let d = sg_edges[i].2.clone();
            if sg_edges[i].1 == N::Suf {
                if let Some(bc) = bot_c { if g.add_edge(tc, bc, d).is_some() { moved[i] = true; } }
            } else if g.add_edge(tc, node(sg_edges[i].1, pre_v, suf_v).unwrap(), d).is_some() {
                moved[i] = true;
            }
        }
    }
    if let Some(bc) = bot_c {
        for &i in &suf_in {
            if moved[i] { continue; }   // containsEdge(e): false, nothing added
            let src = node(sg_edges[i].0, pre_v, suf_v);
            // the prefix vertex may not be in the graph (GATK would throw on a missing vertex)
            let src = src.expect("addEdgesToBottomNode: source vertex not in graph");
            let d = sg_edges[i].2.clone();
            g.add_edge(src, bc, d);
        }
    }
}

/// MergeDiamonds.tryToTransform
fn merge_diamond(g: &mut Graph, top: V) -> bool {
    let middles = g.out_vertices(top);
    if middles.len() <= 1 { return false; }
    let mut bottom: Option<V> = None;
    for &mi in &middles {
        if g.out_degree(mi) < 1 || g.in_degree(mi) != 1 { return false; }
        for mt in g.out_vertices(mi) {
            match bottom { None => bottom = Some(mt), Some(b) if b != mt => return false, _ => {} }
        }
    }
    let bottom = bottom.unwrap();
    if g.in_degree(bottom) != middles.len() { return false; }
    let (pre, suf) = common_prefix_suffix(g, &middles);
    if !(pre.len() >= 1 || suf.len() >= 1) { return false; }
    split_and_update(g, &middles, pre, suf, Some(top), Some(bottom));
    true
}

/// MergeTails.tryToTransform
fn merge_tails(g: &mut Graph, top: V) -> bool {
    let tails = g.out_vertices(top);
    if tails.len() <= 1 { return false; }
    for &t in &tails { if !g.is_sink(t) || g.in_degree(t) > 1 { return false; } }
    let (pre, suf) = common_prefix_suffix(g, &tails);
    if suf.len() < 10 { return false; }
    split_and_update(g, &tails, pre, suf, Some(top), None);
    true
}

/// CommonSuffixSplitter.split
fn split_common_suffix(g: &mut Graph, v: V) -> bool {
    let to_split = g.in_vertices(v);
    if to_split.len() < 2 { return false; }
    // safeToSplit
    let outs_of_bot: HashSet<V> = g.out_vertices(v).into_iter().collect();
    for &m in &to_split {
        if m == v || g.out_degree(m) != 1 || !g.out_vertices(m).contains(&v) { return false; }
        if outs_of_bot.contains(&m) { return false; }
    }
    let ks: Vec<&[u8]> = to_split.iter().map(|&x| g.seq[x as usize].as_slice()).collect();
    let min = ks.iter().map(|k| k.len()).min().unwrap_or(0);
    let sl = common_suffix_len(&ks, min);
    let k0 = ks[0];
    let suffix = k0[k0.len() - sl..].to_vec();
    if suffix.is_empty() { return false; }
    // wouldEliminateRefSource: the first to-split vertex that is a reference source decides
    for &m in &to_split {
        if g.is_ref_source(m) {
            if g.seq[m as usize].len() == suffix.len() { return false; }
            break;
        }
    }
    if to_split.iter().all(|&m| g.seq[m as usize].len() == suffix.len()) { return false; }
    let mut to_remove: Vec<E> = Vec::new();
    for &mid in &to_split {
        let sv = g.add_vertex(suffix.clone());
        let ml = g.seq[mid as usize].len();
        let out = g.out_edge(mid).unwrap();
        let incoming_target;
        if ml > suffix.len() {
            let pv = g.add_vertex(g.seq[mid as usize][..ml - suffix.len()].to_vec());
            incoming_target = pv;
            let r = g.ed(out).is_ref;
            g.add_edge(pv, sv, EdgeData::new(r, 1));
            to_remove.push(out);
        } else {
            incoming_target = sv;
        }
        let (t, d) = (g.tgt(out), g.ed(out).copy());
        g.add_edge(sv, t, d);
        for e in g.ins[mid as usize].clone() {
            let (s, d) = (g.src(e), g.ed(e).copy());
            g.add_edge(s, incoming_target, d);
            to_remove.push(e);
        }
    }
    g.remove_vertices(&to_split);
    g.remove_edges(&to_remove);
    true
}

/// SharedSequenceMerger.merge
fn merge_common_suffix(g: &mut Graph, v: V) -> bool {
    let prevs = g.in_vertices(v);
    if prevs.is_empty() { return false; }
    let first = prevs[0];
    for &p in &prevs {
        if g.seq[p as usize] != g.seq[first as usize] { return false; }
        let po = g.out_vertices(p);
        if po.len() != 1 || po[0] != v { return false; }
        if g.in_degree(p) == 0 { return false; }
    }
    let mut seq = g.seq[first as usize].clone();
    seq.extend_from_slice(&g.seq[v as usize].clone());
    let nv = g.add_vertex(seq);
    let mut to_remove = Vec::new();
    for &p in &prevs {
        for e in g.ins[p as usize].clone() {
            let (s, d) = (g.src(e), g.ed(e).copy());
            g.add_edge(s, nv, d);
            to_remove.push(e);
        }
    }
    for e in g.outs[v as usize].clone() {
        let (t, d) = (g.tgt(e), g.ed(e).copy());
        g.add_edge(nv, t, d);
    }
    g.remove_vertices(&prevs);
    g.remove_vertex(v);
    g.remove_edges(&to_remove);
    true
}

/// VertexBasedTransformer.transformUntilComplete
fn transform_until_complete(g: &mut Graph, mut f: impl FnMut(&mut Graph, V) -> bool) -> bool {
    let mut did = false;
    loop {
        let mut found = false;
        for v in g.vertices() {
            if !g.has_vertex(v) { continue; }
            if f(g, v) { found = true; did = true; break; }
        }
        if !found { return did; }
    }
}

/// BaseGraph.graphEquals
fn graph_equals(a: &Graph, b: &Graph) -> bool {
    if a.vertex_count() != b.vertex_count() || a.edge_count() != b.edge_count() { return false; }
    let av = a.vertices();
    let bv = b.vertices();
    if !av.iter().all(|&x| bv.iter().any(|&y| a.seq[x as usize] == b.seq[y as usize])) { return false; }
    let ae = a.edges();
    let be = b.edges();
    let eq = |g1: &Graph, e1: E, g2: &Graph, e2: E| {
        g1.seq[g1.src(e1) as usize] == g2.seq[g2.src(e2) as usize] && g1.seq[g1.tgt(e1) as usize] == g2.seq[g2.tgt(e2) as usize]
    };
    ae.iter().all(|&x| be.iter().any(|&y| eq(a, x, b, y))) && be.iter().all(|&y| ae.iter().any(|&x| eq(b, y, a, x)))
}

/// SeqGraph.simplifyGraph
pub fn simplify(g: &mut Graph) -> Result<(), String> {
    zip_linear_chains(g);
    let mut prev: Option<Graph> = None;
    for i in 0.. {
        if i > 100 { return Err("Infinite loop detected in simplification routines".into()); }
        let mut did = false;
        did |= transform_until_complete(g, merge_diamond);
        did |= transform_until_complete(g, merge_tails);
        let mut already: HashSet<V> = HashSet::default();
        did |= transform_until_complete(g, |g, v| if already.insert(v) { split_common_suffix(g, v) } else { false });
        did |= transform_until_complete(g, merge_common_suffix);
        did |= zip_linear_chains(g);
        if !did { break; }
        if i > 5 {
            if let Some(p) = &prev { if graph_equals(p, g) { break; } }
            prev = Some(g.clone());
        }
    }
    Ok(())
}

/// ReadThreadingAssembler.cleanupSeqGraph: Ok(true) ASSEMBLED_SOME_VARIATION, Ok(false) JUST_ASSEMBLED_REFERENCE
pub fn cleanup(g: &mut Graph) -> Result<bool, String> {
    zip_linear_chains(g);
    g.remove_singleton_orphans();
    g.remove_vertices_not_connected_to_ref_any_direction();
    simplify(g)?;
    if g.ref_source().is_none() || g.ref_sink().is_none() { return Ok(false); }
    g.remove_paths_not_connected_to_ref()?;
    simplify(g)?;
    if g.vertex_count() == 1 {
        let c = g.vertices()[0];
        let d = g.add_vertex(Vec::new());
        g.add_edge(c, d, EdgeData::new(true, 0));
    }
    Ok(true)
}
