//! Stage 2: HaplotypeCaller's local assembly (ReadThreadingAssembler.runLocalAssembly with the
//! sequence-graph path, GATK 4.7.0.0) in Rust. Input: the region's reads after hardClipSoftClippedBases
//! and the padded reference haplotype; output: the haplotypes GATK's findBestPaths leaves in the
//! AssemblyResultSet, in order. docs/notes/rust-hc.md, stage 2.
pub mod fx;
pub mod graph;
pub mod kbest;
pub mod rt;
pub mod seq;
pub mod sw;

use graph::Graph;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

/// SCANTK_RS_TIMES: nanoseconds per stage (build, prune, cycle/complexity tests, dangling ends, seq graph,
/// k-best paths, haplotype cigars, all of rs_asm, Smith-Waterman), then SW calls and matrix cells.
/// 11-14: non-unique k-mers, refconf_given, lik, realign.
pub static TIMES: [AtomicU64; 15] = [const { AtomicU64::new(0) }; 15];
pub fn add_time(i: usize, t0: Instant) { TIMES[i].fetch_add(t0.elapsed().as_nanos() as u64, Relaxed); }
pub fn times_string() -> String {
    let t: Vec<f64> = TIMES.iter().take(9).map(|x| x.load(Relaxed) as f64 / 1e9).collect();
    format!("SCANTK_RS_ASM_TIMES build {:.2} prune {:.2} tests {:.2} dangling {:.2} seq {:.2} kbest {:.2} cigar {:.2} total {:.2} sw {:.2} sw_calls {} sw_cells {} (build: nonunique {:.2}) refconf_given {:.2} lik {:.2} realign {:.2}",
            t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8], TIMES[9].load(Relaxed), TIMES[10].load(Relaxed),
            TIMES[11].load(Relaxed) as f64 / 1e9, TIMES[12].load(Relaxed) as f64 / 1e9, TIMES[13].load(Relaxed) as f64 / 1e9, TIMES[14].load(Relaxed) as f64 / 1e9)
}
use rt::{RtGraph, SeqForKmers};
use sw::{Cig, Overhang, SwParams};

/// SCANTK: ScantkBranchPrune's settings (SCANTK_PRUNE=1 and its other variables; sample ids as in Read.sample).
#[derive(Clone)]
pub struct BranchPrune {
    pub exempt: Vec<u32>,
    pub min_samples: usize,
    pub scatter: bool,
    pub lonepair: bool,
    pub lowvaf: bool,
    pub max_vaf: f64,
}

/// ScantkBranchPrune's totals: graphs, non-ref chains with per-sample data, chains pruned.
pub static PRUNE_COUNTS: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];

impl BranchPrune {
    /// From the environment as ScantkBranchPrune reads it; None unless SCANTK_PRUNE=1. `id`: sample name -> id.
    pub fn from_env(id: &dyn Fn(&str) -> Option<u32>) -> Result<Option<BranchPrune>, String> {
        if std::env::var("SCANTK_PRUNE").ok().as_deref() != Some("1") { return Ok(None); }
        let exempt = std::env::var("SCANTK_PRUNE_EXEMPT").unwrap_or_default().split(',').filter(|x| !x.is_empty())
            .filter_map(|x| id(x)).collect();
        let min_samples = match std::env::var("SCANTK_PRUNE_MIN_SAMPLES") { Ok(v) => v.parse().map_err(|_| "SCANTK_PRUNE_MIN_SAMPLES")?, Err(_) => 2 };
        let rules = std::env::var("SCANTK_PRUNE_RULES").unwrap_or_else(|_| "scatter,lonepair,lowvaf".into());
        let rules: Vec<&str> = rules.split(',').collect();
        for r in &rules { if !["scatter", "lonepair", "lowvaf"].contains(r) { return Err(format!("SCANTK_PRUNE_RULES: unknown rule {}", r)); } }
        let max_vaf = match std::env::var("SCANTK_PRUNE_MAX_VAF") { Ok(v) => v.parse().map_err(|_| "SCANTK_PRUNE_MAX_VAF")?, Err(_) => 0.10 };
        Ok(Some(BranchPrune { exempt, min_samples, scatter: rules.contains(&"scatter"), lonepair: rules.contains(&"lonepair"),
                              lowvaf: rules.contains(&"lowvaf"), max_vaf }))
    }
}

pub struct Params {
    pub kmer_sizes: Vec<usize>,
    pub dont_increase_kmer_sizes: bool,
    pub allow_non_unique_kmers_in_ref: bool,
    pub min_base_qual: u8,
    pub prune_factor: i32,
    pub recover_dangling: bool,
    pub recover_all_dangling: bool,
    pub min_dangling_branch_length: i32,
    pub min_matching_dangling: i32,
    pub remove_paths_not_connected_to_ref: bool,
    pub max_haplotypes_per_graph: usize,
    pub prune_before_cycle_counting: bool,
    pub dangling_sw: SwParams,
    pub hap_sw: SwParams,
    pub log10: Vec<f64>,   // Math.log10(i) for i < len, from the JVM
    pub branch_prune: Option<BranchPrune>,
}

impl Params {
    pub fn log10(&self, x: i32) -> f64 {
        if x >= 0 && (x as usize) < self.log10.len() { self.log10[x as usize] } else { (x as f64).log10() }
    }
}

pub struct Read<'a> { pub bases: &'a [u8], pub quals: &'a [u8], pub sample: u32 }

#[derive(Clone)]
pub struct Hap { pub bases: Vec<u8>, pub is_ref: bool, pub cigar: Cig, pub score: f64, pub kmer: i32 }

/// Debug dumps (per kmer size and stage) for shadow checks.
#[derive(Default)]
pub struct Trace { pub on: bool, pub dumps: Vec<(usize, &'static str, String)> }
impl Trace {
    fn add(&mut self, k: usize, stage: &'static str, f: impl FnOnce() -> String) {
        if self.on { self.dumps.push((k, stage, f())); }
    }
}

enum Status { Failed, Reference, Variation(Graph) }

fn create_graph(reads: &[Read], refb: &[u8], k: usize, allow_low_complexity: bool, allow_non_unique_ref: bool, p: &Params,
                tr: &mut Trace) -> Result<Option<Status>, String> {
    if refb.len() < k { return Ok(Some(Status::Failed)); }
    if !allow_non_unique_ref && rt::ref_has_non_unique_kmers(refb, k) { return Ok(None); }
    // pending sequences by sample, the reference first (its own sample)
    let mut samples: Vec<(u32, Vec<SeqForKmers>)> = vec![(u32::MAX, vec![SeqForKmers { seq: refb, start: 0, stop: refb.len(), count: 1, is_ref: true }])];
    for r in reads {
        // addRead: runs of usable bases (not N, quality >= the minimum) at least k long
        let n = r.bases.len();
        let mut last_good: i64 = -1;
        for end in 0..=n {
            if end == n || r.bases[end] == b'N' || (r.quals[end] as i8) < (p.min_base_qual as i8) {
                if last_good != -1 && end as i64 - last_good >= k as i64 {
                    let s = SeqForKmers { seq: r.bases, start: last_good as usize, stop: end, count: 1, is_ref: false };
                    match samples.iter_mut().find(|x| x.0 == r.sample) { Some(x) => x.1.push(s), None => samples.push((r.sample, vec![s])) }
                }
                last_good = -1;
            } else if last_good == -1 {
                last_good = end as i64;
            }
        }
    }
    let t0 = Instant::now();
    let mut g = RtGraph::build(k, &samples, p.min_matching_dangling, p.branch_prune.is_some())?;
    add_time(0, t0);
    tr.add(k, "built", || g.g.dump(true));
    let t0 = Instant::now();
    if p.prune_before_cycle_counting { g.prune_low_weight_chains(p.prune_factor); branch_prune(&mut g, p); }
    add_time(1, t0);
    let t0 = Instant::now();
    if g.g.has_cycles() { tr.add(k, "cycles", String::new); add_time(2, t0); return Ok(None); }
    if !allow_low_complexity && g.is_low_quality() { tr.add(k, "lowq", String::new); add_time(2, t0); return Ok(None); }
    add_time(2, t0);
    // getAssemblyResult
    if !p.prune_before_cycle_counting { g.prune_low_weight_chains(p.prune_factor); branch_prune(&mut g, p); }
    tr.add(k, "pruned", || g.g.dump(true));
    if p.recover_dangling {
        let t0 = Instant::now();
        g.recover_dangling_ends(p.prune_factor, p.min_dangling_branch_length, p.recover_all_dangling, &p.dangling_sw)?;
        add_time(3, t0);
        tr.add(k, "dangling", || g.g.dump(true));
    }
    if p.remove_paths_not_connected_to_ref { g.remove_paths_not_connected_to_ref()?; }
    let t0 = Instant::now();
    let mut sg = g.to_seq_graph();
    tr.add(k, "seq", || sg.dump(false));
    seq::clean_non_ref_paths(&mut sg);
    let var = seq::cleanup(&mut sg)?;
    add_time(4, t0);
    tr.add(k, "clean", || sg.dump(false));
    if p.recover_all_dangling && g.g.has_cycles() { return Ok(None); }
    Ok(Some(if var { Status::Variation(sg) } else { Status::Reference }))
}

fn branch_prune(g: &mut RtGraph, p: &Params) {
    let Some(bp) = &p.branch_prune else { return };
    let (seen, pruned) = g.branch_prune(bp);
    PRUNE_COUNTS[0].fetch_add(1, Relaxed);
    PRUNE_COUNTS[1].fetch_add(seen, Relaxed);
    PRUNE_COUNTS[2].fetch_add(pruned, Relaxed);
}

/// BaseGraph.getReferenceBytes(source, sink, true, true)
fn reference_bytes(g: &Graph, from: graph::V, to: graph::V) -> Vec<u8> {
    let mut b = g.seq[from as usize].clone();
    let mut v = g.next_ref_vertex(Some(from), false, None);
    while let Some(x) = v {
        if x == to { break; }
        b.extend_from_slice(&g.seq[x as usize]);
        v = g.next_ref_vertex(Some(x), false, None);
    }
    if v == Some(to) { b.extend_from_slice(&g.seq[to as usize]); }
    b
}

/// runLocalAssembly's haplotypes (seq-graph mode): the reference first if nothing else is found, else
/// findBestPaths' LinkedHashSet order (the reference haplotype where it was first added).
pub fn assemble(reads: &[Read], refb: &[u8], p: &Params, tr: &mut Trace) -> Result<Vec<Hap>, String> {
    let mut results: Vec<Status> = Vec::new();
    for &k in &p.kmer_sizes {
        if let Some(r) = create_graph(reads, refb, k, p.dont_increase_kmer_sizes, p.allow_non_unique_kmers_in_ref, p, tr)? { results.push(r); }
    }
    if results.is_empty() && !p.dont_increase_kmer_sizes {
        let mut k = p.kmer_sizes.iter().copied().max().ok_or("Array size cannot be 0!")? + 10;
        let mut it = 1;
        while results.is_empty() && it <= 6 {
            let last = it == 6;
            if let Some(r) = create_graph(reads, refb, k, last, last, p, tr)? { results.push(r); }
            k += 10;
            it += 1;
        }
    }
    // findBestPaths over the graphs with variation, in order
    let ref_hap_len = refb.len() as u32;   // the reference haplotype's cigar is <len>M
    let mut out: Vec<Hap> = Vec::new();
    let mut any = false;
    let mut capped = false;
    for r in &results {
        let Status::Variation(g) = r else { continue };
        let (Some(src), Some(sink)) = (g.ref_source(), g.ref_sink()) else {
            return Err("All reference graphs must have a reference source and sink vertex.".into());
        };
        if reference_bytes(g, src, sink) != refb {
            return Err("Mismatch between the reference haplotype and the reference assembly graph path".into());
        }
        let t0 = Instant::now();
        let (gs, best) = kbest::find_best(g, src, sink, p.max_haplotypes_per_graph, &|x| p.log10(x))?;
        add_time(5, t0);
        if best.len() >= p.max_haplotypes_per_graph { capped = true; }
        let t0 = Instant::now();
        for kb in &best {
            let bases = kb.bases(&gs).clone();
            if out.iter().any(|h| !h.is_ref && h.bases == bases) { continue; }
            let Some(cig) = sw::calculate_cigar(refb, &bases, &p.hap_sw, Overhang::SoftClip)? else { continue };
            if cig.is_empty() { return Err("Smith-Waterman alignment failure (empty cigar)".into()); }
            if cig.iter().any(|e| e.0 == b'N') || sw::ref_len(&cig) < 30 { continue; }
            if sw::ref_len(&cig) != ref_hap_len {
                let ind = sw::calculate_cigar(refb, &bases, &p.hap_sw, Overhang::Indel)?;
                if ind.as_ref().map(|c| sw::ref_len(c)) == Some(ref_hap_len) { continue; }
                return Err("Smith-Waterman alignment failure (reference length)".into());
            }
            out.push(Hap { bases, is_ref: false, cigar: cig, score: kb.score, kmer: g.kmer as i32 });
        }
        add_time(6, t0);
        if !out.is_empty() {
            // remove the assembled copy of the reference (non-ref flag), then add the reference haplotype
            if let Some(i) = out.iter().position(|h| !h.is_ref && h.bases == refb) { out.remove(i); }
            if !out.iter().any(|h| h.is_ref) {
                out.push(Hap { bases: refb.to_vec(), is_ref: true, cigar: vec![(b'M', ref_hap_len)], score: f64::NAN, kmer: 0 });
            }
            any = true;
        }
    }
    if capped { crate::progress::capped(); }
    if !any {
        return Ok(vec![Hap { bases: refb.to_vec(), is_ref: true, cigar: vec![(b'M', ref_hap_len)], score: f64::NAN, kmer: 0 }]);
    }
    Ok(out)
}

// ---- FFI (c/hc/shim.c: RustReads.nAsmInit / nAsm) ----

static PARAMS: std::sync::OnceLock<Params> = std::sync::OnceLock::new();
/// 4g (ii): the assembler's settings (rs_asm_init), if set.
pub fn params() -> Option<&'static Params> { PARAMS.get() }

thread_local! {
    static OUT: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The assembler's settings, once per process. ints: [dontIncrease, allowNonUniqueRef, minBaseQual, pruneFactor,
/// recoverDangling, recoverAllDangling, minDanglingBranchLength, minMatchingDangling, removePathsNotConnectedToRef,
/// maxHaplotypesPerGraph, pruneBeforeCycleCounting, danglingSW x4, haplotypeSW x4, nKmers, kmers...];
/// log10: Math.log10(i) for i < nlog. 0, or -1 if the ints are malformed.
#[no_mangle]
pub extern "C" fn rs_asm_init(ints: *const i32, n: i32, log10: *const f64, nlog: i32) -> i32 {
    let v = unsafe { std::slice::from_raw_parts(ints, n as usize) };
    let l = unsafe { std::slice::from_raw_parts(log10, nlog as usize) };
    let Some(p) = Params::from_ints(v, l) else { return -1 };
    crate::rec::record("asm", &[&crate::rec::i32s(v), &crate::rec::f64s(l)]);
    let _ = PARAMS.set(p);
    0
}

impl Params {
    /// rs_asm_init's ints and table (no branch pruning); None if the ints are malformed.
    pub fn from_ints(v: &[i32], log10: &[f64]) -> Option<Params> {
    if v.len() < 20 || v.len() != 20 + v[19] as usize { return None; }
    let mut ks: Vec<usize> = v[20..].iter().map(|&x| x as usize).collect();
    ks.sort();
    let p = Params {
        kmer_sizes: ks,
        dont_increase_kmer_sizes: v[0] != 0,
        allow_non_unique_kmers_in_ref: v[1] != 0,
        min_base_qual: v[2] as u8,
        prune_factor: v[3],
        recover_dangling: v[4] != 0,
        recover_all_dangling: v[5] != 0,
        min_dangling_branch_length: v[6],
        min_matching_dangling: v[7],
        remove_paths_not_connected_to_ref: v[8] != 0,
        max_haplotypes_per_graph: v[9] as usize,
        prune_before_cycle_counting: v[10] != 0,
        dangling_sw: SwParams { w_match: v[11], w_mismatch: v[12], w_open: v[13], w_extend: v[14] },
        hap_sw: SwParams { w_match: v[15], w_mismatch: v[16], w_open: v[17], w_extend: v[18] },
        log10: log10.to_vec(),
        branch_prune: None,
    };
    Some(p)
    }
}

fn put_i32(o: &mut Vec<u8>, x: i32) { o.extend_from_slice(&x.to_le_bytes()); }
fn put_bytes(o: &mut Vec<u8>, b: &[u8]) { put_i32(o, b.len() as i32); o.extend_from_slice(b); }

/// One region's assembly. Reads: bases and quals concatenated, lens and sample ids per read. The result (in a
/// per-thread buffer, valid until this thread's next call): i32 nhap, then per haplotype u8 isRef, i32 kmer,
/// f64 score, bytes bases, bytes cigar; then i32 ndump and per dump i32 k, bytes stage, bytes text. Returns the
/// buffer length, or -(length) of an error message in the buffer.
#[no_mangle]
pub extern "C" fn rs_asm(refb: *const u8, nref: i32, bases: *const u8, quals: *const u8, lens: *const i32,
                         samples: *const i32, n: i32, trace: i32, out: *mut *const u8) -> i64 {
    let Some(p) = PARAMS.get() else { return 0 };
    let refb = unsafe { std::slice::from_raw_parts(refb, nref as usize) };
    let lens = unsafe { std::slice::from_raw_parts(lens, n as usize) };
    let samples = unsafe { std::slice::from_raw_parts(samples, n as usize) };
    let tot: usize = lens.iter().map(|&l| l as usize).sum();
    let bases = unsafe { std::slice::from_raw_parts(bases, tot) };
    let quals = unsafe { std::slice::from_raw_parts(quals, tot) };
    let mut reads = Vec::with_capacity(n as usize);
    let mut off = 0usize;
    for i in 0..n as usize {
        let l = lens[i] as usize;
        reads.push(Read { bases: &bases[off..off + l], quals: &quals[off..off + l], sample: samples[i] as u32 });
        off += l;
    }
    let mut tr = Trace { on: trace != 0, dumps: Vec::new() };
    let t0 = Instant::now();
    if std::env::var_os("SCANTK_FLOW_DEBUG").is_some() { eprintln!("ASMDBG java {}", digest(&reads, refb)); }
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| assemble(&reads, refb, p, &mut tr)));
    add_time(7, t0);
    OUT.with(|o| {
        let mut o = o.borrow_mut();
        o.clear();
        let res = match r {
            Ok(Ok(h)) => {
                put_i32(&mut o, h.len() as i32);
                for x in &h {
                    o.push(x.is_ref as u8);
                    put_i32(&mut o, x.kmer);
                    o.extend_from_slice(&x.score.to_le_bytes());
                    put_bytes(&mut o, &x.bases);
                    put_bytes(&mut o, sw::cigar_string(&x.cigar).as_bytes());
                }
                put_i32(&mut o, tr.dumps.len() as i32);
                for (k, s, t) in &tr.dumps {
                    put_i32(&mut o, *k as i32);
                    put_bytes(&mut o, s.as_bytes());
                    put_bytes(&mut o, t.as_bytes());
                }
                o.len() as i64
            }
            Ok(Err(e)) => { o.extend_from_slice(e.as_bytes()); -(o.len() as i64) }
            Err(_) => { o.extend_from_slice(b"panic in rs_asm"); -(o.len() as i64) }
        };
        unsafe { *out = o.as_ptr(); }
        res
    })
}

/// Debug digest of an assembly input: read count and, per read, length, sample and a base/qual checksum.
pub fn digest(reads: &[Read], refb: &[u8]) -> String {
    let mut o = format!("ref={} n={}", refb.len(), reads.len());
    for r in reads {
        let h = r.bases.iter().chain(r.quals.iter()).fold(1469598103u64, |h, &b| (h ^ b as u64).wrapping_mul(1099511628211));
        o.push_str(&format!(" {}:{}:{:x}", r.bases.len(), r.sample, h & 0xffff));
    }
    o
}
