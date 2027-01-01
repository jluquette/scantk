//! The reads source behind RustReads (Java): htslib reads (through the C shim), handed to Java as
//! BAM-encoded batches, with each branch's filters and downsampling run in Rust alongside, so Java
//! can check them (piece B, docs/notes/rust-hc.md).
use crate::activity::{Consts, Pileup};
use crate::bam::{hc_standard_filters, java_hash, Rec, EQ, I, M, S, X};
use crate::downsample::Positional;
use crate::refconf::{finalize, ref_confidence, RcConsts, RefRec, WRead};
use crate::regions::{Maker, Region, RegionArgs, Step};
use crate::store::{Seq, Store};
use std::os::raw::{c_char, c_int, c_void};

extern "C" {
    fn sk_reads_open(path: *const c_char, refp: *const c_char, threads: c_int) -> *mut c_void;
    fn sk_reads_close(r: *mut c_void);
    fn sk_reads_query_multi(r: *mut c_void, regs: *mut *mut c_char, n: u32) -> c_int;
    fn sk_reads_batch(r: *mut c_void, want: usize, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_reads_ncontigs(r: *mut c_void) -> c_int;
    fn sk_reads_contig_len(r: *mut c_void, tid: c_int) -> i64;
    fn sk_reads_tid(r: *mut c_void, name: *const c_char) -> c_int;
    fn sk_fai_load(path: *const c_char) -> *mut c_void;
    fn sk_fai_destroy(f: *mut c_void);
}

/// A branch: reads with min <= MAPQ < max that pass HaplotypeCaller's standard filters, downsampled.
struct Branch {
    min: u8,
    max: u16,
    ds: Option<Positional>,
    kept: Seq<u32>,   // without downsampling
}

impl Branch {
    fn out(&self) -> &Seq<u32> { match &self.ds { Some(d) => &d.out, None => &self.kept } }
}

pub struct Source {
    c: *mut c_void,
    contig_len: Vec<i64>,
    branches: Vec<Branch>,
    pileups: Vec<Pileup>,
    consts: Option<Consts>,
    rc: Option<RcConsts>,
    fai: *mut c_void,
    rargs: Option<RegionArgs>,
    makers: Vec<Option<Maker>>,   // per branch, for the current shard
    ended: bool,                  // the current query has no more reads
    region_out: Vec<i32>,
    lean_hi: Vec<u32>,            // lean mode: the last active region's reads and lower-MAPQ reads
    lean_lo: Vec<u32>,
    lean_bytes: Vec<u8>,
    lean_span: (i64, i64),        // lean mode: the last active region's padded span
    fin_token: i64,               // rs_lean_final's last result (for rs_lean_trim): its token, reads and
    fin_reads: Vec<WRead>,        // the original records they came from (copied: the store moves on)
    fin_orig: Vec<u8>,
    fin_off: Vec<usize>,
    rg_sample: std::collections::HashMap<Vec<u8>, i32>,   // read group -> sample index (rs_set_samples)
    geno: Vec<(i32, WRead)>,      // stage 4c: the last rs_lean_geno's genotyping reads (sample, read)
    geno_out: Vec<i32>,
    reach_at: [i64; 2],           // unit cut bookkeeping: padStart of the unit and of the next (0: none)
    times: [f64; 6],              // SCANTK_RS_TIMES: seconds in pull, regions (activity), reference model, read handoff; of the reference model: finalize, ref_confidence
    reach: [i64; 2],              // max end of raw reads starting before reach_at[0]; of those also reaching reach_at[1]
    store: Store,         // records kept by some branch's filters in this query (BAM-encoded)
    store_off: Seq<usize>,  // per query index: absolute offset in store (usize::MAX: not stored)
    n: u32,                 // records handed out in this query
    lean: bool,             // lean mode seen in this query (store compaction on)
    low_branch: Option<usize>,   // lean mode: the lower-MAPQ branch (read through the makers' low windows)
    compacted: usize,       // store bytes dropped (SCANTK_RS_TIMES)
    peak_held: usize,       // most store bytes held at once
    pub error: Option<String>,
}

impl Source {
    fn reset(&mut self) {
        self.n = 0;
        self.ended = false;
        self.makers.clear();
        self.reach_at = [0, 0];
        self.reach = [0, 0];
        self.store.clear();
        self.store_off.clear();
        self.lean = false;
        self.low_branch = None;
        self.pileups = self.branches.iter().map(|_| Pileup::new()).collect();
        for b in &mut self.branches {
            b.kept.clear();
            if let Some(d) = &mut b.ds { *d = Positional::new_like(d); }
        }
    }

    fn see(&mut self, batch: &[u8]) {
        let mut o = 0;
        while o < batch.len() {
            let (r, len) = Rec::at(&batch[o..]);
            o += len;
            let idx = self.n;
            self.n += 1;
            self.store_off.push(usize::MAX);
            if self.reach_at[0] > 0 || self.reach_at[1] > 0 {
                // ScantkHC's Unit.reach / nextReach, over the raw reads (GATKRead getStart/getEnd: 0 when unmapped)
                let mapped = r.flag() & 0x4 == 0 && r.tid() >= 0 && r.pos() >= 0;
                let (st, en) = if mapped {
                    let rl: i64 = r.cigar().filter(|e| matches!(e.0, 0 | 2 | 3 | 7 | 8)).map(|e| e.1 as i64).sum();
                    (r.start(), r.start() + rl - 1)
                } else { (0, 0) };
                if self.reach_at[0] > 0 && st < self.reach_at[0] { self.reach[0] = self.reach[0].max(en); }
                if self.reach_at[1] > 0 && st < self.reach_at[1] && en >= self.reach_at[1] { self.reach[1] = self.reach[1].max(en); }
            }
            if self.branches.is_empty() { continue; }
            let mq = r.mapq();
            let mut pass: Option<bool> = None;
            for b in &mut self.branches {
                if mq < b.min || mq as u16 >= b.max { continue; }
                let p = *pass.get_or_insert_with(|| hc_standard_filters(&r, &self.contig_len));
                if !p { continue; }
                if self.store_off[idx as usize] == usize::MAX {
                    self.store_off[idx as usize] = self.store.len();
                    self.store.extend_from_slice(r.b);
                }
                match &mut b.ds {
                    Some(d) => {
                        if let Err(e) = d.submit(idx, r.tid(), r.start(), java_hash(r.name())) {
                            self.error.get_or_insert(e);
                        }
                    }
                    None => b.kept.push(idx),
                }
            }
        }
    }

    fn end(&mut self) {
        for b in &mut self.branches {
            if let Some(d) = &mut b.ds { d.end(); }
        }
    }
}

impl Source {
    /// Lean mode: the next batch of the query into the branches (false at the end).
    fn pull(&mut self) -> Result<bool, String> {
        if self.ended { return Ok(false); }
        let t0 = std::time::Instant::now();
        let r = self.pull_inner();
        self.times[0] += t0.elapsed().as_secs_f64();
        self.times[1] -= t0.elapsed().as_secs_f64();   // (pulls happen inside region making)
        r
    }

    fn pull_inner(&mut self) -> Result<bool, String> {
        let mut p: *const u8 = std::ptr::null();
        let mut len = 0usize;
        let n = unsafe { sk_reads_batch(self.c, 4 << 20, &mut p, &mut len) };
        if n < 0 { return Err("htslib read error".into()); }
        if n == 0 {
            self.end();
            self.ended = true;
            return Ok(false);
        }
        let b = unsafe { std::slice::from_raw_parts(p, len) }.to_vec();
        self.see(&b);
        if let Some(e) = &self.error { return Err(e.clone()); }
        Ok(true)
    }

    /// Branch k's next region, pulling reads in lean mode.
    fn next_region(&mut self, k: usize, lean: bool) -> Result<Option<(Region, Vec<u32>)>, String> {
        loop {
            let (Some(c), Some(a)) = (&self.consts, &self.rargs) else { return Err("no constants or region settings".into()) };
            let Some(Some(m)) = self.makers.get_mut(k) else { return Err("no shard".into()) };
            let kept: &Seq<u32> = match &self.branches[k].ds { Some(d) => &d.out, None => &self.branches[k].kept };
            let offs = &self.store_off;
            let off = |i: u32| offs[i as usize] as usize;
            match m.next(a, kept, self.ended, &self.store, &off, c, self.fai)? {
                Step::Region(r) => {
                    let reads = m.window.reads(r.ps, r.pe, kept, &self.store, &off);
                    return Ok(Some((r, reads)));
                }
                Step::End => return Ok(None),
                Step::NeedMore => {
                    if !lean {
                        return Err(format!("region maker (branch {}): the branch's reads do not reach the next position yet", k));
                    }
                    self.pull()?;
                }
            }
        }
    }
}

impl Source {
    /// Lean mode: drop the store's records, offsets and kept-list entries no consumer can still need (the
    /// region makers' pileups and windows; Java holds its own copies of the reads it was given). Exact:
    /// it only frees memory.
    fn compact(&mut self) {
        if !self.lean { return; }
        let low = self.low_branch;
        if self.pileups.iter().any(|p| p.needs().0 > 0) { return; }   // piece C's shadow pileups in use
        let nb = self.branches.len();
        let mut pos = vec![usize::MAX; nb];
        let (mut min_off, mut min_idx) = (usize::MAX, usize::MAX);
        for (k, m) in self.makers.iter().enumerate() {
            if Some(k) == low { continue; }
            let Some(m) = m else { continue };
            let (n, o) = m.pileup.needs();
            pos[k] = pos[k].min(n);
            min_off = min_off.min(o);
            let (n, i) = m.window.needs();
            pos[k] = pos[k].min(n);
            min_idx = min_idx.min(i);
            if let Some(l) = low {
                let (n, i) = m.low.needs();
                pos[l] = pos[l].min(n);
                min_idx = min_idx.min(i);
            }
        }
        for k in 0..nb {
            let b = &mut self.branches[k];
            let list = match &b.ds { Some(d) => &d.out, None => &b.kept };
            let p = pos[k].min(list.len());
            // kept order is index order except within one alignment start (at most `target` reads)
            let w = match &b.ds { Some(d) => d.target().max(1), None => 1 };
            let tail = list.tail(p);
            if let Some(&m) = tail[..tail.len().min(w)].iter().min() { min_idx = min_idx.min(m as usize); }
            if let Some(d) = &b.ds { min_idx = min_idx.min(d.pending_min()); }
            match &mut b.ds { Some(d) => d.out_mut().drop_before(p), None => b.kept.drop_before(p) }
        }
        let min_idx = min_idx.min(self.store_off.len());
        if min_idx < self.store_off.len() {
            let o = self.store_off[min_idx];
            if o != usize::MAX { min_off = min_off.min(o); }
        }
        let min_off = min_off.min(self.store.len());
        self.peak_held = self.peak_held.max(self.store.held());
        let dead = min_off - self.store.base();
        if dead >= (16 << 20) || (dead > 0 && 2 * dead >= self.store.held()) {
            self.store.drop_before(min_off);
            self.compacted += dead;
            self.store_off.drop_before(min_idx);
        }
    }
}

impl Positional {
    fn new_like(d: &Positional) -> Positional { Positional::new(d.target()) }
}

#[no_mangle]
pub extern "C" fn rs_open(path: *const c_char, refp: *const c_char) -> *mut Source {
    let c = unsafe { sk_reads_open(path, refp, 0) };
    if c.is_null() { return std::ptr::null_mut(); }
    let n = unsafe { sk_reads_ncontigs(c) };
    let contig_len = (0..n).map(|t| unsafe { sk_reads_contig_len(c, t) }).collect();
    let fai = unsafe { sk_fai_load(refp) };
    Box::into_raw(Box::new(Source { c, contig_len, branches: Vec::new(), pileups: Vec::new(), consts: None, rc: None,
        fai, rargs: None, makers: Vec::new(), ended: false, region_out: Vec::new(),
        lean_hi: Vec::new(), lean_lo: Vec::new(), lean_bytes: Vec::new(), lean_span: (0, 0), fin_token: 0, fin_reads: Vec::new(), fin_orig: Vec::new(), fin_off: Vec::new(), rg_sample: std::collections::HashMap::new(), geno: Vec::new(), geno_out: Vec::new(), reach_at: [0, 0], reach: [0, 0], times: [0.0; 6],
        store: Store::new(), store_off: Seq::new(), n: 0, lean: false, low_branch: None, compacted: 0, peak_held: 0, error: None }))
}

/// Branches k = 0..n: MAPQ in [min[k], max[k]); target 0: no downsampling.
#[no_mangle]
pub extern "C" fn rs_configure(s: *mut Source, n: c_int, min: *const c_int, max: *const c_int, target: c_int) {
    let s = unsafe { &mut *s };
    let (min, max) = unsafe { (std::slice::from_raw_parts(min, n as usize), std::slice::from_raw_parts(max, n as usize)) };
    s.branches = (0..n as usize).map(|k| Branch {
        min: min[k].clamp(0, 255) as u8,
        max: max[k].clamp(0, 256) as u16,
        ds: if target > 0 { Some(Positional::new(target as usize)) } else { None },
        kept: Seq::new(),
    }).collect();
    s.pileups = s.branches.iter().map(|_| Pileup::new()).collect();
}

/// GATK's constants for isActive (from the JVM; see activity::Consts). d: qualToProbLog10[256], then
/// jacobian table (nj values), then max tolerance, inv step, LOG10_ONE_THIRD, log10(2), log10(1),
/// prior[3], alt weight, HQ soft clip mean threshold; b: min base qual, deletion qual, HQ soft clip qual.
#[no_mangle]
pub extern "C" fn rs_set_consts(s: *mut Source, d: *const f64, nd: c_int, nj: c_int, b: *const c_int) {
    let s = unsafe { &mut *s };
    let d = unsafe { std::slice::from_raw_parts(d, nd as usize) };
    let b = unsafe { std::slice::from_raw_parts(b, 3) };
    let nj = nj as usize;
    let mut i = 256 + nj;
    let mut nx = || { let v = d[i]; i += 1; v };
    let c = Consts {
        qual_to_prob_log10: d[..256].to_vec(),
        jacobian: d[256..256 + nj].to_vec(),
        jacobian_max_tolerance: nx(),
        jacobian_inv_step: nx(),
        log10_one_third: nx(),
        log10_ploidy: nx(),
        log10_1: nx(),
        prior: [nx(), nx(), nx()],
        alt_weight: nx(),
        hq_softclip_mean: nx(),
        min_base_qual: b[0] as u8,
        del_qual: b[1] as u8,
        hq_softclip_qual: b[2] as u8,
    };
    s.consts = Some(c);
}

/// Branch k's isActive state at 1-based position p: out = [prob, type (1: HIGH_QUALITY_SOFT_CLIPS), value].
/// Returns 0, or -1 without constants.
#[no_mangle]
pub extern "C" fn rs_activity(s: *mut Source, k: c_int, p: i64, ref_base: u8, out: *mut f64) -> c_int {
    let s = unsafe { &mut *s };
    let Some(consts) = &s.consts else { return -1 };
    let k = k as usize;
    let kept: &Seq<u32> = match &s.branches[k].ds { Some(d) => &d.out, None => &s.branches[k].kept };
    let offs = &s.store_off;
    let st = s.pileups[k].at(p, ref_base, kept, &s.store, &|i| offs[i as usize] as usize, consts);
    let o = unsafe { std::slice::from_raw_parts_mut(out, 3) };
    o[0] = st.prob;
    o[1] = if st.hq_soft_clips { 1.0 } else { 0.0 };
    o[2] = st.mean_clips;
    0
}

/// The reference model's constants (refconf::RcConsts): d = getIndelPLs(2, n) vectors for n = 0..=nmax
/// (3 values each); b = min tail qual, MAPQ threshold, low scoring minimum, half PCR qual, base qual
/// threshold, indel size, read length threshold, correct overlaps (0/1); t = Nucleotide.intersect, 65536.
#[no_mangle]
pub extern "C" fn rs_set_rc_consts(s: *mut Source, d: *const f64, nd: c_int, b: *const c_int, t: *const u8) {
    let s = unsafe { &mut *s };
    let d = unsafe { std::slice::from_raw_parts(d, nd as usize) };
    let b = unsafe { std::slice::from_raw_parts(b, 8) };
    let t = unsafe { std::slice::from_raw_parts(t, 65536) };
    let indel_gl: Vec<[f64; 3]> = d.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
    s.rc = Some(RcConsts {
        max_indel_informative: indel_gl.len() - 1,
        indel_gl,
        min_tail_qual: b[0] as u8,
        mq_threshold: b[1],
        low_scoring_min: b[2],
        half_pcr_qual: b[3],
        base_qual_threshold: b[4] as u8,
        indel_size: b[5] as i64,
        read_length_threshold: b[6] as i64,
        correct_overlap: b[7] != 0,
        intersect: t.to_vec(),
    });
}

/// Piece D: the reference records of an inactive region (span and padded span 1-based, inclusive; refb the
/// padded span's reference). hi: the region's reads (query indices, GATK's order); lo: the lower-MAPQ
/// reads (nl < 0: none). out: 9 ints per span position (AD ref, AD non-ref, DP, GQ, PL x3, low AD x2).
/// Returns 0, -1 without constants, -2 on an error (rs_error).
#[no_mangle]
pub extern "C" fn rs_refconf(s: *mut Source, hi: *const i32, nh: c_int, lo: *const i32, nl: c_int, span_s: i64, span_e: i64,
                             pad_s: i64, pad_e: i64, refb: *const u8, nref: c_int, out: *mut i32) -> c_int {
    let s = unsafe { &mut *s };
    let (Some(c), Some(k)) = (&s.consts, &s.rc) else { return -1 };
    let refb = unsafe { std::slice::from_raw_parts(refb, nref as usize) };
    let n = (span_e - span_s + 1) as usize;
    let out = unsafe { std::slice::from_raw_parts_mut(out, 9 * n) };
    let load = |ix: &[i32]| -> Vec<WRead> {
        ix.iter().map(|&i| {
            let off = s.store_off[i as usize] as usize;
            WRead::from_rec(&Rec::at(&s.store[off..]).0)
        }).collect()
    };
    let run = || -> Result<(Vec<RefRec>, Option<Vec<RefRec>>), String> {
        let hi = unsafe { std::slice::from_raw_parts(hi, nh as usize) };
        let mut reads = finalize(load(hi), pad_s, pad_e, k, Some(k.mq_threshold))?;
        let mut recs = Vec::with_capacity(n);
        ref_confidence(&mut reads, span_s, span_e, pad_s, refb, c, k, true, &mut recs)?;
        let low = if nl >= 0 {
            let lo = unsafe { std::slice::from_raw_parts(lo, nl as usize) };
            let mut reads = finalize(load(lo), pad_s, pad_e, k, Some(k.low_scoring_min))?;
            let mut l = Vec::with_capacity(n);
            ref_confidence(&mut reads, span_s, span_e, pad_s, refb, c, k, false, &mut l)?;
            Some(l)
        } else { None };
        Ok((recs, low))
    };
    match run() {
        Ok((recs, low)) => {
            for (i, r) in recs.iter().enumerate() {
                let o = &mut out[9 * i..9 * i + 9];
                o[0] = r.ad[0]; o[1] = r.ad[1]; o[2] = r.dp; o[3] = r.gq;
                o[4] = r.pl[0]; o[5] = r.pl[1]; o[6] = r.pl[2];
                let (a, b) = low.as_ref().map(|l| (l[i].ad[0], l[i].ad[1])).unwrap_or((0, 0));
                o[7] = a; o[8] = b;
            }
            0
        }
        Err(e) => { s.error.get_or_insert(e); -2 }
    }
}

/// ScantkRefConf: calculateRefConfidence's reference numbers for reads given by Java, already in GATK's pileup
/// order (ReadCoordinateComparator) and already finalized/filtered/realigned as GATK's pileups use them. ints: 6
/// per read (start, flags, MAPQ, mate start, fragment length, cigar elements); cig: length << 4 | op; bases and
/// quals concatenated. out: 7 ints per span position (AD ref, AD non-ref, DP, GQ, PL x3). 0, -1 without
/// constants, -2 on an error (rs_error).
#[no_mangle]
pub extern "C" fn rs_refconf_given(s: *mut Source, ints: *const i32, nreads: c_int, cig: *const i32, ncig: c_int,
                                   bases: *const u8, quals: *const u8, nbases: c_int, span_s: i64, span_e: i64,
                                   pad_s: i64, refb: *const u8, nref: c_int, out: *mut i32) -> c_int {
    let s = unsafe { &mut *s };
    let (Some(c), Some(k)) = (&s.consts, &s.rc) else { return -1 };
    let t0 = std::time::Instant::now();
    let refb = unsafe { std::slice::from_raw_parts(refb, nref as usize) };
    let ints = unsafe { std::slice::from_raw_parts(ints, 6 * nreads as usize) };
    let cig = unsafe { std::slice::from_raw_parts(cig, ncig as usize) };
    let bases = unsafe { std::slice::from_raw_parts(bases, nbases as usize) };
    let quals = unsafe { std::slice::from_raw_parts(quals, nbases as usize) };
    let n = (span_e - span_s + 1) as usize;
    let out = unsafe { std::slice::from_raw_parts_mut(out, 7 * n) };
    let run = || -> Result<Vec<RefRec>, String> {
        let mut reads = Vec::with_capacity(nreads as usize);
        let (mut ci, mut bi) = (0usize, 0usize);
        for r in ints.chunks(6) {
            let nc = r[5] as usize;
            if ci + nc > cig.len() { return Err("rs_refconf_given: cigar overrun".into()); }
            let cigar: Vec<(u8, u32)> = cig[ci..ci + nc].iter().map(|&e| ((e & 0xf) as u8, (e as u32) >> 4)).collect();
            ci += nc;
            let len: usize = cigar.iter().filter(|e| matches!(e.0, M | I | S | EQ | X)).map(|e| e.1 as usize).sum();
            if bi + len > bases.len() { return Err("rs_refconf_given: bases overrun".into()); }
            reads.push(WRead::from_parts(r[0] as i64, r[1] as u16, r[2] as u8, r[3] as i64, r[4], cigar,
                                         bases[bi..bi + len].to_vec(), quals[bi..bi + len].to_vec()));
            bi += len;
        }
        if ci != cig.len() || bi != bases.len() { return Err("rs_refconf_given: arrays not used up".into()); }
        let mut recs = Vec::with_capacity(n);
        ref_confidence(&mut reads, span_s, span_e, pad_s, refb, c, k, true, &mut recs)?;
        Ok(recs)
    };
    let rc = match run() {
        Ok(recs) => {
            for (i, r) in recs.iter().enumerate() {
                let o = &mut out[7 * i..7 * i + 7];
                o[0] = r.ad[0]; o[1] = r.ad[1]; o[2] = r.dp; o[3] = r.gq;
                o[4] = r.pl[0]; o[5] = r.pl[1]; o[6] = r.pl[2];
            }
            0
        }
        Err(e) => { s.error.get_or_insert(e); -2 }
    };
    crate::asm::TIMES[12].fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    rc
}

/// Region settings (regions::RegionArgs): b = padding, min size, max size, max propagation distance,
/// filter size; threshold; kernel (2 * filter size + 1 values).
#[no_mangle]
pub extern "C" fn rs_set_region_args(s: *mut Source, b: *const c_int, threshold: f64, kernel: *const f64, nk: c_int) {
    let s = unsafe { &mut *s };
    let b = unsafe { std::slice::from_raw_parts(b, 5) };
    let kernel = unsafe { std::slice::from_raw_parts(kernel, nk as usize) }.to_vec();
    s.rargs = Some(RegionArgs {
        padding: b[0] as i64, min_size: b[1] as i64, max_size: b[2] as i64, max_prop: b[3] as i64,
        filter_size: b[4] as i64, threshold, kernel,
    });
}

/// The current query's traversal intervals (one contig; 1-based inclusive pairs) and forced-allele spans
/// (sorted pairs): one region maker per branch. Returns 0, or -1 for an unknown contig / no reference.
#[no_mangle]
pub extern "C" fn rs_shard(s: *mut Source, contig: *const c_char, ivs: *const i64, niv: c_int, forced: *const i64,
                           nf: c_int) -> c_int {
    let s = unsafe { &mut *s };
    let tid = unsafe { sk_reads_tid(s.c, contig) };
    if tid < 0 || s.fai.is_null() { return -1; }
    let name = unsafe { std::ffi::CStr::from_ptr(contig) }.to_string_lossy().into_owned();
    let pairs = |p: *const i64, n: c_int| -> Vec<(i64, i64)> {
        let v = unsafe { std::slice::from_raw_parts(p, 2 * n as usize) };
        v.chunks(2).map(|c| (c[0], c[1])).collect()
    };
    let ivs = pairs(ivs, niv);
    let mut f = pairs(forced, nf);
    f.sort();
    let mut merged: Vec<(i64, i64)> = Vec::new();
    for (a, b) in f {
        match merged.last_mut() {
            Some(m) if a <= m.1 + 1 => { if b > m.1 { m.1 = b; } }
            _ => merged.push((a, b)),
        }
    }
    let clen = s.contig_len[tid as usize];
    s.makers = (0..s.branches.len()).map(|_| Some(Maker::new(&name, ivs.clone(), merged.clone(), clen))).collect();
    0
}

/// Branch k's next assembly region: out -> [1, start, end, active, padded start, padded end, n, n read
/// indices] or [0] at the end. Returns the length, or -2 (rs_error).
#[no_mangle]
pub extern "C" fn rs_next_region(s: *mut Source, k: c_int, out: *mut *const i32) -> c_int {
    let s = unsafe { &mut *s };
    match s.next_region(k as usize, false) {
        Ok(Some((r, reads))) => {
            s.region_out.clear();
            s.region_out.extend_from_slice(&[1, r.s as i32, r.e as i32, r.active as i32, r.ps as i32, r.pe as i32,
                reads.len() as i32]);
            s.region_out.extend(reads.iter().map(|&x| x as i32));
        }
        Ok(None) => { s.region_out.clear(); s.region_out.push(0); }
        Err(e) => { s.error.get_or_insert(e); return -2; }
    }
    unsafe { *out = s.region_out.as_ptr(); }
    s.region_out.len() as c_int
}

/// Lean mode: branch k's next region with Rust doing the reading. low: the lower-MAPQ branch (-1: none).
/// out -> [1, start, end, active, padded start, padded end, n reads, n lower-MAPQ reads, records] or [0];
/// records (inactive regions only): 10 ints per span position (AD ref, AD non-ref, DP, GQ, PL x3,
/// lower-MAPQ AD x2, reference base). An active region's reads: rs_lean_reads. Returns the length or -2.
#[no_mangle]
pub extern "C" fn rs_lean_next(s: *mut Source, k: c_int, low: c_int, out: *mut *const i32) -> c_int {
    let s = unsafe { &mut *s };
    let run = |s: &mut Source| -> Result<(), String> {
        s.region_out.clear();
        s.lean = true;
        s.low_branch = if low >= 0 { Some(low as usize) } else { None };
        if std::env::var_os("SCANTK_NO_COMPACT").is_none() { s.compact(); }
        let t0 = std::time::Instant::now();
        let nr = s.next_region(k as usize, true);
        s.times[1] += t0.elapsed().as_secs_f64();
        let Some((r, hi)) = nr? else { s.region_out.push(0); return Ok(()) };
        let t1 = std::time::Instant::now();
        let lo: Option<Vec<u32>> = if low >= 0 {
            // the lower-MAPQ branch must be settled through the padded end too (as LowReads.overlapping pulls)
            loop {
                let kept: &Seq<u32> = match &s.branches[low as usize].ds { Some(d) => &d.out, None => &s.branches[low as usize].kept };
                let last = kept.last().map(|&i| Rec::at(&s.store[s.store_off[i as usize] as usize..]).0.start()).unwrap_or(0);
                if s.ended || last > r.pe { break; }
                s.pull()?;
            }
            let kept: &Seq<u32> = match &s.branches[low as usize].ds { Some(d) => &d.out, None => &s.branches[low as usize].kept };
            let offs = &s.store_off;
            let off = |i: u32| offs[i as usize] as usize;
            let m = s.makers[k as usize].as_mut().unwrap();
            Some(m.low.reads(r.ps, r.pe, kept, &s.store, &off))
        } else { None };
        s.region_out.extend_from_slice(&[1, r.s as i32, r.e as i32, r.active as i32, r.ps as i32, r.pe as i32,
            hi.len() as i32, lo.as_ref().map(|v| v.len() as i32).unwrap_or(-1)]);
        if r.active {
            s.lean_hi = hi;
            s.lean_lo = lo.unwrap_or_default();
            s.lean_span = (r.ps, r.pe);
            s.times[1] += t1.elapsed().as_secs_f64();
            return Ok(());
        }
        let (Some(c), Some(kc)) = (&s.consts, &s.rc) else { return Err("no reference-model constants".into()) };
        let m = s.makers[k as usize].as_mut().unwrap();
        let refb = m.ref_cache.get(s.fai, r.ps, r.pe)?.to_vec();
        let load = |ix: &[u32]| -> Vec<WRead> {
            ix.iter().map(|&i| WRead::from_rec(&Rec::at(&s.store[s.store_off[i as usize] as usize..]).0)).collect()
        };
        let n = (r.e - r.s + 1) as usize;
        let ta = std::time::Instant::now();
        let mut reads = finalize(load(&hi), r.ps, r.pe, kc, Some(kc.mq_threshold))?;
        let tb = std::time::Instant::now();
        let mut recs: Vec<RefRec> = Vec::with_capacity(n);
        ref_confidence(&mut reads, r.s, r.e, r.ps, &refb, c, kc, true, &mut recs)?;
        let tc = std::time::Instant::now();
        let mut lrecs: Vec<RefRec> = Vec::new();
        let mut tl = [0.0f64; 2];
        if let Some(lo) = &lo {
            let t0 = std::time::Instant::now();
            let mut lr = finalize(load(lo), r.ps, r.pe, kc, Some(kc.low_scoring_min))?;
            let t1 = std::time::Instant::now();
            ref_confidence(&mut lr, r.s, r.e, r.ps, &refb, c, kc, false, &mut lrecs)?;
            tl = [(t1 - t0).as_secs_f64(), t1.elapsed().as_secs_f64()];
        }
        s.times[4] += (tb - ta).as_secs_f64() + tl[0];
        s.times[5] += (tc - tb).as_secs_f64() + tl[1];
        for (i, x) in recs.iter().enumerate() {
            let (la, lb) = lrecs.get(i).map(|l| (l.ad[0], l.ad[1])).unwrap_or((0, 0));
            s.region_out.extend_from_slice(&[x.ad[0], x.ad[1], x.dp, x.gq, x.pl[0], x.pl[1], x.pl[2], la, lb,
                refb[(r.s - r.ps) as usize + i] as i32]);
        }
        s.times[2] += t1.elapsed().as_secs_f64();
        Ok(())
    };
    if let Err(e) = run(s) { s.error.get_or_insert(e); return -2; }
    unsafe { *out = s.region_out.as_ptr(); }
    s.region_out.len() as c_int
}

/// Lean mode: the last active region's reads then its lower-MAPQ reads, BAM-encoded and concatenated.
#[no_mangle]
pub extern "C" fn rs_lean_reads(s: *mut Source, out: *mut *const u8, len: *mut usize) {
    let s = unsafe { &mut *s };
    let t0 = std::time::Instant::now();
    s.lean_bytes.clear();
    for &i in s.lean_hi.iter().chain(s.lean_lo.iter()) {
        let o = s.store_off[i as usize] as usize;
        let (r, _) = Rec::at(&s.store[o..]);
        s.lean_bytes.extend_from_slice(r.b);
    }
    unsafe { *out = s.lean_bytes.as_ptr(); *len = s.lean_bytes.len(); }
    s.times[3] += t0.elapsed().as_secs_f64();
}

/// Lean mode: the last active region's reads after GATK's finalizeRegion (AssemblyBasedCallerUtils, as
/// configured for the reference model; no hard-clipped pileup reads), BAM-encoded and concatenated.
/// Returns the count, -1 when not done here (the caller finalizes), -2 on error.
#[no_mangle]
pub extern "C" fn rs_lean_final(s: *mut Source, out: *mut *const u8, len: *mut usize) -> c_int {
    let s = unsafe { &mut *s };
    let t0 = std::time::Instant::now();
    let run = |s: &mut Source| -> Result<c_int, String> {
        let Some(kc) = &s.rc else { return Err("no reference-model constants".into()) };
        let reads: Vec<WRead> = s.lean_hi.iter().enumerate().map(|(j, &i)| {
            let mut w = WRead::from_rec(&Rec::at(&s.store[s.store_off[i as usize] as usize..]).0);
            w.src = j as u32;
            w
        }).collect();
        let fin = finalize(reads, s.lean_span.0, s.lean_span.1, kc, None)?;
        s.fin_token += 1;
        s.lean_bytes.clear();
        s.lean_bytes.extend_from_slice(&s.fin_token.to_le_bytes());
        s.fin_orig.clear();
        s.fin_off.clear();
        for &i in &s.lean_hi {
            let (r, _) = Rec::at(&s.store[s.store_off[i as usize] as usize..]);
            s.fin_off.push(s.fin_orig.len());
            s.fin_orig.extend_from_slice(r.b);
        }
        for w in &fin {
            let (r, _) = Rec::at(&s.fin_orig[s.fin_off[w.src as usize]..]);
            if crate::refconf::encode_bam(w, &r, &mut s.lean_bytes).is_none() { s.fin_reads.clear(); s.fin_token += 1; return Ok(-1); }
        }
        let n = fin.len();
        s.fin_reads = fin;
        Ok(n as c_int)
    };
    let n = match run(s) { Ok(n) => n, Err(e) => { s.error.get_or_insert(e); -2 } };
    unsafe { *out = s.lean_bytes.as_ptr(); *len = s.lean_bytes.len(); }
    s.times[3] += t0.elapsed().as_secs_f64();
    n
}

/// Lean mode: AssemblyRegion.trim's reads for rs_lean_final's reads (token: its result's first 8 bytes),
/// clipped to [pad_s, pad_e]: the count n, then n little-endian i32 (i: rs_lean_final's read i itself,
/// -(j + 1): the j-th record that follows), then the clipped reads BAM-encoded. Returns n, -1 for another
/// token (the caller trims), -2 on error.
#[no_mangle]
pub extern "C" fn rs_lean_trim(s: *mut Source, token: i64, pad_s: i64, pad_e: i64, out: *mut *const u8, len: *mut usize) -> c_int {
    let s = unsafe { &mut *s };
    let t0 = std::time::Instant::now();
    if token != s.fin_token { return -1; }
    let run = |s: &mut Source| -> Result<c_int, String> {
        let tr = crate::refconf::trim_reads(&s.fin_reads, pad_s, pad_e)?;
        s.lean_bytes.clear();
        s.lean_bytes.extend_from_slice(&(tr.len() as i32).to_le_bytes());
        let mut j = 0i32;
        for (i, c) in &tr {
            let v = if c.is_some() { j += 1; -j } else { *i as i32 };
            s.lean_bytes.extend_from_slice(&v.to_le_bytes());
        }
        for (_, c) in &tr {
            if let Some(w) = c {
                let (r, _) = Rec::at(&s.fin_orig[s.fin_off[w.src as usize]..]);
                if crate::refconf::encode_bam(w, &r, &mut s.lean_bytes).is_none() { return Ok(-1); }
            }
        }
        Ok(tr.len() as c_int)
    };
    let n = match run(s) { Ok(n) => n, Err(e) => { s.error.get_or_insert(e); -2 } };
    unsafe { *out = s.lean_bytes.as_ptr(); *len = s.lean_bytes.len(); }
    s.times[3] += t0.elapsed().as_secs_f64();
    n
}

/// Stage 4c: read group -> sample index (GATK's sample list order). ids: NUL-terminated read-group ids.
#[no_mangle]
pub extern "C" fn rs_set_samples(s: *mut Source, ids: *const u8, nids: usize, idx: *const i32, n: c_int) {
    let s = unsafe { &mut *s };
    let ids = if nids == 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ids, nids) } };
    let idx = if n <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(idx, n as usize) } };
    s.rg_sample = ids.split(|&c| c == 0).zip(idx.iter()).map(|(a, &b)| (a.to_vec(), b)).collect();
}

/// Stage 4c: callRegion's genotyping reads for rs_lean_final's reads (token) trimmed to [pad_s, pad_e]
/// (as rs_lean_trim): read stubs (unclipped length < 10) removed, then filterNonPassingReads (unclipped
/// length < 10, MAPQ < min_mq, mate on another contig). Output, per trimmed read in order: class (0 stub,
/// 1 filtered, 2 kept), sample index, start, flag, MAPQ, ncig, cig (len << 4 | op)..., name length, name bytes...
/// The kept reads are held for the later stages. Returns the int count, -1 for another token or a read
/// without a known sample, -2 on error.
#[no_mangle]
pub extern "C" fn rs_lean_geno(s: *mut Source, token: i64, pad_s: i64, pad_e: i64, min_mq: c_int, out: *mut *const i32) -> c_int {
    let s = unsafe { &mut *s };
    let t0 = std::time::Instant::now();
    if token != s.fin_token { return -1; }
    let run = |s: &mut Source| -> Result<c_int, String> {
        let tr = crate::refconf::trim_reads(&s.fin_reads, pad_s, pad_e)?;
        s.geno.clear();
        s.geno_out.clear();
        for (i, c) in tr {
            let w = c.unwrap_or_else(|| s.fin_reads[i].clone());
            let (r, _) = Rec::at(&s.fin_orig[s.fin_off[w.src as usize]..]);
            let sample = match r.aux(b"RG") { Some((b'Z', id)) => s.rg_sample.get(id).copied(), _ => None };
            let Some(sample) = sample else { return Ok(-1) };
            let class = if w.unclipped_len() < 10 { 0 }
                else if (w.mapq as i32) < min_mq || !w.mate_same_contig_or_unmapped() { 1 } else { 2 };
            let o = &mut s.geno_out;
            o.extend_from_slice(&[class, sample, w.gstart() as i32, w.flag() as i32, w.mapq as i32, w.cigar.len() as i32]);
            o.extend(w.cigar.iter().map(|&(op, l)| ((l << 4) | op as u32) as i32));   // BAM op codes
            o.push(w.name.len() as i32);
            o.extend(w.name.iter().map(|&b| b as i32));
            if class == 2 { s.geno.push((sample, w)); }
        }
        Ok(s.geno_out.len() as c_int)
    };
    let n = match run(s) { Ok(n) => n, Err(e) => { s.error.get_or_insert(e); -2 } };
    unsafe { *out = s.geno_out.as_ptr(); }
    s.times[3] += t0.elapsed().as_secs_f64();
    n
}

/// Unit cut bookkeeping: the unit's padStart and the next unit's (0: none); reach -> [reach, next reach].
#[no_mangle]
pub extern "C" fn rs_reach(s: *mut Source, set: c_int, a: i64, b: i64, out: *mut i64) {
    let s = unsafe { &mut *s };
    if set != 0 {
        s.reach_at = [a, b];
        s.reach = [0, 0];
    } else {
        unsafe { *out = s.reach[0]; *out.add(1) = s.reach[1]; }
    }
}

#[no_mangle]
pub extern "C" fn rs_query_multi(s: *mut Source, regs: *mut *mut c_char, n: u32) -> c_int {
    let s = unsafe { &mut *s };
    s.reset();
    unsafe { sk_reads_query_multi(s.c, regs, n) }
}

/// The query's next records (BAM-encoded, concatenated): count, 0 at the end (branches then finalized).
#[no_mangle]
pub extern "C" fn rs_batch(s: *mut Source, want: usize, out: *mut *const u8, len: *mut usize) -> c_int {
    let s = unsafe { &mut *s };
    let n = unsafe { sk_reads_batch(s.c, want, out, len) };
    if n > 0 {
        let b = unsafe { std::slice::from_raw_parts(*out, *len) };
        s.see(b);
    } else if n == 0 {
        s.end();
        s.ended = true;
    }
    n
}

/// Branch k's kept reads (indices in this query, in GATK's order) from `from` on: pointer and count.
#[no_mangle]
pub extern "C" fn rs_kept(s: *mut Source, k: c_int, from: c_int, out: *mut *const u32) -> c_int {
    let s = unsafe { &mut *s };
    let v = s.branches[k as usize].out();
    let f = (from as usize).min(v.len());
    unsafe { *out = v.tail(f).as_ptr(); }
    (v.len() - f) as c_int
}

/// The first error seen (NUL-terminated, valid until close), or null.
#[no_mangle]
pub extern "C" fn rs_error(s: *mut Source) -> *const c_char {
    let s = unsafe { &mut *s };
    match &mut s.error {
        Some(e) => { if !e.ends_with('\0') { e.push('\0'); } e.as_ptr() as *const c_char }
        None => std::ptr::null(),
    }
}

#[no_mangle]
pub extern "C" fn rs_close(s: *mut Source) {
    if s.is_null() { return; }
    let s = unsafe { Box::from_raw(s) };
    if std::env::var_os("SCANTK_RS_TIMES").is_some() { eprintln!("{}", crate::asm::times_string()); }
    if std::env::var_os("SCANTK_RS_TIMES").is_some() {
        eprintln!("SCANTK_RS_TIMES pull {:.2} regions {:.2} refconf {:.2} (finalize {:.2} model {:.2}) handoff {:.2} store_capacity {} peak_held {} compacted {} offs_bytes {}",
                  s.times[0], s.times[1], s.times[2], s.times[4], s.times[5], s.times[3], s.store.capacity(), s.peak_held, s.compacted, s.store_off.bytes());
    }
    unsafe { sk_reads_close(s.c) };
    if !s.fai.is_null() { unsafe { sk_fai_destroy(s.fai) }; }
}
