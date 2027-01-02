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
    fn sk_reads_set_hook(r: *mut c_void, hook: Option<unsafe extern "C" fn(*mut c_void, *const c_void) -> c_int>, ctx: *mut c_void);
    fn sk_reads_drain(r: *mut c_void, until: i64) -> c_int;
    fn pk_unit_read(u: *mut c_void, b: *const c_void) -> c_int;
    fn pk_unit_own(u: *mut c_void, tid: c_int, clen: i64, lo: i64, hi: i64, qstart: i64, qend: i64, first: c_int, last: c_int);
    fn pk_unit_floor(u: *mut c_void, q: i64);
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
    pub(crate) iread_hi: Option<Vec<u32>>,   // --i-reads-output: the last region's reads (any region)
    defer_inactive: bool,                     // drive_unit: inactive regions' records only when emitted
    pending_inactive: Option<(Region, Vec<u32>, Option<Vec<u32>>)>,
    lean_hi: Vec<u32>,            // lean mode: the last active region's reads and lower-MAPQ reads
    lean_lo: Vec<u32>,
    lean_bytes: Vec<u8>,
    /// 4g: the last inactive region's VCF text (only with rs_set_flow)
    inactive_text: Option<String>,
    lean_span: (i64, i64),        // lean mode: the last active region's padded span
    lean_region: (i64, i64),      // and its span, and its padded span's reference (4f: its records)
    lean_ref: Vec<u8>,
    geno_min_mq: i32,             // rs_lean_geno's MAPQ minimum
    fin_token: i64,               // rs_lean_final's last result (for rs_lean_trim): its token, reads and
    fin_reads: Vec<WRead>,        // the original records they came from (copied: the store moves on)
    fin_orig: Vec<u8>,
    fin_off: Vec<usize>,
    rg_sample: std::collections::HashMap<Vec<u8>, i32>,   // read group -> sample index (rs_set_samples)
    geno: Vec<(i32, WRead)>,      // stage 4c: the last rs_lean_geno's genotyping reads (sample, read)
    geno_filt: Vec<(i32, WRead)>, // and the reads filterNonPassingReads removed (class 1; 4e: annotation evidence)
    geno_out: Vec<i32>,
    reach_at: [i64; 2],           // unit cut bookkeeping: padStart of the unit and of the next (0: none)
    times: [f64; 6],              // SCANTK_RS_TIMES: seconds in pull, regions (activity), reference model, read handoff; of the reference model: finalize, ref_confidence
    reach: [i64; 2],              // max end of raw reads starting before reach_at[0]; of those also reaching reach_at[1]
    store: Store,         // records kept by some branch's filters in this query (BAM-encoded)
    store_off: Seq<usize>,  // per query index: absolute offset in store (usize::MAX: not stored)
    rank: Seq<u32>,         // per query index: reads of the query before it at the same start (its place in the file)
    rank_at: (i32, i64, u32),
    /// the current query's first position (0-based): a read starting there or later has its true rank
    pub(crate) query_from: i64,
    n: u32,                 // records handed out in this query
    lean: bool,             // lean mode seen in this query (store compaction on)
    low_branch: Option<usize>,   // lean mode: the lower-MAPQ branch (read through the makers' low windows)
    compacted: usize,       // store bytes dropped (SCANTK_RS_TIMES)
    peak_held: usize,       // most store bytes held at once
    contig_name: String,    // the current shard's contig
    dbsnp: Option<std::cell::RefCell<crate::dbsnp::Dbsnp>>,   // 4e: --dbsnp (rs_set_dbsnp)
    contig_tid: i32,
    flow: Option<FlowConsts>,               // 4g (ii): rs_set_flow
    forced: Option<crate::dbsnp::Forced>,   // its --alleles VCF
    flow_ref: Option<crate::regions::RefCache>,           // the current contig's reference for the flow
    /// combine stage 4: haplotypes to genotype against instead of assembling (ScantkHaplotypeReuse.replay)
    replay: Option<Vec<crate::asm::Hap>>,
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
        self.rank.clear();
        self.rank_at = (-2, -2, 0);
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
            let at = (r.tid(), r.pos() as i64);
            if (at.0, at.1) == (self.rank_at.0, self.rank_at.1) { self.rank_at.2 += 1; } else { self.rank_at = (at.0, at.1, 0); }
            self.rank.push(self.rank_at.2);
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
            self.rank.drop_before(min_idx);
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
        iread_hi: None, defer_inactive: false, pending_inactive: None, lean_hi: Vec::new(), lean_lo: Vec::new(), lean_bytes: Vec::new(), inactive_text: None, lean_span: (0, 0), lean_region: (0, 0), lean_ref: Vec::new(), geno_min_mq: 0, fin_token: 0, fin_reads: Vec::new(), fin_orig: Vec::new(), fin_off: Vec::new(), rg_sample: std::collections::HashMap::new(), geno: Vec::new(), geno_filt: Vec::new(), geno_out: Vec::new(), reach_at: [0, 0], reach: [0, 0], times: [0.0; 6],
        store: Store::new(), store_off: Seq::new(), rank: Seq::new(), rank_at: (-2, -2, 0), query_from: 0, n: 0, lean: false, low_branch: None, compacted: 0, peak_held: 0, contig_name: String::new(), dbsnp: None, contig_tid: -1, flow: None, forced: None, flow_ref: None, replay: None, error: None }))
}

/// Branches k = 0..n: MAPQ in [min[k], max[k]); target 0: no downsampling.
#[no_mangle]
pub extern "C" fn rs_configure(s: *mut Source, n: c_int, min: *const c_int, max: *const c_int, target: c_int) {
    let s = unsafe { &mut *s };
    let (min, max) = unsafe { (std::slice::from_raw_parts(min, n as usize), std::slice::from_raw_parts(max, n as usize)) };
    crate::rec::record("configure", &[&crate::rec::i32s(min), &crate::rec::i32s(max), &crate::rec::i32s(&[target])]);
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
    crate::rec::record("consts", &[&crate::rec::f64s(d), &crate::rec::i32s(&[nj]), &crate::rec::i32s(b)]);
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
/// threshold, indel size, read length threshold, correct overlaps (0/1), one count per pair (0/1), AD_MMQ key n (-1 none);
/// t = Nucleotide.intersect, 65536.
/// 4e: the --dbsnp VCF (bgzipped, tabix index) for rsIDs on variant records. 0, or -1 (see rs_error).
#[no_mangle]
pub extern "C" fn rs_set_dbsnp(s: *mut Source, path: *const c_char) -> c_int {
    let s = unsafe { &mut *s };
    let p = unsafe { std::ffi::CStr::from_ptr(path) }.to_string_lossy().into_owned();
    match crate::dbsnp::Dbsnp::open(&p) {
        Ok(d) => { s.dbsnp = Some(std::cell::RefCell::new(d)); 0 }
        Err(e) => { s.error.get_or_insert(e); -1 }
    }
}

#[no_mangle]
pub extern "C" fn rs_set_rc_consts(s: *mut Source, d: *const f64, nd: c_int, b: *const c_int, t: *const u8) {
    let s = unsafe { &mut *s };
    let d = unsafe { std::slice::from_raw_parts(d, nd as usize) };
    let b = unsafe { std::slice::from_raw_parts(b, 10) };
    let t = unsafe { std::slice::from_raw_parts(t, 65536) };
    crate::rec::record("rc_consts", &[&crate::rec::f64s(d), &crate::rec::i32s(b), t]);
    s.rc = Some(RcConsts::from_parts(d, b, t));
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
    crate::rec::record("region_args", &[&crate::rec::i32s(b), &crate::rec::f64s(&[threshold]), &crate::rec::f64s(&kernel)]);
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
    if std::env::var_os("SCANTK_CONSTS_DUMP").is_some() {
        let iv: Vec<i64> = ivs.iter().flat_map(|&(a, b)| [a, b]).collect();
        let fv: Vec<i64> = f.iter().flat_map(|&(a, b)| [a, b]).collect();
        let b8 = |v: &[i64]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
        crate::rec::record("shard", &[name.as_bytes(), &b8(&iv), &b8(&fv)]);
    }
    f.sort();
    let mut merged: Vec<(i64, i64)> = Vec::new();
    for (a, b) in f {
        match merged.last_mut() {
            Some(m) if a <= m.1 + 1 => { if b > m.1 { m.1 = b; } }
            _ => merged.push((a, b)),
        }
    }
    let clen = s.contig_len[tid as usize];
    s.contig_name = name.clone();
    s.contig_tid = tid;
    s.flow_ref = Some(crate::regions::RefCache::new(&name));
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
        s.inactive_text = None;
        s.pending_inactive = None;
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
        if let Some(ih) = s.iread_hi.as_mut() { ih.clear(); ih.extend_from_slice(&hi); }
        if r.active {
            s.lean_hi = hi;
            s.lean_lo = lo.unwrap_or_default();
            s.lean_span = (r.ps, r.pe);
            s.lean_region = (r.s, r.e);
            let m = s.makers[k as usize].as_mut().unwrap();
            s.lean_ref = m.ref_cache.get(s.fai, r.ps, r.pe)?.to_vec();
            s.times[1] += t1.elapsed().as_secs_f64();
            return Ok(());
        }
        if s.defer_inactive {
            // drive_unit computes an inactive region's records only if it emits the region (inactive_region)
            s.pending_inactive = Some((r, hi, lo));
            s.times[2] += t1.elapsed().as_secs_f64();
            return Ok(());
        }
        inactive_region(s, k as usize, &r, &hi, lo.as_ref())?;
        s.times[2] += t1.elapsed().as_secs_f64();
        Ok(())
    };
    if let Err(e) = run(s) { s.error.get_or_insert(e); return -2; }
    unsafe { *out = s.region_out.as_ptr(); }
    s.region_out.len() as c_int
}

/// An inactive region's reference-confidence records (region_out's per-position values) and, with the
/// flow settings, its VCF lines (inactive_text).
fn inactive_region(s: &mut Source, k: usize, r: &Region, hi: &[u32], lo: Option<&Vec<u32>>) -> Result<(), String> {
    let (Some(c), Some(kc)) = (&s.consts, &s.rc) else { return Err("no reference-model constants".into()) };
    let m = s.makers[k].as_mut().unwrap();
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
    if let Some(lo) = lo {
        let t0 = std::time::Instant::now();
        let mut lr = finalize(load(lo), r.ps, r.pe, kc, Some(kc.low_scoring_min))?;
        let t1 = std::time::Instant::now();
        if kc.pairs {
            // ScantkLowMq.addRefPairs: the region's reads through its filter, once per pair with the
            // lower-MAPQ reads
            let hp = finalize(load(&hi), r.ps, r.pe, kc, Some(kc.low_scoring_min))?;
            let pr = crate::refconf::pair_ref(&hp, Some(&lr), r.s, r.e, r.ps, &refb, c, kc);
            lrecs = recs.iter_mut().zip(&pr).map(|(x, p)| {
                let l = crate::refconf::apply_pairs(x, p);
                RefRec { ad: l, ..Default::default() }
            }).collect();
        } else {
            ref_confidence(&mut lr, r.s, r.e, r.ps, &refb, c, kc, false, &mut lrecs)?;
        }
        tl = [(t1 - t0).as_secs_f64(), t1.elapsed().as_secs_f64()];
    }
    s.times[4] += (tb - ta).as_secs_f64() + tl[0];
    s.times[5] += (tc - tb).as_secs_f64() + tl[1];
    for (i, x) in recs.iter().enumerate() {
        let (la, lb) = lrecs.get(i).map(|l| (l.ad[0], l.ad[1])).unwrap_or((0, 0));
        s.region_out.extend_from_slice(&[x.ad[0], x.ad[1], x.dp, x.gq, x.pl[0], x.pl[1], x.pl[2], la, lb,
            refb[(r.s - r.ps) as usize + i] as i32]);
    }
    if s.flow.is_some() {
        // 4g: the region's lines as leanRecords and the writer build them
        let mm = if lo.is_some() { Some(kc.low_mmq) } else { None };
        let mut t = String::with_capacity(recs.len() * 64);
        for (i, x) in recs.iter().enumerate() {
            let (la, lb) = lrecs.get(i).map(|l| (l.ad[0], l.ad[1])).unwrap_or((0, 0));
            crate::vcf::ref_line_into(&mut t, &s.contig_name, r.s + i as i64, refb[(r.s - r.ps) as usize + i], x.ad, x.dp, x.gq, x.pl,
                mm.map(|n| (n, [x.ad[0] + la, x.ad[1] + lb], x.dp + la + lb)));
            t.push('\n');
        }
        s.inactive_text = Some(t);
    }
    Ok(())
}

/// drive_unit: the deferred inactive region's records, now that the unit emits it.
fn inactive_pending(s: &mut Source) -> Result<(), String> {
    let Some((r, hi, lo)) = s.pending_inactive.take() else { return Err("no pending inactive region".into()) };
    let t0 = std::time::Instant::now();
    inactive_region(s, 0, &r, &hi, lo.as_ref())?;
    s.times[2] += t0.elapsed().as_secs_f64();
    Ok(())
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
    crate::rec::record("samples", &[ids, &crate::rec::i32s(idx)]);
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
    let n = match lean_geno_run(s, pad_s, pad_e, min_mq) { Ok(n) => n, Err(e) => { s.error.get_or_insert(e); -2 } };
    unsafe { *out = s.geno_out.as_ptr(); }
    s.times[3] += t0.elapsed().as_secs_f64();
    n
}

/// rs_lean_geno's work (the reads in s.geno and s.geno_filt; the record list in s.geno_out); -1: a read
/// without a known sample.
fn lean_geno_run(s: &mut Source, pad_s: i64, pad_e: i64, min_mq: c_int) -> Result<c_int, String> {
        let tr = crate::refconf::trim_reads(&s.fin_reads, pad_s, pad_e)?;
        s.geno.clear();
        s.geno_filt.clear();
        s.geno_min_mq = min_mq;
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
            // class 0: read stubs, dropped; class 1: filterNonPassingReads' reads (4e: annotation evidence)
            if class == 2 { s.geno.push((sample, w)); } else if class == 1 { s.geno_filt.push((sample, w)); }
        }
        Ok(s.geno_out.len() as c_int)
}

/// Stage 4d (vi): the genotyping engine run on Rust's own data for the reads rs_lean_geno kept (token):
/// ints = [log10 mismapping rate (hi, lo), symmetric, expected error rate (hi, lo), dynamic disqualification,
/// SW match, mismatch, open, extend, lower-MAPQ scoring minimum (-1: no ScantkLowMq), the genotyping
/// region's padded start and end (4f: the lower-MAPQ reads' trim)], then rs_gls's ints with no reads per
/// sample (and its call section);
/// bytes as rs_gls's without likelihoods. Output: geno::gls_impl's region output ([-3]: not possible in
/// Rust: another token, BI/BD tags, or GATK's realignment path). Returns 0, or -2 on error.
#[no_mangle]
pub extern "C" fn rs_lean_region(s: *mut Source, token: i64, ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int,
                                 out: *mut *const i32, len: *mut usize) -> c_int {
    let s = unsafe { &mut *s };
    let t0 = std::time::Instant::now();
    let ints = if nints <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ints, nints as usize) } };
    let bytes = if nbytes <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(bytes, nbytes as usize) } };
    let rc = match lean_region_run(s, token, ints, bytes) { Ok(()) => 0, Err(e) => { s.error.get_or_insert(e); -2 } };
    unsafe { *out = s.geno_out.as_ptr(); *len = s.geno_out.len(); }
    s.times[3] += t0.elapsed().as_secs_f64();
    rc
}

/// 4g (ii): the region's lower-MAPQ reads finalized with ScantkLowMq's filter (reference records; None
/// without the lower-MAPQ branch).
fn low_all(s: &Source, low_min: i32) -> Result<Option<Vec<WRead>>, String> {
    let Some(kc) = &s.rc else { return Err("no reference-model constants".into()) };
    if low_min < 0 { return Ok(None); }
    let reads: Vec<WRead> = s.lean_lo.iter()
        .map(|&i| WRead::from_rec(&Rec::at(&s.store[s.store_off[i as usize] as usize..]).0)).collect();
    Ok(Some(finalize(reads, s.lean_span.0, s.lean_span.1, kc, Some(kc.low_scoring_min))?))
}

/// rs_lean_region's work: output in s.geno_out.
fn lean_region_run(s: &mut Source, token: i64, ints: &[i32], bytes: &[u8]) -> Result<(), String> {
        s.geno_out.clear();
        let bi = s.geno.iter().any(|(_, w)| { let (r, _) = Rec::at(&s.fin_orig[s.fin_off[w.src as usize]..]); r.aux(b"BI").is_some() || r.aux(b"BD").is_some() });
        if token != s.fin_token || ints.len() < 14 || ints[5] != 0 || bi { s.geno_out.push(-3); return Ok(()); }
        // 4f: ScantkLowMq.State.score's reads: the region's lower-MAPQ reads finalized, trimmed to the
        // genotyping region, without stubs, through its filterNonPassingReads (its own MAPQ minimum)
        let low_min = ints[10];
        let low: Option<Vec<(i32, WRead)>> = if low_min < 0 { None } else {
            let Some(kc) = &s.rc else { return Err("no reference-model constants".into()) };
            let mut orig: Vec<&[u8]> = Vec::with_capacity(s.lean_lo.len());
            let reads: Vec<WRead> = s.lean_lo.iter().enumerate().map(|(j, &i)| {
                let (r, _) = Rec::at(&s.store[s.store_off[i as usize] as usize..]);
                orig.push(r.b);
                let mut w = WRead::from_rec(&r);
                w.src = j as u32;
                w
            }).collect();
            let fin = finalize(reads, s.lean_span.0, s.lean_span.1, kc, None)?;
            // AssemblyRegion.trim: the padded span intersected with the region's own
            let tr = crate::refconf::trim_reads(&fin, (ints[11] as i64).max(s.lean_span.0), (ints[12] as i64).min(s.lean_span.1))?;
            let mut v = Vec::with_capacity(tr.len());
            for (i, c) in tr {
                let w = c.unwrap_or_else(|| fin[i].clone());
                if w.unclipped_len() < 10 || (w.mapq as i32) < low_min || !w.mate_same_contig_or_unmapped() { continue; }
                let (r, _) = Rec::at(orig[w.src as usize]);
                if r.aux(b"BI").is_some() || r.aux(b"BD").is_some() { s.geno_out.push(-3); return Ok(()); }
                let sample = match r.aux(b"RG") { Some((b'Z', id)) => s.rg_sample.get(id).copied(), _ => None };
                let Some(sample) = sample else { s.geno_out.push(-3); return Ok(()) };
                v.push((sample, w));
            }
            Some(v)
        };
        let d = |i: usize| f64::from_bits(((ints[i] as u32 as u64) << 32) | ints[i + 1] as u32 as u64);
        let rp = crate::geno::RegionParams { mismap: d(0), symmetric: ints[2] != 0, err_rate: d(3),
            sw: crate::asm::sw::SwParams { w_match: ints[6], w_mismatch: ints[7], w_open: ints[8], w_extend: ints[9] } };
        // 4f (ii): the lower-MAPQ reads for reference records outside the genotyping window (finalized with
        // ScantkLowMq's filter, as the inactive path)
        let (Some(c), Some(kc)) = (&s.consts, &s.rc) else { return Err("no reference-model constants".into()) };
        let low_all = low_all(s, low_min)?;
        let padding = s.rargs.as_ref().map(|a| a.padding).unwrap_or(0);
        let gpad = ((ints[11] as i64).max(s.lean_span.0), (ints[12] as i64).min(s.lean_span.1));
        let recs = crate::geno::RecCtx { contig: &s.contig_name, c, kc, span: s.lean_region, pad: s.lean_span, refb: &s.lean_ref, fin: &s.fin_reads,
            min_mq: s.geno_min_mq, padding, contig_len: 0, gpad, low_all: low_all.as_deref() };
        let mut o = Vec::new();
        let r = crate::geno::gls_impl(&ints[13..], bytes, &mut o,
            Some(crate::geno::RegionReads { geno: &s.geno, filt: &s.geno_filt, low: low.as_deref(), p: &rp, recs: Some(recs),
                db: s.dbsnp.as_ref().map(|d| (d, s.contig_name.as_str())) }));
        s.geno_out = o;
        r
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
    if std::env::var_os("SCANTK_CONSTS_DUMP").is_some() {
        let q: Vec<String> = (0..n as usize).map(|i| unsafe { std::ffi::CStr::from_ptr(*regs.add(i)) }.to_string_lossy().into_owned()).collect();
        crate::rec::record("query", &[q.join(",").as_bytes()]);
    }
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
    if std::env::var_os("SCANTK_RS_TIMES").is_some() { eprintln!("{}\n{}", crate::asm::times_string(), crate::lik::stats_string()); }
    if std::env::var_os("SCANTK_RS_TIMES").is_some() {
        eprintln!("SCANTK_RS_TIMES pull {:.2} regions {:.2} refconf {:.2} (finalize {:.2} model {:.2}) handoff {:.2} store_capacity {} peak_held {} compacted {} offs_bytes {}",
                  s.times[0], s.times[1], s.times[2], s.times[4], s.times[5], s.times[3], s.store.capacity(), s.peak_held, s.compacted, s.store_off.bytes());
    }
    unsafe { sk_reads_close(s.c) };
    if !s.fai.is_null() { unsafe { sk_fai_destroy(s.fai) }; }
}

// ---- 4g (ii): an active region's whole flow in Rust (callRegion after finalizeRegion) ----

/// The engine settings the flow needs (rs_set_flow; doubles as two ints, high then low).
pub struct FlowConsts {
    head: [i32; 10],    // rs_lean_region's header: mismapping rate, symmetric, error rate, dynamic, read SW x4
    low_min: i32,       // ScantkLowMq scoring minimum (-1: none)
    trim: crate::geno::TrimArgs,
    hap_sw: crate::asm::sw::SwParams,
    max_mnp: i64,
    margin: i32,
    non_ref: bool,
    call: [i32; 13],    // annotateAllSitesWithPLs, EMIT_ALL_ACTIVE, EMIT_ALL_CONFIDENT, refConf, maxAltAlleles,
                        // snpHet, indelHet, hetSD, standardConfidence (2 ints each)
    min_mq: i32,
    force_filtered: bool,
    ns: i32,
    pairs: bool,
}

/// ints: [head x10, lowMin, snpPad, indelPad, strPad, hapSW x4, maxMnp, margin, nonRef, call x13, minMq,
/// forceCallFiltered, nsamples, pairs] (38); alleles: the --alleles VCF ("" none). 0, or -1 (rs_error).
#[no_mangle]
pub extern "C" fn rs_set_flow(s: *mut Source, ints: *const i32, n: c_int, alleles: *const c_char) -> c_int {
    let s = unsafe { &mut *s };
    let v = unsafe { std::slice::from_raw_parts(ints, n as usize) };
    if v.len() != 38 { s.error.get_or_insert("rs_set_flow: 38 ints".into()); return -1; }
    crate::rec::record("flow", &[&crate::rec::i32s(v)]);
    let mut head = [0; 10];
    head.copy_from_slice(&v[0..10]);
    let mut call = [0; 13];
    call.copy_from_slice(&v[21..34]);
    s.flow = Some(FlowConsts {
        head, low_min: v[10],
        trim: crate::geno::TrimArgs { snp_pad: v[11] as i64, indel_pad: v[12] as i64, str_pad: v[13] as i64 },
        hap_sw: crate::asm::sw::SwParams { w_match: v[14], w_mismatch: v[15], w_open: v[16], w_extend: v[17] },
        max_mnp: v[18] as i64, margin: v[19], non_ref: v[20] != 0, call, min_mq: v[34], force_filtered: v[35] != 0,
        ns: v[36], pairs: v[37] != 0,
    });
    let p = unsafe { std::ffi::CStr::from_ptr(alleles) }.to_string_lossy().into_owned();
    if !p.is_empty() {
        match crate::dbsnp::Forced::open(&p) {
            Ok(f) => s.forced = Some(f),
            Err(e) => { s.error.get_or_insert(e); return -1; }
        }
    }
    0
}

/// The last active region (rs_lean_final's token) through callRegion in Rust: assembly, trimming, reads for
/// genotyping, genotyping, annotations and records; its VCF text in s.lean_bytes. 0 (text), 1 (not
/// possible in Rust: Java's path), or -2 (error, see rs_error). The upstream-deletion state is left as it was.
#[no_mangle]
pub extern "C" fn rs_flow(s: *mut Source, token: i64, out: *mut *const u8, len: *mut usize) -> c_int {
    let s = unsafe { &mut *s };
    let saved = crate::geno::upstream_save();
    // token -1: the last inactive region's text (rs_lean_next)
    let r = if token == -1 { Ok(Ok(s.inactive_text.take())) }
        else { std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| flow(s, token))) };
    crate::geno::upstream_restore(saved);
    let rc = match r {
        Ok(Ok(Some(t))) => { s.lean_bytes = t.into_bytes(); 0 }
        Ok(Ok(None)) => { s.lean_bytes.clear(); 1 }
        Ok(Err(e)) => { s.error.get_or_insert(e); -2 }
        Err(_) => { s.error.get_or_insert("rs_flow: panic".into()); -2 }
    };
    unsafe { *out = s.lean_bytes.as_ptr(); *len = s.lean_bytes.len(); }
    rc
}


fn flow(s: &mut Source, token: i64) -> Result<Option<String>, String> {
    use crate::geno::{event_map, variation_events, trim_spans, trim_to, add_given, Hap};
    let skip = |why: i32| -> Result<Option<String>, String> {
        if std::env::var_os("SCANTK_FLOW_DEBUG").is_some() { eprintln!("FLOWDBG skip {}", why); }
        Ok(None)
    };
    if token != s.fin_token || s.flow.is_none() || s.consts.is_none() || s.rc.is_none() { return skip(1); }
    let Some(ap) = crate::asm::params() else { return skip(2) };
    let (ps, pe) = s.lean_span;
    let (rs, re) = s.lean_region;
    let clen = s.contig_len[s.contig_tid as usize];
    let contig = s.contig_name.clone();
    let (low_min, force_filtered, max_mnp) = { let f = s.flow.as_ref().unwrap(); (f.low_min, f.force_filtered, f.max_mnp) };
    // the given alleles (FeatureContext over the padded span; events starting in the span)
    let given = match s.forced.as_mut() { Some(f) => f.events(&contig, ps, pe, rs, force_filtered)?, None => Vec::new() };
    let low_all = low_all(s, low_min)?;
    let padding = s.rargs.as_ref().map(|a| a.padding).unwrap_or(0);
    // referenceModelForNoVariation (with ScantkLowMq's and ScantkPairs' additions)
    let no_var = |s: &Source| -> Result<Option<String>, String> {
        let (c, kc) = (s.consts.as_ref().unwrap(), s.rc.as_ref().unwrap());
        let x = crate::geno::RecCtx { contig: &s.contig_name, c, kc, span: s.lean_region, pad: s.lean_span, refb: &s.lean_ref,
            fin: &s.fin_reads, min_mq: s.flow.as_ref().unwrap().min_mq, padding, contig_len: clen, gpad: (0, 0),
            low_all: low_all.as_deref() };
        Ok(Some(crate::geno::no_variation_lines(&x)?))
    };
    if given.is_empty() && s.lean_hi.is_empty() { return no_var(s); }
    // assembleReads: the reference with 500 bases of padding, the reference haplotype over the padded span
    let (f0, f1) = ((ps - 500).max(1), (pe + 500).min(clen));
    let full = s.flow_ref.as_mut().ok_or("flow: no reference")?.get(s.fai, f0, f1)?.to_vec();
    let refhap = full[(ps - f0) as usize..=(pe - f0) as usize].to_vec();
    if refhap != s.lean_ref { return Err(format!("flow: reference mismatch at {}:{}", contig, ps)); }
    // runLocalAssembly: the finalized reads with soft clips hard-clipped, samples in order of appearance
    let mut ids: Vec<Vec<u8>> = Vec::new();
    let mut clipped: Vec<(usize, usize, u32)> = Vec::with_capacity(s.fin_reads.len());
    for w in &s.fin_reads {
        let (r, _) = Rec::at(&s.fin_orig[s.fin_off[w.src as usize]..]);
        let rg = match r.aux(b"RG") { Some((b'Z', id)) => id.to_vec(), _ => Vec::new() };
        let smp = match s.rg_sample.get(&rg) { Some(&k) => format!("#{}", k).into_bytes(), None => rg };
        let id = match ids.iter().position(|x| *x == smp) { Some(i) => i, None => { ids.push(smp); ids.len() - 1 } };
        let lead: u32 = w.cigar.iter().take_while(|c| c.0 == b'S' || c.0 == b'H').filter(|c| c.0 == b'S').map(|c| c.1).sum();
        let trail: u32 = w.cigar.iter().rev().take_while(|c| c.0 == b'S' || c.0 == b'H').filter(|c| c.0 == b'S').map(|c| c.1).sum();
        let n = w.bases.len();
        let (a, b) = ((lead as usize).min(n), n.saturating_sub(trail as usize).max((lead as usize).min(n)));
        clipped.push((a, b, id as u32));
    }
    let reads: Vec<crate::asm::Read> = s.fin_reads.iter().zip(&clipped)
        .map(|(w, &(a, b, id))| crate::asm::Read { bases: &w.bases[a..b], quals: &w.quals[a..b], sample: id }).collect();
    let st = ps - f0;
    let ref_h = Hap { bases: refhap.clone(), cig: vec![(b'M', refhap.len() as u32)], st, is_ref: true, loc: (ps, pe), score: f64::NAN };
    let dbg = std::env::var_os("SCANTK_FLOW_DEBUG").is_some();
    let haps: Vec<Hap> = if let Some(rp) = &s.replay {
        // the reference, then the recorded haplotypes (ReadThreadingAssembler's replay)
        let mut v = vec![ref_h];
        v.extend(rp.iter().map(|h| Hap { bases: h.bases.clone(), cig: h.cigar.clone(), st, is_ref: false, loc: (ps, pe), score: h.score }));
        v
    } else {
    let mut tr = crate::asm::Trace::default();
    let ah = crate::asm::assemble(&reads, &refhap, ap, &mut tr)?;
    if dbg { eprintln!("FLOWDBG {}:{}-{} reads={} haps={} given={}\nASMDBG flow {}", contig, rs, re, reads.len(), ah.len(), given.len(), crate::asm::digest(&reads, &refhap)); }
    if ah.len() == 1 { vec![ref_h] } else {
        ah.into_iter().map(|h| if h.is_ref { Hap { bases: refhap.clone(), cig: vec![(b'M', refhap.len() as u32)], st, is_ref: true, loc: (ps, pe), score: f64::NAN } }
            else { Hap { bases: h.bases, cig: h.cigar, st, is_ref: false, loc: (ps, pe), score: h.score } }).collect()
    }
    };
    // trimming (AssemblyRegionTrimmer over the padded span's reference context)
    let mut maps = Vec::with_capacity(haps.len());
    for h in &haps {
        match event_map(&h.bases, &h.cig, h.st, &full, f0, max_mnp) { Ok(m) => maps.push(m), Err(_) => return skip(3) }
    }
    let ev = variation_events(&maps, &given);
    let tp = &s.flow.as_ref().unwrap().trim;
    let Ok(tr) = trim_spans(&ev, (rs, re), (ps, pe), &refhap, ps, tp) else { return skip(4) };
    let Some((v, pv)) = tr else { if dbg { eprintln!("FLOWDBG  exit trim ev={}", ev.len()); } return no_var(s) };
    let Ok(mut t) = trim_to(&haps, pv) else { return skip(5) };
    let hsw = s.flow.as_ref().unwrap().hap_sw;
    if add_given(&mut t, &given, &full, f0, max_mnp, &hsw).is_err() { return skip(6); }
    // trimTo sets variationPresent from the untrimmed haplotypes; addGivenAlleles (given alleles only) ends
    // with regenerateVariationEvents, which resets it from the haplotypes after the additions
    let variation = if given.is_empty() { haps.iter().any(|h| !h.is_ref) } else { t.iter().any(|h| !h.is_ref) };
    // reads for genotyping (the trimmed region's padded span)
    let min_mq = s.flow.as_ref().unwrap().min_mq;
    if lean_geno_run(s, pv.0, pv.1, min_mq)? < 0 { return skip(7); }
    if dbg { eprintln!("FLOWDBG  trimmed={} variation={} geno={}", t.len(), variation, s.geno.len()); }
    if !(variation && t.len() > 1) { return no_var(s); }
    if s.geno.is_empty() { return no_var(s); }
    // the genotyping engine (rs_lean_region's input as glsBegin and regionHeader build it)
    let f = s.flow.as_ref().unwrap();
    let mut ints: Vec<i32> = f.head.to_vec();
    ints.extend_from_slice(&[f.low_min, pv.0 as i32, pv.1 as i32]);
    ints.extend_from_slice(&[t.len() as i32, f0 as i32, f.max_mnp as i32, full.len() as i32, v.0 as i32, v.1 as i32,
        f.margin, clen as i32, f.non_ref as i32, f.ns]);
    let mut bytes: Vec<u8> = full.clone();
    for h in &t {
        ints.extend_from_slice(&[h.bases.len() as i32, h.st as i32, h.cig.len() as i32]);
        for &(op, l) in &h.cig {
            let code = b"MIDNSHP=X".iter().position(|&o| o == op).ok_or("flow: cigar op")? as u32;
            ints.push(((l << 4) | code) as i32);
        }
        bytes.extend_from_slice(&h.bases);
    }
    for _ in 0..f.ns { ints.push(0); }
    ints.push(s.contig_tid);
    ints.extend_from_slice(&f.call);
    ints.push(given.len() as i32);
    for e in &given {
        ints.push(e.refb.len() as i32);
        ints.push(e.alt.len() as i32);
        bytes.extend_from_slice(&e.refb);
        bytes.extend_from_slice(&e.alt);
    }
    for h in &t { ints.push(h.is_ref as i32); }
    ints.push(f.pairs as i32);
    let _ = crate::geno::take_last_lines();
    lean_region_run(s, token, &ints, &bytes)?;
    if s.geno_out.first().map_or(true, |&x| x < 0) { return skip(8); }
    Ok(crate::geno::take_last_lines())
}

// ---- combine stage 4: one cell's region through callRegion ----

/// ScantkCombine.scoreShared's callLow on one cell's engine: the region (span and padded span), its reads
/// (BAM records in the cell cursor's order), its lower-MAPQ reads, and the pooled haplotypes to replay
/// (None: assemble as usual). The records' VCF text (one line per record). The caller keeps the cell's
/// upstream-deletion state (geno::upstream_save/restore) across its regions.
pub(crate) fn score_region(s: &mut Source, contig: &str, span: (i64, i64), pad: (i64, i64), hi: &[&[u8]], lo: &[&[u8]],
                           replay: Option<&[crate::asm::Hap]>) -> Result<String, String> {
    if s.contig_name != contig {
        let c = std::ffi::CString::new(contig).map_err(|e| e.to_string())?;
        let tid = unsafe { sk_reads_tid(s.c, c.as_ptr()) };
        if tid < 0 { return Err(format!("{}: not in the reads' header", contig)); }
        s.contig_name = contig.to_string();
        s.contig_tid = tid;
        s.flow_ref = Some(crate::regions::RefCache::new(contig));
    }
    s.store.clear();
    s.store_off.clear();
    s.lean_hi.clear();
    s.lean_lo.clear();
    for (i, r) in hi.iter().chain(lo.iter()).enumerate() {
        s.store_off.push(s.store.len());
        s.store.extend_from_slice(r);
        if i < hi.len() { s.lean_hi.push(i as u32); } else { s.lean_lo.push(i as u32); }
    }
    s.lean_span = pad;
    s.lean_region = span;
    s.lean_ref = s.flow_ref.as_mut().unwrap().get(s.fai, pad.0, pad.1)?.to_vec();
    lean_finalize(s)?;
    s.replay = replay.map(|h| h.to_vec());
    let _ = crate::geno::take_last_lines();
    let r = flow(s, s.fin_token);
    s.replay = None;
    r?.ok_or_else(|| format!("{}:{}-{}: a region the Rust flow does not cover", contig, span.0, span.1))
}

/// combine: the --alleles records held in memory (the union), instead of a file.
pub(crate) fn set_forced(s: &mut Source, f: crate::dbsnp::Forced) { s.forced = Some(f); }

// ---- 4g (iii): the Rust-only hc's traversal ----

/// rs_lean_final's work without the BAM encoding: the last active region's finalized reads, a new token.
fn lean_finalize(s: &mut Source) -> Result<(), String> {
    let Some(kc) = &s.rc else { return Err("no reference-model constants".into()) };
    let reads: Vec<WRead> = s.lean_hi.iter().enumerate().map(|(j, &i)| {
        let mut w = WRead::from_rec(&Rec::at(&s.store[s.store_off[i as usize] as usize..]).0);
        w.src = j as u32;
        w
    }).collect();
    let fin = finalize(reads, s.lean_span.0, s.lean_span.1, kc, None)?;
    s.fin_token += 1;
    s.fin_orig.clear();
    s.fin_off.clear();
    for &i in &s.lean_hi {
        let (r, _) = Rec::at(&s.store[s.store_off[i as usize] as usize..]);
        s.fin_off.push(s.fin_orig.len());
        s.fin_orig.extend_from_slice(r.b);
    }
    s.fin_reads = fin;
    Ok(())
}

/// Counts from drive: regions, active regions, lines.
#[derive(Default, Clone, Copy)]
pub struct DriveStats { pub regions: usize, pub active: usize, pub lines: usize }

/// ScantkHC.UNIT_VERIFY / UNIT_SETTLE.
pub const UNIT_VERIFY: i64 = 2000;
pub const UNIT_SETTLE: i64 = 151;

/// One work unit (ScantkHC.Unit): traversal from `a`; cuts at or after `s`; `ivs` the contig's intervals
/// clipped to [a, end]; `pad_start` the first padded position read.
#[derive(Clone)]
pub struct Unit { pub index: usize, pub a: i64, pub s: i64, pub ivs: Vec<(i64, i64)>, pub pad_start: i64 }

impl Unit {
    pub fn new(index: usize, a: i64, s: i64, contig_ivs: &[(i64, i64)], padding: i64) -> Unit {
        let ivs: Vec<(i64, i64)> = contig_ivs.iter().filter(|i| i.1 >= a).map(|i| (i.0.max(a), i.1)).collect();
        let pad_start = if ivs.is_empty() { a } else { (ivs[0].0 - padding).max(1) };
        Unit { index, a, s, ivs, pad_start }
    }
    /// Unit.cutOk: whether an active start at q may be this unit's start cut, given the reach of early reads.
    fn cut_ok(&self, q: i64, reach: i64) -> bool {
        self.ivs.iter().find(|i| i.0 <= q && q <= i.1).is_some_and(|i| q >= self.s && q >= i.0 + UNIT_SETTLE && q >= reach + UNIT_SETTLE)
    }
}

/// java.util.Random (48-bit LCG), for --unit-random-cuts: the same seed draws the same unit lengths as
/// the JVM hc.
pub struct JavaRandom(u64);
impl JavaRandom {
    const MUL: u64 = 0x5DEECE66D;
    const MASK: u64 = (1 << 48) - 1;
    pub fn new(seed: i64) -> Self { JavaRandom((seed as u64 ^ Self::MUL) & Self::MASK) }
    fn next(&mut self, bits: u32) -> i32 {
        self.0 = (self.0.wrapping_mul(Self::MUL).wrapping_add(0xB)) & Self::MASK;
        (self.0 >> (48 - bits)) as i64 as i32
    }
    /// Random.nextInt(bound), bound > 0.
    pub fn next_int(&mut self, bound: i32) -> i32 {
        if bound & -bound == bound { return ((bound as i64 * self.next(31) as i64) >> 31) as i32; }
        loop {
            let bits = self.next(31);
            let val = bits % bound;
            if bits.wrapping_sub(val).wrapping_add(bound - 1) >= 0 { return val; }
        }
    }
}

/// ScantkHC.makeUnits: the contig's units for `threads` workers (size from the span; 50 kb to 1 Mb), or
/// with `random` (--unit-random-cuts) lengths drawn from 1 to twice the size.
pub fn make_units(contig_ivs: &[(i64, i64)], threads: usize, unit_size: i64, padding: i64, mut random: Option<&mut JavaRandom>) -> Vec<Unit> {
    let lo = contig_ivs[0].0;
    let hi = contig_ivs[contig_ivs.len() - 1].1;
    let size = if unit_size > 0 { unit_size } else { 50_000i64.max(1_000_000i64.min((hi - lo + 1) / (16 * threads as i64))) };
    let mut units = vec![Unit::new(0, lo, lo, contig_ivs, padding)];
    let mut x = lo;
    loop {
        x += match random.as_deref_mut() { Some(r) => 1 + r.next_int((2 * size) as i32) as i64, None => size };
        if x > hi { break; }
        let v = Unit::new(units.len(), lo.max(x - 1000), x, contig_ivs, padding);
        if v.ivs.is_empty() { break; }
        units.push(v);
    }
    units
}

/// One unit's output: its text and the cut bookkeeping for the handover check.
#[derive(Default)]
pub struct UnitOut { pub text: String, pub ireads: crate::ireads::IReads, pub cut_from: i64, pub cut_to: i64, pub head: Vec<[i64; 3]>, pub tail: Vec<[i64; 3]>, pub stats: DriveStats }

/// ScantkHC.checkHandover: this unit starts where the previous one cut, and the regions of the first
/// UNIT_VERIFY bases after the cut are the same in both.
pub fn check_handover(prev: &UnitOut, this: &UnitOut, u: &Unit, contig: &str) -> Result<(), String> {
    let why = if prev.cut_to != this.cut_from {
        Some(format!("previous unit cut at {}, this unit starts at {}", prev.cut_to, this.cut_from))
    } else if prev.cut_to >= 0 {
        let h: Vec<&[i64; 3]> = this.head.iter().filter(|x| x[0] < prev.cut_to + UNIT_VERIFY).collect();
        if h.len() != prev.tail.len() {
            Some(format!("region counts after the cut differ: {} vs {}", prev.tail.len(), h.len()))
        } else {
            h.iter().zip(&prev.tail).find(|(a, b)| **a != *b).map(|(a, b)| format!("region {:?} vs {:?}", b, a))
        }
    } else { None };
    match why {
        Some(w) => Err(format!("unit {} ({}, core from {}): handover check failed: {}", u.index, contig, u.s, w)),
        None => Ok(()),
    }
}

/// The Rust-only hc over one unit of one contig (settings already given to s): queries the reads over the
/// unit's intervals padded by the region padding (as MultiIntervalLocalReadShard), builds the regions
/// (forced: the --alleles records' spans overlapping the unit's intervals, in file order) and keeps the text
/// of the regions between its cuts (ScantkHC.unitGate; no next unit: to the end), or hands it to `emit` as
/// it goes. Only one output branch
/// (plus the lower-MAPQ branch) is supported.
/// `pk` (scantk hcpileup's single pass, else null): the unit's pileup pass (pack_scan.c), given every read of
/// the query as it is read, and which reads it counts (those starting from this unit's core to the next's).
pub(crate) fn drive_unit(s: &mut Source, contig: &str, u: &Unit, next: Option<&Unit>, forced: &[(i64, i64)],
                         mut emit: Option<&mut dyn FnMut(&str)>, pk: *mut c_void) -> Result<UnitOut, String> {
    let c = std::ffi::CString::new(contig).map_err(|e| e.to_string())?;
    let tid = unsafe { sk_reads_tid(s.c, c.as_ptr()) };
    if tid < 0 { return Err(format!("contig {} is not in the reads' header", contig)); }
    let clen = s.contig_len[tid as usize];
    let pad = s.rargs.as_ref().ok_or("no region settings")?.padding;
    let name = if contig.contains(':') { format!("{{{}}}", contig) } else { contig.to_string() };
    let qs: Vec<std::ffi::CString> = u.ivs.iter()
        .map(|&(a, b)| std::ffi::CString::new(format!("{}:{}-{}", name, (a - pad).max(1), (b + pad).min(clen))).unwrap()).collect();
    if let Some(q) = qs.first() { crate::rec::record("query", &[q.as_bytes()]); }
    let mut regs: Vec<*mut c_char> = qs.iter().map(|q| q.as_ptr() as *mut c_char).collect();
    s.reset();
    if unsafe { sk_reads_query_multi(s.c, regs.as_mut_ptr(), regs.len() as u32) } != 0 { return Err(format!("cannot query {}:{}", contig, u.a)); }
    let qstart = u.ivs.first().map_or(u.a, |i| (i.0 - pad).max(1)) - 1;
    let qend = u.ivs.last().map_or(u.a, |i| (i.1 + pad).min(clen));
    s.query_from = qstart;
    if !pk.is_null() {
        if u.ivs.len() != 1 { return Err(format!("{}: the single pass takes one interval per contig", contig)); }
        let lo = if u.index == 0 { qstart } else { u.s - 1 };
        let hi = next.map_or(i64::MAX, |n| n.s - 1);
        unsafe {
            pk_unit_own(pk, tid, clen, lo, hi, qstart, qend, (u.index == 0) as c_int, next.is_none() as c_int);
            sk_reads_set_hook(s.c, Some(pk_unit_read), pk);
        }
    }
    let r = drive_unit_inner(s, contig, u, next, forced, emit.take(), pk, clen, &c);
    if !pk.is_null() {
        // every read the unit counts (starting before the next unit's core) is read, or the query's end for the last
        let until = next.map_or(i64::MAX, |n| n.s - 1);
        let d = if r.is_ok() { unsafe { sk_reads_drain(s.c, until) } } else { 0 };
        unsafe { sk_reads_set_hook(s.c, None, std::ptr::null_mut()); }
        if d != 0 { return Err(format!("{}: reading past unit {}'s traversal failed", contig, u.index)); }
    }
    r
}

#[allow(clippy::too_many_arguments)]
fn drive_unit_inner(s: &mut Source, contig: &str, u: &Unit, next: Option<&Unit>, forced: &[(i64, i64)],
                    mut emit: Option<&mut dyn FnMut(&str)>, pk: *mut c_void, clen: i64, c: &std::ffi::CString) -> Result<UnitOut, String> {
    let _ = clen;
    let ivs: Vec<i64> = u.ivs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let fl: Vec<i64> = forced.iter().filter(|f| u.ivs.iter().any(|i| f.1 >= i.0 && f.0 <= i.1)).flat_map(|&(a, b)| [a, b]).collect();
    if rs_shard(s, c.as_ptr(), ivs.as_ptr(), u.ivs.len() as c_int, fl.as_ptr(), (fl.len() / 2) as c_int) != 0 {
        return Err(format!("cannot start the traversal of {}", contig));
    }
    let low: c_int = match &s.rc { Some(kc) if kc.low_mmq >= 0 => s.branches.len() as c_int - 1, _ => -1 };
    let outputs = s.branches.len() - if low >= 0 { 1 } else { 0 };
    if outputs != 1 { return Err(format!("{} output branches (the Rust-only hc writes one)", outputs)); }
    if s.flow.is_none() { return Err("no flow settings".into()); }
    let mut reach = [0i64; 2];
    rs_reach(s, 1, u.pad_start, next.map_or(0, |n| n.pad_start), reach.as_mut_ptr());
    crate::geno::upstream_restore((-1, Vec::new()));
    // ScantkHC.unitGate decides before the engine runs: regions the unit does not emit get no records
    s.defer_inactive = true;
    let mut o = UnitOut { cut_from: -1, cut_to: -1, ..Default::default() };
    let (mut prev_end, mut prev_active, mut emitting, mut verifying) = (-1i64, false, u.index == 0, false);
    loop {
        let mut p: *const i32 = std::ptr::null();
        if rs_lean_next(s, 0, low, &mut p) < 0 {
            return Err(s.error.take().unwrap_or_else(|| "rs_lean_next failed".into()));
        }
        if s.region_out.first() != Some(&1) { break; }
        let (q, e, active) = (s.region_out[1] as i64, s.region_out[2] as i64, s.region_out[3] == 1);
        rs_reach(s, 0, 0, 0, reach.as_mut_ptr());
        // ScantkHC.unitGate
        let flip = active && !prev_active && prev_end == q - 1;
        prev_end = e;
        prev_active = active;
        let bounds = [q, e, active as i64];
        let add_head = |o: &mut UnitOut| if o.cut_from >= 0 && q < o.cut_from + UNIT_VERIFY { o.head.push(bounds); };
        if verifying {
            if q >= o.cut_to + UNIT_VERIFY { break; }
            o.tail.push(bounds);
            add_head(&mut o);
            continue;
        }
        if !emitting {
            if !flip || !u.cut_ok(q, reach[0]) {
                if !pk.is_null() { unsafe { pk_unit_floor(pk, q) }; }   // no line of this unit before q
                continue;
            }
            emitting = true;
            o.cut_from = q;
        }
        if let Some(n) = next {
            if flip && n.cut_ok(q, reach[1]) {
                emitting = false;
                verifying = true;
                o.cut_to = q;
                o.tail.push(bounds);
                add_head(&mut o);
                continue;
            }
        }
        add_head(&mut o);
        o.stats.regions += 1;
        crate::progress::region(e, active);
        let ir = s.iread_hi.is_some();
        if ir && active { crate::ireads::begin(); }
        let text = if active {
            o.stats.active += 1;
            lean_finalize(s)?;
            let token = s.fin_token;
            flow(s, token)?.ok_or_else(|| format!("{}:{}-{}: an active region the Rust flow does not cover", contig, q, e))?
        } else {
            inactive_pending(s)?;
            s.inactive_text.take().ok_or_else(|| format!("{}:{}-{}: no text for an inactive region", contig, q, e))?
        };
        if ir {
            // ScantkHC.collectIReads: the region's reads as they entered the engine, with the flow's marks
            let marks = if active { crate::ireads::finish() } else { Default::default() };
            let (store, offs, rank, from) = (&s.store, &s.store_off, &s.rank, s.query_from);
            o.ireads.collect(s.iread_hi.as_ref().unwrap().iter().map(|&i| {
                let r = Rec::at(&store[offs[i as usize] as usize..]).0;
                let exact = r.pos() as i64 >= from;
                (r, rank[i as usize], exact)
            }), &marks);
        }
        o.stats.lines += text.bytes().filter(|&b| b == b'\n').count();
        match emit.as_mut() { Some(f) => f(&text), None => o.text.push_str(&text) }
    }
    Ok(o)
}

/// The reads' SAM header text.
pub(crate) fn reads_header(s: &Source) -> String {
    extern "C" { fn sk_reads_header(r: *mut c_void, len: *mut usize) -> *const c_char; }
    let mut n = 0usize;
    let p = unsafe { sk_reads_header(s.c, &mut n) };
    if p.is_null() { return String::new(); }
    String::from_utf8_lossy(unsafe { std::slice::from_raw_parts(p as *const u8, n) }).into_owned()
}

/// The first error recorded on s, if any.
pub(crate) fn s_error(s: &Source) -> Option<String> { s.error.clone() }
