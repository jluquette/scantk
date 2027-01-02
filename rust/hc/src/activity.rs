//! HaplotypeCallerEngine.isActive in Rust (piece C, docs/notes/rust-hc.md): GATK's pileup
//! (LocusIteratorByState: the branch's downsampled reads in their order, deletions included),
//! ReferenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny (before assembly) and
//! AlleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior. GATK's tables and constants
//! come from the JVM (Consts), so only pow/log10 in the posterior are Rust's own.
use crate::bam::{Rec, D, EQ, H, I, M, N, P, S, X};
use crate::store::{Seq, Store};

/// Values from the JVM, computed by GATK itself.
pub struct Consts {
    pub qual_to_prob_log10: Vec<f64>,   // QualityUtils.qualToProbLog10(byte), 0..=255
    pub jacobian: Vec<f64>,             // MathUtils.JacobianLogTable.cache
    pub jacobian_max_tolerance: f64,
    pub jacobian_inv_step: f64,
    pub log10_one_third: f64,           // MathUtils.LOG10_ONE_THIRD
    pub log10_ploidy: f64,              // Math.log10(2)
    pub log10_1: f64,                   // Math.log10(1)
    pub prior: [f64; 3],                // logToLog10(binomialCoefficientLog(2, n) + logGamma(n + snp) + logGamma(2 - n + ref))
    pub min_base_qual: u8,              // --min-base-quality-score
    pub del_qual: u8,                   // ReferenceConfidenceModel's refModelDeletionQuality
    pub alt_weight: f64,                // --active-region-alt-multiplier
    pub hq_softclip_qual: u8,           // HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD (28)
    pub hq_softclip_mean: f64,          // AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD (6.0)
}

impl Consts {
    /// rs_set_consts' input: 256 qual-to-prob values, the Jacobian table (nj), then the scalars; 3 ints.
    pub fn from_parts(d: &[f64], nj: usize, b: &[i32]) -> Consts {
        let mut i = 256 + nj;
        let mut nx = || { let v = d[i]; i += 1; v };
        Consts {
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
        }
    }

    fn qual_to_error_prob_log10(q: u8) -> f64 { (q as f64) * -0.1 }

    pub(crate) fn approx_log10_sum_log10(&self, a: f64, b: f64) -> f64 {
        let (a, b) = if a > b { (b, a) } else { (a, b) };
        if a == f64::NEG_INFINITY { return b; }
        let diff = b - a;
        b + if diff < self.jacobian_max_tolerance { self.jacobian[fast_round(diff * self.jacobian_inv_step) as usize] } else { 0.0 }
    }
}

fn debug_pos() -> i64 {
    use std::sync::OnceLock;
    static P: OnceLock<i64> = OnceLock::new();
    *P.get_or_init(|| std::env::var("SCANTK_RS_DEBUG_POS").ok().and_then(|v| v.parse().ok()).unwrap_or(-1))
}

/// Java's Math.round(double) (floor(a + 1/2), exactly), for finite values in range.
fn java_round(a: f64) -> i64 {
    let f = a.floor();
    (if a - f >= 0.5 { f + 1.0 } else { f }) as i64
}

fn fast_round(d: f64) -> i32 { if d > 0.0 { (d + 0.5) as i32 } else { (d - 0.5) as i32 } }

fn max_index(a: &[f64]) -> usize {
    let mut m = 0;
    for i in 1..a.len() { if a[i] > a[m] { m = i; } }
    m
}

/// MathUtils.log10SumLog10(double[])
fn log10_sum_log10(v: &[f64]) -> f64 {
    let mi = max_index(v);
    let max = v[mi];
    if max == f64::NEG_INFINITY { return max; }
    let mut sum = 1.0;
    for (i, &x) in v.iter().enumerate() {
        if i == mi || x == f64::NEG_INFINITY { continue; }
        sum += 10f64.powf(x - max);
    }
    max + if sum != 1.0 { sum.log10() } else { 0.0 }
}

/// One read in the pileup window: where its alignment is at the current position.
struct Cursor {
    off: usize,          // the record in the store
    cig: Vec<(u8, u32)>,
    ci: usize,           // current CIGAR element
    ref_at: i64,         // 1-based reference position of the current element's first base
    read_at: usize,      // read offset of the current element's first base (for read-consuming ops)
    end: i64,            // 1-based last aligned reference position
    hq_clips: i32,       // AlignmentUtils.countHighQualitySoftClips, computed when first needed (-1)
    adaptor: Option<(bool, i64)>,   // (reverse strand, ReadUtils.getAdaptorBoundary) when the read has one that counts
    sample: u32,         // combine's joint isActive: the read's sample (0 otherwise)
}

/// What LocusIteratorByState needs of ReadUtils.isBaseInsideAdaptor: None if no base is ever inside.
fn adaptor(r: &Rec, end: i64) -> Option<(bool, i64)> {
    const PAIRED: u16 = 0x1;
    const MUNMAP: u16 = 0x8;
    const REVERSE: u16 = 0x10;
    const MREVERSE: u16 = 0x20;
    let f = r.flag();
    let frag = r.isize();
    // hasWellDefinedFragmentSize
    if frag == 0 || f & PAIRED == 0 { return None; }
    // (the read is mapped: the filters ran); mateIsUnmapped
    if f & MUNMAP != 0 || r.mtid() < 0 || r.mstart() == 0 { return None; }
    let rev = f & REVERSE != 0;
    if rev == (f & MREVERSE != 0) { return None; }
    let well = if rev { end > r.mstart() } else { r.start() <= r.mstart() + frag as i64 };
    if !well { return None; }
    // isBaseInsideAdaptor: no boundary, or fragment length > DEFAULT_ADAPTOR_SIZE (100, signed)
    if frag > 100 { return None; }
    let boundary = if rev { r.mstart() - 1 } else { r.start() + (frag as i64).abs() };
    Some((rev, boundary))
}

fn consumes_ref(op: u8) -> bool { matches!(op, M | D | N | EQ | X) }
fn consumes_read(op: u8) -> bool { matches!(op, M | I | S | EQ | X) }
fn on_genome(op: u8) -> bool { matches!(op, M | EQ | X | D) }

impl Cursor {
    fn new(off: usize, r: &Rec) -> Cursor {
        let cig: Vec<(u8, u32)> = r.cigar().collect();
        let start = r.start();
        let rl: i64 = cig.iter().filter(|e| consumes_ref(e.0)).map(|e| e.1 as i64).sum();
        let end = start + rl - 1;
        let mut c = Cursor { off, cig, ci: 0, ref_at: start, read_at: 0, end, hq_clips: -1, adaptor: adaptor(r, end), sample: 0 };
        c.skip_non_ref();
        c
    }

    /// Moves past elements that do not consume the reference (S, I, H, P) at the current place.
    fn skip_non_ref(&mut self) {
        while self.ci < self.cig.len() && !consumes_ref(self.cig[self.ci].0) {
            let (op, l) = self.cig[self.ci];
            if consumes_read(op) { self.read_at += l as usize; }
            self.ci += 1;
        }
    }

    /// Advances to reference position p (p >= the current element's start).
    fn seek(&mut self, p: i64) {
        while self.ci < self.cig.len() {
            let (op, l) = self.cig[self.ci];
            if p < self.ref_at + l as i64 { return; }
            self.ref_at += l as i64;
            if consumes_read(op) { self.read_at += l as usize; }
            self.ci += 1;
            self.skip_non_ref();
        }
    }
}

pub struct ActivityState {
    pub prob: f64,
    pub hq_soft_clips: bool,   // ActivityProfileState.Type.HIGH_QUALITY_SOFT_CLIPS
    pub mean_clips: f64,       // the result value (average HQ soft clips)
}

/// combine's joint isActive (every sample's reads in one stream): each read's sample, and what GATK's
/// isActive needs of the samples.
pub struct MultiSample {
    pub sample: crate::store::Seq<u32>,   // per read index (the kept list's values)
    pub hash: Vec<i32>,                // per sample (samples numbered in name order): Java's String.hashCode of the name
    pub call: crate::geno::CallArgs,   // the active-region genotyping engine's settings (confidence 4)
}

/// The order of a Java HashMap<String, _>'s entries: by bucket of the final table (16, doubled while more than 3/4
/// full), then in insertion order (here: `present`'s order).
pub fn java_hashmap_order(present: &[usize], hash: &[i32]) -> Vec<usize> {
    let mut cap = 16usize;
    while present.len() > cap / 4 * 3 { cap *= 2; }
    let bucket = |h: i32| ((h ^ ((h as u32) >> 16) as i32) as u32 as usize) & (cap - 1);
    let mut v = present.to_vec();
    v.sort_by_key(|&s| bucket(hash[s]));
    v
}

/// The pileup window of one branch, moved forward position by position.
pub struct Pileup {
    window: Vec<Cursor>,
    next: usize,   // next entry of the branch's kept list to enter the window
}

impl Pileup {
    pub fn new() -> Pileup { Pileup { window: Vec::new(), next: 0 } }

    /// Store compaction: the next kept position to enter, and the smallest store offset still held.
    pub fn needs(&self) -> (usize, usize) {
        (self.next, self.window.iter().map(|c| c.off).min().unwrap_or(usize::MAX))
    }

    /// isActive's value at 1-based position p (non-decreasing between calls). `kept` is the branch's
    /// kept reads (query indices, GATK order; all those starting at or before p); `store_off(i)` the
    /// store offset of read i.
    pub fn at(&mut self, p: i64, ref_base: u8, kept: &Seq<u32>, store: &Store, store_off: &dyn Fn(u32) -> usize,
              k: &Consts) -> ActivityState {
        self.at_ms(p, ref_base, kept, store, store_off, k, None).expect("single-sample isActive")
    }

    /// at(), over several samples' reads when `ms` is given (HaplotypeCallerEngine.isActive's multi-sample path).
    #[allow(clippy::too_many_arguments)]
    pub fn at_ms(&mut self, p: i64, ref_base: u8, kept: &Seq<u32>, store: &Store, store_off: &dyn Fn(u32) -> usize,
                 k: &Consts, ms: Option<&MultiSample>) -> Result<ActivityState, String> {
        while self.next < kept.len() {
            let ri = kept[self.next];
            let off = store_off(ri);
            let (r, _) = Rec::at(&store[off..]);
            if r.start() > p { break; }
            let mut c = Cursor::new(off, &r);
            if let Some(m) = ms { c.sample = m.sample[ri as usize]; }
            self.window.push(c);
            self.next += 1;
        }
        self.window.retain(|c| c.end >= p);

        let ns = ms.map_or(1, |m| m.hash.len());
        let mut gls = vec![[0.0f64; 3]; ns];
        let mut counts = vec![0i64; ns];
        let mut nonempty = vec![false; ns];
        let mut clips: Vec<(u32, i32)> = Vec::new();   // (sample, HQ soft clips), pileup order
        for c in self.window.iter_mut() {
            if c.ref_at > p { continue; }   // cannot happen for reads in order; kept for safety
            c.seek(p);
            if c.ci >= c.cig.len() { continue; }
            let (op, len) = c.cig[c.ci];
            if op == N { continue; }
            if let Some((rev, b)) = c.adaptor {
                if if rev { p <= b } else { p >= b } { continue; }   // LocusIteratorByState: base inside the adaptor
            }
            let si = c.sample as usize;
            nonempty[si] = true;
            let (r, _) = Rec::at(&store[c.off..]);
            let in_el = (p - c.ref_at) as usize;
            let is_del = op == D;
            let at_start = in_el == 0;
            let at_end = in_el == len as usize - 1;
            let adj = |d: isize| -> Option<u8> {
                let j = c.ci as isize + d;
                if j < 0 || j as usize >= c.cig.len() { None } else { Some(c.cig[j as usize].0) }
            };
            let near_on_genome = |d: isize| -> Option<u8> {
                let mut j = c.ci as isize + d;
                while j >= 0 && (j as usize) < c.cig.len() {
                    let o = c.cig[j as usize].0;
                    if on_genome(o) { return Some(o); }
                    j += d;
                }
                None
            };
            let qual = if is_del { k.del_qual } else { r.qual()[c.read_at + in_el] };
            if qual <= k.min_base_qual && !is_del { continue; }
            let base = if is_del { b'D' } else { r.base(c.read_at + in_el) };
            let before_del_start = !is_del && at_end && near_on_genome(1) == Some(D);
            let after_del_end = !is_del && at_start && near_on_genome(-1) == Some(D);
            let before_ins = at_end && adj(1) == Some(I);
            let after_ins = at_start && adj(-1) == Some(I);
            let next_to_clip = (at_start && adj(-1) == Some(S)) || (at_end && adj(1) == Some(S));
            let is_alt = base != ref_base || is_del || before_del_start || after_del_end || before_ins || after_ins || next_to_clip;
            if debug_pos() == p {
                eprintln!("RSDEBUG {} {} op={} in_el={} base={} ref={} qual={} alt={} flags del={} bds={} ade={} bi={} ai={} clip={}",
                          p, String::from_utf8_lossy(r.name()), op, in_el, base as char, ref_base as char, qual, is_alt,
                          is_del, before_del_start, after_del_end, before_ins, after_ins, next_to_clip);
            }
            counts[si] += 1;
            let gl = &mut gls[si];
            let (refl, nonrefl) = if is_alt {
                (Consts::qual_to_error_prob_log10(qual) + k.log10_one_third, k.qual_to_prob_log10[qual as usize])
            } else {
                (k.qual_to_prob_log10[qual as usize], Consts::qual_to_error_prob_log10(qual) + k.log10_one_third)
            };
            let w = if is_alt { k.alt_weight } else { 1.0 };
            gl[0] += w * (refl + k.log10_ploidy);
            gl[2] += w * (nonrefl + k.log10_ploidy);
            gl[1] += w * k.approx_log10_sum_log10(refl + k.log10_1, nonrefl + k.log10_1);
            if is_alt && next_to_clip {
                if c.hq_clips < 0 { c.hq_clips = hq_soft_clips(&r, &c.cig, k.hq_softclip_qual); }
                clips.push((c.sample, c.hq_clips));
            }
        }
        let present: Vec<usize> = (0..ns).filter(|&s| nonempty[s]).collect();
        if present.is_empty() {
            return Ok(ActivityState { prob: 0.0, hq_soft_clips: false, mean_clips: 0.0 });
        }
        // each sample's likelihoods: isActive stores them as a Genotype's PL (GenotypeBuilder.PL(double[])) and reads
        // them back (getLikelihoods().getAsVector()): integer PLs, then PL / -10
        let mut pls = vec![[0i32; 3]; ns];
        for &s in &present {
            let gl = &mut gls[s];
            if debug_pos() == p { eprintln!("RSDEBUG {} sample {} gl before den {:?} count {}", p, s, gl, counts[s]); }
            let den = counts[s] as f64 * k.log10_ploidy;
            for g in gl.iter_mut() { *g -= den; }
            let max = gl.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            for (i, g) in gl.iter_mut().enumerate() {
                let pl = java_round((-10.0 * (*g - max)).min(i32::MAX as f64)) as i32;
                pls[s][i] = pl;
                *g = pl as f64 / -10.0;
            }
        }
        // the samples in splitContextBySampleName's order; the HQ soft clips' running average over them
        let order = match ms { Some(m) => java_hashmap_order(&present, &m.hash), None => present };
        let (mut n_clip, mut mean_clip) = (0i64, 0.0f64);
        for &s in &order {
            for &(cs, v) in &clips {
                if cs as usize == s { n_clip += 1; mean_clip += (v as f64 - mean_clip) / n_clip as f64; }
            }
        }
        let prob = if order.len() == 1 { posterior(&gls[order[0]], k) } else {
            // calculateGenotypes on (N, <FAKE_ALT>) with the samples' PLs; its own engine (no deletion memory)
            let m = ms.unwrap();
            let alleles = vec![b"N".to_vec(), b"<FAKE_ALT>".to_vec()];
            let refs: Vec<Option<&[i32]>> = order.iter().map(|&s| Some(&pls[s][..])).collect();
            let saved = crate::geno::upstream_save();
            let r = crate::geno::calculate_genotypes_opt(&alleles, &refs, &vec![false; order.len()], &[], p, &m.call);
            crate::geno::upstream_restore(saved);
            match r? {
                None => 0.0,
                // VariantContext.getPhredScaledQual (log10PError * -10), QualityUtils.qualToProb
                Some(c) => { let q = c.log10_err * (-10.0); 1.0 - 10f64.powf(q / -10.0) }
            }
        };
        Ok(ActivityState { prob, hq_soft_clips: mean_clip > k.hq_softclip_mean, mean_clips: mean_clip })
    }
}

/// calculateSingleSampleBiallelicNonRefPosterior(gl, true)
fn posterior(gl: &[f64; 3], k: &Consts) -> f64 {
    if max_index(gl) == 0 { return 0.0; }
    let post = [gl[0] + k.prior[0], gl[1] + k.prior[1], gl[2] + k.prior[2]];
    if max_index(&post) == 0 { return 0.0; }
    let s = log10_sum_log10(&post);
    1.0 - 10f64.powf(post[0] - s)
}

fn hq_soft_clips(r: &Rec, cig: &[(u8, u32)], thr: u8) -> i32 {
    let q = r.qual();
    let (mut n, mut at) = (0, 0usize);
    for &(op, l) in cig {
        if op == S {
            for _ in 0..l { if q[at] > thr { n += 1; } at += 1; }
        } else if consumes_read(op) {
            at += l as usize;
        }
    }
    let _ = (H, P);
    n
}
