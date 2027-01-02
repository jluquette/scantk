//! Assembly regions in Rust (piece E, docs/notes/rust-hc.md): GATK's AssemblyRegionIterator over one
//! shard (every position of the shard's intervals, covered or not), its BandPassActivityProfile and
//! ActivityProfile.popReadyAssemblyRegions, with isActive from activity.rs (forced-allele positions: 1).
//! A region's reads are the branch's kept reads that overlap its padded span, in the branch's order
//! (what the iterator's read cache yields: a region becomes ready only after the locus iterator has
//! passed its padded end, so every read starting inside it has been cached).
use crate::activity::{Consts, Pileup};
use crate::bam::{Rec, D, EQ, M, N, X};
use crate::store::{Seq, Store};
use std::collections::VecDeque;
use std::ffi::CString;
use std::os::raw::{c_char, c_void};

extern "C" {
    fn sk_fai_fetch(f: *mut c_void, contig: *const c_char, beg: i64, end: i64, len: *mut i64) -> *mut c_char;
    fn sk_free(p: *mut c_void);
}

/// Reference bases as GATK's CachingIndexedFastaSequenceFile gives them (upper case, IUPAC codes to N),
/// fetched in chunks.
pub struct RefCache {
    contig: CString,
    beg: i64,        // 1-based position of bases[0]
    bases: Vec<u8>,
}

const REF_CHUNK: i64 = 1 << 20;

impl RefCache {
    pub fn new(contig: &str) -> RefCache {
        RefCache { contig: CString::new(contig).unwrap(), beg: 0, bases: Vec::new() }
    }
    /// Bases s..=e (1-based); the contig must contain them.
    pub fn get(&mut self, fai: *mut c_void, s: i64, e: i64) -> Result<&[u8], String> {
        if !(self.beg > 0 && s >= self.beg && e < self.beg + self.bases.len() as i64) {
            let b = s.max(1);
            let to = e.max(b + REF_CHUNK);
            let mut len = 0i64;
            let p = unsafe { sk_fai_fetch(fai, self.contig.as_ptr(), b - 1, to - 1, &mut len) };
            if p.is_null() || len < 0 { return Err(format!("faidx cannot fetch {:?}:{}-{}", self.contig, b, to)); }
            let raw = unsafe { std::slice::from_raw_parts(p as *const u8, len as usize) };
            self.bases = raw.iter().map(|&c| {
                let u = c.to_ascii_uppercase();
                if matches!(u, b'A' | b'C' | b'G' | b'T' | b'N') { u } else { b'N' }
            }).collect();
            unsafe { sk_free(p as *mut c_void) };
            self.beg = b;
            if e >= self.beg + self.bases.len() as i64 { return Err(format!("reference ends before {}", e)); }
        }
        Ok(&self.bases[(s - self.beg) as usize..=(e - self.beg) as usize])
    }
}

/// The region and activity settings (AssemblyRegionArgumentCollection, BandPassActivityProfile).
pub struct RegionArgs {
    pub padding: i64,
    pub min_size: i64,
    pub max_size: i64,
    pub max_prop: i64,       // maxProbPropagationDistance (ActivityProfile's own)
    pub threshold: f64,      // activeProbThreshold
    pub filter_size: i64,    // BandPassActivityProfile's (adaptive) filter size
    pub kernel: Vec<f64>,    // its Gaussian kernel (2 * filter_size + 1)
}

/// ActivityProfile + BandPassActivityProfile: states from `start` on (contiguous).
pub(crate) struct Profile {
    probs: Vec<f64>,
    start: i64,          // regionStartLoc (0: null)
    stop: i64,           // regionStopLoc (0: null)
    contig_len: i64,
}

#[derive(Clone, Copy, Debug)]
pub struct Region { pub s: i64, pub e: i64, pub active: bool, pub ps: i64, pub pe: i64 }

impl Profile {
    pub(crate) fn new(contig_len: i64) -> Profile { Profile { probs: Vec::new(), start: 0, stop: 0, contig_len } }
    /// ActivityProfile.isEmpty
    pub(crate) fn is_empty(&self) -> bool { self.probs.is_empty() }
    /// getEnd (regionStopLoc)
    pub(crate) fn end(&self) -> i64 { self.stop }

    fn incorporate(&mut self, loc: i64, p: f64) -> Result<(), String> {
        let pos = loc - self.start;
        if pos >= 0 {
            let n = self.probs.len() as i64;
            if pos < n { self.probs[pos as usize] += p; }
            else if pos == n { self.probs.push(p); }
            else { return Err(format!("activity profile: state at {} not contiguous", loc)); }
        }
        Ok(())
    }

    pub(crate) fn add(&mut self, pos: i64, prob: f64, hq: Option<f64>, a: &RegionArgs) -> Result<(), String> {
        if self.start == 0 {
            self.start = pos;
            self.stop = pos;
        } else {
            if self.stop != pos - 1 { return Err(format!("activity profile: {} not after {}", pos, self.stop)); }
            self.stop = pos;
        }
        let clen = self.contig_len;
        let in_contig = |l: i64| l >= 1 && l <= clen;
        // ActivityProfile.processState: HIGH_QUALITY_SOFT_CLIPS spreads the state to +-n positions
        // (n capped by getMaxProbPropagationDistance, which BandPass widens by its filter size)
        let copies = match hq {
            Some(v) => {
                let n = (v as i32 as i64).min(a.max_prop + a.filter_size);
                (-n..=n).filter(|&i| in_contig(pos + i)).count()
            }
            None => 1,
        };
        // BandPassActivityProfile.processState: each state spread over the kernel around the added
        // state's own position (GATK uses justAddedState's location for every copy)
        for _ in 0..copies {
            if prob > 0.0 {
                for i in -a.filter_size..=a.filter_size {
                    let loc = pos + i;
                    if in_contig(loc) {
                        self.incorporate(loc, prob * a.kernel[(i + a.filter_size) as usize])?;
                    }
                }
            } else {
                self.incorporate(pos, prob)?;
            }
        }
        Ok(())
    }

    pub(crate) fn pop_ready(&mut self, a: &RegionArgs, force: bool, contig_len: i64, out: &mut VecDeque<Region>) {
        loop {
            if self.probs.is_empty() { return; }
            if force {
                let span = (self.stop - self.start + 1) as usize;
                if self.probs.len() > span { self.probs.truncate(span); }
            }
            let active = self.probs[0] > a.threshold;
            // findEndOfRegion
            let n = self.probs.len() as i64;
            if !force && n < a.max_size + a.max_prop + a.filter_size { return; }
            let mut end = 0i64;
            while end < n && end < a.max_size {
                if (self.probs[end as usize] > a.threshold) != active { break; }
                end += 1;
            }
            if active && end == a.max_size {
                // findBestCutSite
                let mut min_i = end - 1;
                let mut min_p = f64::MAX;
                let mut i = min_i;
                while i >= a.min_size - 1 {
                    let cur = self.probs[i as usize];
                    let is_min = i != n - 1 && i >= 1
                        && cur <= self.probs[(i + 1) as usize] && cur < self.probs[(i - 1) as usize];
                    if cur < min_p && is_min { min_p = cur; min_i = i; }
                    i -= 1;
                }
                end = min_i + 1;
            }
            let last = end - 1;
            let first = self.start;
            self.probs.drain(0..=last as usize);
            if self.probs.is_empty() { self.start = 0; self.stop = 0; } else { self.start += last + 1; }
            let (s, e) = (first, first + last);
            out.push_back(Region { s, e, active, ps: (s - a.padding).max(1), pe: (e + a.padding).min(contig_len) });
        }
    }
}

/// Maker::next's outcome.
pub enum Step { Region(Region), End, NeedMore }

/// A window over a branch's kept reads, for regions in start order: the reads overlapping a span.
pub struct Window { next_read: usize, live: Vec<(u32, i64, i64)> }

impl Window {
    pub fn new() -> Window { Window { next_read: 0, live: Vec::new() } }

    /// Store compaction: the next kept position to enter, and the smallest read index still held.
    pub fn needs(&self) -> (usize, usize) {
        (self.next_read, self.live.iter().map(|x| x.0 as usize).min().unwrap_or(usize::MAX))
    }
    /// The kept reads overlapping [ps, pe], in order.
    pub fn reads(&mut self, ps: i64, pe: i64, kept: &Seq<u32>, store: &Store, store_off: &dyn Fn(u32) -> usize) -> Vec<u32> {
        while self.next_read < kept.len() {
            let i = kept[self.next_read];
            let (r, _) = Rec::at(&store[store_off(i)..]);
            let s = r.start();
            if s > pe { break; }
            self.live.push((i, s, s + ref_len(&r) - 1));
            self.next_read += 1;
        }
        self.live.retain(|x| x.2 >= ps);
        self.live.iter().filter(|x| x.1 <= pe).map(|x| x.0).collect()
    }
}

/// One branch's region iterator over the current shard.
pub struct Maker {
    ivs: Vec<(i64, i64)>,
    iv: usize,
    p: i64,
    prof: Profile,
    pending: VecDeque<Region>,
    pub pileup: Pileup,
    pub ref_cache: RefCache,
    forced: Vec<(i64, i64)>,   // merged, sorted
    fi: usize,
    pub window: Window,          // the region's reads
    pub low: Window,             // the lower-MAPQ branch's reads (lean mode)
    pub ms: Option<crate::activity::MultiSample>,   // combine's joint isActive (None: one sample)
}

fn ref_len(r: &Rec) -> i64 {
    r.cigar().filter(|e| matches!(e.0, M | D | N | EQ | X)).map(|e| e.1 as i64).sum()
}

impl Maker {
    pub fn new(contig: &str, ivs: Vec<(i64, i64)>, forced: Vec<(i64, i64)>, contig_len: i64) -> Maker {
        let p = ivs.first().map(|x| x.0).unwrap_or(0);
        Maker {
            ivs, iv: 0, p, prof: Profile { probs: Vec::new(), start: 0, stop: 0, contig_len }, pending: VecDeque::new(),
            pileup: Pileup::new(), ref_cache: RefCache::new(contig), forced, fi: 0, window: Window::new(), low: Window::new(),
            ms: None,
        }
    }

    fn is_forced(&mut self, p: i64) -> bool {
        while self.fi < self.forced.len() && self.forced[self.fi].1 < p { self.fi += 1; }
        self.fi < self.forced.len() && self.forced[self.fi].0 <= p
    }

    /// The next region, End at the end of the shard, or NeedMore when the branch's reads so far do not
    /// settle the next position (pull more and call again). `kept`: the branch's kept reads so far;
    /// `ended`: the query has no more reads.
    pub fn next(&mut self, a: &RegionArgs, kept: &Seq<u32>, ended: bool, store: &Store, store_off: &dyn Fn(u32) -> usize,
                k: &Consts, fai: *mut c_void) -> Result<Step, String> {
        let contig_len = self.prof.contig_len;
        let last_start = kept.last().map(|&i| Rec::at(&store[store_off(i)..]).0.start()).unwrap_or(0);
        while self.iv < self.ivs.len() {
            let p = self.p;
            if !ended && last_start <= p {
                return Ok(Step::NeedMore);
            }
            if !self.prof.probs.is_empty() {
                let force = p != self.prof.stop + 1;
                self.prof.pop_ready(a, force, contig_len, &mut self.pending);
            }
            let (prob, hq) = if self.is_forced(p) {
                (1.0, None)
            } else {
                let rb = self.ref_cache.get(fai, p, p)?[0];
                let st = self.pileup.at_ms(p, rb, kept, store, store_off, k, self.ms.as_ref())?;
                (st.prob, if st.hq_soft_clips { Some(st.mean_clips) } else { None })
            };
            self.prof.add(p, prob, hq, a)?;
            self.p += 1;
            if self.p > self.ivs[self.iv].1 {
                self.iv += 1;
                if self.iv < self.ivs.len() { self.p = self.ivs[self.iv].0; }
            }
            if let Some(f) = self.pending.front() {
                if p > f.pe { return Ok(Step::Region(self.pending.pop_front().unwrap())); }
            }
        }
        if !self.prof.probs.is_empty() {
            self.prof.pop_ready(a, true, contig_len, &mut self.pending);
        }
        Ok(match self.pending.pop_front() { Some(r) => Step::Region(r), None => Step::End })
    }

}
