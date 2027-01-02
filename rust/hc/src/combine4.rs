//! scantk combine in Rust, step 3 (docs/notes/combine-rust.md): stage 4, the shared rescoring, as
//! ScantkCombine.decodeOnce runs it. 3b (here): the rescoring regions, each one's pooled assembly
//! (assembleShared: participants' reads, ScantkBranchPrune, --max-haplotypes) and the haplotypes it
//! records. 3c (to come): each lacking cell scored against them (scoreShared).
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::ffi::CString;
use std::os::raw::{c_char, c_void};

use crate::bam::{hc_standard_filters, java_hash, Rec};
use crate::combine::{align_end, Combine, Reads, R};
use crate::downsample::Positional;
use crate::regions::{Profile, RefCache, Region, RegionArgs};

extern "C" {
    fn sk_fai_load(path: *const c_char) -> *mut c_void;
    fn sk_fai_destroy(f: *mut c_void);
}

/// ScantkCombine.SHARED_SPAN_PADDING, TAPE_SAFETY
const SHARED_SPAN_PADDING: i64 = 25;
const TAPE_SAFETY: i64 = 2000;

/// One shared rescoring region (ScantkCombine.Shared): its lacked positions, who assembles, who is scored,
/// and the pooled haplotypes recorded (None: the engine stopped before assembly).
pub struct Shared {
    pub id: usize,
    pub span: (i64, i64),
    pub padded: (i64, i64),
    pub loci: Vec<i64>,
    pub participants: BTreeSet<usize>,
    pub scored: BTreeSet<usize>,
    pub rec: Option<Recorded>,
    pub asm_reads: usize,
    pub all_reads: usize,
    /// --locus-metrics: the finders among the participants, assembly time
    pub finders: BTreeSet<usize>,
    pub asm_ns: u64,
}

/// ScantkHaplotypeReuse.Region: the non-reference haplotypes of one assembly.
pub struct Recorded {
    pub ref_loc: (i64, i64),
    pub start_wrt_ref: i64,
    pub haps: Vec<crate::asm::Hap>,
}

/// htsjdk's SAMRecordCoordinateComparator (MergingSamRecordIterator's order over one dictionary).
pub(crate) fn coord_cmp(a: &Rec, b: &Rec) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    let (ta, tb) = (a.tid(), b.tid());
    let c = if ta == -1 { if tb == -1 { Equal } else { Greater } } else if tb == -1 { Less } else { ta.cmp(&tb) };
    if c != Equal { return c; }
    let c = (a.pos() as i64 + 1).cmp(&(b.pos() as i64 + 1));
    if c != Equal { return c; }
    let (ra, rb) = (a.flag() & 0x10 != 0, b.flag() & 0x10 != 0);
    if ra != rb { return if ra { Greater } else { Less }; }
    a.name().cmp(b.name())
        .then(a.flag().cmp(&b.flag()))
        .then(a.mapq().cmp(&b.mapq()))
        .then(a.mtid().cmp(&b.mtid()))
        .then(a.mstart().cmp(&b.mstart()))
        .then(a.isize().cmp(&b.isize()))
}

/// Every cell's reads over one span, merged in htsjdk's order (one reads file per cell).
pub(crate) struct Merged<'a> {
    files: &'a mut [Reads],
    heads: Vec<Option<Vec<u8>>>,
    ties: u64,
}

impl<'a> Merged<'a> {
    pub(crate) fn new(files: &'a mut [Reads], contig: &str, beg: i64, end: i64) -> R<Merged<'a>> {
        let mut heads = Vec::with_capacity(files.len());
        for f in files.iter_mut() {
            f.query(contig, beg, end)?;
            heads.push(f.next()?.map(|b| b.to_vec()));
        }
        Ok(Merged { files, heads, ties: 0 })
    }

    /// The next record and its cell.
    fn next(&mut self) -> R<Option<(usize, Vec<u8>)>> {
        let mut best: Option<usize> = None;
        for i in 0..self.heads.len() {
            let Some(h) = &self.heads[i] else { continue };
            match best {
                None => best = Some(i),
                Some(b) => {
                    let o = coord_cmp(&Rec::at(h).0, &Rec::at(self.heads[b].as_ref().unwrap()).0);
                    if o == std::cmp::Ordering::Less { best = Some(i); } else if o == std::cmp::Ordering::Equal { self.ties += 1; }
                }
            }
        }
        let Some(b) = best else { return Ok(None) };
        let next = self.files[b].next()?.map(|x| x.to_vec());
        let rec = std::mem::replace(&mut self.heads[b], next).unwrap();
        Ok(Some((b, rec)))
    }
}

/// One read of the pooled stream: its cell, record, 1-based start and end (GATKRead's).
pub(crate) struct PRead { pub cell: usize, pub rec: Vec<u8>, pub start: i64, pub end: i64 }

/// The rescoring stream's reads (tapeRegionReads): those overlapping the padded intervals, through
/// HaplotypeCaller's read filters (MAPQ >= --mmq) and one positional downsampler over all cells.
pub(crate) struct Pooled<'a> {
    src: Merged<'a>,
    contig_len: Vec<i64>,
    mmq: u8,
    starts: Vec<i64>,
    ends: Vec<i64>,
    ds: Positional,
    taken: usize,
    held: HashMap<u32, PRead>,
    n: u32,
    queue: VecDeque<PRead>,
    ended: bool,
}

impl<'a> Pooled<'a> {
    pub(crate) fn new(src: Merged<'a>, contig_len: Vec<i64>, mmq: i32, padded: &[(i64, i64)], max_per_start: usize) -> Pooled<'a> {
        // ReadTape.overlapping: the intervals sorted and merged where they overlap
        let mut m: Vec<(i64, i64)> = Vec::new();
        let mut v = padded.to_vec();
        v.sort_by_key(|x| x.0);
        for x in v {
            match m.last_mut() { Some(l) if x.0 <= l.1 => l.1 = l.1.max(x.1), _ => m.push(x) }
        }
        Pooled { src, contig_len, mmq: mmq.clamp(0, 255) as u8, starts: m.iter().map(|x| x.0).collect(), ends: m.iter().map(|x| x.1).collect(),
                 ds: Positional::new(max_per_start), taken: 0, held: HashMap::new(), n: 0, queue: VecDeque::new(), ended: false }
    }

    fn drain(&mut self) {
        let out = self.ds.out_mut();
        let t: Vec<u32> = out.tail(self.taken).to_vec();
        self.taken += t.len();
        out.drop_before(self.taken);
        for i in t { self.queue.push_back(self.held.remove(&i).expect("downsampler output")); }
    }

    pub(crate) fn next(&mut self) -> R<Option<PRead>> {
        loop {
            if let Some(r) = self.queue.pop_front() { return Ok(Some(r)); }
            if self.ended { return Ok(None); }
            let Some((cell, rec)) = self.src.next()? else {
                self.ds.end();
                self.drain();
                self.ended = true;
                continue;
            };
            let r = Rec::at(&rec).0;
            // the tape's span: alignment start, and end (an unmapped read placed at a start: the start)
            let s = r.start();
            let e = if r.flag() & 0x4 != 0 && s != 0 { s } else { align_end(&r) };
            let hi = self.starts.partition_point(|&x| x <= e);
            if !(hi > 0 && self.ends[hi - 1] >= s) { continue; }
            if r.mapq() < self.mmq || !hc_standard_filters(&r, &self.contig_len) { continue; }
            let (tid, start, hash, end) = (r.tid(), r.start(), java_hash(r.name()), align_end(&r));
            let idx = self.n;
            self.n += 1;
            self.held.insert(idx, PRead { cell, rec, start, end });
            self.ds.submit(idx, tid, start, hash)?;
            self.drain();
        }
    }
}

/// ActivitySidecar.RegionIterator without sidecars: every position of the intervals active (1.0) through
/// the band-pass profile; each region gets the stream's reads overlapping its padded span.
struct Regions {
    loci: Vec<(i64, i64)>,
    ii: usize,
    position: i64,   // -1: past the last
    profile: Profile,
    pending: VecDeque<Region>,
    window: Vec<PRead>,
    peeked: Option<PRead>,
    clen: i64,
}

impl Regions {
    fn new(loci: Vec<(i64, i64)>, clen: i64) -> Regions {
        let position = loci[0].0;
        Regions { loci, ii: 0, position, profile: Profile::new(clen), pending: VecDeque::new(), window: Vec::new(), peeked: None, clen }
    }

    fn advance(&mut self) -> bool {
        if self.position < self.loci[self.ii].1 { self.position += 1; return true; }
        self.ii += 1;
        if self.ii < self.loci.len() { self.position = self.loci[self.ii].0; return true; }
        self.position = -1;
        false
    }

    /// loadNext
    fn next(&mut self, a: &RegionArgs, reads: &mut Pooled) -> R<Option<(Region, Vec<PRead>)>> {
        let mut next: Option<Region> = None;
        while self.position >= 0 && next.is_none() {
            let p = self.position;
            let more = self.advance();
            if !self.profile.is_empty() {
                let force = p != self.profile.end() + 1;
                self.profile.pop_ready(a, force, self.clen, &mut self.pending);
            }
            self.profile.add(p, 1.0, None, a)?;
            if self.pending.front().is_some_and(|r| p > r.pe) { next = self.pending.pop_front(); }
            if !more { break; }
        }
        if self.position < 0 && next.is_none() {
            if !self.profile.is_empty() { self.profile.pop_ready(a, true, self.clen, &mut self.pending); }
            next = self.pending.pop_front();
        }
        let Some(r) = next else { return Ok(None) };
        // fill
        loop {
            if self.peeked.is_none() {
                match reads.next()? { Some(x) => self.peeked = Some(x), None => break }
            }
            if self.peeked.as_ref().unwrap().start > r.pe { break; }
            self.window.push(self.peeked.take().unwrap());
        }
        let mut region = Vec::new();
        let mut keep = Vec::with_capacity(self.window.len());
        for x in self.window.drain(..) {
            let overlaps = x.start <= r.pe && x.end >= r.ps;
            let stays = x.end >= r.ps;
            match (overlaps, stays) {
                (true, true) => { region.push(PRead { cell: x.cell, rec: x.rec.clone(), start: x.start, end: x.end }); keep.push(x); }
                (true, false) => region.push(x),
                (false, true) => keep.push(x),
                (false, false) => {}
            }
        }
        self.window = keep;
        Ok(Some((r, region)))
    }
}

/// The engines' settings for combine's assembly (parseHcArgs: --hc-args and --max-num-haplotypes-in-population).
pub struct Engine {
    pub consts: crate::activity::Consts,
    pub rc: crate::refconf::RcConsts,
    pub asm: crate::asm::Params,
    pub rargs: RegionArgs,
    pub max_per_start: usize,
}

pub(crate) fn hc_arg(hc_args: &str, key: &str) -> Option<String> {
    let v: Vec<&str> = hc_args.split_whitespace().collect();
    v.iter().position(|x| *x == key).and_then(|i| v.get(i + 1)).map(|x| x.to_string())
}

impl Engine {
    pub fn new(c: &Combine) -> R<Engine> {
        let min_bq = match hc_arg(&c.o.hc_args, "--min-base-quality-score") { Some(v) => v.parse().map_err(|_| "--hc-args: --min-base-quality-score")?, None => 10 };
        for k in c.o.hc_args.split_whitespace().filter(|x| x.starts_with("--")) {
            if !["--dont-use-soft-clipped-bases", "--min-base-quality-score"].contains(&k) {
                return Err(format!("--hc-args {}: not supported by the Rust combine", k));
            }
        }
        if !c.o.hc_args.split_whitespace().any(|x| x == "--dont-use-soft-clipped-bases") {
            return Err("--hc-args without --dont-use-soft-clipped-bases: not supported by the Rust combine".into());
        }
        let o = crate::settings::Opts { min_bq, call_mmq: c.o.mmq, low_mmq: -1, pairs: false, low_min: 20, max_start: 50 };
        let r = crate::settings::build(&o, &[]);
        let rc = crate::refconf::RcConsts::from_parts(&r.doubles("rc_consts", 0)?, &r.ints("rc_consts", 1)?, r.part("rc_consts", 2)?);
        let consts = crate::activity::Consts::from_parts(&r.doubles("consts", 0)?, r.ints("consts", 1)?[0] as usize, &r.ints("consts", 2)?);
        let mut ai = r.ints("asm", 0)?;
        ai[9] = c.o.max_haplotypes;
        let mut asm = crate::asm::Params::from_ints(&ai, &r.doubles("asm", 1)?).ok_or("assembler settings")?;
        let names: Vec<String> = c.cells.iter().map(|x| x.sample.clone()).collect();
        asm.branch_prune = crate::asm::BranchPrune::from_env(&|s| names.iter().position(|x| x == s).map(|i| i as u32))?;
        let (b, th, k) = (r.ints("region_args", 0)?, r.doubles("region_args", 1)?, r.doubles("region_args", 2)?);
        let rargs = RegionArgs { padding: b[0] as i64, min_size: b[1] as i64, max_size: b[2] as i64, max_prop: b[3] as i64,
                                 filter_size: b[4] as i64, threshold: th[0], kernel: k };
        Ok(Engine { consts, rc, asm, rargs, max_per_start: 50 })
    }
}

/// ScantkCombine.mergeSpans
fn merge_spans(mut spans: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    spans.sort_by_key(|x| x.0);
    let mut out = Vec::new();
    let (mut a, mut b) = (-1i64, -1i64);
    for s in spans {
        if a >= 0 && s.0 <= b { b = b.max(s.1); } else {
            if a >= 0 { out.push((a, b)); }
            a = s.0.max(1);
            b = s.1;
        }
    }
    if a >= 0 { out.push((a, b)); }
    out
}

/// Stage 4 totals for the log.
#[derive(Default)]
pub struct Stats { pub regions: usize, pub shared: usize, pub recorded: usize, pub haps: usize, pub ties: u64, pub discarded: u64 }

/// Stage 4a-b over every work interval: the shared regions with their pooled haplotypes, per work.
pub fn assemble_all(c: &Combine, e: &Engine) -> R<(Vec<Vec<Shared>>, Stats)> {
    let mut files: Vec<Reads> = c.cells.iter().map(|x| Reads::open(&x.reads, &c.o.reference)).collect::<R<_>>()?;
    for (f, x) in files.iter().zip(&c.cells) {
        if f.rg_sample.values().any(|s| *s != x.sample) {
            return Err(format!("{}: read groups of a sample other than {} (one sample per reads file)", x.reads, x.sample));
        }
    }
    let rp = CString::new(c.o.reference.as_str()).map_err(|_| "reference path")?;
    let fai = unsafe { sk_fai_load(rp.as_ptr()) };
    if fai.is_null() { return Err(format!("{}: cannot load the reference index", c.o.reference)); }
    let r = assemble_works(c, e, &mut files, fai);
    unsafe { sk_fai_destroy(fai) };
    r
}

fn assemble_works(c: &Combine, e: &Engine, files: &mut [Reads], fai: *mut c_void) -> R<(Vec<Vec<Shared>>, Stats)> {
    let mut st = Stats::default();
    let mut all = Vec::new();
    let contig_len = files[0].contig_len.clone();
    for w in &c.works {
        let mut shared: Vec<Shared> = Vec::new();
        // the lacked positions outside the indel intervals, and the cells lacking each
        let mut lackers: BTreeMap<i64, BTreeSet<usize>> = BTreeMap::new();
        for (ci, cell) in c.cells.iter().enumerate() {
            for &p in cell.lack.range(w.start..=w.end) {
                if !w.indel_intervals.iter().any(|&(a, b)| a <= p && p <= b) { lackers.entry(p).or_default().insert(ci); }
            }
        }
        if lackers.is_empty() { all.push(shared); continue; }
        let tid = files[0].tid(&w.contig).ok_or_else(|| format!("{}: not in the reads' header", w.contig))?;
        let clen = contig_len[tid];
        let ivs = merge_spans(lackers.keys().map(|&p| (p - SHARED_SPAN_PADDING,
            clen.min(p + w.refs.get(&p).map_or(1, |x| x.len() as i64) - 1 + SHARED_SPAN_PADDING))).collect());
        let pad = e.rargs.padding;
        let lo = (ivs[0].0 - pad - TAPE_SAFETY).max(1);
        let hi = (ivs[ivs.len() - 1].1 + pad + TAPE_SAFETY).min(clen);
        let padded: Vec<(i64, i64)> = ivs.iter().map(|&(a, b)| ((a - pad).max(1), (b + pad).min(clen))).collect();
        let merged = Merged::new(files, &w.contig, lo, hi)?;
        let mut pooled = Pooled::new(merged, contig_len.clone(), c.o.mmq, &padded, e.max_per_start);
        let mut regions = Regions::new(ivs, clen);
        let mut refc = RefCache::new(&w.contig);
        while let Some((reg, reads)) = regions.next(&e.rargs, &mut pooled)? {
            st.regions += 1;
            if let Some(s) = assemble_shared(c, e, w, &lackers, reg, reads, shared.len(), &mut refc, fai, clen)? {
                st.shared += 1;
                if let Some(r) = &s.rec { st.recorded += 1; st.haps += r.haps.len(); }
                shared.push(s);
            }
        }
        st.ties += pooled.src.ties;
        st.discarded += pooled.n as u64 - pooled.taken as u64;
        all.push(shared);
    }
    Ok((all, st))
}

/// assembleShared: who assembles (the always-samples, and per lacked allele its best holders), then the
/// HaplotypeCaller engine up to its assembly (finalizeRegion, the screen, runLocalAssembly).
#[allow(clippy::too_many_arguments)]
fn assemble_shared(c: &Combine, e: &Engine, w: &crate::combine::Work, lackers: &BTreeMap<i64, BTreeSet<usize>>, reg: Region,
                   reads: Vec<PRead>, id: usize, refc: &mut RefCache, fai: *mut c_void, clen: i64) -> R<Option<Shared>> {
    let here: Vec<(i64, &BTreeSet<usize>)> = lackers.range(reg.s..=reg.e).map(|(p, s)| (*p, s)).collect();
    if here.is_empty() { return Ok(None); }
    let mut s = Shared { id, span: (reg.s, reg.e), padded: (reg.ps, reg.pe), loci: Vec::new(), participants: BTreeSet::new(),
                         scored: BTreeSet::new(), rec: None, asm_reads: 0, all_reads: reads.len(),
                         finders: BTreeSet::new(), asm_ns: 0 };
    for (ci, cell) in c.cells.iter().enumerate() {
        if c.o.always.contains(&cell.sample) { s.participants.insert(ci); }
    }
    for &(p, lack) in &here {
        s.loci.push(p);
        s.scored.extend(lack.iter().copied());
        let Some(union) = w.union.get(&p) else { continue };
        if c.o.rescore_finders <= 0 { continue; }
        let lr = w.refs.get(&p).map(|x| x.as_str()).unwrap_or("");
        for al in union {
            if !c.cells.iter().enumerate().any(|(ci, x)| lack.contains(&ci) && !x.holds(p, lr, al)) { continue; }
            let mut holders: Vec<usize> = (0..c.cells.len())
                .filter(|&ci| !c.o.always.contains(&c.cells[ci].sample) && c.cells[ci].holds(p, lr, al)).collect();
            holders.sort_by_key(|&ci| (-c.cells[ci].ad_for(p, lr, al), -c.cells[ci].cands[&p].pl0));
            for ci in holders.into_iter().take(c.o.rescore_finders as usize) { s.participants.insert(ci); s.finders.insert(ci); }
        }
    }
    s.asm_reads = reads.iter().filter(|r| s.participants.contains(&r.cell)).count();
    // callRegion: no reads, no assembly
    if reads.is_empty() { return Ok(Some(s)); }
    let t_asm = std::time::Instant::now();
    let (ps, pe) = (reg.ps, reg.pe);
    let wr: Vec<crate::refconf::WRead> = reads.iter().enumerate().map(|(j, r)| {
        let mut x = crate::refconf::WRead::from_rec(&Rec::at(&r.rec).0);
        x.src = j as u32;
        x
    }).collect();
    let fin = crate::refconf::finalize(wr, ps, pe, &e.rc, None)?;
    // assembleReads: the reference with 500 bases of padding; the screen keeps the participants' reads
    let (f0, f1) = ((ps - 500).max(1), (pe + 500).min(clen));
    let full = refc.get(fai, f0, f1)?.to_vec();
    let refhap = full[(ps - f0) as usize..=(pe - f0) as usize].to_vec();
    let mut ar: Vec<crate::asm::Read> = Vec::new();
    for x in &fin {
        let cell = reads[x.src as usize].cell;
        if !s.participants.contains(&cell) { continue; }
        let lead: u32 = x.cigar.iter().take_while(|c| c.0 == b'S' || c.0 == b'H').filter(|c| c.0 == b'S').map(|c| c.1).sum();
        let trail: u32 = x.cigar.iter().rev().take_while(|c| c.0 == b'S' || c.0 == b'H').filter(|c| c.0 == b'S').map(|c| c.1).sum();
        let n = x.bases.len();
        let (a, b) = ((lead as usize).min(n), n.saturating_sub(trail as usize).max((lead as usize).min(n)));
        ar.push(crate::asm::Read { bases: &x.bases[a..b], quals: &x.quals[a..b], sample: cell as u32 });
    }
    let mut tr = crate::asm::Trace::default();
    let haps = crate::asm::assemble(&ar, &refhap, &e.asm, &mut tr)?;
    s.rec = Some(Recorded { ref_loc: (f0, f1), start_wrt_ref: ps - f0, haps: haps.into_iter().filter(|h| !h.is_ref).collect() });
    s.asm_ns = t_asm.elapsed().as_nanos() as u64;
    Ok(Some(s))
}

/// Java's Double.toString for the comparison's messages (Rust's shortest form otherwise).
fn jd(x: f64) -> String { format!("{:?}", x) }

/// 3b's check: the recorded haplotypes against Java's stage5.haps.tsv. Returns a summary line.
pub fn check_haps(c: &Combine, all: &[Vec<Shared>], path: &str) -> R<String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
    // (contig, id) -> (span, padded, refloc, haps as (start, cigar, score, kmer, bases))
    type JHap = (i64, String, f64, i32, String);
    let mut java: BTreeMap<(String, usize), ((i64, i64), (i64, i64), (i64, i64), Vec<JHap>)> = BTreeMap::new();
    for l in text.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 14 { return Err(format!("{}: bad line {}", path, l)); }
        let n = |i: usize| f[i].parse::<i64>().map_err(|_| format!("{}: bad number in {}", path, l));
        let k = (f[0].to_string(), n(1)? as usize);
        let ent = java.entry(k).or_insert(((n(2)?, n(3)?), (n(4)?, n(5)?), (n(6)?, n(7)?), Vec::new()));
        if f[8] != "-1" {
            ent.3.push((n(9)?, f[10].to_string(), f[11].parse().map_err(|_| "score")?, n(12)? as i32, f[13].to_string()));
        }
    }
    let (mut same, mut diff, mut only_r, mut shown) = (0, 0, 0, 0);
    let mut seen = BTreeSet::new();
    for (w, shared) in c.works.iter().zip(all) {
        for s in shared {
            let Some(r) = &s.rec else { continue };
            let k = (w.contig.clone(), s.id);
            seen.insert(k.clone());
            let Some(j) = java.get(&k) else { only_r += 1; continue };
            let mine: Vec<JHap> = r.haps.iter().map(|h| (r.start_wrt_ref, crate::asm::sw::cigar_string(&h.cigar), h.score, h.kmer,
                String::from_utf8_lossy(&h.bases).into_owned())).collect();
            let ok = j.0 == s.span && j.1 == s.padded && j.2 == r.ref_loc && j.3.len() == mine.len()
                && j.3.iter().zip(&mine).all(|(a, b)| a.0 == b.0 && a.1 == b.1 && a.2.to_bits() == b.2.to_bits() && a.3 == b.3 && a.4 == b.4);
            if ok { same += 1; continue; }
            diff += 1;
            if shown < 5 {
                shown += 1;
                eprintln!("HAPDIFF {}:{} span {:?}/{:?} padded {:?}/{:?} haps java {} rust {} participants {:?} reads {}/{}", k.0, k.1, j.0, s.span,
                          j.1, s.padded, j.3.len(), mine.len(), s.participants, s.asm_reads, s.all_reads);
                for (i, (a, b)) in j.3.iter().zip(&mine).enumerate() {
                    if !(a.1 == b.1 && a.2.to_bits() == b.2.to_bits() && a.3 == b.3 && a.4 == b.4) {
                        eprintln!("  hap {}: java {} {} k{} | rust {} {} k{}", i, a.1, jd(a.2), a.3, b.1, jd(b.2), b.3);
                    }
                }
            }
        }
    }
    let only_j = java.keys().filter(|k| !seen.contains(*k)).count();
    Ok(format!("recorded regions: {} identical, {} differ, {} only in Rust, {} only in Java", same, diff, only_r, only_j))
}

/// One cell's reads over one work interval, as its two ReadTape cursors take them (ScantkCombine.decodeOnce's
/// scoreCursor and lowCursor): from the first span scored on, reads ending before it dropped; MAPQ >= --mmq
/// through HaplotypeCaller's filters and a positional downsampler; below it, --low-mmq's filters, all kept.
struct CellReads {
    reads: Reads,
    contig_len: Vec<i64>,
    mmq: u8,
    low_mmq: Option<u8>,
    s0: i64,
    ds: Positional,
    taken: usize,
    n: u32,
    pend: HashMap<u32, PRead>,
    ready: VecDeque<PRead>,
    lo_inbox: VecDeque<PRead>,
    held: VecDeque<PRead>,
    held_lo: VecDeque<PRead>,
    last_start: i64,   // the last raw read decoded
    ended: bool,
}

impl CellReads {
    fn new(mut reads: Reads, contig: &str, beg: i64, end: i64, s0: i64, mmq: i32, low_mmq: Option<i32>, max_per_start: usize) -> R<CellReads> {
        reads.query(contig, beg, end)?;
        let contig_len = reads.contig_len.clone();
        Ok(CellReads { reads, contig_len, mmq: mmq.clamp(0, 255) as u8, low_mmq: low_mmq.map(|x| x.clamp(0, 255) as u8), s0,
                       ds: Positional::new(max_per_start), taken: 0, n: 0, pend: HashMap::new(), ready: VecDeque::new(),
                       lo_inbox: VecDeque::new(), held: VecDeque::new(), held_lo: VecDeque::new(), last_start: i64::MIN, ended: false })
    }

    fn drain(&mut self) {
        let out = self.ds.out_mut();
        let t: Vec<u32> = out.tail(self.taken).to_vec();
        self.taken += t.len();
        out.drop_before(self.taken);
        for i in t { self.ready.push_back(self.pend.remove(&i).expect("downsampler output")); }
    }

    /// Decodes one more raw read; false at the end.
    fn decode(&mut self) -> R<bool> {
        let Some(b) = self.reads.next()? else {
            if !self.ended { self.ds.end(); self.drain(); self.ended = true; }
            return Ok(false);
        };
        let rec = b.to_vec();
        let r = Rec::at(&rec).0;
        let s = r.start();
        let e = if r.flag() & 0x4 != 0 && s != 0 { s } else { align_end(&r) };
        self.last_start = s;
        if e < self.s0 { return Ok(true); }
        let (mq, tid, hash, end) = (r.mapq(), r.tid(), java_hash(r.name()), align_end(&r));
        if mq >= self.mmq {
            if !hc_standard_filters(&r, &self.contig_len) { return Ok(true); }
            let idx = self.n;
            self.n += 1;
            self.pend.insert(idx, PRead { cell: 0, rec, start: s, end });
            self.ds.submit(idx, tid, s, hash)?;
            self.drain();
        } else if let Some(lm) = self.low_mmq {
            if mq >= lm && hc_standard_filters(&r, &self.contig_len) { self.lo_inbox.push_back(PRead { cell: 0, rec, start: s, end }); }
        }
        Ok(true)
    }

    /// The reads (and lower-MAPQ reads) overlapping the padded span, in the cursors' order.
    fn overlapping(&mut self, ps: i64, pe: i64) -> R<(Vec<&[u8]>, Vec<&[u8]>)> {
        // every downsampling group starting at or before pe finalized, every raw read starting there decoded
        while !self.ended && (self.last_start <= pe || self.pend_min_start() <= pe) {
            self.decode()?;
        }
        while self.ready.front().is_some_and(|r| r.start <= pe) { self.held.push_back(self.ready.pop_front().unwrap()); }
        while self.lo_inbox.front().is_some_and(|r| r.start <= pe) { self.held_lo.push_back(self.lo_inbox.pop_front().unwrap()); }
        // spans only move forward: reads ending before this one are done
        while self.held.front().is_some_and(|r| r.end < ps) { self.held.pop_front(); }
        while self.held_lo.front().is_some_and(|r| r.end < ps) { self.held_lo.pop_front(); }
        let hi = self.held.iter().filter(|r| r.end >= ps && r.start <= pe).map(|r| r.rec.as_slice()).collect();
        let lo = self.held_lo.iter().filter(|r| r.end >= ps && r.start <= pe).map(|r| r.rec.as_slice()).collect();
        Ok((hi, lo))
    }

    fn pend_min_start(&self) -> i64 { self.pend.values().map(|r| r.start).min().unwrap_or(i64::MAX) }
}

/// Stage 4c totals.
#[derive(Default)]
pub struct ScoreStats { pub scorings: usize, pub overrides: usize,
                        /// --locus-metrics: per work, per shared region: samples scored, their reads, scoring ns
                        pub per: Vec<Vec<(usize, usize, u64)>> }

/// Stage 4c: each lacking cell scored against its regions' recorded haplotypes (scoreShared); the records at
/// its lacked positions become its overrides: per cell, position -> the record's VCF line.
pub fn score_all(c: &Combine, all: &[Vec<Shared>]) -> R<(Vec<BTreeMap<i64, String>>, ScoreStats)> {
    let mut st = ScoreStats::default();
    st.per = all.iter().map(|x| vec![(0, 0, 0); x.len()]).collect();
    let min_bq = match hc_arg(&c.o.hc_args, "--min-base-quality-score") { Some(v) => v.parse().map_err(|_| "--hc-args: --min-base-quality-score")?, None => 10 };
    // cells in parallel (--threads): each has its own engine and upstream-deletion state, the geno
    // settings are thread-local, and the results are gathered in cell order
    let n = c.cells.len();
    let nt = c.o.threads.min(n).max(1);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let slots: Vec<std::sync::Mutex<Option<R<CellScore>>>> = (0..n).map(|_| std::sync::Mutex::new(None)).collect();
    let work = || {
        crate::geno::set_nhap(false);
        loop {
            let ci = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if ci >= n { break; }
            crate::geno::upstream_restore((-1, Vec::new()));
            let r = score_cell(c, all, ci, min_bq);
            *slots[ci].lock().unwrap() = Some(r);
        }
        crate::geno::upstream_restore((-1, Vec::new()));
        crate::geno::set_nhap(true);
    };
    if nt <= 1 { work(); } else {
        std::thread::scope(|sc| { for _ in 0..nt { sc.spawn(|| { unsafe { sk_set_ftz() }; work() }); } });
    }
    let mut over = Vec::with_capacity(n);
    for m in slots {
        let x = m.into_inner().unwrap().unwrap_or_else(|| Err("score_all: a cell was not run".into()))?;
        st.scorings += x.scorings;
        st.overrides += x.over.len();
        for (w, v) in x.per.iter().enumerate() { for (i, y) in v.iter().enumerate() { let t = &mut st.per[w][i]; t.0 += y.0; t.1 += y.1; t.2 += y.2; } }
        over.push(x.over);
    }
    Ok((over, st))
}

extern "C" { fn sk_set_ftz(); }

/// One cell's stage 4c: its overrides, scorings and per-region (samples, reads, ns) counts.
struct CellScore { over: BTreeMap<i64, String>, scorings: usize, per: Vec<Vec<(usize, usize, u64)>> }

fn score_cell(c: &Combine, all: &[Vec<Shared>], ci: usize, min_bq: i32) -> R<CellScore> {
    let cell = &c.cells[ci];
    let mut cs = CellScore { over: BTreeMap::new(), scorings: 0, per: all.iter().map(|x| vec![(0, 0, 0); x.len()]).collect() };
    let probe = Reads::open(&cell.reads, &c.o.reference)?;
    let mut rg: Vec<String> = probe.rg_sample.keys().map(|k| String::from_utf8_lossy(k).into_owned()).collect();
    rg.sort();
    drop(probe);
    let o = crate::settings::Opts { min_bq, call_mmq: c.o.mmq, low_mmq: c.o.low_mmq.unwrap_or(-1), pairs: false, low_min: 20, max_start: 50 };
    let mut rec = crate::settings::build(&o, &rg);
    let mut ai = rec.ints("asm", 0)?;
    ai[9] = c.o.max_haplotypes;
    let l10 = rec.doubles("asm", 1)?;
    rec.0.insert("asm".into(), vec![crate::rec::i32s(&ai), crate::rec::f64s(&l10)]);
    let sp = crate::hcmain::open_source(&cell.reads, &c.o.reference, &rec, c.o.dbsnp.as_deref(), None, false)?;
    let s = unsafe { &mut *sp };
    // each cell's engine keeps its own upstream-deletion state, from empty
    let mut upstream: (i32, Vec<(i64, i64)>) = (-1, Vec::new());
    let r = (|| -> R<()> {
        for (wi, (w, shared)) in c.works.iter().zip(all).enumerate() {
            let mine: Vec<&Shared> = shared.iter().filter(|x| x.scored.contains(&ci)).collect();
            let Some(first) = mine.first() else { continue };
            // the given alleles: the union
            let mut recs = Vec::new();
            for (p, al) in &w.union {
                let r = w.refs.get(p).ok_or("union position without a reference allele")?;
                recs.push((*p, p + r.len() as i64 - 1, false, r.as_bytes().to_vec(), al.iter().map(|a| a.as_bytes().to_vec()).collect()));
            }
            crate::source::set_forced(s, crate::dbsnp::Forced::from_records(&w.contig, recs));
            let rd = Reads::open(&cell.reads, &c.o.reference)?;
            let clen = rd.tid(&w.contig).map(|t| rd.contig_len[t]).ok_or_else(|| format!("{}: not in {}", w.contig, cell.reads))?;
            let lo = (first.padded.0 - TAPE_SAFETY).max(1);
            let hi = (mine.last().unwrap().padded.1 + TAPE_SAFETY).min(clen);
            let mut cr = CellReads::new(rd, &w.contig, lo, hi, first.padded.0, c.o.mmq, c.o.low_mmq, 50)?;
            for sh in mine {
                let (hi_r, lo_r) = cr.overlapping(sh.padded.0, sh.padded.1)?;
                crate::geno::upstream_restore(upstream.clone());
                let t_sc = std::time::Instant::now();
                let text = crate::source::score_region(s, &w.contig, sh.span, sh.padded, &hi_r, &lo_r, sh.rec.as_ref().map(|x| x.haps.as_slice()));
                upstream = crate::geno::upstream_save();
                let text = text?;
                cs.scorings += 1;
                let pr = &mut cs.per[wi][sh.id];
                pr.0 += 1; pr.1 += hi_r.len(); pr.2 += t_sc.elapsed().as_nanos() as u64;
                for line in text.lines() {
                    let p: i64 = line.split('\t').nth(1).and_then(|x| x.parse().ok()).ok_or("a record without POS")?;
                    if sh.loci.contains(&p) && cell.lack.contains(&p) && !cs.over.contains_key(&p) {
                        cs.over.insert(p, line.to_string());
                    }
                }
            }
        }
        Ok(())
    })();
    crate::source::rs_close(sp);
    r?;
    Ok(cs)
}

/// 3c's check: the overrides against Java's stage5.override.SAMPLE.vcf. Returns a summary line.
pub fn check_overrides(c: &Combine, over: &[BTreeMap<i64, String>], dir: &str) -> R<String> {
    let (mut same, mut diff, mut only_r, mut only_j, mut shown) = (0, 0, 0, 0, 0);
    for (cell, mine) in c.cells.iter().zip(over) {
        let path = format!("{}/stage5.override.{}.vcf", dir, cell.sample);
        let text = std::fs::read_to_string(&path).map_err(|e| format!("{}: {}", path, e))?;
        let mut java: BTreeMap<i64, &str> = BTreeMap::new();
        for l in text.lines().filter(|l| !l.starts_with('#')) {
            let p: i64 = l.split('\t').nth(1).and_then(|x| x.parse().ok()).ok_or("override without POS")?;
            java.insert(p, l);
        }
        for (p, l) in mine {
            match java.get(p) {
                None => only_r += 1,
                Some(j) if *j == l.as_str() => same += 1,
                Some(j) => {
                    diff += 1;
                    if shown < 8 { shown += 1; eprintln!("OVERDIFF {} {}\n  java {}\n  rust {}", cell.sample, p, j, l); }
                }
            }
        }
        only_j += java.keys().filter(|p| !mine.contains_key(p)).count();
        if shown < 8 {
            for p in java.keys().filter(|p| !mine.contains_key(p)).take(2) { shown += 1; eprintln!("OVERJAVA {} {}: {}", cell.sample, p, java[p]); }
        }
    }
    Ok(format!("overrides: {} identical, {} differ, {} only in Rust, {} only in Java", same, diff, only_r, only_j))
}
