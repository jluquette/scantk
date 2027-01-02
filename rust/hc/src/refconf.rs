//! The inactive-region path of HaplotypeCallerEngine in Rust (piece D, docs/notes/rust-hc.md):
//! referenceModelForNoVariation, i.e. AssemblyBasedCallerUtils.finalizeRegion (GATK's read clipping,
//! sort and overlapping-mate quality fix), filterNonPassingReads and
//! ReferenceConfidenceModel.calculateRefConfidence (one reference record per position: AD, DP, GQ, PL),
//! plus scantk's AD_MMQn/DP_MMQn counts from the lower-MAPQ reads (ScantkLowMq.addRef).
//!
//! Every step mirrors the GATK 4.7.0.0 / htsjdk 5.0.0 source it names, including the parts that
//! look odd (CigarBuilder's reordering, the per-read indel cache that is filled at the first
//! position a read is asked about). Supported setup: one sample, ploidy 2, --dont-use-soft-clipped-bases,
//! no --soft-clip-low-quality-ends, no error correction, no pileup detection (Java checks it).
use crate::activity::Consts;
use crate::bam::{Rec, D, EQ, H, I, M, N, S, X};
use std::cmp::Ordering;
use std::collections::HashMap;

/// Values for the reference model from the JVM (GATK's own objects; see ScantkHC.rustRefConsts).
pub struct RcConsts {
    pub indel_gl: Vec<[f64; 3]>,  // ReferenceConfidenceModel.getIndelPLs(2, n).getAsVector(), n = 0..=40
    pub min_tail_qual: u8,        // minBaseQualityScore - 1
    pub mq_threshold: i32,        // --mapping-quality-threshold-for-genotyping (filterNonPassingReads)
    pub low_scoring_min: i32,     // ScantkLowMq's scoring threshold for the lower-MAPQ reads
    pub half_pcr_qual: i32,       // FragmentUtils.HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL
    pub base_qual_threshold: u8,  // ReferenceConfidenceModel.BASE_QUAL_THRESHOLD (6)
    pub indel_size: i64,          // --indel-size-to-eliminate-in-ref-model (10)
    pub max_indel_informative: usize, // MAX_N_INDEL_INFORMATIVE_READS (40)
    pub read_length_threshold: i64,   // HaplotypeCallerEngine.READ_LENGTH_FILTER_THRESHOLD (10)
    pub correct_overlap: bool,    // !--do-not-correct-overlapping-base-qualities
    pub intersect: Vec<u8>,       // Nucleotide.intersect(a, b) as 256 x 256
    pub pairs: bool,              // --count-pairs-once (ScantkPairs.ON)
    pub low_mmq: i32,             // 4g: the AD_MMQn/DP_MMQn key's n (-1: no lower-MAPQ branch)
}

impl RcConsts {
    /// rs_set_rc_consts' input: the indel PLs (3 per count), 10 ints, the 256 x 256 intersect table.
    pub fn from_parts(d: &[f64], b: &[i32], t: &[u8]) -> RcConsts {
        let indel_gl: Vec<[f64; 3]> = d.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        RcConsts {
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
            pairs: b[8] != 0,
            low_mmq: b[9],
        }
    }
}

fn consumes_ref(op: u8) -> bool { matches!(op, M | D | N | EQ | X) }
fn consumes_read(op: u8) -> bool { matches!(op, M | I | S | EQ | X) }
fn is_clip(op: u8) -> bool { op == S || op == H }
fn on_genome(op: u8) -> bool { matches!(op, M | EQ | X | D) }

const PAIRED: u16 = 0x1;
const MUNMAP: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MREVERSE: u16 = 0x20;

/// A read being clipped (GATKRead's fields that the clipping and the reference model use).
#[derive(Clone)]
pub struct WRead {
    pub name: Vec<u8>,
    flag: u16,
    pub mapq: u8,
    tid: i32,
    mtid: i32,
    mpos1: i64,     // SAMRecord.getMateAlignmentStart (0: none)
    isize: i32,
    unmapped: bool,
    pub start: i64, // 1-based alignment start
    pub cigar: Vec<(u8, u32)>,
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    indel_cache: Option<Vec<bool>>,
    pub src: u32,   // the record it came from (caller's numbering)
    pub qoff: u32,  // offset of bases[0] in that record's bases (left hard clips)
}

impl WRead {
    pub fn from_rec(r: &Rec) -> WRead {
        let n = r.l_seq();
        WRead {
            name: r.name().to_vec(), flag: r.flag(), mapq: r.mapq(), tid: r.tid(), mtid: r.mtid(), mpos1: r.mstart(),
            isize: r.isize(), unmapped: false, start: r.start(), cigar: r.cigar().collect(),
            bases: (0..n).map(|i| r.base(i)).collect(), quals: r.qual().to_vec(), indel_cache: None, src: 0, qoff: 0,
        }
    }
    /// A read as Java hands it over (ScantkRefConf): no name, mate on the same contig (only its start is used).
    pub fn from_parts(start: i64, flag: u16, mapq: u8, mpos1: i64, isize: i32, cigar: Vec<(u8, u32)>, bases: Vec<u8>,
                      quals: Vec<u8>) -> WRead {
        WRead {
            name: Vec::new(), flag, mapq, tid: 0, mtid: if mpos1 > 0 { 0 } else { -1 }, mpos1, isize,
            unmapped: flag & 0x4 != 0, start, cigar, bases, quals, indel_cache: None, src: 0, qoff: 0,
        }
    }
    pub fn len(&self) -> usize { self.bases.len() }
    pub fn flag(&self) -> u16 { self.flag }
    /// AlignmentUtils.unclippedReadLength: length without soft clips.
    pub fn unclipped_len(&self) -> usize {
        self.bases.len() - self.cigar.iter().filter(|e| e.0 == S).map(|e| e.1 as usize).sum::<usize>()
    }
    /// ReadFilterLibrary.MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE
    pub fn mate_same_contig_or_unmapped(&self) -> bool {
        !self.paired() || self.mate_unmapped() || (!self.unmapped && self.tid == self.mtid)
    }
    fn paired(&self) -> bool { self.flag & PAIRED != 0 }
    fn reverse(&self) -> bool { self.flag & REVERSE != 0 }
    /// SAMRecordToGATKReadAdapter.mateIsUnmapped (paired reads only)
    fn mate_unmapped(&self) -> bool { self.flag & MUNMAP != 0 || self.mtid < 0 || self.mpos1 == 0 }
    /// GATKRead.getStart / getEnd (0 when unmapped)
    pub fn gstart(&self) -> i64 { if self.unmapped { 0 } else { self.start } }
    pub fn gend(&self) -> i64 {
        if self.unmapped { return 0; }
        let rl: i64 = self.cigar.iter().filter(|e| consumes_ref(e.0)).map(|e| e.1 as i64).sum();
        self.start + rl - 1
    }
    /// GATKRead.getMateStart
    fn mate_start(&self) -> i64 { if self.mate_unmapped() { 0 } else { self.mpos1 } }
    /// htsjdk getSoftStart: leading soft clips (after any hard clips) moved back
    fn soft_start(&self) -> i64 {
        let mut s = self.start;
        for &(op, l) in &self.cigar {
            if op == S { s -= l as i64; } else if op != H { break; }
        }
        s
    }
    /// ReadUtils.emptyRead
    /// The read realigned (AlignmentUtils.createReadAlignedToRef's copy): new start and CIGAR (BAM codes).
    pub fn realigned(&self, start: i64, cigar: Vec<(u8, u32)>) -> WRead {
        let mut w = self.clone();
        w.start = start;
        w.cigar = cigar;
        w.indel_cache = None;
        w
    }
    fn empty(self) -> WRead {
        let mut e = self;
        e.unmapped = true;
        e.mapq = 0;
        e.cigar.clear();
        e.bases.clear();
        e.quals.clear();
        e
    }
}

/// CigarBuilder(removeDeletionsAtEnds = true), add and make, as GATK writes them.
struct CigarBuilder { el: Vec<(u8, u32)>, last: Option<u8> }

impl CigarBuilder {
    fn new() -> CigarBuilder { CigarBuilder { el: Vec::new(), last: None } }
    fn add(&mut self, op: u8, len: u32) {
        if len == 0 { return; }
        if op == D {
            match self.last {
                None => return,
                Some(l) if is_clip(l) => return,
                Some(I) if self.el.len() == 1 || is_clip(self.el[self.el.len() - 2].0) => return,
                _ => {}
            }
        }
        let n = self.el.len();
        if Some(op) == self.last {
            self.el[n - 1].1 += len;
        } else if self.last.is_none() {
            self.el.push((op, len));
            self.last = Some(op);
        } else if is_clip(op) {
            let last = self.last.unwrap();
            if !consumes_read(last) && !is_clip(last) {
                self.el[n - 1] = (op, len);
                self.last = Some(op);
            } else if self.last_two_del_ins() {
                self.el[n - 2] = self.el[n - 1];
                self.el[n - 1] = (op, len);   // (GATK leaves lastOperator as the insertion here)
            } else {
                self.el.push((op, len));
                self.last = Some(op);
            }
        } else if op == D && self.last == Some(I) {
            if n > 1 && self.el[n - 2].0 == D {
                self.el[n - 2].1 += len;
            } else {
                self.el.insert(n - 1, (op, len));
            }
        } else {
            self.el.push((op, len));
            self.last = Some(op);
        }
    }
    fn last_two_del_ins(&self) -> bool {
        self.last == Some(I) && self.el.len() > 1 && self.el[self.el.len() - 2].0 == D
    }
    fn make(mut self) -> Vec<(u8, u32)> {
        if self.last == Some(D) {
            self.el.pop();
        } else if self.last_two_del_ins() {
            let n = self.el.len();
            self.el.remove(n - 2);
        }
        self.el
    }
}

/// CigarUtils.clipCigar(cigar, start, stop, HARD_CLIP)
fn clip_cigar(c: &[(u8, u32)], start: i64, stop: i64) -> Vec<(u8, u32)> {
    let clip_left = start == 0;
    let mut b = CigarBuilder::new();
    let mut es: i64 = 0;
    for &(op, len) in c {
        if op == H { b.add(H, len); continue; }
        let ee = es + if consumes_read(op) { len as i64 } else { 0 };
        if ee <= start || es >= stop {
            if consumes_read(op) || (es != start && es != stop) { b.add(op, len); }
        } else {
            let unclipped = if clip_left { ee - stop } else { start - es };
            let clipped = len as i64 - unclipped;
            if unclipped <= 0 {
                if consumes_read(op) { b.add(H, len); }
            } else if clip_left {
                b.add(H, clipped as u32);
                b.add(op, unclipped as u32);
            } else {
                b.add(op, unclipped as u32);
                b.add(H, clipped as u32);
            }
        }
        es = ee;
    }
    b.make()
}

/// CigarUtils.alignmentStartShift
fn alignment_start_shift(c: &[(u8, u32)], n_clipped: i64) -> i64 {
    let mut shift = 0i64;
    let mut es = 0i64;
    for &(op, len) in c {
        if op == H { continue; }
        let ee = es + if consumes_read(op) { len as i64 } else { 0 };
        if ee <= n_clipped {
            if consumes_ref(op) { shift += len as i64; }
        } else if es < n_clipped {
            if consumes_ref(op) { shift += n_clipped - es; }
            break;
        }
        es = ee;
    }
    shift
}

/// ReadUtils.getReadIndexForReferenceCoordinate(alignmentStart, cigar, refCoord): (index, operator)
fn read_index_for_ref(a_start: i64, c: &[(u8, u32)], coord: i64) -> Option<(i64, u8)> {
    if coord < a_start { return None; }
    let (mut last_read, mut last_ref) = (0i64, a_start);
    for &(op, len) in c {
        let first_read = last_read;
        let first_ref = last_ref;
        if consumes_read(op) { last_read += len as i64; }
        if consumes_ref(op) || op == S { last_ref += len as i64; }
        if first_ref <= coord && coord < last_ref {
            return Some((first_read + if consumes_read(op) { coord - first_ref } else { 0 }, op));
        }
    }
    None
}

/// ClippingOp.applyHardClipBases
fn apply_hard_clip(r: WRead, start: i64, stop: i64) -> WRead {
    let new_len = r.len() as i64 - (stop - start + 1);
    if new_len == 0 { return r.empty(); }
    let copy_start = if start == 0 { (stop + 1) as usize } else { 0 };
    let mut c = r;
    let cigar = if c.unmapped { Vec::new() } else { clip_cigar(&c.cigar, start, stop + 1) };
    if start == 0 && !c.unmapped {
        c.start += alignment_start_shift(&c.cigar, stop + 1);
    }
    c.cigar = cigar;
    if copy_start > 0 {
        c.bases.drain(..copy_start);
        c.quals.drain(..copy_start);
    }
    c.bases.truncate(new_len as usize);
    c.quals.truncate(new_len as usize);
    if start == 0 { c.qoff += (stop + 1) as u32; }
    c
}

/// ReadClipper.clipRead(HARDCLIP_BASES) with these operations (none: the read itself).
fn clip_read(r: WRead, ops: &[(i64, i64)]) -> WRead {
    if ops.is_empty() { return r; }
    let mut c = r;
    for &(s, e) in ops {
        let l = c.len() as i64;
        if s < l {
            let e = if e >= l { l - 1 } else { e };
            c = apply_hard_clip(c, s, e);
        }
    }
    if c.len() == 0 { return c.empty(); }
    c
}

fn hard_clip_soft_clipped(r: WRead) -> WRead {
    if r.len() == 0 { return r; }
    let (mut ri, mut cut_left, mut cut_right, mut right_tail) = (0i64, -1i64, -1i64, false);
    for &(op, l) in &r.cigar {
        if op == S {
            if right_tail { cut_right = ri; } else { cut_left = ri + l as i64 - 1; }
        } else if op != H {
            right_tail = true;
        }
        if consumes_read(op) { ri += l as i64; }
    }
    let mut ops = Vec::new();
    if cut_right >= 0 { ops.push((cut_right, r.len() as i64 - 1)); }
    if cut_left >= 0 { ops.push((0, cut_left)); }
    clip_read(r, &ops)
}

fn hard_clip_low_qual_ends(r: WRead, q: u8) -> WRead {
    if r.len() == 0 { return r; }
    let l = r.len() as i64;
    let mut right = l - 1;
    while right >= 0 && (r.quals[right as usize] as i8) <= q as i8 { right -= 1; }
    let mut left = 0i64;
    while left < l && (r.quals[left as usize] as i8) <= q as i8 { left += 1; }
    if left > right { return r.empty(); }
    let mut ops = Vec::new();
    if right < l - 1 { ops.push((right + 1, l - 1)); }
    if left > 0 { ops.push((0, left - 1)); }
    clip_read(r, &ops)
}

/// ReadClipper.clipByReferenceCoordinates(refStart, refStop, HARDCLIP_BASES); Err: GATK would throw.
fn clip_by_ref(r: WRead, ref_start: i64, ref_stop: i64) -> Result<WRead, String> {
    if r.len() == 0 { return Ok(r); }
    let (start, stop);
    if ref_start < 0 {
        start = 0;
        match read_index_for_ref(r.soft_start(), &r.cigar, ref_stop) {
            Some((i, op)) => stop = i - if consumes_read(op) { 0 } else { 1 },
            None => return Err(format!("{}: no read index at {} (GATK: NullPointerException)", String::from_utf8_lossy(&r.name), ref_stop)),
        }
    } else {
        start = read_index_for_ref(r.soft_start(), &r.cigar, ref_start).map(|x| x.0).unwrap_or(-1);
        stop = r.len() as i64 - 1;
    }
    if start == -1 || stop == -1 { return Ok(r); }
    let l = r.len() as i64;
    if start < 0 || stop > l - 1 || start > stop || (start > 0 && stop < l - 1) {
        return Err(format!("{}: bad clip {}-{} (GATK throws)", String::from_utf8_lossy(&r.name), start, stop));
    }
    Ok(clip_read(r, &[(start, stop)]))
}

fn hard_clip_both_ends(r: WRead, left: i64, right: i64) -> Result<WRead, String> {
    if r.len() == 0 || left == right { return Ok(r.empty()); }
    let lt = clip_by_ref(r, right, -1)?;
    // (GATK empties the unclipped read here; the right clip kept its start, and empty reads are dropped)
    if left > lt.gend() { return Ok(lt.empty()); }
    clip_by_ref(lt, -1, left)
}

/// ReadClipper.hardClipToRegion
fn hard_clip_to_region(r: WRead, s: i64, e: i64) -> Result<WRead, String> {
    let (a, b) = (r.gstart(), r.gend());
    if a <= e && b >= s {
        if a < s && b > e { hard_clip_both_ends(r, s - 1, e + 1) }
        else if a < s { clip_by_ref(r, -1, s - 1) }
        else if b > e { clip_by_ref(r, e + 1, -1) }
        else { Ok(r) }
    } else {
        Ok(r.empty())
    }
}

/// ReadUtils.hasWellDefinedFragmentSize
fn well_defined_fragment(r: &WRead) -> bool {
    if r.isize == 0 || !r.paired() { return false; }
    if r.unmapped || r.mate_unmapped() { return false; }
    if r.reverse() == (r.flag & MREVERSE != 0) { return false; }
    if r.reverse() { r.gend() > r.mate_start() } else { r.gstart() <= r.mate_start() + r.isize as i64 }
}

/// ReadUtils.getAdaptorBoundary (None: CANNOT_COMPUTE_ADAPTOR_BOUNDARY)
fn adaptor_boundary(r: &WRead) -> Option<i64> {
    if !well_defined_fragment(r) { return None; }
    Some(if r.reverse() { r.mate_start() - 1 } else { r.gstart() + (r.isize as i64).abs() })
}

fn hard_clip_adaptor(r: WRead) -> Result<WRead, String> {
    match adaptor_boundary(&r) {
        Some(b) if b >= r.gstart() && b <= r.gend() => {
            if r.reverse() { clip_by_ref(r, -1, b) } else { clip_by_ref(r, b, -1) }
        }
        _ => Ok(r.clone()),
    }
}

/// ReadCoordinateComparator (one contig; the reads are mapped)
pub fn compare(a: &WRead, b: &WRead) -> Ordering {
    let c = a.tid.cmp(&b.tid).then(a.gstart().cmp(&b.gstart()));
    if c != Ordering::Equal { return c; }
    if a.reverse() != b.reverse() { return if a.reverse() { Ordering::Greater } else { Ordering::Less }; }
    let c = a.name.cmp(&b.name).then(a.flag.cmp(&b.flag)).then(a.mapq.cmp(&b.mapq));
    if c != Ordering::Equal { return c; }
    if a.paired() && b.paired() {
        let mref = |r: &WRead| if r.mate_unmapped() { -1 } else { r.mtid };
        let c = mref(a).cmp(&mref(b)).then(a.mate_start().cmp(&b.mate_start()));
        if c != Ordering::Equal { return c; }
    }
    a.isize.cmp(&b.isize)
}

/// FragmentUtils.adjustQualsOfOverlappingPairedFragments(pair, true, empty, empty)
fn adjust_overlap(reads: &mut [WRead], left: usize, right: usize, half: i32) {
    let in_order = reads[left].soft_start() < reads[right].soft_start();
    let (fi, si) = if in_order { (left, right) } else { (right, left) };
    let (first, second) = (&reads[fi], &reads[si]);
    if first.gend() < second.gstart() || first.tid != second.tid { return; }
    let (off, op) = match read_index_for_ref(first.soft_start(), &first.cigar, second.gstart()) {
        Some(x) => x,
        None => return,
    };
    if is_clip(op) { return; }
    let ix = |r: &WRead, p: i64| read_index_for_ref(r.soft_start(), &r.cigar, p).map(|x| x.0).unwrap_or(-1);
    let first_end = ix(first, first.gend());
    let second_end = ix(second, second.gend());
    let second_off = ix(second, second.gstart());
    let n = (first_end - off).min(second_end - second_off) + 1;
    let (mut fq, mut sq) = (first.quals.clone(), second.quals.clone());
    for i in 0..n.max(0) {
        let (a, b) = ((off + i) as usize, (second_off + i) as usize);
        if first.bases[a] == second.bases[b] {
            fq[a] = (fq[a] as i8 as i32).min(half) as u8;
            sq[b] = (sq[b] as i8 as i32).min(half) as u8;
        } else {
            fq[a] = 0;
            sq[b] = 0;
        }
    }
    reads[fi].quals = fq;
    reads[si].quals = sq;
}

/// finalizeRegion (as configured above) on the region's reads, then the given filterNonPassingReads.
/// min_mq None: finalizeRegion only (an active region; HaplotypeCallerEngine filters later).
pub fn finalize(reads: Vec<WRead>, pad_s: i64, pad_e: i64, k: &RcConsts, min_mq: Option<i32>) -> Result<Vec<WRead>, String> {
    let mut out = Vec::with_capacity(reads.len());
    for orig in reads {
        let t = hard_clip_soft_clipped(orig);
        let r = hard_clip_low_qual_ends(t, k.min_tail_qual);
        // HardClipAndPossiblyAddToCollection
        if !(r.gstart() <= r.gend() && !r.unmapped) { continue; }
        let a = hard_clip_adaptor(r)?;
        let cigar_read_len: u64 = a.cigar.iter().filter(|e| consumes_read(e.0)).map(|e| e.1 as u64).sum();
        if a.len() == 0 || cigar_read_len == 0 { continue; }
        let (a_s, a_e) = (a.gstart(), a.gend());
        let b = hard_clip_to_region(a, pad_s, pad_e)?;
        if b.gstart() <= b.gend() && b.len() > 0 && a_s <= pad_e && pad_s <= a_e {
            out.push(b);
        }
    }
    out.sort_by(compare);
    if k.correct_overlap {
        // FragmentCollection.create(reads).getOverlappingPairs()
        let mut names: HashMap<Vec<u8>, usize> = HashMap::new();
        let mut pairs = Vec::new();
        for i in 0..out.len() {
            let r = &out[i];
            if !r.paired() || r.mate_unmapped() || r.mate_start() == 0 || r.mate_start() > r.gend() { continue; }
            match names.remove(&r.name) {
                Some(j) => pairs.push((j, i)),
                None => { names.insert(r.name.clone(), i); }
            }
        }
        for (j, i) in pairs { adjust_overlap(&mut out, j, i, k.half_pcr_qual); }
    }
    let Some(min_mq) = min_mq else { return Ok(out) };
    // HaplotypeCallerEngine.filterNonPassingReads (unclippedReadLength: the length less soft clips)
    out.retain(|r| {
        let soft: i64 = r.cigar.iter().filter(|e| e.0 == S).map(|e| e.1 as i64).sum();
        !(r.len() as i64 - soft < k.read_length_threshold
            || (r.mapq as i32) < min_mq
            || !(!r.paired() || r.mate_unmapped() || r.mtid == r.tid))
    });
    Ok(out)
}

/// One read in the reference-model pileup.
struct Cur {
    r: usize,
    ci: usize,
    ref_at: i64,
    read_at: usize,
    modoff: usize,   // getCigarModifiedOffset's sum over the elements before ci
    end: i64,
    adaptor: Option<(bool, i64)>,
}

impl Cur {
    fn new(i: usize, r: &WRead) -> Cur {
        let end = r.gend();
        // LocusIteratorByState: ReadUtils.isBaseInsideAdaptor (boundary; fragment length > 100 (signed): never)
        let adaptor = match adaptor_boundary(r) {
            Some(b) if r.isize <= 100 => Some((r.reverse(), b)),
            _ => None,
        };
        let mut c = Cur { r: i, ci: 0, ref_at: r.start, read_at: 0, modoff: 0, end, adaptor };
        c.skip_non_ref(&r.cigar);
        c
    }
    fn step(&mut self, c: &[(u8, u32)]) {
        let (op, l) = c[self.ci];
        if consumes_read(op) { self.read_at += l as usize; }
        if consumes_ref(op) { self.ref_at += l as i64; }
        if consumes_ref(op) || op == S { self.modoff += l as usize; }
        self.ci += 1;
    }
    fn skip_non_ref(&mut self, c: &[(u8, u32)]) {
        while self.ci < c.len() && !consumes_ref(c[self.ci].0) { self.step(c); }
    }
    fn seek(&mut self, p: i64, c: &[(u8, u32)]) {
        while self.ci < c.len() {
            if p < self.ref_at + c[self.ci].1 as i64 { return; }
            self.step(c);
            self.skip_non_ref(c);
        }
    }
}

/// One reference record: AD (ref, non-ref), DP, GQ, PL.
#[derive(Clone, Copy, Default)]
pub struct RefRec { pub ad: [i32; 2], pub dp: i32, pub gq: i32, pub pl: [i32; 3] }

fn java_round(a: f64) -> i64 {
    let f = a.floor();
    (if a - f >= 0.5 { f + 1.0 } else { f }) as i64
}

fn as_pls(gl: &[f64; 3]) -> [i32; 3] {
    let max = gl.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let mut o = [0; 3];
    for i in 0..3 { o[i] = java_round((-10.0 * (gl[i] - max)).min(i32::MAX as f64)) as i32; }
    o
}

/// GenotypeLikelihoods.getGQLog10FromLikelihoods(0, gl); None where GATK would normalize (never expected).
fn gq_log10_hom_ref(gl: &[f64; 3]) -> Option<f64> {
    let mut q = f64::NEG_INFINITY;
    for i in 1..3 { if gl[i] >= q { q = gl[i]; } }
    let q = gl[0] - q;
    if q < 0.0 { None } else { Some(-1.0 * q) }
}

fn gq_from_pls(p: &[i32; 3]) -> i32 {
    let (mut first, mut second) = (p[0], p[1]);
    if first > second { second = first; first = p[1]; }
    let c = p[2];
    if c < second {
        if c <= first { second = first; first = c; } else { second = c; }
    }
    second - first
}

/// AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne (deletions padded with '-' and quality 0)
fn aligned_one_to_one(r: &WRead) -> (Vec<u8>, Vec<u8>) {
    if !r.cigar.iter().any(|e| e.0 == I || e.0 == D) { return (r.bases.clone(), r.quals.clone()); }
    let (mut b, mut q) = (Vec::new(), Vec::new());
    let mut lit = 0usize;
    for &(op, l) in &r.cigar {
        let l = l as usize;
        if consumes_read(op) {
            if consumes_ref(op) {
                b.extend_from_slice(&r.bases[lit..lit + l]);
                q.extend_from_slice(&r.quals[lit..lit + l]);
            }
            lit += l;
        } else if consumes_ref(op) {
            for _ in 0..l { b.push(b'-'); q.push(0); }
        }
    }
    (b, q)
}

impl RcConsts {
    fn mismatch(&self, read_base: u8, ref_base: u8) -> bool {
        self.intersect[read_base as usize * 256 + ref_base as usize] == 0 && read_base != b'-'
    }

    /// ReferenceConfidenceModel.readHasNoPlausibleIdealsOfSize, with GATK's per-read cache.
    fn no_plausible_indels(&self, r: &mut WRead, read_start: i64, refb: &[u8], ref_start: i64) -> bool {
        if r.indel_cache.is_none() {
            let max = self.indel_size;
            let (rb, rq) = aligned_one_to_one(r);
            let mut bits = vec![false; rb.len().max(r.len()) + 2];
            let rlen = r.len() as i64;
            let reflen = refb.len() as i64;
            if !(rlen - read_start < max) && !(reflen - ref_start < max) {
                let secondary = rlen - max;
                let rbl = rb.len() as i64;
                if rbl - read_start > max {
                    let (last, ref_shorter) = if rbl < reflen - ref_start + read_start + 1 {
                        (rbl - max, false)
                    } else {
                        (reflen - ref_start + read_start - max + 1, true)
                    };
                    // calculateBaselineMMQualities
                    let n = (rbl - read_start).min(reflen - ref_start);
                    let mut base = vec![0i32; n.max(0) as usize];
                    let mut sum = 0i32;
                    for i in (0..n).rev() {
                        let (a, b) = ((read_start + i) as usize, (ref_start + i) as usize);
                        if self.mismatch(rb[a], refb[b]) { sum += rq[a] as i8 as i32; }
                        base[i as usize] = sum;
                    }
                    for size in 1..=max {
                        for &ins in &[false, true] {
                            // traverseEndOfReadForIndelMismatches
                            let global = base[0];
                            let mut qs = 0i32;
                            let il = if ins { size } else { 0 };
                            let dl = if ins { 0 } else { size };
                            let nb = (rbl - read_start - il).min(reflen - ref_start - dl);
                            let (mut ro, mut fo) = (nb + il - 1, nb + dl - 1);
                            while ro >= 0 && fo >= 0 {
                                let a = (read_start + ro) as usize;
                                if self.mismatch(rb[a], refb[(ref_start + fo) as usize]) {
                                    qs += rq[a] as i8 as i32;
                                    if qs > global { break; }
                                }
                                let site = ro.min(fo);
                                let at = read_start + site;
                                if rb[at as usize] != b'-' && at < last && at <= secondary && base[site as usize] >= qs {
                                    bits[at as usize] = true;
                                }
                                ro -= 1;
                                fo -= 1;
                            }
                        }
                    }
                    let flip_to = if last <= secondary { last } else { secondary + 1 };
                    for i in 0..flip_to.max(0) as usize {
                        if i >= bits.len() { bits.resize(i + 1, false); }
                        bits[i] = !bits[i];
                    }
                    if last <= secondary && ref_shorter && last >= 1 {
                        bits[(last - 1) as usize] = false;
                    }
                }
            }
            r.indel_cache = Some(bits);
        }
        let c = r.indel_cache.as_ref().unwrap();
        read_start >= 0 && (read_start as usize) < c.len() && c[read_start as usize]
    }
}

/// calculateRefConfidence over span (1-based, inclusive) for the finalized, filtered reads; ref is the
/// padded span's reference (ref[0] at pad_s). With `full` false, only AD (ScantkLowMq.refVsAny).
pub fn ref_confidence(reads: &mut [WRead], span_s: i64, span_e: i64, pad_s: i64, refb: &[u8], c: &Consts,
                      k: &RcConsts, full: bool, out: &mut Vec<RefRec>) -> Result<(), String> {
    let mut window: Vec<Cur> = Vec::new();
    let mut next = 0usize;   // reads are sorted by start; LocusIteratorByState's order is theirs
    for p in span_s..=span_e {
        while next < reads.len() && reads[next].start <= p {
            let cur = Cur::new(next, &reads[next]);
            if cur.end >= p { window.push(cur); }
            next += 1;
        }
        window.retain(|w| w.end >= p);
        let ref_off = p - pad_s;
        let ref_base = refb[ref_off as usize];
        let mut gl = [0.0f64; 3];
        let (mut nref, mut nalt, mut read_count) = (0i32, 0i32, 0i64);
        let mut n_inf = 0usize;
        let mut capped = false;
        for w in window.iter_mut() {
            let r = &mut reads[w.r];
            if w.ref_at > p { continue; }
            w.seek(p, &r.cigar);
            if w.ci >= r.cigar.len() { continue; }
            let (op, len) = r.cigar[w.ci];
            if op == N { continue; }
            if let Some((rev, b)) = w.adaptor {
                if if rev { p <= b } else { p >= b } { continue; }
            }
            let in_el = (p - w.ref_at) as usize;
            let is_del = op == D;
            let at_end = in_el == len as usize - 1;
            let cig = &r.cigar;
            let ci = w.ci;
            let next_on_genome = || -> Option<u8> {
                let mut j = ci + 1;
                while j < cig.len() { let o = cig[j].0; if on_genome(o) { return Some(o); } j += 1; }
                None
            };
            let before_del_start = !is_del && at_end && next_on_genome() == Some(D);
            let before_ins = at_end && ci + 1 < cig.len() && cig[ci + 1].0 == I;
            let qual = if is_del { c.del_qual } else { r.quals[w.read_at + in_el] };
            if !(qual as i8 <= k.base_qual_threshold as i8 && !is_del) {
                let base = if is_del { b'D' } else { r.bases[w.read_at + in_el] };
                let is_alt = base != ref_base || is_del;
                read_count += 1;
                let e = qual as f64 * -0.1;
                let (refl, nonrefl) = if is_alt {
                    nalt += 1;
                    (e + c.log10_one_third, c.qual_to_prob_log10[qual as usize])
                } else {
                    nref += 1;
                    (c.qual_to_prob_log10[qual as usize], e + c.log10_one_third)
                };
                if full {
                    gl[0] += 1.0 * (refl + c.log10_ploidy);
                    gl[2] += 1.0 * (nonrefl + c.log10_ploidy);
                    gl[1] += 1.0 * c.approx_log10_sum_log10(refl + c.log10_1, nonrefl + c.log10_1);
                }
            }
            if full && !capped && !(before_del_start || before_ins || is_del) {
                let off = (w.modoff + in_el) as i64;
                if k.no_plausible_indels(r, off, refb, ref_off) {
                    n_inf += 1;
                    if n_inf > k.max_indel_informative { capped = true; }
                }
            }
        }
        let mut rec = RefRec { ad: [nref, nalt], dp: nref + nalt, ..Default::default() };
        if full {
            let den = read_count as f64 * c.log10_ploidy;
            for g in gl.iter_mut() { *g -= den; }
            let snp = [gl[0], gl[1].min(gl[0]), gl[2].min(gl[0])];
            let n_inf = n_inf.min(k.max_indel_informative);
            let indel = k.indel_gl[n_inf];
            let gi = gq_log10_hom_ref(&indel).ok_or("indel GQ needs normalization")?;
            let gs = gq_log10_hom_ref(&snp).ok_or("SNP GQ needs normalization")?;
            let chosen = if gi > gs { indel } else { snp };
            rec.pl = as_pls(&chosen);
            rec.gq = gq_from_pls(&rec.pl);
        }
        out.push(rec);
    }
    Ok(())
}

/// LocusIteratorByState's pileup elements at successive positions, as ref_confidence walks them:
/// (read, deletion, base, base quality).
struct Piler { window: Vec<Cur>, next: usize }

impl Piler {
    fn new() -> Piler { Piler { window: Vec::new(), next: 0 } }
    fn at(&mut self, reads: &[WRead], p: i64, out: &mut Vec<(usize, bool, u8, u8)>) {
        out.clear();
        while self.next < reads.len() && reads[self.next].start <= p {
            let cur = Cur::new(self.next, &reads[self.next]);
            if cur.end >= p { self.window.push(cur); }
            self.next += 1;
        }
        self.window.retain(|w| w.end >= p);
        for w in self.window.iter_mut() {
            let r = &reads[w.r];
            if w.ref_at > p { continue; }
            w.seek(p, &r.cigar);
            if w.ci >= r.cigar.len() { continue; }
            let (op, _) = r.cigar[w.ci];
            if op == N { continue; }
            if let Some((rev, b)) = w.adaptor {
                if if rev { p <= b } else { p >= b } { continue; }
            }
            let in_el = (p - w.ref_at) as usize;
            if op == D { out.push((w.r, true, b'D', 0)); } else {
                out.push((w.r, false, r.bases[w.read_at + in_el], r.quals[w.read_at + in_el]));
            }
        }
    }
}

/// ScantkLowMq.addRefPairs' numbers at one position: refVsAny AD of the calling-MAPQ pileup (a), of it
/// once per pair (b), the names it holds twice (dup), and of both pileups together once per pair (bu).
#[derive(Clone, Copy, Default)]
pub struct PairRef { pub a: [i32; 2], pub b: [i32; 2], pub dup: i32, pub bu: [i32; 2] }

/// PairRef over span for the calling-MAPQ reads and (optional) lower-MAPQ reads, each sorted as
/// ref_confidence's; refb as ref_confidence's.
pub fn pair_ref(high: &[WRead], low: Option<&[WRead]>, span_s: i64, span_e: i64, pad_s: i64, refb: &[u8], c: &Consts,
                k: &RcConsts) -> Vec<PairRef> {
    let (mut ph, mut pl) = (Piler::new(), Piler::new());
    let (mut eh, mut el) = (Vec::new(), Vec::new());
    let mut out = Vec::with_capacity((span_e - span_s + 1) as usize);
    // refVsAny's AD over elements (set 0: high, 1: low) not dropped
    let ad = |els: &[(u8, (usize, bool, u8, u8))], keep: &[bool], refb_p: u8| -> [i32; 2] {
        let mut v = [0i32; 2];
        for (i, (_, e)) in els.iter().enumerate() {
            if !keep[i] { continue; }
            let qual = if e.1 { c.del_qual } else { e.3 };
            if qual as i8 <= k.base_qual_threshold as i8 && !e.1 { continue; }
            if e.2 != refb_p || e.1 { v[1] += 1 } else { v[0] += 1 }
        }
        v
    };
    // ScantkPairs.oncePerPair
    let once = |els: &[(u8, (usize, bool, u8, u8))]| -> Vec<bool> {
        let name = |x: &(u8, (usize, bool, u8, u8))| -> &[u8] { if x.0 == 0 { &high[x.1 .0].name } else { &low.unwrap()[x.1 .0].name } };
        let mut first: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
        let mut keep = vec![true; els.len()];
        for i in 0..els.len() {
            let o = match first.get(name(&els[i])) { None => { first.insert(name(&els[i]), i); continue; } Some(&o) => o };
            let (e, f) = (&els[i].1, &els[o].1);
            let same = e.1 == f.1 && (e.1 || e.2 == f.2);
            let (qe, qo) = (if e.1 { 0 } else { e.3 }, if f.1 { 0 } else { f.3 });
            if qe > qo { keep[o] = false; } else if qe < qo || same { keep[i] = false; } else { keep[i] = false; keep[o] = false; }
        }
        keep
    };
    for p in span_s..=span_e {
        let rb = refb[(p - pad_s) as usize];
        ph.at(high, p, &mut eh);
        let hs: Vec<(u8, (usize, bool, u8, u8))> = eh.iter().map(|&e| (0u8, e)).collect();
        let all = vec![true; hs.len()];
        let a = ad(&hs, &all, rb);
        let b = ad(&hs, &once(&hs), rb);
        let mut count: std::collections::HashMap<&[u8], i32> = std::collections::HashMap::new();
        let mut dup = 0;
        for x in &eh { let n = count.entry(&high[x.0].name).or_insert(0); *n += 1; if *n == 2 { dup += 1; } }
        let mut us = hs.clone();
        if let Some(l) = low {
            pl.at(l, p, &mut el);
            us.extend(el.iter().map(|&e| (1u8, e)));
        }
        let bu = ad(&us, &once(&us), rb);
        out.push(PairRef { a, b, dup, bu });
    }
    out
}

/// ScantkLowMq.addRefPairs on a reference record: AD and DP once per pair, and the lower-MAPQ additions
/// (AD_MMQn = AD + these) once per pair across both sets.
pub fn apply_pairs(r: &mut RefRec, pr: &PairRef) -> [i32; 2] {
    let nad = [0.max(r.ad[0] - (pr.a[0] - pr.b[0])), 0.max(r.ad[1] - (pr.a[1] - pr.b[1]))];
    r.ad = nad;
    r.dp = 0.max(r.dp - pr.dup);
    [pr.bu[0] - pr.b[0], pr.bu[1] - pr.b[1]]
}

/// AssemblyRegion.trim(span, paddedSpan)'s reads: each hard-clipped to [pad_s, pad_e], kept when not
/// empty and overlapping it, sorted (ReadCoordinateComparator; the sort is stable, as Java's). Each
/// result is (index in `reads`, the clipped read, or None where ReadClipper.hardClipToRegion returns the
/// read itself: inside the span).
pub fn trim_reads(reads: &[WRead], pad_s: i64, pad_e: i64) -> Result<Vec<(usize, Option<WRead>)>, String> {
    let mut out: Vec<(usize, Option<WRead>)> = Vec::with_capacity(reads.len());
    for (i, w) in reads.iter().enumerate() {
        let (a, b) = (w.gstart(), w.gend());
        if a <= pad_e && b >= pad_s && a >= pad_s && b <= pad_e {
            if w.len() > 0 && !w.unmapped { out.push((i, None)); }
            continue;
        }
        let r = hard_clip_to_region(w.clone(), pad_s, pad_e)?;
        if r.len() > 0 && !r.unmapped && r.gstart() <= pad_e && pad_s <= r.gend() { out.push((i, Some(r))); }
    }
    out.sort_by(|x, y| compare(x.1.as_ref().unwrap_or(&reads[x.0]), y.1.as_ref().unwrap_or(&reads[y.0])));
    Ok(out)
}

/// htslib hts_reg2bin(beg, end, 14, 5) (end exclusive).
fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    let (mut s, mut t) = (14, ((1i64 << 15) - 1) / 7);
    for l in (1..=5).rev() {
        if beg >> s == end >> s { return (t + (beg >> s)) as u16; }
        s += 3;
        t -= 1 << (3 * l);
    }
    0
}

/// A finalized read as a BAM record: the original record `o` with this read's position, CIGAR, bases
/// (the original's, from qoff) and qualities, and BI/BD cut to match (ClippingOp.applyHardClipBases).
/// None: the record has only one of BI and BD (GATK would add the other; not done here).
pub fn encode_bam(w: &WRead, o: &Rec, out: &mut Vec<u8>) -> Option<()> {
    let (bi, bd) = (o.aux(b"BI").is_some(), o.aux(b"BD").is_some());
    if bi != bd { return None; }
    let n = w.len();
    let q0 = w.qoff as usize;
    let at = out.len();
    out.extend_from_slice(&[0u8; 4]);
    let ob = o.b;
    out.extend_from_slice(&ob[4..8]);                                  // tid
    let pos = (w.start - 1) as i32;
    out.extend_from_slice(&pos.to_le_bytes());
    let rl: i64 = w.cigar.iter().filter(|e| consumes_ref(e.0)).map(|e| e.1 as i64).sum();
    let end = pos as i64 + if rl > 0 { rl } else { 1 };
    out.push(ob[12]);                                                  // l_qname
    out.push(w.mapq);
    out.extend_from_slice(&reg2bin(pos as i64, end).to_le_bytes());
    out.extend_from_slice(&(w.cigar.len() as u16).to_le_bytes());
    out.extend_from_slice(&w.flag.to_le_bytes());
    out.extend_from_slice(&(n as i32).to_le_bytes());
    out.extend_from_slice(&ob[24..36]);                                // mate tid, mate pos, isize
    out.extend_from_slice(&ob[36..36 + ob[12] as usize]);              // name + NUL
    for &(op, l) in &w.cigar { out.extend_from_slice(&((l << 4) | op as u32).to_le_bytes()); }
    let so = o.seq_off();
    let nib = |i: usize| { let b = ob[so + i / 2]; if i % 2 == 0 { b >> 4 } else { b & 0xf } };
    let mut i = 0;
    while i < n {
        let hi = nib(q0 + i);
        let lo = if i + 1 < n { nib(q0 + i + 1) } else { 0 };
        out.push((hi << 4) | lo);
        i += 2;
    }
    out.extend_from_slice(&w.quals);
    let full = o.l_seq();
    let mut p = o.aux_off();
    while p + 3 <= ob.len() {
        let (t, ty) = ([ob[p], ob[p + 1]], ob[p + 2]);
        let v = p + 3;
        let len = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => ob[v..].iter().position(|&c| c == 0)? + 1,
            b'B' => {
                let sub = ob[v];
                let cnt = u32::from_le_bytes([ob[v + 1], ob[v + 2], ob[v + 3], ob[v + 4]]) as usize;
                let wd = match sub { b'c' | b'C' => 1, b's' | b'S' => 2, _ => 4 };
                5 + cnt * wd
            }
            _ => return None,
        };
        if (t == *b"BI" || t == *b"BD") && ty == b'Z' && (q0 != 0 || n != full) {
            if len - 1 != full { return None; }
            out.extend_from_slice(&ob[p..v]);
            out.extend_from_slice(&ob[v + q0..v + q0 + n]);
            out.push(0);
        } else {
            out.extend_from_slice(&ob[p..v + len]);
        }
        p = v + len;
    }
    let bs = (out.len() - at - 4) as i32;
    out[at..at + 4].copy_from_slice(&bs.to_le_bytes());
    Some(())
}
