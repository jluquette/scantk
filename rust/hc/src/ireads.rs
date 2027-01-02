//! `--i-reads-output` (ScantkIReads and ScantkHC's I-read buffer): the reads a cell's own hc ties to an
//! indel, written as BAM with their original records plus XI:i (flags) and XE:Z (the indel events).
//!
//! Flags (ScantkIReads): 1 HAP_INDEL (the read's best haplotype, GATK's default tie-breaking, has an indel
//! event the realigned read overlaps), 2 INFORMATIVE (and the read is informative for it), 4 CIGAR_INDEL
//! (the read's own alignment has I or D; any region, active or not), 8 COMPANION (best haplotype has an
//! indel the read does not overlap, read informative). Reads are kept per contig (ScantkHC's LinkedHashMap:
//! the first flagged copy, flags and events merged across regions) and written in coordinate order.
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};

pub const HAP_INDEL: u8 = 1;
pub const INFORMATIVE: u8 = 2;
pub const CIGAR_INDEL: u8 = 4;
pub const COMPANION: u8 = 8;

/// ScantkIReads.key: name "/" (paired and second of pair ? 2 : 1) + (supplementary ? 4 : 0).
pub fn key(name: &[u8], flag: u16) -> Vec<u8> {
    let which = (if flag & 0x1 != 0 && flag & 0x80 != 0 { 2 } else { 1 }) + if flag & 0x800 != 0 { 4 } else { 0 };
    let mut k = name.to_vec();
    k.push(b'/');
    k.push(b'0' + which);
    k
}

/// One region's genotyping result: flags and events by key.
pub type Marks = HashMap<Vec<u8>, (u8, BTreeSet<String>)>;

thread_local! { static MARKS: RefCell<Option<Marks>> = const { RefCell::new(None) }; }

/// Turn recording on for the next genotyping call on this thread (ScantkIReads.begin).
pub fn begin() { MARKS.with(|m| *m.borrow_mut() = Some(HashMap::new())); }
/// The marks recorded since begin(), recording off (ScantkIReads.finish).
pub fn finish() -> Marks { MARKS.with(|m| m.borrow_mut().take().unwrap_or_default()) }
pub fn on() -> bool { MARKS.with(|m| m.borrow().is_some()) }

/// ScantkIReads.record: per sample, each kept read's best haplotype (searchBestAllele with reference-first
/// tie-breaking); `reads[s]` (name, flag, realigned start, end) parallel to `lk[s]` ([hap][read]).
pub fn record(reads: &[Vec<(&[u8], u16, i64, i64)>], lk: &[&Vec<Vec<f64>>], maps: &[Vec<crate::geno::Event>], is_ref: &[bool]) {
    MARKS.with(|m| {
        let mut g = m.borrow_mut();
        let Some(marks) = g.as_mut() else { return };
        let nh = is_ref.len();
        let prio: Vec<f64> = is_ref.iter().map(|&r| if r { 1.0 } else { 0.0 }).collect();
        let indels: Vec<Vec<&crate::geno::Event>> = maps.iter()
            .map(|mp| mp.iter().filter(|e| e.refb.len() != e.alt.len()).collect()).collect();
        for (rs, l) in reads.iter().zip(lk) {
            for (k, &(name, flag, st, en)) in rs.iter().enumerate() {
                let (b, conf) = best(l, k, nh, &prio);
                if is_ref[b] || indels[b].is_empty() { continue; }
                let informative = conf > 0.2;
                let mut hit: Vec<String> = Vec::new();
                for e in &indels[b] {
                    if st <= e.end() && en >= e.start {
                        hit.push(format!("{}:{}:{}", e.start, String::from_utf8_lossy(&e.refb), String::from_utf8_lossy(&e.alt)));
                    }
                }
                let key = key(name, flag);
                if !hit.is_empty() {
                    let x = marks.entry(key).or_insert((0, BTreeSet::new()));
                    x.0 |= HAP_INDEL | if informative { INFORMATIVE } else { 0 };
                    x.1.extend(hit);
                } else if informative {
                    marks.entry(key).or_insert((0, BTreeSet::new())).0 |= COMPANION;
                }
            }
        }
    });
}

/// AlleleLikelihoods.searchBestAllele (canBeReference) with priorities: (best allele, confidence).
fn best(l: &[Vec<f64>], k: usize, nh: usize, prio: &[f64]) -> (usize, f64) {
    let (mut b, mut sb) = (0usize, 0usize);
    let (mut bl, mut sl) = (l[0][k], f64::NEG_INFINITY);
    for a in 1..nh {
        let c = l[a][k];
        if c > bl { sb = b; b = a; sl = bl; bl = c; } else if c > sl { sb = a; sl = c; }
    }
    if bl - sl < 0.2 {
        let (mut bp, mut sp) = (prio[b], prio[sb]);
        for a in 0..nh {
            let c = l[a][k];
            if a == b || bl - c > 0.2 { continue; }
            if prio[a] > bp { sb = b; b = a; sp = bp; bp = prio[a]; } else if prio[a] > sp { sb = a; sp = prio[a]; }
        }
    }
    let lb = l[b][k];
    let ls = if sb != b { l[sb][k] } else { f64::NEG_INFINITY };
    (b, if lb == ls { 0.0 } else { lb - ls })
}

/// rank: reads before it at its start in the query it was collected from, its place in the input file when
/// `exact` (the read starts inside that query, so the query returned every read at its start)
pub struct IRead { rec: Vec<u8>, flags: u8, events: BTreeSet<String>, rank: u32, exact: bool }

/// ScantkHC's iBuffer (one contig, or one unit's part of it).
#[derive(Default)]
pub struct IReads { v: Vec<IRead>, idx: HashMap<Vec<u8>, usize> }

impl IReads {
    /// about the memory held (records; for the writer's in-flight limit)
    pub fn bytes(&self) -> usize { self.v.iter().map(|r| r.rec.len() + 64).sum() }
}

/// htsjdk's SAMRecordCoordinateComparator (mapped reads of one contig): start, forward before reverse,
/// name, flags, mapping quality, mate contig, mate start, insert size.
fn coordinate_cmp(a: &crate::bam::Rec, b: &crate::bam::Rec) -> std::cmp::Ordering {
    let rev = |r: &crate::bam::Rec| r.flag() & 0x10 != 0;
    a.start().cmp(&b.start())
        .then(rev(a).cmp(&rev(b)))
        .then(a.name().cmp(b.name()))
        .then(a.flag().cmp(&b.flag()))
        .then(a.mapq().cmp(&b.mapq()))
        .then(a.mtid().cmp(&b.mtid()))
        .then(a.mstart().cmp(&b.mstart()))
        .then(a.isize().cmp(&b.isize()))
}

fn cigar_has_indel(r: &crate::bam::Rec) -> bool { r.cigar().any(|(op, _)| op == crate::bam::I || op == crate::bam::D) }

impl IReads {

    /// ScantkHC.collectIReads for one region: its reads (BAM records, region order) and its marks.
    pub fn collect<'a>(&mut self, recs: impl Iterator<Item = (crate::bam::Rec<'a>, u32, bool)>, marks: &Marks) {
        for (r, rank, exact) in recs {
            let key = key(r.name(), r.flag());
            let mk = marks.get(&key);
            let f = mk.map_or(0, |x| x.0) | if cigar_has_indel(&r) { CIGAR_INDEL } else { 0 };
            let i = match self.idx.get(&key) {
                Some(&i) => {
                    let x = &mut self.v[i];
                    x.flags |= f;
                    if exact && !x.exact { x.rank = rank; x.exact = true; }
                    Some(i)
                }
                None if f != 0 => {
                    self.v.push(IRead { rec: r.b.to_vec(), flags: f, events: BTreeSet::new(), rank, exact });
                    self.idx.insert(key, self.v.len() - 1);
                    Some(self.v.len() - 1)
                }
                None => None,
            };
            if let (Some(i), Some(m)) = (i, mk) { self.v[i].events.extend(m.1.iter().cloned()); }
        }
    }

    /// The next unit's buffer appended (the same as collecting its regions here).
    pub fn merge(&mut self, o: IReads) {
        for (ir, key) in o.v.into_iter().zip(keys_in_order(&o.idx)) {
            match self.idx.get(&key) {
                Some(&i) => {
                    let x = &mut self.v[i];
                    x.flags |= ir.flags;
                    x.events.extend(ir.events);
                    if ir.exact && !x.exact { x.rank = ir.rank; x.exact = true; }
                }
                None => { self.v.push(ir); self.idx.insert(key, self.v.len() - 1); }
            }
        }
    }

    /// ScantkHC.flushIReads: the buffered reads as BAM records (XE:Z then XI:i appended), counts by flags,
    /// in coordinate order (ScantkHC's htsjdk writer is not presorted: it sorts with
    /// SAMRecordCoordinateComparator, stably).
    pub fn flush(&mut self, out: &mut Vec<u8>, counts: &mut [u64; 16]) {
        self.v.sort_by(|x, y| coordinate_cmp(&crate::bam::Rec::at(&x.rec).0, &crate::bam::Rec::at(&y.rec).0));
        for ir in self.v.drain(..) {
            let start = out.len();
            out.extend_from_slice(&ir.rec);
            if !ir.events.is_empty() {
                out.extend_from_slice(b"XEZ");
                let ev: Vec<&str> = ir.events.iter().map(|s| s.as_str()).collect();
                out.extend_from_slice(ev.join(";").as_bytes());
                out.push(0);
            }
            out.extend_from_slice(b"XIC");
            out.push(ir.flags);
            let bs = (out.len() - start - 4) as i32;
            out[start..start + 4].copy_from_slice(&bs.to_le_bytes());
            counts[(ir.flags & 15) as usize] += 1;
        }
        self.idx.clear();
    }
}

impl IReads {
    /// scantk hcpileup's single pass: the buffered reads in the input file's order (start, then place among the
    /// reads at that start), as pack's pass keeps them, for pk_contig_close: per read its record, XI (1 byte),
    /// XE's length (4 bytes) and XE. Counts by flags as flush.
    pub fn flush_single(&mut self, out: &mut Vec<u8>, counts: &mut [u64; 16]) -> Result<(), String> {
        let key = |x: &IRead| { let r = crate::bam::Rec::at(&x.rec).0; (r.tid(), r.pos(), x.rank) };
        self.v.sort_by_key(key);
        for w in self.v.windows(2) {
            // reads at one start all have places from one query (exact), or are all before the contig's first query
            // (the first unit's, which alone returned them, in file order)
            if key(&w[0]) == key(&w[1]) || (key(&w[0]).1 == key(&w[1]).1 && w[0].exact != w[1].exact) {
                let r = crate::bam::Rec::at(&w[1].rec).0;
                return Err(format!("the I reads at {} cannot be put in the input's order (a read's place is not known)", r.pos() + 1));
            }
        }
        for ir in self.v.drain(..) {
            out.extend_from_slice(&ir.rec);
            out.push(ir.flags);
            let ev: Vec<&str> = ir.events.iter().map(|s| s.as_str()).collect();
            let xe = ev.join(";");
            out.extend_from_slice(&(xe.len() as u32).to_le_bytes());
            out.extend_from_slice(xe.as_bytes());
            counts[(ir.flags & 15) as usize] += 1;
        }
        self.idx.clear();
        Ok(())
    }
}

fn keys_in_order(idx: &HashMap<Vec<u8>, usize>) -> Vec<Vec<u8>> {
    let mut k: Vec<(usize, &Vec<u8>)> = idx.iter().map(|(k, &i)| (i, k)).collect();
    k.sort_unstable();
    k.into_iter().map(|(_, k)| k.clone()).collect()
}

/// The BAM header: the reads' header text (@HD SO:coordinate, as ScantkHC sets it) and its @SQ references.
pub fn bam_header(text: &str) -> Result<Vec<u8>, String> {
    let mut t = String::new();
    let mut hd = false;
    for l in text.lines() {
        if l.starts_with("@HD\t") {
            hd = true;
            let mut f: Vec<String> = l.split('\t').filter(|x| !x.starts_with("SO:")).map(|x| x.to_string()).collect();
            f.push("SO:coordinate".into());
            t.push_str(&f.join("\t"));
        } else {
            t.push_str(l);
        }
        t.push('\n');
    }
    if !hd { t = format!("@HD\tVN:1.6\tSO:coordinate\n{}", t); }
    let mut refs: Vec<(String, i32)> = Vec::new();
    for l in t.lines().filter(|l| l.starts_with("@SQ\t")) {
        let sn = l.split('\t').find_map(|f| f.strip_prefix("SN:")).ok_or("reads header: @SQ without SN")?;
        let ln = l.split('\t').find_map(|f| f.strip_prefix("LN:")).and_then(|x| x.parse().ok()).ok_or("reads header: @SQ without LN")?;
        refs.push((sn.to_string(), ln));
    }
    let mut b = b"BAM\x01".to_vec();
    b.extend_from_slice(&(t.len() as i32).to_le_bytes());
    b.extend_from_slice(t.as_bytes());
    b.extend_from_slice(&(refs.len() as i32).to_le_bytes());
    for (n, l) in &refs {
        b.extend_from_slice(&(n.len() as i32 + 1).to_le_bytes());
        b.extend_from_slice(n.as_bytes());
        b.push(0);
        b.extend_from_slice(&l.to_le_bytes());
    }
    Ok(b)
}
