//! scantk combine in Rust, step 4 (docs/notes/combine-rust.md): stage 5, the joint indel stage, as
//! ScantkCombine.decodeOnce runs it (--indel-regions activity). 4b (here): the regions, from
//! HaplotypeCaller's multi-sample isActive over the pooled reads, and each one's screen (who assembles).
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::ffi::CString;
use std::os::raw::{c_char, c_void};

use crate::activity::MultiSample;
use crate::annot::{inbreeding_coeff, jfmt};
use crate::bam::{hc_standard_filters, java_hash, Rec};
use crate::combine::{align_end, Combine, Reads, R};
use crate::combine4::{coord_cmp, hc_arg, Engine, Merged, Pooled};
use crate::geno::VCall;
use crate::ggvcf::{fs_value, sor_value, JRandom};
use crate::vcf::{fmt_double, fmt_qual};
use crate::regions::{Maker, RefCache, Region, Step};
use crate::store::{Seq, Store};

extern "C" {
    fn sk_fai_load(path: *const c_char) -> *mut c_void;
    fn sk_fai_destroy(f: *mut c_void);
}

/// ScantkCombine.TAPE_SAFETY
const TAPE_SAFETY: i64 = 2000;

/// One indel-stage region: its spans, its reads (cell, record) and the samples whose reads assemble.
pub struct IndelRegion {
    pub reg: Region,
    pub reads: Vec<(usize, Vec<u8>)>,
    pub keep: BTreeSet<usize>,
}

/// The joint isActive's genotyping engine (HaplotypeCallerEngine's localActiveGenotypingEngine): the
/// standard settings with the calling confidence min(4, --standard-min-confidence-threshold-for-calling 30).
fn active_call_args() -> crate::geno::CallArgs {
    crate::geno::CallArgs { snp_het: 0.001, indel_het: 1.25e-4, het_sd: 0.01, std_conf: 4.0, all_pls: false,
                            emit_all_active: false, emit_all_confident: false, keep_all: false, max_alt: 6, contig: -1 }
}

/// Stage 5's regions over every work interval, handed to `each` in order (work index, region).
pub fn regions_all(c: &Combine, e: &Engine, each: &mut dyn FnMut(usize, IndelRegion) -> R<()>) -> R<usize> {
    let mut files: Vec<Reads> = c.cells.iter().map(|x| Reads::open(&x.reads, &c.o.reference)).collect::<R<_>>()?;
    let rp = CString::new(c.o.reference.as_str()).map_err(|_| "reference path")?;
    let fai = unsafe { sk_fai_load(rp.as_ptr()) };
    if fai.is_null() { return Err(format!("{}: cannot load the reference index", c.o.reference)); }
    let r = regions_works(c, e, &mut files, fai, each);
    unsafe { sk_fai_destroy(fai) };
    r
}

fn regions_works(c: &Combine, e: &Engine, files: &mut [Reads], fai: *mut c_void,
                 each: &mut dyn FnMut(usize, IndelRegion) -> R<()>) -> R<usize> {
    let contig_len = files[0].contig_len.clone();
    // samples numbered in name order (LocusIteratorByState's sample order), with their Java hash codes
    let mut by_name: Vec<usize> = (0..c.cells.len()).collect();
    by_name.sort_by(|&a, &b| c.cells[a].sample.cmp(&c.cells[b].sample));
    let mut rank = vec![0u32; c.cells.len()];
    for (r, &ci) in by_name.iter().enumerate() { rank[ci] = r as u32; }
    let hash: Vec<i32> = by_name.iter().map(|&ci| java_hash(c.cells[ci].sample.as_bytes())).collect();
    let always: Vec<usize> = (0..c.cells.len()).filter(|&i| c.o.always.contains(&c.cells[i].sample)).collect();
    let mut n = 0usize;
    for (wi, w) in c.works.iter().enumerate() {
        if w.indel_intervals.is_empty() { continue; }
        let tid = files[0].tid(&w.contig).ok_or_else(|| format!("{}: not in the reads' header", w.contig))?;
        let clen = contig_len[tid];
        let pad = e.rargs.padding;
        let ivs = w.indel_intervals.clone();
        let padded: Vec<(i64, i64)> = ivs.iter().map(|&(a, b)| ((a - pad).max(1), (b + pad).min(clen))).collect();
        let lo = (ivs[0].0 - pad - TAPE_SAFETY).max(1);
        let hi = (ivs[ivs.len() - 1].1 + pad + TAPE_SAFETY).min(clen);
        let screen: Vec<BTreeSet<usize>> = w.screen.iter()
            .map(|s| (0..c.cells.len()).filter(|&i| s.contains(&c.cells[i].sample)).collect()).collect();
        let merged = Merged::new(files, &w.contig, lo, hi)?;
        let mut pooled = Pooled::new(merged, contig_len.clone(), c.o.mmq, &padded, e.max_per_start);
        let mut maker = Maker::new(&w.contig, ivs.clone(), vec![], clen);
        maker.ms = Some(MultiSample { sample: Seq::new(), hash: hash.clone(), call: active_call_args() });
        let mut store = Store::new();
        let mut offs: Seq<usize> = Seq::new();
        let mut cell_of: Seq<usize> = Seq::new();
        let mut pulls = 0usize;
        let mut kept: Seq<u32> = Seq::new();
        let mut ended = false;
        loop {
            let off = |i: u32| offs[i as usize];
            let step = maker.next(&e.rargs, &kept, ended, &store, &off, &e.consts, fai)?;
            match step {
                Step::NeedMore => {
                    pull(&mut pooled, &mut store, &mut offs, &mut cell_of, &mut maker, &mut kept, &mut ended, &rank)?;
                    pulls += 1;
                    if pulls % 4096 == 0 { compact(&mut maker, &mut kept, &mut store, &mut offs, &mut cell_of); }
                }
                Step::End => break,
                Step::Region(reg) => {
                    // the stream's reads up to the padded span's end (past the last interval, the maker stops asking)
                    while !ended && kept.last().is_none_or(|&i| crate::bam::Rec::at(&store[offs[i as usize]..]).0.start() <= reg.pe) {
                        pull(&mut pooled, &mut store, &mut offs, &mut cell_of, &mut maker, &mut kept, &mut ended, &rank)?;
                    }
                    let off = |i: u32| offs[i as usize];
                    let ids = maker.window.reads(reg.ps, reg.pe, &kept, &store, &off);
                    let reads = ids.iter().map(|&i| {
                        let o = offs[i as usize];
                        let (_, len) = crate::bam::Rec::at(&store[o..]);
                        (cell_of[i as usize], store[o..][..len].to_vec())
                    }).collect();
                    let mut keep = BTreeSet::new();
                    for (k, iv) in ivs.iter().enumerate() {
                        if iv.0 <= reg.pe && reg.ps <= iv.1 {
                            keep.extend(screen[k].iter().copied());
                            keep.extend(always.iter().copied());
                        }
                    }
                    n += 1;
                    each(wi, IndelRegion { reg, reads, keep })?;
                    compact(&mut maker, &mut kept, &mut store, &mut offs, &mut cell_of);
                }
            }
        }
    }
    Ok(n)
}

/// Store compaction (as source.rs's lean mode): drop the reads neither the maker's isActive pileup nor its
/// region window can still need. Exact: it only frees memory. The kept list's last entry stays (the
/// driver and the maker read the last kept start).
fn compact(maker: &mut Maker, kept: &mut Seq<u32>, store: &mut Store, offs: &mut Seq<usize>, cell_of: &mut Seq<usize>) {
    let (n1, o1) = maker.pileup.needs();
    let (n2, i2) = maker.window.needs();
    let p = n1.min(n2).min(kept.len().saturating_sub(1));
    // kept is in read-index order here (no reordering after the pooled stream)
    let mut min_idx = i2;
    if p < kept.len() { min_idx = min_idx.min(kept[p] as usize); }
    kept.drop_before(p);
    let min_idx = min_idx.min(offs.len());
    let mut min_off = o1;
    if min_idx < offs.len() { min_off = min_off.min(offs[min_idx]); }
    let min_off = min_off.min(store.len());
    let dead = min_off - store.base();
    if dead >= (16 << 20) || (dead > 0 && 2 * dead >= store.held()) {
        store.drop_before(min_off);
        offs.drop_before(min_idx);
        cell_of.drop_before(min_idx);
        if let Some(m) = maker.ms.as_mut() { m.sample.drop_before(min_idx); }
    }
}

/// One more read of the pooled stream into the store (or the stream's end).
#[allow(clippy::too_many_arguments)]
fn pull(pooled: &mut Pooled, store: &mut Store, offs: &mut Seq<usize>, cell_of: &mut Seq<usize>, maker: &mut Maker,
        kept: &mut Seq<u32>, ended: &mut bool, rank: &[u32]) -> R<()> {
    match pooled.next()? {
        Some(r) => {
            let i = offs.len() as u32;
            offs.push(store.len());
            store.extend_from_slice(&r.rec);
            cell_of.push(r.cell);
            maker.ms.as_mut().unwrap().sample.push(rank[r.cell]);
            kept.push(i);
        }
        None => *ended = true,
    }
    Ok(())
}

/// 4b's check: the regions (spans, padded spans, read counts, screens) against Java's stage5.indelregions.tsv.
pub fn check_regions(c: &Combine, e: &Engine, path: &str) -> R<(usize, usize)> {
    let text = std::fs::read_to_string(path).map_err(|x| format!("{}: {}", path, x))?;
    let mut java: Vec<String> = text.lines().skip(1)
        .map(|l| l.split('\t').take(7).collect::<Vec<_>>().join("\t")).collect();
    java.reverse();
    let mut diffs = 0usize;
    let n = regions_all(c, e, &mut |wi, r| {
        let w = &c.works[wi];
        let names: Vec<&str> = r.keep.iter().map(|&i| c.cells[i].sample.as_str()).collect::<BTreeSet<_>>().into_iter().collect();
        let mine = format!("{}\t{}\t{}\t{}\t{}\t{}\t{}", w.contig, r.reg.s, r.reg.e, r.reg.ps, r.reg.pe, r.reads.len(), names.join(","));
        let j = java.pop();
        if j.as_deref() != Some(mine.as_str()) {
            diffs += 1;
            if diffs <= 20 { eprintln!("REGDIFF java {:?}\n        rust {}", j, mine); }
        }
        Ok(())
    })?;
    diffs += java.len();
    Ok((n, diffs))
}

/// 4c: the region's assembly as the indel engine runs it (callRegion in VCF mode): inactive regions and
/// regions without reads stop before assembly (None); otherwise finalizeRegion, the screen (the kept
/// samples' reads assemble), runLocalAssembly. The non-reference haplotypes, as ScantkHaplotypeReuse
/// observes them.
pub fn assemble_indel(e: &Engine, r: &IndelRegion, refc: &mut RefCache, fai: *mut c_void, clen: i64) -> R<Option<Vec<crate::asm::Hap>>> {
    if !r.reg.active || r.reads.is_empty() { return Ok(None); }
    let (ps, pe) = (r.reg.ps, r.reg.pe);
    let wr: Vec<crate::refconf::WRead> = r.reads.iter().enumerate().map(|(j, (_, b))| {
        let mut x = crate::refconf::WRead::from_rec(&crate::bam::Rec::at(b).0);
        x.src = j as u32;
        x
    }).collect();
    let fin = crate::refconf::finalize(wr, ps, pe, &e.rc, None)?;
    let (f0, f1) = ((ps - 500).max(1), (pe + 500).min(clen));
    let full = refc.get(fai, f0, f1)?.to_vec();
    let refhap = full[(ps - f0) as usize..=(pe - f0) as usize].to_vec();
    let mut ar: Vec<crate::asm::Read> = Vec::new();
    for x in &fin {
        let cell = r.reads[x.src as usize].0;
        if !r.keep.contains(&cell) { continue; }
        let lead: u32 = x.cigar.iter().take_while(|c| c.0 == b'S' || c.0 == b'H').filter(|c| c.0 == b'S').map(|c| c.1).sum();
        let trail: u32 = x.cigar.iter().rev().take_while(|c| c.0 == b'S' || c.0 == b'H').filter(|c| c.0 == b'S').map(|c| c.1).sum();
        let n = x.bases.len();
        let (a, b) = ((lead as usize).min(n), n.saturating_sub(trail as usize).max((lead as usize).min(n)));
        ar.push(crate::asm::Read { bases: &x.bases[a..b], quals: &x.quals[a..b], sample: cell as u32 });
    }
    let mut tr = crate::asm::Trace::default();
    let haps = crate::asm::assemble(&ar, &refhap, &e.asm, &mut tr)?;
    Ok(Some(haps.into_iter().filter(|h| !h.is_ref).collect()))
}

/// 4c's check: each region's recorded haplotypes against Java's stage5.indelregions.tsv (count, -1: no
/// assembly) and stage5.indelhaps.tsv.
pub fn check_indel_haps(c: &Combine, e: &Engine, dir: &str) -> R<(usize, usize, usize)> {
    let rd = |f: &str| std::fs::read_to_string(format!("{}/{}", dir, f)).map_err(|x| format!("{}/{}: {}", dir, f, x));
    let mut count: std::collections::BTreeMap<String, i64> = std::collections::BTreeMap::new();
    for l in rd("stage5.indelregions.tsv")?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        count.insert(f[..5].join("\t"), f[8].parse().map_err(|_| "haps count")?);
    }
    let mut haps: std::collections::BTreeMap<String, Vec<String>> = std::collections::BTreeMap::new();
    for l in rd("stage5.indelhaps.tsv")?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        let score: f64 = f[8].parse().map_err(|_| "score")?;
        haps.entry(f[..5].join("\t")).or_default().push(format!("{}\t{}\t{}\t{}\t{}", f[6], f[7], score.to_bits(), f[9], f[10]));
    }
    let rp = CString::new(c.o.reference.as_str()).map_err(|_| "reference path")?;
    let fai = unsafe { sk_fai_load(rp.as_ptr()) };
    if fai.is_null() { return Err(format!("{}: cannot load the reference index", c.o.reference)); }
    let (mut assembled, mut same, mut diff) = (0usize, 0usize, 0usize);
    let mut refc: Option<(String, RefCache, i64)> = None;
    let clens: Vec<i64> = Reads::open(&c.cells[0].reads, &c.o.reference)?.contig_len.clone();
    let tids = Reads::open(&c.cells[0].reads, &c.o.reference)?;
    let res = regions_all(c, e, &mut |wi, r| {
        let w = &c.works[wi];
        if refc.as_ref().is_none_or(|x| x.0 != w.contig) {
            let clen = clens[tids.tid(&w.contig).ok_or("contig")?];
            refc = Some((w.contig.clone(), RefCache::new(&w.contig), clen));
        }
        let (_, rc, clen) = refc.as_mut().unwrap();
        let key = format!("{}\t{}\t{}\t{}\t{}", w.contig, r.reg.s, r.reg.e, r.reg.ps, r.reg.pe);
        let mine = assemble_indel(e, &r, rc, fai, *clen)?;
        if mine.is_some() { assembled += 1; }
        let mine_n = mine.as_ref().map_or(-1, |h| h.len() as i64);
        let mine_s: Vec<String> = mine.iter().flatten().map(|h| format!("{}\t{}\t{}\t{}\t{}", r.reg.ps - (r.reg.ps - 500).max(1),
            crate::asm::sw::cigar_string(&h.cigar), h.score.to_bits(), h.kmer, String::from_utf8_lossy(&h.bases))).collect();
        let jn = count.get(&key).copied();
        let js = haps.get(&key).cloned().unwrap_or_default();
        if jn == Some(mine_n) && js == mine_s { same += 1; } else {
            diff += 1;
            if diff <= 10 {
                eprintln!("IHAPDIFF {} haps java {:?} rust {} keep {:?} reads {}", key, jn, mine_n, r.keep, r.reads.len());
                for (a, b) in js.iter().zip(&mine_s) { if a != b { eprintln!("   java {}\n   rust {}", &a[..a.len().min(120)], &b[..b.len().min(120)]); } }
            }
        }
        Ok(())
    });
    unsafe { sk_fai_destroy(fai) };
    res?;
    Ok((assembled, same, diff))
}

// ---- 4d: the joint VCF-mode genotyping (HaplotypeCallerEngine.callRegion after assembly) ----

/// ScantkCombine.indelMinQual
const INDEL_MIN_QUAL: f64 = 30.0;

/// The lower-MAPQ reads of every cell for the indel stage's low pass (decodeOnce's lowAll cursor): the
/// merged stream, reads below --mmq through --low-mmq's filters, none downsampled; spans only move forward.
struct LowAll {
    files: Vec<Reads>,
    heads: Vec<Option<Vec<u8>>>,
    contig_len: Vec<i64>,
    mmq: u8,
    low: u8,
    last_start: i64,
    ended: bool,
    held: VecDeque<(i64, i64, Vec<u8>)>,
}

impl LowAll {
    fn new(c: &Combine, contig: &str, beg: i64, end: i64, low: i32) -> R<LowAll> {
        let mut files: Vec<Reads> = c.cells.iter().map(|x| Reads::open(&x.reads, &c.o.reference)).collect::<R<_>>()?;
        let mut heads = Vec::with_capacity(files.len());
        for f in files.iter_mut() {
            f.query(contig, beg, end)?;
            heads.push(f.next()?.map(|b| b.to_vec()));
        }
        let contig_len = files[0].contig_len.clone();
        Ok(LowAll { files, heads, contig_len, mmq: c.o.mmq.clamp(0, 255) as u8, low: low.clamp(0, 255) as u8,
                    last_start: i64::MIN, ended: false, held: VecDeque::new() })
    }

    fn next_raw(&mut self) -> R<Option<Vec<u8>>> {
        let mut best: Option<usize> = None;
        for i in 0..self.heads.len() {
            let Some(h) = &self.heads[i] else { continue };
            if best.is_none_or(|b| coord_cmp(&Rec::at(h).0, &Rec::at(self.heads[b].as_ref().unwrap()).0) == std::cmp::Ordering::Less) {
                best = Some(i);
            }
        }
        let Some(b) = best else { return Ok(None) };
        let next = self.files[b].next()?.map(|x| x.to_vec());
        Ok(std::mem::replace(&mut self.heads[b], next))
    }

    fn overlapping(&mut self, ps: i64, pe: i64) -> R<Vec<Vec<u8>>> {
        while !self.ended && self.last_start <= pe {
            let Some(rec) = self.next_raw()? else { self.ended = true; break };
            let r = Rec::at(&rec).0;
            self.last_start = r.start();
            let mq = r.mapq();
            if mq < self.mmq && mq >= self.low && hc_standard_filters(&r, &self.contig_len) {
                let (s, e) = (r.start(), align_end(&r));
                self.held.push_back((s, e, rec));
            }
        }
        while self.held.front().is_some_and(|x| x.1 < ps) { self.held.pop_front(); }
        Ok(self.held.iter().filter(|x| x.1 >= ps && x.0 <= pe).map(|x| x.2.clone()).collect())
    }
}

/// The indel stage's genotyping engine: a Source over every cell's read groups (samples numbered in name
/// order, the VCF's columns), in VCF mode (no <NON_REF>, standard calling confidence 30).
fn indel_source(c: &Combine, rank: &[u32]) -> R<*mut crate::source::Source> {
    let min_bq = match hc_arg(&c.o.hc_args, "--min-base-quality-score") { Some(v) => v.parse().map_err(|_| "--hc-args: --min-base-quality-score")?, None => 10 };
    let mut rgs: Vec<(String, i32)> = Vec::new();
    for (ci, cell) in c.cells.iter().enumerate() {
        let probe = Reads::open(&cell.reads, &c.o.reference)?;
        for k in probe.rg_sample.keys() { rgs.push((String::from_utf8_lossy(k).into_owned(), rank[ci] as i32)); }
    }
    rgs.sort();
    let o = crate::settings::Opts { min_bq, call_mmq: c.o.mmq, low_mmq: c.o.low_mmq.unwrap_or(-1), pairs: false, low_min: 20, max_start: 50 };
    let names: Vec<String> = rgs.iter().map(|x| x.0.clone()).collect();
    let mut rec = crate::settings::build(&o, &names);
    let mut ids = Vec::new();
    for r in &names { ids.extend_from_slice(r.as_bytes()); ids.push(0); }
    let idx: Vec<i32> = rgs.iter().map(|x| x.1).collect();
    rec.0.insert("samples".into(), vec![ids, crate::rec::i32s(&idx)]);
    let mut f = rec.ints("flow", 0)?;
    if f.len() != 38 { return Err("settings: flow malformed".into()); }
    f[20] = 0;   // no reference confidence: no <NON_REF>
    f[21] = 0;   // annotateAllSitesWithPLs (GVCF mode only)
    f[24] = 0;   // reference confidence mode
    let b = 30f64.to_bits();
    f[32] = (b >> 32) as i32;
    f[33] = b as u32 as i32;   // --standard-min-confidence-threshold-for-calling
    f[36] = c.cells.len() as i32;
    rec.0.insert("flow".into(), vec![crate::rec::i32s(&f)]);
    let sp = crate::hcmain::open_source(&c.cells[0].reads, &c.o.reference, &rec, c.o.dbsnp.as_deref(), None, false)?;
    unsafe { (*sp).vcf = true; }
    Ok(sp)
}

/// One call's VCF record as the indel stage writes it (HaplotypeCaller VCF mode with ScantkLowMq's
/// AD_MMQ1/DP_MMQ1, then SCANTK_NHAP and SCANTK_HAPCAP): the annotation engine's values (annotate_call)
/// finished as the VCF-mode annotations (MQ, QD, FS, SOR, AC/AF/AN, InbreedingCoeff).
fn vcf_line(contig: &str, c: &VCall, nhap: usize, max_hap: i32, rng: &mut JRandom) -> R<String> {
    let (head, rest) = c.an.split_once('#').ok_or("annotation string without '#'")?;
    let mut parts = rest.split('|');
    let info_s = parts.next().unwrap_or("");
    let per: Vec<&str> = parts.collect();
    if per.len() != c.gts.len() { return Err("annotation string: samples".into()); }
    let mut id = ".".to_string();
    let mut db = false;
    for kv in head.split(' ') {
        if let Some(v) = kv.strip_prefix("ID=") { id = v.to_string(); }
        if kv == "DB=1" { db = true; }
    }
    let mut info: BTreeMap<String, String> = BTreeMap::new();
    for kv in info_s.split(';').filter(|x| !x.is_empty()) {
        let (k, v) = kv.split_once('=').ok_or("annotation INFO without '='")?;
        info.insert(k.to_string(), v.to_string());
    }
    if let Some(raw) = info.remove("RAW_MQandDP") {
        let (sq, n) = raw.split_once(',').ok_or("RAW_MQandDP")?;
        let (sq, n): (f64, f64) = (sq.parse().map_err(|_| "RAW_MQandDP")?, n.parse().map_err(|_| "RAW_MQandDP")?);
        info.insert("MQ".into(), jfmt((sq / n).sqrt(), 2));
    }
    if db { info.insert("DB".into(), String::new()); }
    let nalt = c.alleles.len() - 1;
    // per sample: AD, DP, SB, AD_MMQ1/DP_MMQ1
    let mut ads: Vec<Option<Vec<i32>>> = Vec::new();
    let mut fmt: Vec<String> = Vec::new();
    let (mut fs, mut so, mut found) = ([0i32; 4], [0i32; 4], false);
    let ints = |v: &str| -> R<Vec<i32>> { v.split(',').map(|x| x.parse::<i32>().map_err(|_| format!("bad integer {}", x))).collect() };
    for (p, g) in per.iter().zip(&c.gts) {
        let (mut ad, mut dp, mut mm_ad, mut mm_dp) = (None, None, None, None);
        for kv in p.split(' ') {
            let (k, v) = kv.split_once('=').ok_or("per-sample annotation")?;
            match k {
                "AD" if v != "-" => ad = Some(ints(v)?),
                "DP" if v != "-" => dp = Some(v.to_string()),
                "SB" | "SBU" if v != "-" => {
                    let d = ints(v)?;
                    if d.len() != 4 { return Err("SB is not four numbers".into()); }
                    found = true;
                    let t: i32 = d.iter().sum();
                    for k in 0..4 { if t > 2 { fs[k] += d[k]; } if t > 0 { so[k] += d[k]; } }
                }
                "MM" => { let (a, b) = v.split_once(';').ok_or("MM")?; mm_ad = Some(a.to_string()); mm_dp = Some(b.to_string()); }
                _ => {}
            }
        }
        let gt = |a: i32| if a < 0 { ".".to_string() } else { a.to_string() };
        let join = |v: &[i32]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
        fmt.push(format!("{}/{}:{}:{}:{}:{}:{}:{}", gt(g.0), gt(g.1), ad.as_ref().map_or(".".into(), |a| join(a)),
            mm_ad.ok_or("no AD_MMQ1")?, dp.unwrap_or(".".into()), mm_dp.ok_or("no DP_MMQ1")?, g.2.min(99), join(&g.3)));
        ads.push(ad);
    }
    if found {
        info.insert("FS".into(), fs_value(fs)?);
        info.insert("SOR".into(), sor_value(so));
    }
    let an: i32 = c.gts.iter().map(|g| (g.0 >= 0) as i32 + (g.1 >= 0) as i32).sum();
    let ac: Vec<i32> = (1..=nalt as i32).map(|a| c.gts.iter().map(|g| (g.0 == a) as i32 + (g.1 == a) as i32).sum()).collect();
    info.insert("AN".into(), an.to_string());
    info.insert("AC".into(), ac.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    info.insert("AF".into(), ac.iter().map(|&x| fmt_double(if an == 0 { 0.0 } else { x as f64 / an as f64 })).collect::<Vec<_>>().join(","));
    info.insert("MLEAC".into(), c.mleac.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    info.insert("MLEAF".into(), c.mleaf.iter().map(|&x| fmt_double(x)).collect::<Vec<_>>().join(","));
    // QualByDepth: the called non-reference genotypes' AD (restricted to informative ones when any)
    let qual = -10.0 * c.log10_err;
    let (mut depth, mut restricted) = (0i64, 0i64);
    for (g, ad) in c.gts.iter().zip(&ads) {
        if !(g.0 >= 0 && g.1 >= 0 && (g.0 != g.1 || g.0 > 0)) { continue; }
        if let Some(ad) = ad {
            let t: i64 = ad.iter().map(|&v| v as i64).sum();
            if t - ad[0] as i64 > 1 { restricted += t; }
            depth += t;
        }
    }
    if restricted > 0 { depth = restricted; }
    if depth != 0 {
        let mut qd = qual / depth as f64;
        if qd >= 35.0 { qd = 30.0 + rng.next_gaussian() * 3.0; }
        info.insert("QD".into(), jfmt(qd, 2));
    }
    if let Some(ic) = inbreeding_coeff(&c.gts, nalt) { info.insert("InbreedingCoeff".into(), ic); }
    info.insert("SCANTK_NHAP".into(), nhap.to_string());
    if nhap as i64 >= max_hap as i64 { info.insert("SCANTK_HAPCAP".into(), String::new()); }
    let info_t = info.iter().map(|(k, v)| if v.is_empty() { k.clone() } else { format!("{}={}", k, v) }).collect::<Vec<_>>().join(";");
    let s = |a: &[u8]| String::from_utf8_lossy(a).into_owned();
    Ok(format!("{}\t{}\t{}\t{}\t{}\t{}\t.\t{}\tGT:AD:AD_MMQ1:DP:DP_MMQ1:GQ:PL\t{}", contig, c.start, id, s(&c.alleles[0]),
               c.alleles[1..].iter().map(|a| s(a)).collect::<Vec<_>>().join(","), fmt_qual(qual), info_t, fmt.join("\t")))
}

/// Stage 5 over every work interval: the kept indel calls' VCF records, per work. `rng`: GATK's generator as
/// the indel stage starts (QualByDepth's draws).
pub fn indel_calls(c: &Combine, e: &Engine, rng: &mut JRandom) -> R<Vec<Vec<String>>> {
    if c.o.extra_alleles.is_some() { return Err("--extra-alleles: not supported by the Rust combine yet".into()); }
    let mut by_name: Vec<usize> = (0..c.cells.len()).collect();
    by_name.sort_by(|&a, &b| c.cells[a].sample.cmp(&c.cells[b].sample));
    let mut rank = vec![0u32; c.cells.len()];
    for (r, &ci) in by_name.iter().enumerate() { rank[ci] = r as u32; }
    let rp = CString::new(c.o.reference.as_str()).map_err(|_| "reference path")?;
    let fai = unsafe { sk_fai_load(rp.as_ptr()) };
    if fai.is_null() { return Err(format!("{}: cannot load the reference index", c.o.reference)); }
    let sp = match indel_source(c, &rank) { Ok(x) => x, Err(x) => { unsafe { sk_fai_destroy(fai) }; return Err(x); } };
    let s = unsafe { &mut *sp };
    crate::geno::set_nhap(false);
    crate::geno::upstream_restore((-1, Vec::new()));
    // the engine's samples in name order: which are --panel-sample
    crate::geno::set_panel(by_name.iter().map(|&ci| c.o.panel.contains(&c.cells[ci].sample)).collect());
    crate::annot::set_sb_uncalled(true);
    let probe = Reads::open(&c.cells[0].reads, &c.o.reference)?;
    let mut out: Vec<Vec<String>> = vec![Vec::new(); c.works.len()];
    let mut cur: Option<(usize, RefCache, i64, LowAll)> = None;
    // seconds: low reads, assembly, genotyping, region making (between regions)
    let mut tm = [0f64; 4];
    let mut t_out: Option<std::time::Instant> = None;
    let res = regions_all(c, e, &mut |wi, r| {
        let w = &c.works[wi];
        if cur.as_ref().is_none_or(|x| x.0 != wi) {
            let clen = probe.tid(&w.contig).map(|t| probe.contig_len[t]).ok_or_else(|| format!("{}: not in the reads' header", w.contig))?;
            let pad = e.rargs.padding;
            let lo = (w.indel_intervals[0].0 - pad - TAPE_SAFETY).max(1);
            let hi = (w.indel_intervals[w.indel_intervals.len() - 1].1 + pad + TAPE_SAFETY).min(clen);
            let low = LowAll::new(c, &w.contig, lo, hi, c.o.low_mmq.unwrap_or(i32::MAX))?;
            cur = Some((wi, RefCache::new(&w.contig), clen, low));
        }
        let t_in = std::time::Instant::now();
        let (_, refc, clen, low) = cur.as_mut().unwrap();
        // the low pass's reads are taken for every region the engine is called on (ScantkLowMq.begin)
        let lo_reads = if c.o.low_mmq.is_some() { low.overlapping(r.reg.ps, r.reg.pe)? } else { Vec::new() };
        let t1 = std::time::Instant::now();
        tm[0] += (t1 - t_in).as_secs_f64();
        if let Some(t) = t_out { tm[3] += (t_in - t).as_secs_f64(); }
        let haps = assemble_indel(e, &r, refc, fai, *clen)?;
        let t2 = std::time::Instant::now();
        tm[1] += (t2 - t1).as_secs_f64();
        t_out = Some(t2);
        let Some(haps) = haps else { return Ok(()) };
        // the assembly's haplotypes replayed through the genotyping flow (reference first, as assembled)
        let hi: Vec<&[u8]> = r.reads.iter().map(|x| x.1.as_slice()).collect();
        let lo: Vec<&[u8]> = lo_reads.iter().map(|x| x.as_slice()).collect();
        crate::source::score_region(s, &w.contig, (r.reg.s, r.reg.e), (r.reg.ps, r.reg.pe), &hi, &lo, Some(&haps))?;
        let t3 = std::time::Instant::now();
        tm[2] += (t3 - t2).as_secs_f64();
        t_out = Some(t3);
        for call in crate::geno::take_last_calls() {
            let q = -10.0 * call.log10_err;
            if !(q >= INDEL_MIN_QUAL && w.indel_intervals.iter().any(|&(a, b)| a <= call.start && call.start <= b)) { continue; }
            out[wi].push(vcf_line(&w.contig, &call, haps.len(), c.o.max_haplotypes, rng)?);
        }
        Ok(())
    });
    eprintln!("{}", crate::lik::stats_string());
    crate::geno::PROF.with(|p| eprintln!("scantk-hc-rs combine: stage 5 genotyping: finalize {:.1}, geno reads {:.1}, likelihoods {:.1} + low {:.1}, region run {:.1}", p.borrow()[0], p.borrow()[2], p.borrow()[3], p.borrow()[4], p.borrow()[5]));
    eprintln!("scantk-hc-rs combine: stage 5 times: low reads {:.1} s, assembly {:.1} s, genotyping {:.1} s, regions {:.1} s", tm[0], tm[1], tm[2], tm[3]);
    crate::source::rs_close(sp);
    unsafe { sk_fai_destroy(fai) };
    crate::geno::upstream_restore((-1, Vec::new()));
    crate::geno::set_nhap(true);
    crate::geno::set_panel(Vec::new());
    crate::annot::set_sb_uncalled(false);
    res?;
    Ok(out)
}

/// 4d's check: the indel calls against Java's stage5.indelcalls.vcf (records in order).
pub fn check_indel_calls(c: &Combine, e: &Engine, dir: &str) -> R<(usize, usize, usize)> {
    let rd = |f: &str| std::fs::read_to_string(format!("{}/{}", dir, f)).map_err(|x| format!("{}/{}: {}", dir, f, x));
    let r: Vec<String> = rd("stage4.random.tsv")?.trim().split('\t').map(String::from).collect();
    let mut rng = JRandom { seed: r[0].parse().map_err(|_| "bad seed")?,
                            next_g: if r[1] == "true" { Some(f64::from_bits(r[2].parse::<i64>().map_err(|_| "bad gaussian")? as u64)) } else { None } };
    let mine: Vec<String> = indel_calls(c, e, &mut rng)?.into_iter().flatten().collect();
    let java: Vec<String> = rd("stage5.indelcalls.vcf")?.lines().filter(|l| !l.starts_with('#')).map(String::from).collect();
    let (mut same, mut diff) = (0, 0);
    for i in 0..mine.len().max(java.len()) {
        let (a, b) = (java.get(i), mine.get(i));
        if a == b { same += 1; continue; }
        diff += 1;
        if diff <= 12 { eprintln!("CALLDIFF {}\n  java {}\n  rust {}", i, a.map_or("-", |x| x.as_str()), b.map_or("-", |x| x.as_str())); }
    }
    Ok((mine.len(), same, diff))
}
