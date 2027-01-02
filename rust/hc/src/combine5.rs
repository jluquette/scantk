//! scantk combine in Rust, step 4 (docs/notes/combine-rust.md): stage 5, the joint indel stage, as
//! ScantkCombine.decodeOnce runs it (--indel-regions activity). 4b (here): the regions, from
//! HaplotypeCaller's multi-sample isActive over the pooled reads, and each one's screen (who assembles).
use std::collections::BTreeSet;
use std::ffi::CString;
use std::os::raw::{c_char, c_void};

use crate::activity::MultiSample;
use crate::bam::java_hash;
use crate::combine::{Combine, Reads, R};
use crate::combine4::{Engine, Merged, Pooled};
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
        maker.ms = Some(MultiSample { sample: Vec::new(), hash: hash.clone(), call: active_call_args() });
        let mut store = Store::new();
        let mut offs: Vec<usize> = Vec::new();
        let mut cell_of: Vec<usize> = Vec::new();
        let mut kept: Seq<u32> = Seq::new();
        let mut ended = false;
        loop {
            let off = |i: u32| offs[i as usize];
            let step = maker.next(&e.rargs, &kept, ended, &store, &off, &e.consts, fai)?;
            match step {
                Step::NeedMore => pull(&mut pooled, &mut store, &mut offs, &mut cell_of, &mut maker, &mut kept, &mut ended, &rank)?,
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
                }
            }
        }
    }
    Ok(n)
}

/// One more read of the pooled stream into the store (or the stream's end).
#[allow(clippy::too_many_arguments)]
fn pull(pooled: &mut Pooled, store: &mut Store, offs: &mut Vec<usize>, cell_of: &mut Vec<usize>, maker: &mut Maker,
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
