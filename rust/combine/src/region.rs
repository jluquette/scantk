//! `combine region`: one region job. Reads the region from every sample's CREV (its GVCFs and, for
//! cells, pack's evidence table), builds the region's site catalog and writes the region file.
//!
//! C1 (this version): the catalog is the union of the non-reference alleles any sample's GVCF
//! calls; each sample's counts come from its GVCF, else pack's evidence table, else stay NA
//! (src 0) for the targeted counts of C3. The sharing test (C2), CIGAR counts (C3), indel
//! reassembly (C4) and near-miss rows come later.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::block::{Block, NA};
use crate::ffi::{indexed_url, zip_list, zip_read, Tbx, ZipWriter, R};
use crate::gvcf::{self, is_real, normalize, Key};
use crate::json::J;
use crate::sha256::{self, Sha256};

pub const SITES_HEADER: &str = "#chr\tpos\trefnt\taltnt\tmuttype\tsource\tcells_cov\tcells_alt\talt_total\tshare_p\tpanel\n";
pub const NEARMISS_HEADER: &str = "#chr\tpos\trefnt\taltnt\tstage\trule\tvalue\tthreshold\tcells_alt\talt_total\tbulk_alt\n";

/// src values in sample blocks.
pub const SRC_NONE: u32 = 0;
pub const SRC_GVCF: u32 = 1;
pub const SRC_EVIDENCE: u32 = 2;

pub struct Region { pub chrom: String, pub start: u32, pub end: u32 }

impl Region {
    pub fn parse(s: &str) -> R<Region> {
        let s = s.replace(',', "");
        match s.rsplit_once(':') {
            Some((c, r)) if r.chars().all(|x| x.is_ascii_digit() || x == '-') && !r.is_empty() => {
                let (a, b) = r.split_once('-').ok_or_else(|| format!("region {}: expected CHROM:START-END", s))?;
                let (a, b) = (a.parse::<u32>().map_err(|_| format!("region {}: bad start", s))?, b.parse::<u32>().map_err(|_| format!("region {}: bad end", s))?);
                if a < 1 || b < a { return Err(format!("region {}: need 1 <= START <= END", s)); }
                Ok(Region { chrom: c.into(), start: a, end: b })
            }
            _ => Ok(Region { chrom: s, start: 1, end: u32::MAX }),
        }
    }
    pub fn query(&self) -> String {
        if self.end == u32::MAX { self.chrom.clone() } else { format!("{}:{}-{}", self.chrom, self.start, self.end) }
    }
    fn has(&self, pos: u32) -> bool { pos >= self.start && pos <= self.end }
}

pub struct Opts { pub region: String, pub out: String, pub bulks: Vec<String>, pub cells: Vec<String>, pub threads: usize, pub command: String }

struct Sample { path: String, role: &'static str, name: String, gvcfs: Vec<String>, evidence: Option<String>, size: u64, manifest_sha: String }

#[derive(Clone, Copy)]
struct Counts { dp: u32, dp1: u32, refc: u32, alt: u32, ref1: u32, alt1: u32 }

fn na(x: i32) -> u32 { if x < 0 { NA } else { x as u32 } }

fn open_sample(path: &str, role: &'static str) -> R<Sample> {
    let members = zip_list(path)?;
    let have: HashSet<&str> = members.iter().map(|s| s.as_str()).collect();
    let mut gvcfs: Vec<String> = members.iter()
        .filter(|m| m.starts_with("hc/") && m.ends_with(".vcf.gz") && have.contains(format!("{}.tbi", m).as_str()))
        .cloned().collect();
    gvcfs.sort();
    if gvcfs.is_empty() { return Err(format!("{}: no indexed GVCF under hc/ (made by scantk pack, or scantk bulk for a bulk)", path)); }
    let evidence = if have.contains("evidence.tsv.gz") && have.contains("evidence.tsv.gz.tbi") { Some("evidence.tsv.gz".to_string()) } else { None };
    if role == "cell" && evidence.is_none() { return Err(format!("{}: no evidence.tsv.gz: a cell's CREV must come from scantk pack", path)); }
    let mut name: Option<String> = None;
    for g in &gvcfs {
        let mut t = Tbx::open(&indexed_url(path, g))?;
        let n = gvcf::sample_name(&t.header()?).ok_or_else(|| format!("{}: {} has no sample column", path, g))?;
        match &name { Some(x) if *x != n => return Err(format!("{}: GVCFs name two samples ({} and {})", path, x, n)), _ => name = Some(n) }
    }
    let name = name.unwrap();
    if name.is_empty() || name.contains('/') || name.starts_with('.') || name.contains(char::is_whitespace) {
        return Err(format!("{}: sample name {:?} cannot name a member file", path, name));
    }
    let size = std::fs::metadata(path).map_err(|e| format!("{}: {}", path, e))?.len();
    let manifest_sha = sha256::hex(&zip_read(path, "manifest.json")?);
    Ok(Sample { path: path.into(), role, name, gvcfs, evidence, size, manifest_sha })
}

/// Pass 1: the alleles a sample's GVCF calls in the region, with their counts, and its evidence rows.
fn pass1(s: &Sample, reg: &Region) -> R<(HashMap<Key, Counts>, HashMap<Key, (u32, u32)>)> {
    let mut named = HashMap::new();
    for g in &s.gvcfs {
        let mut t = Tbx::open(&indexed_url(&s.path, g))?;
        if !t.query(&reg.query())? { continue; }
        while let Some(line) = t.next()? {
            if !has_real_alt(line) { continue; }
            let r = gvcf::parse(line).map_err(|e| format!("{} {}: {}", s.path, g, e))?;
            for (i, a) in r.alts.iter().enumerate() {
                if !is_real(a) { continue; }
                let k = normalize(r.pos, r.refa, a);
                if !reg.has(k.pos) { continue; }
                let at = |v: &Vec<i32>, j: usize| v.get(j).copied().unwrap_or(-1);
                named.entry(k).or_insert(Counts {
                    dp: na(r.dp), dp1: na(r.dp1), refc: na(at(&r.ad, 0)), alt: na(at(&r.ad, i + 1)),
                    ref1: na(at(&r.ad1, 0)), alt1: na(at(&r.ad1, i + 1)),
                });
            }
        }
    }
    let mut evid = HashMap::new();
    if let Some(e) = &s.evidence {
        let mut t = Tbx::open(&indexed_url(&s.path, e))?;
        if t.query(&reg.query())? {
            while let Some(line) = t.next()? {
                let line = std::str::from_utf8(line).map_err(|_| format!("{}: evidence is not UTF-8", s.path))?;
                let f: Vec<&str> = line.split('\t').collect();
                if f.len() < 7 { return Err(format!("{}: evidence row with {} columns, expected 7", s.path, f.len())); }
                let pos = f[1].parse::<u32>().map_err(|_| format!("{}: evidence: bad position {}", s.path, f[1]))?;
                let k = normalize(pos, f[2], f[3]);
                if !reg.has(k.pos) { continue; }
                let (r, a) = (f[5].parse::<u32>().unwrap_or(NA), f[6].parse::<u32>().unwrap_or(NA));
                evid.entry(k).or_insert((r, a));
            }
        }
    }
    Ok((named, evid))
}

/// A record with an allele other than <NON_REF> (a call, not a reference block).
fn has_real_alt(line: &[u8]) -> bool {
    let alt = line.split(|&c| c == b'\t').nth(4).unwrap_or(b"");
    alt.split(|&c| c == b',').any(|a| a != b"<NON_REF>" && a != b"*")
}

/// What a sample's GVCF says at a position, for alleles it does not name.
struct PosInfo { dp: u32, dp1: u32, refc: u32, ref1: u32, nonref: u32, nonref1: u32 }

/// Pass 2: the sample's GVCF records at the catalog's positions.
fn pass2(s: &Sample, reg: &Region, positions: &HashSet<u32>) -> R<HashMap<u32, PosInfo>> {
    let mut info = HashMap::new();
    for g in &s.gvcfs {
        let mut t = Tbx::open(&indexed_url(&s.path, g))?;
        if !t.query(&reg.query())? { continue; }
        while let Some(line) = t.next()? {
            let p = line.split(|&c| c == b'\t').nth(1).and_then(|x| std::str::from_utf8(x).ok()).and_then(|x| x.parse::<u32>().ok());
            let Some(p) = p else { return Err(format!("{} {}: bad record", s.path, g)) };
            if !positions.contains(&p) || info.contains_key(&p) { continue; }
            let r = gvcf::parse(line).map_err(|e| format!("{} {}: {}", s.path, g, e))?;
            let nr = r.alts.iter().position(|a| *a == "<NON_REF>").map(|i| i + 1);
            let at = |v: &Vec<i32>, j: Option<usize>| j.and_then(|j| v.get(j).copied()).unwrap_or(-1);
            info.insert(p, PosInfo {
                dp: na(r.dp), dp1: na(r.dp1), refc: na(at(&r.ad, Some(0))), ref1: na(at(&r.ad1, Some(0))),
                nonref: na(at(&r.ad, nr)), nonref1: na(at(&r.ad1, nr)),
            });
        }
    }
    Ok(info)
}

/// Runs f(i) for i in 0..n on up to `threads` threads; results in order.
pub fn par_map<T: Send, F: Fn(usize) -> T + Sync>(n: usize, threads: usize, f: F) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<T>>> = Mutex::new((0..n).map(|_| None).collect());
    std::thread::scope(|sc| {
        for _ in 0..threads.max(1).min(n.max(1)) {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= n { break; }
                let r = f(i);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

/// SHA-256 of the site keys: chr, pos, refnt and altnt of every row, tab-separated, one row per line.
pub fn keys_sha<'a>(rows: impl Iterator<Item = (&'a str, u32, &'a str, &'a str)>) -> String {
    let mut h = Sha256::new();
    for (c, p, r, a) in rows { h.update(format!("{}\t{}\t{}\t{}\n", c, p, r, a).as_bytes()); }
    h.hex()
}

pub fn run(o: &Opts) -> R<()> {
    let t0 = std::time::Instant::now();
    let reg = Region::parse(&o.region)?;
    if o.cells.is_empty() { return Err("no cell CREVs given".into()); }
    let specs: Vec<(&String, &'static str)> = o.bulks.iter().map(|p| (p, "bulk")).chain(o.cells.iter().map(|p| (p, "cell"))).collect();
    let samples: Vec<Sample> = par_map(specs.len(), o.threads, |i| open_sample(specs[i].0, specs[i].1)).into_iter().collect::<R<_>>()?;
    let mut seen = HashSet::new();
    for s in &samples { if !seen.insert(s.name.clone()) { return Err(format!("two samples are named {} (the second: {})", s.name, s.path)); } }

    // Pass 1, and the catalog.
    let p1: Vec<_> = par_map(samples.len(), o.threads, |i| pass1(&samples[i], &reg)).into_iter().collect::<R<_>>()?;
    let mut catalog: BTreeMap<Key, (bool, bool)> = BTreeMap::new();
    for (s, (named, _)) in samples.iter().zip(&p1) {
        for k in named.keys() {
            let e = catalog.entry(k.clone()).or_insert((false, false));
            if s.role == "cell" { e.0 = true } else { e.1 = true }
        }
    }
    let keys: Vec<Key> = catalog.keys().cloned().collect();
    let n = keys.len();
    let positions: HashSet<u32> = keys.iter().map(|k| k.pos).collect();
    let sha = keys_sha(keys.iter().map(|k| (reg.chrom.as_str(), k.pos, k.refa.as_str(), k.alt.as_str())));

    // Pass 2: each sample's block, written as it is filled.
    let tmp = format!("{}.tmp.d", o.out);
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).map_err(|e| format!("{}: {}", tmp, e))?;
    let res = (|| -> R<()> {
        let agg = Mutex::new((vec![0u32; n], vec![0u32; n], vec![0u64; n]));
        par_map(samples.len(), o.threads, |i| -> R<()> {
            let s = &samples[i];
            let (named, evid) = &p1[i];
            let info = pass2(s, &reg, &positions)?;
            let mut c: Vec<Vec<u32>> = vec![Vec::with_capacity(n); 7];
            for k in &keys {
                let v = if let Some(x) = named.get(k) {
                    [x.dp, x.dp1, x.refc, x.alt, x.ref1, x.alt1, SRC_GVCF]
                } else if let Some(pi) = info.get(&k.pos) {
                    if let Some(&(r, a)) = evid.get(k) {
                        [pi.dp, pi.dp1, r, a, NA, NA, SRC_EVIDENCE]
                    } else if pi.nonref == 0 {
                        [pi.dp, pi.dp1, pi.refc, 0, pi.ref1, if pi.nonref1 == 0 { 0 } else { NA }, SRC_GVCF]
                    } else {
                        [pi.dp, pi.dp1, pi.refc, NA, pi.ref1, NA, SRC_NONE]
                    }
                } else { [NA, NA, NA, NA, NA, NA, SRC_NONE] };
                for (col, x) in c.iter_mut().zip(v) { col.push(x); }
            }
            if s.role == "cell" {
                let mut g = agg.lock().unwrap();
                for j in 0..n {
                    if c[0][j] != NA && c[0][j] > 0 { g.0[j] += 1; }
                    if c[3][j] != NA && c[3][j] > 0 { g.1[j] += 1; g.2[j] += c[3][j] as u64; }
                }
            }
            let names = ["dp", "dp1", "ref", "alt", "ref1", "alt1", "src"];
            let b = Block { sample: s.name.clone(), role: s.role.into(), n_sites: n as u64, sites_sha256: sha.clone(),
                            columns: names.iter().map(|x| x.to_string()).zip(c).collect() };
            b.write(&format!("{}/{}.bin", tmp, s.name))
        }).into_iter().collect::<R<Vec<()>>>()?;
        let (cov, calt, atot) = agg.into_inner().unwrap();

        let mut sites = crate::ffi::BgzfWriter::create(&format!("{}/sites.tsv.gz", tmp))?;
        sites.write(SITES_HEADER.as_bytes())?;
        for (j, (k, &(c, b))) in catalog.iter().enumerate() {
            let src = match (c, b) { (true, true) => "gvcf,bulk", (true, false) => "gvcf", _ => "bulk" };
            sites.write(format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tNA\t.\n", reg.chrom, k.pos, k.refa, k.alt, gvcf::muttype(k), src, cov[j], calt[j], atot[j]).as_bytes())?;
        }
        sites.finish()?;
        let mut nm = crate::ffi::BgzfWriter::create(&format!("{}/nearmiss.tsv.gz", tmp))?;
        nm.write(NEARMISS_HEADER.as_bytes())?;
        nm.finish()?;

        let manifest = J::obj(vec![
            ("format", J::s("scantk-combine-region")), ("format_version", J::n(1)),
            ("made_by", J::s(&format!("scantk combine {}", env!("CARGO_PKG_VERSION")))),
            ("command", J::s(&o.command)),
            ("region", J::obj(vec![("chrom", J::s(&reg.chrom)), ("start", J::n(reg.start as u64)),
                                   ("end", if reg.end == u32::MAX { J::Null } else { J::n(reg.end as u64) })])),
            ("n_sites", J::n(n as u64)), ("site_keys_sha256", J::s(&sha)),
            ("samples", J::Arr(samples.iter().map(|s| J::obj(vec![
                ("name", J::s(&s.name)), ("role", J::s(s.role)), ("member", J::s(&format!("samples/{}.bin", s.name))),
                ("crev", J::s(&s.path)), ("crev_size", J::n(s.size)), ("crev_manifest_sha256", J::s(&s.manifest_sha)),
                ("gvcfs", J::Arr(s.gvcfs.iter().map(|g| J::s(g)).collect())),
            ])).collect())),
            ("stages", J::obj(vec![("catalog", J::s("gvcf union")), ("sharing_test", J::Null), ("targeted_counts", J::Null),
                                   ("cigars", J::Null), ("indel_reassembly", J::Null), ("panel", J::Null), ("nearmiss_band", J::Null)])),
        ]).write();

        let part = format!("{}.part", o.out);
        let mut z = ZipWriter::create(&part)?;
        z.add_bytes("manifest.json", manifest.as_bytes())?;
        z.add_file("sites.tsv.gz", &format!("{}/sites.tsv.gz", tmp))?;
        for s in &samples { z.add_file(&format!("samples/{}.bin", s.name), &format!("{}/{}.bin", tmp, s.name))?; }
        z.add_file("nearmiss.tsv.gz", &format!("{}/nearmiss.tsv.gz", tmp))?;
        z.finish()?;
        std::fs::rename(&part, &o.out).map_err(|e| format!("{}: {}", o.out, e))
    })();
    let _ = std::fs::remove_dir_all(&tmp);
    if res.is_err() { let _ = std::fs::remove_file(format!("{}.part", o.out)); }
    res?;
    eprintln!("scantk combine region {}: {} samples, {} sites, {:.1} s", reg.query(), samples.len(), n, t0.elapsed().as_secs_f64());
    Ok(())
}
