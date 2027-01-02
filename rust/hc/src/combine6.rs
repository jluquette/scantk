//! scantk combine stage 6 in Rust (docs/notes/combine-rust.md, step 2): at each variant position outside the
//! indel intervals, the samples' GVCF records (with stage 4's rescored records patched in) merged and
//! genotyped as GATK 4.7.0.0 does it in ScantkCombine.genotype: ReferenceConfidenceVariantContextMerger.merge
//! (removeNonRef, samples not uniquified) and GenotypeGVCFsEngine.callRegion (regenotypeVC), StandardAnnotation
//! with dbSNP; then the same records genotyped again with AD/DP taken from AD_MMQ1/DP_MMQ1 (--low-mmq), whose
//! AD/DP become the call's AD_MMQ1/DP_MMQ1.
//!
//! The merge (per position p; records starting at p "here", the others spanning p):
//!   reference allele: the longest REF of the records starting at p; a record starting at p has its alternates
//!   extended by the reference's extra bases; a spanning record's REF becomes no-call, its alternates * (when
//!   shorter than its REF) or no-call, <NON_REF> kept. The merged alleles: REF, then each record's alleles in
//!   order (no <NON_REF>, no no-call), then * if a spanning deletion and a variant record starting at p were
//!   seen. Each genotype's PL and AD are remapped (alleles a record lacks take its <NON_REF>), its GT becomes a
//!   no-call; GQ, DP and the other FORMAT fields are kept as they are (AD_MMQ1 is not remapped: the low pass
//!   remaps it as AD). INFO: DP is the sum of the records' INFO DP; RAW_MQandDP is summed; other numbers of the
//!   records starting at p take the median (the upper one); AC, AF, AN, MLEAC, MLEAF are dropped.
//! regenotypeVC: with alternates and DP > 0, GenotypingEngine.calculateGenotypes (geno::calculate_genotypes_opt),
//!   QUAL >= 30, not only *; MQ from RAW_MQandDP; reverse trimming; Number=R/A FORMAT fields follow the kept
//!   alleles; a site needs a called alternate allele. GQ-0 hom-ref genotypes without depth become no-calls;
//!   AC/AF/AN, FS/SOR (FORMAT SB, then dropped), QD (jitter above 35 from GATK's java.util.Random), ExcessHet,
//!   InbreedingCoeff (10 samples or more), dbSNP ID and DB. PGT of a hom-var genotype becomes 1|1.
use crate::annot::{excess_het, inbreeding_coeff, jfmt};
use crate::dbsnp::Dbsnp;
use crate::geno::{self, CallArgs, NON_REF, SPAN_DEL};
use crate::ggvcf::{fs_value, parse_def, sor_value, Cnt, JRandom, Ty};
use crate::vcf::fmt_double;
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;

type R<T> = Result<T, String>;

const AD_LOW: &str = "AD_MMQ1";
const DP_LOW: &str = "DP_MMQ1";

/// The INFO and FORMAT definitions of the samples' GVCF headers (the first of an ID wins).
#[derive(Default)]
pub struct Defs { pub info: HashMap<String, (Cnt, Ty)>, pub format: HashMap<String, (Cnt, Ty)>, pub lines: Vec<String> }

impl Defs {
    pub fn add(&mut self, header_lines: &[String]) {
        for l in header_lines {
            if l.starts_with("##INFO=") { if let Some((id, c, t)) = parse_def(l) { self.info.entry(id).or_insert((c, t)); } }
            if l.starts_with("##FORMAT=") { if let Some((id, c, t)) = parse_def(l) { self.format.entry(id).or_insert((c, t)); } }
            if l.starts_with("##") && !self.lines.contains(l) { self.lines.push(l.clone()); }
        }
    }
}

/// One sample's genotype as htsjdk holds it (GT allele indices, -1 no-call; "." values absent).
#[derive(Clone, Debug)]
pub struct G {
    pub gt: (i32, i32),
    pub phased: bool,
    pub gq: Option<i32>,
    pub dp: Option<i32>,
    pub ad: Option<Vec<i32>>,
    pub pl: Option<Vec<i32>>,
    pub ext: Vec<(String, String)>,
}

impl G {
    fn attr(&self, k: &str) -> Option<&str> { self.ext.iter().find(|x| x.0 == k).map(|x| x.1.as_str()) }
    fn set(&mut self, k: &str, v: String) {
        match self.ext.iter_mut().find(|x| x.0 == k) { Some(x) => x.1 = v, None => self.ext.push((k.to_string(), v)) }
    }
    fn homref(&self) -> bool { self.gt == (0, 0) }
    fn nocall(&self) -> bool { self.gt == (-1, -1) }
}

/// One GVCF record of one sample.
#[derive(Debug)]
pub struct GRec {
    pub start: i64,
    pub end: i64,
    pub alleles: Vec<String>,
    pub info: Vec<(String, String)>,
    pub g: G,
}

fn ints(v: &str) -> R<Vec<i32>> { v.split(',').map(|x| x.parse::<i32>().map_err(|_| format!("bad integer {}", x))).collect() }

impl GRec {
    pub fn parse(line: &str) -> R<GRec> {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 10 { return Err(format!("a GVCF record with {} columns (one sample expected)", f.len())); }
        let start: i64 = f[1].parse().map_err(|_| format!("bad POS {}", f[1]))?;
        let mut alleles = vec![f[3].to_string()];
        if f[4] != "." { alleles.extend(f[4].split(',').map(String::from)); }
        let mut info = Vec::new();
        let mut end = start + f[3].len() as i64 - 1;
        if f[7] != "." {
            for kv in f[7].split(';') {
                let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
                if k == "END" { end = v.parse().map_err(|_| format!("{}:{}: bad END {}", f[0], start, v))?; }
                info.push((k.to_string(), v.to_string()));
            }
        }
        let keys: Vec<&str> = f[8].split(':').collect();
        let vals: Vec<&str> = f[9].split(':').collect();
        let mut g = G { gt: (-1, -1), phased: false, gq: None, dp: None, ad: None, pl: None, ext: Vec::new() };
        for (i, k) in keys.iter().enumerate() {
            let Some(&v) = vals.get(i) else { break };
            if *k == "GT" {
                g.phased = v.contains('|');
                let a: Vec<i32> = v.split(['/', '|']).map(|x| if x == "." { Ok(-1) } else { x.parse::<i32>().map_err(|_| format!("{}:{}: bad GT {}", f[0], start, v)) }).collect::<R<_>>()?;
                if a.len() != 2 { return Err(format!("{}:{}: GT {} is not diploid", f[0], start, v)); }
                g.gt = (a[0], a[1]);
                continue;
            }
            if v == "." { continue; }
            let at = |e: String| format!("{}:{}: {}", f[0], start, e);
            match *k {
                "GQ" => g.gq = Some(v.parse().map_err(|_| at(format!("bad GQ {}", v)))?),
                "DP" => g.dp = Some(v.parse().map_err(|_| at(format!("bad DP {}", v)))?),
                "AD" => g.ad = Some(ints(v).map_err(at)?),
                "PL" => g.pl = Some(ints(v).map_err(at)?),
                _ => g.ext.push((k.to_string(), v.to_string())),
            }
        }
        Ok(GRec { start, end, alleles, info, g })
    }
    fn has_real_alt(&self) -> bool { self.alleles[1..].iter().any(|a| crate::combine::real_alt(a)) }
}

fn symbolic(a: &str) -> bool { a.starts_with('<') || a.ends_with('>') || a.contains('[') || a.contains(']') }

/// htsjdk VariantContext.isMixed (alternates of more than one type) and isSymbolic (only symbolic alternates).
fn vc_types(r: &GRec) -> (bool, bool) {
    let rl = r.alleles[0].len();
    let mut ty: Vec<u8> = Vec::new();
    for a in &r.alleles[1..] {
        let t = if symbolic(a) { 0 } else if a.len() == rl { if rl == 1 { 1 } else { 2 } } else { 3 };
        if !ty.contains(&t) { ty.push(t); }
    }
    (ty.len() > 1, ty.len() == 1 && ty[0] == 0)
}

#[derive(Clone, Copy, PartialEq, PartialOrd, Debug)]
enum Num { I(i32), D(f64) }

/// One sample's merged genotype.
#[derive(Clone)]
struct MG { s: usize, g: G }

struct Merged { alleles: Vec<String>, gts: Vec<MG>, depth: i64, attrs: BTreeMap<String, Num>, raw_mq: Option<(i64, i64)> }

/// GenotypeIndexCalculator.newToOldGenotypeMap (diploid) applied to PLs.
fn remap_pl(pl: &[i32], idx: &[usize]) -> R<Vec<i32>> {
    let mut out = Vec::with_capacity(idx.len() * (idx.len() + 1) / 2);
    for (a, b) in geno::diploid(idx.len()) {
        let o = geno::gidx(idx[a], idx[b]);
        out.push(*pl.get(o).ok_or("PLs shorter than the alleles need")?);
    }
    Ok(out)
}

/// ReferenceConfidenceVariantContextMerger.merge(here, p, removeNonRef = true, samplesAreUniquified = false).
/// low: each genotype's AD/DP taken from AD_MMQ1/DP_MMQ1 first (ScantkCombine.lowAsStandard).
fn merge(here: &[(usize, Rc<GRec>)], p: i64, low: bool, defs: &Defs) -> R<Merged> {
    let mut refa: Option<&str> = None;
    for (_, r) in here.iter().filter(|(_, r)| r.start == p) {
        let x = r.alleles[0].as_str();
        refa = match refa {
            None => Some(x),
            Some(y) if y.len() < x.len() => Some(x),
            Some(y) if y.len() == x.len() && y != x => return Err(format!("{}: reference alleles {} and {} disagree", p, y, x)),
            Some(y) => Some(y),
        };
    }
    let refa = refa.ok_or_else(|| format!("{}: no record starts here", p))?.to_string();
    // each record's alleles as the merge sees them ("." for no-call)
    let mut remapped: Vec<Vec<String>> = Vec::with_capacity(here.len());
    let (mut saw_sd, mut saw_nonspan) = (false, false);
    for (_, r) in here {
        let spanning = r.start != p;
        let (mixed, _) = vc_types(r);
        let mut v = Vec::with_capacity(r.alleles.len());
        if spanning {
            v.push(".".to_string());
            for a in &r.alleles[1..] {
                v.push(if a.as_bytes() == NON_REF { a.clone() } else if !symbolic(a) && a.len() < r.alleles[0].len() { "*".into() } else { ".".into() });
            }
        } else {
            if refa.len() < r.alleles[0].len() { return Err(format!("{}: the wrong reference was selected", p)); }
            let extra = &refa[r.alleles[0].len()..];
            v.push(refa.clone());
            for a in &r.alleles[1..] {
                v.push(if symbolic(a) || a == "*" || a == "." { a.clone() } else { format!("{}{}", a, extra) });
            }
        }
        saw_sd |= (spanning && mixed) || r.alleles.iter().any(|a| a == "*" || a == "<*:DEL>");
        saw_nonspan |= !spanning && mixed;
        remapped.push(v);
    }
    let mut alleles = vec![refa.clone()];
    for ((_, r), v) in here.iter().zip(&remapped) {
        let (_, vsym) = vc_types(r);
        for a in &v[1..] {
            if a.as_bytes() == NON_REF || a == "." || (symbolic(a) && vsym) { continue; }
            if !alleles[1..].contains(a) { alleles.push(a.clone()); }
        }
    }
    if saw_sd && saw_nonspan && !alleles[1..].iter().any(|a| a == "*") { alleles.push("*".into()); }
    // genotypes
    let mut gts = Vec::with_capacity(here.len());
    let mut depth: i64 = 0;
    for ((s, r), v) in here.iter().zip(&remapped) {
        let mut g = r.g.clone();
        if low {
            if let Some(a) = g.attr(AD_LOW) { g.ad = Some(ints(a)?); if let Some(d) = g.attr(DP_LOW) { g.dp = Some(d.parse().map_err(|_| "bad DP_MMQ1")?); } }
        }
        let o = g.clone(); // the genotype makeGenotypeCall sees as the original
        if g.pl.is_some() || g.ad.is_some() {
            let nr = v.iter().position(|a| a.as_bytes() == NON_REF)
                .ok_or_else(|| format!("{}: a record without <NON_REF> (not a HaplotypeCaller GVCF)", p))?;
            let nsd = v.iter().filter(|a| *a == "*").count();
            let mut idx = vec![0usize; alleles.len()];
            for (i, t) in alleles.iter().enumerate().skip(1) {
                if t == "*" && nsd > 1 && g.pl.is_some() {
                    // indexOfBestDel: the * whose hom-var PL is lowest
                    let pl = g.pl.as_ref().unwrap();
                    let (mut best, mut bpl) = (None, i32::MAX);
                    for (j, a) in v.iter().enumerate() {
                        if a == "*" { let x = pl[geno::gidx(j, j)]; if x < bpl { best = Some(j); bpl = x; } }
                    }
                    idx[i] = best.unwrap_or(nr);
                    continue;
                }
                idx[i] = v.iter().skip(1).position(|a| a == t).map(|j| j + 1).unwrap_or(nr);
            }
            if let Some(pl) = &g.pl { g.pl = Some(remap_pl(pl, &idx)?); }
            if let Some(ad) = &g.ad { g.ad = Some(idx.iter().map(|&o| ad.get(o).copied().unwrap_or(0)).collect()); }
        }
        // makeGenotypeCall (the merger is built with callGTAlleles): BEST_MATCH_TO_ORIGINAL for a genotype
        // with informative PLs or GQ > 0, else SET_TO_NO_CALL; a GQ-0 hom-ref or no-call without depth is
        // left bare
        let best = o.pl.as_ref().map_or(false, |x| x.iter().any(|&v| v != 0)) || o.gq.map_or(false, |q| q > 0);
        if best && (o.homref() || o.nocall()) && o.gq == Some(0) && o.dp == Some(0) {
            g = G { gt: (-1, -1), phased: g.phased, gq: None, dp: None, ad: None, pl: None, ext: Vec::new() };
        } else if !best || (o.gq == Some(0) && o.pl.as_ref().map_or(true, |x| x[0] == 0)) || ((o.homref() || o.nocall()) && o.gq == Some(0)) {
            g.gt = (-1, -1);
        } else {
            // bestMatchToOriginalGT: an original allele among the merged ones keeps its place, others become REF
            let m = |a: i32| -> i32 {
                if a <= 0 { return a; }
                let al = &r.alleles[a as usize];
                alleles.iter().skip(1).position(|t| t == al).map(|j| j as i32 + 1).unwrap_or(0)
            };
            g.gt = (m(o.gt.0), m(o.gt.1));
        }
        // calculateVCDepth
        depth += match r.info.iter().find(|x| x.0 == "DP") {
            Some((_, v)) => v.parse::<i64>().unwrap_or(0),
            None => r.g.attr("MIN_DP").and_then(|x| x.parse::<i64>().ok()).or(g.dp.map(|x| x as i64)).unwrap_or(0),
        };
        gts.push(MG { s: *s, g });
    }
    // INFO of the records starting at p
    let mut vals: BTreeMap<String, Vec<Num>> = BTreeMap::new();
    let mut raw_mq: Option<(i64, i64)> = None;
    for (_, r) in here.iter().filter(|(_, r)| r.start == p) {
        for (k, v) in &r.info {
            if k == "RAW_MQandDP" {
                let x: Vec<i64> = v.split(',').map(|y| y.parse::<f64>().map(|z| z.round() as i64).map_err(|_| format!("{}: bad RAW_MQandDP {}", p, v))).collect::<R<_>>()?;
                if x.len() != 2 { return Err(format!("{}: RAW_MQandDP {} is not two numbers", p, v)); }
                raw_mq = Some(match raw_mq { Some((a, b)) => (a + x[0], b + x[1]), None => (x[0], x[1]) });
                continue;
            }
            let ty = defs.info.get(k).map(|d| d.1);
            let list = vals.entry(k.clone()).or_default();
            for x in v.split(['[', ',', ']']).filter(|x| !x.is_empty()) {
                let n = match ty {
                    Some(Ty::Int) => x.parse::<i32>().ok().map(Num::I),
                    Some(Ty::Float) => x.parse::<f64>().ok().map(Num::D),
                    Some(_) => None,
                    None => if x.contains('.') { x.parse::<f64>().ok().map(Num::D) } else { x.parse::<i32>().ok().map(Num::I) },
                };
                match n { Some(n) => list.push(n), None => break }
            }
        }
    }
    let mut attrs = BTreeMap::new();
    for (k, mut v) in vals {
        if v.is_empty() { continue; }
        v.sort_by(|a, b| match (a, b) {
            (Num::I(x), Num::I(y)) => x.cmp(y),
            (Num::D(x), Num::D(y)) => x.total_cmp(y),
            _ => std::cmp::Ordering::Equal,
        });
        attrs.insert(k, v[v.len() / 2]);
    }
    for k in ["AC", "AF", "AN", "MLEAC", "MLEAF", "END"] { attrs.remove(k); }
    Ok(Merged { alleles, gts, depth, attrs, raw_mq })
}

/// One output record before formatting.
pub struct Out {
    pub alleles: Vec<String>,
    pub id: String,
    pub qual: f64,
    pub info: Vec<(String, String)>,
    /// per merged genotype: sample, GT (None for a bare no-call), genotype
    pub gts: Vec<(usize, G)>,
}

pub struct Site<'a> { pub contig: &'a str, pub p: i64, pub defs: &'a Defs, pub args: &'a CallArgs }

/// GenotypeGVCFsEngine.callRegion at p (regenotypeVC and annotateContext); None: no record.
fn call_region(x: &Site, here: &[(usize, Rc<GRec>)], low: bool, rng: &mut JRandom, db: Option<&mut Dbsnp>) -> R<Option<Out>> {
    let m = merge(here, x.p, low, x.defs)?;
    if m.alleles.len() < 2 || m.depth <= 0 { return Ok(None); }
    let ab: Vec<Vec<u8>> = m.alleles.iter().map(|a| a.as_bytes().to_vec()).collect();
    let pls: Vec<Option<&[i32]>> = m.gts.iter().map(|g| g.g.pl.as_deref()).collect();
    let nodata: Vec<bool> = m.gts.iter().map(|g| (g.g.homref() || g.g.nocall()) && g.g.gq == Some(0) && g.g.dp == Some(0)).collect();
    if m.gts.iter().any(|g| g.g.pl.is_none() && g.g.homref() && g.g.gq.is_some()) {
        return Err(format!("{}: a hom-ref genotype without PLs (GQ-approximated likelihoods are not ported)", x.p));
    }
    let Some(call) = geno::calculate_genotypes_opt(&ab, &pls, &nodata, &[], x.p, x.args)? else { return Ok(None) };
    let keep = &call.alleles;
    // isProperlyPolymorphic
    if keep.len() < 2 || (keep.len() == 2 && ab[keep[1]] == SPAN_DEL) { return Ok(None); }
    let kal: Vec<Vec<u8>> = keep.iter().map(|&i| ab[i].clone()).collect();
    let rt = geno::reverse_trim(&kal);
    let tal: Vec<String> = kal.iter().map(|a| String::from_utf8_lossy(if a == SPAN_DEL || rt == 0 { a } else { &a[..a.len() - rt] }).into_owned()).collect();
    // genotypes: subsetAlleles + makeGenotypeCall, then subsetAlleleSpecificFormatFields
    let mut gts: Vec<(usize, G)> = Vec::with_capacity(m.gts.len());
    for (i, mg) in m.gts.iter().enumerate() {
        let mut g = mg.g.clone();
        if nodata[i] {
            gts.push((mg.s, G { gt: (-1, -1), phased: g.phased, gq: None, dp: None, ad: None, pl: None, ext: Vec::new() }));
            continue;
        }
        let (g0, g1, gq, pl) = &call.gts[i];
        if g.pl.is_some() {
            g.gt = (*g0, *g1);
            g.gq = Some(*gq);
            g.pl = Some(pl.clone());
        } else {
            // no likelihoods: bestMatchToOriginalGT against the kept alleles
            let m = |a: i32| if a < 0 { a } else { keep.iter().position(|&k| k == a as usize).map_or(0, |j| j as i32) };
            g.gt = (m(g.gt.0), m(g.gt.1));
        }
        if let Some(ad) = &g.ad { g.ad = Some(keep.iter().map(|&k| ad[k]).collect()); }
        for (k, v) in g.ext.iter_mut() {
            let Some(&(cnt, _)) = x.defs.format.get(k.as_str()) else { return Err(format!("FORMAT {} has no header definition", k)) };
            let list: Vec<&str> = v.split(',').collect();
            *v = match cnt {
                Cnt::R => keep.iter().map(|&o| list.get(o).copied().unwrap_or(".")).collect::<Vec<_>>().join(","),
                Cnt::A => keep[1..].iter().map(|&o| list.get(o - 1).copied().unwrap_or(".")).collect::<Vec<_>>().join(","),
                _ => continue,
            };
        }
        gts.push((mg.s, g));
    }
    // isPolymorphicInSamples
    if !gts.iter().any(|(_, g)| g.gt.0 > 0 || g.gt.1 > 0) { return Ok(None); }
    // assignNoCallsAnnotationExcludedGenotypes
    for (_, g) in gts.iter_mut() {
        if (g.homref() || g.nocall()) && g.dp.map_or(true, |d| d == 0) && g.gq == Some(0) { g.gt = (-1, -1); }
    }
    // INFO: the merged numbers, DP, MLEAC/MLEAF, MQ, then the annotations
    let mut info: BTreeMap<String, String> = BTreeMap::new();
    for (k, v) in &m.attrs {
        info.insert(k.clone(), match v { Num::I(i) => i.to_string(), Num::D(d) => fmt_double(*d) });
    }
    info.insert("DP".into(), m.depth.to_string());
    info.insert("MLEAC".into(), call.mleac.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    info.insert("MLEAF".into(), call.mleaf.iter().map(|&x| fmt_double(x)).collect::<Vec<_>>().join(","));
    if let Some((ssq, n)) = m.raw_mq { info.insert("MQ".into(), jfmt((ssq as f64 / n as f64).sqrt(), 2)); }
    let nalt = keep.len() - 1;
    let an: i32 = gts.iter().map(|(_, g)| (g.gt.0 >= 0) as i32 + (g.gt.1 >= 0) as i32).sum();
    let ac: Vec<i32> = (1..=nalt as i32).map(|a| gts.iter().map(|(_, g)| (g.gt.0 == a) as i32 + (g.gt.1 == a) as i32).sum()).collect();
    info.insert("AN".into(), an.to_string());
    info.insert("AC".into(), ac.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    info.insert("AF".into(), ac.iter().map(|&c| fmt_double(if an == 0 { 0.0 } else { c as f64 / an as f64 })).collect::<Vec<_>>().join(","));
    // FS and SOR from the samples' SB
    let (mut fs, mut so, mut found) = ([0i32; 4], [0i32; 4], false);
    for (_, g) in &gts {
        let Some(v) = g.attr("SB") else { continue };
        found = true;
        let d = ints(v)?;
        if d.len() != 4 { return Err(format!("{}: SB {} is not four numbers", x.p, v)); }
        let t: i32 = d.iter().sum();
        for k in 0..4 { if t > 2 { fs[k] += d[k]; } if t > 0 { so[k] += d[k]; } }
    }
    if found {
        info.insert("FS".into(), fs_value(fs)?);
        info.insert("SOR".into(), sor_value(so));
    }
    // QD
    let qual = -10.0 * call.log10_err;
    let (mut depth, mut restricted) = (0i64, 0i64);
    for (_, g) in &gts {
        let (a, b) = g.gt;
        if !(a >= 0 && b >= 0 && (a != b || a > 0)) { continue; }
        if let Some(ad) = &g.ad {
            let t: i64 = ad.iter().map(|&v| v as i64).sum();
            if t != 0 {
                if t - ad[0] as i64 > 1 { restricted += t; }
                depth += t;
                continue;
            }
        }
        if let Some(d) = g.dp { depth += d as i64; }
    }
    if restricted > 0 { depth = restricted; }
    if depth != 0 {
        let mut qd = qual / depth as f64;
        if qd >= 35.0 { qd = 30.0 + rng.next_gaussian() * 3.0; }
        info.insert("QD".into(), jfmt(qd, 2));
    }
    let tuples: Vec<(i32, i32, i32, Vec<i32>)> = gts.iter().map(|(_, g)| (g.gt.0, g.gt.1, g.gq.unwrap_or(-1), g.pl.clone().unwrap_or_default())).collect();
    if let Some(eh) = excess_het(&tuples, nalt) { info.insert("ExcessHet".into(), eh); }
    if let Some(ic) = inbreeding_coeff(&tuples, nalt) { info.insert("InbreedingCoeff".into(), ic); }
    // cleanupGenotypeAnnotations: SB dropped, PGT of hom-var 1|1, AD from DP when missing
    for (_, g) in gts.iter_mut() {
        g.ext.retain(|e| e.0 != "SB");
        if g.gt.0 > 0 && g.gt.0 == g.gt.1 && g.attr("PGT").is_some() { g.set("PGT", "1|1".into()); }
        if let Some(md) = g.attr("MIN_DP").map(String::from) { g.dp = Some(md.parse().map_err(|_| "bad MIN_DP")?); g.ext.retain(|e| e.0 != "MIN_DP"); }
        let d = g.dp.unwrap_or(0);
        if g.ad.is_none() && d > 0 { let mut a = vec![0; keep.len()]; a[0] = d; g.ad = Some(a); }
    }
    // dbSNP
    let mut id = ".".to_string();
    if let Some(db) = db {
        let al: Vec<&[u8]> = tal.iter().map(|a| a.as_bytes()).collect();
        if let Some(rs) = db.rsid(x.contig, x.p, &al)? { id = rs; info.insert("DB".into(), String::new()); }
    }
    Ok(Some(Out { alleles: tal, id, qual, info: info.into_iter().collect(), gts }))
}

/// ScantkCombine.withLow: the low pass's AD/DP as AD_MMQ1/DP_MMQ1 when its alleles are the call's.
fn with_low(mut vc: Out, low: Option<Out>, mismatch: &mut u64) -> Out {
    let Some(low) = low.filter(|l| l.alleles == vc.alleles) else { *mismatch += 1; return vc };
    for (s, g) in vc.gts.iter_mut() {
        let Some((_, l)) = low.gts.iter().find(|(t, _)| t == s) else { continue };
        if let Some(ad) = &l.ad { g.set(AD_LOW, ad.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")); }
        if let Some(dp) = l.dp { g.set(DP_LOW, dp.to_string()); }
    }
    vc
}

/// The record's line, samples in header order (a sample without a genotype is "./.").
pub fn out_line(contig: &str, p: i64, o: &Out, nsamples: usize) -> R<String> {
    let mut by: Vec<Option<&G>> = vec![None; nsamples];
    for (s, g) in &o.gts {
        if by[*s].is_some() { return Err(format!("{}:{}: sample {} has two merged records", contig, p, s)); }
        by[*s] = Some(g);
    }
    let gts: Vec<crate::vcf::Gt> = by.iter().map(|g| match g {
        None => crate::vcf::Gt::default(),
        Some(g) => {
            let mut f: Vec<(String, String)> = Vec::new();
            let j = |v: &[i32]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
            if let Some(a) = &g.ad { f.push(("AD".into(), j(a))); }
            if let Some(d) = g.dp { f.push(("DP".into(), d.to_string())); }
            if let Some(q) = g.gq { f.push(("GQ".into(), q.min(99).to_string())); }
            if let Some(pl) = &g.pl { f.push(("PL".into(), j(pl))); }
            f.extend(g.ext.iter().cloned());
            crate::vcf::Gt { gt: Some((g.gt.0, g.gt.1, g.phased)), fields: f }
        }
    }).collect();
    let al: Vec<&[u8]> = o.alleles.iter().map(|a| a.as_bytes()).collect();
    let mut info = o.info.clone();
    Ok(crate::vcf::line(contig, p, &o.id, &al, Some(o.qual), ".", &mut info, &gts))
}

/// One sample's GVCF records over the work interval, its stage-4 patches, and the records active at p.
pub struct CellRecs { pub recs: GvcfStream, pub active: Vec<Rc<Lite>>, pub patch: BTreeMap<i64, Rc<GRec>> }

/// A GVCF record as stage 6's position sweep sees it: start, end and whether it has a real ALT, with the
/// full parse deferred until a position it covers is genotyped (most records are reference blocks never used).
pub struct Lite { pub start: i64, pub end: i64, real: bool, line: String, full: std::cell::OnceCell<Rc<GRec>> }

impl Lite {
    fn from_line(line: String) -> R<Lite> {
        let mut f = line.splitn(9, '\t');
        let (_, pos, _, rref, alt, _, _, info) = (f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next());
        let (Some(pos), Some(rref), Some(alt), Some(info)) = (pos, rref, alt, info) else {
            return Err(format!("a GVCF record with too few columns: {}", line));
        };
        let start: i64 = pos.parse().map_err(|_| format!("bad POS {}", pos))?;
        let mut end = start + rref.len() as i64 - 1;
        if info != "." {
            if let Some(v) = info.split(';').find_map(|kv| kv.strip_prefix("END=")) {
                end = v.parse().map_err(|_| format!("{}: bad END {}", start, v))?;
            }
        }
        let real = alt != "." && alt.split(',').any(crate::combine::real_alt);
        Ok(Lite { start, end, real, line, full: std::cell::OnceCell::new() })
    }
    fn from_full(g: Rc<GRec>) -> Lite {
        let (start, end, real) = (g.start, g.end, g.has_real_alt());
        let full = std::cell::OnceCell::new();
        let _ = full.set(g);
        Lite { start, end, real, line: String::new(), full }
    }
    fn full(&self) -> R<Rc<GRec>> {
        if let Some(g) = self.full.get() { return Ok(g.clone()); }
        let g = Rc::new(GRec::parse(&self.line)?);
        let _ = self.full.set(g.clone());
        Ok(g)
    }
}

/// A GVCF's records over [beg, end] in file order, read through tabix a window at a time (the file's
/// records overlapping beg, then those starting in each window), so a per-base GVCF is never held whole.
pub struct GvcfStream { h: *mut std::os::raw::c_void, path: String, contig: std::ffi::CString, at: i64, end: i64, started: bool, buf: std::collections::VecDeque<Rc<Lite>> }

const STREAM_WINDOW: i64 = 100_000;

extern "C" {
    fn sk_tbx_open(path: *const std::os::raw::c_char) -> *mut std::os::raw::c_void;
    fn sk_tbx_fetch(h: *mut std::os::raw::c_void, contig: *const std::os::raw::c_char, beg: i64, end: i64, out: *mut *const u8, len: *mut usize) -> std::os::raw::c_int;
    fn sk_tbx_close(h: *mut std::os::raw::c_void);
}

impl GvcfStream {
    pub fn open(path: &str, contig: &str, beg: i64, end: i64) -> R<GvcfStream> {
        let c = std::ffi::CString::new(path).map_err(|_| "bad path")?;
        let h = unsafe { sk_tbx_open(c.as_ptr()) };
        if h.is_null() { return Err(format!("{}: cannot open it with its tabix index", path)); }
        Ok(GvcfStream { h, path: path.to_string(), contig: std::ffi::CString::new(contig).map_err(|_| "bad contig")?, at: beg, end, started: false, buf: Default::default() })
    }
    fn fill(&mut self) -> R<()> {
        while self.buf.is_empty() && self.at <= self.end {
            let (beg, e) = (self.at, (self.at + STREAM_WINDOW - 1).min(self.end));
            let (mut o, mut n) = (std::ptr::null(), 0usize);
            let r = unsafe { sk_tbx_fetch(self.h, self.contig.as_ptr(), beg - 1, e, &mut o, &mut n) };
            if r < 0 { return Err(format!("{}: cannot read {}-{}", self.path, beg, e)); }
            let text = if r > 0 && n > 0 { String::from_utf8_lossy(unsafe { std::slice::from_raw_parts(o, n) }).into_owned() } else { String::new() };
            for l in text.lines() {
                let g = Lite::from_line(l.to_string())?;
                // later windows: only the records starting in them (the others came with an earlier window);
                // the first window also gives the records overlapping the interval's start
                if g.start >= beg || !self.started { self.buf.push_back(Rc::new(g)); }
            }
            self.started = true;
            self.at = e + 1;
        }
        Ok(())
    }
    pub fn peek(&mut self) -> R<Option<&Rc<Lite>>> { self.fill()?; Ok(self.buf.front()) }
    pub fn pop(&mut self) -> Option<Rc<Lite>> { self.buf.pop_front() }
}
impl Drop for GvcfStream { fn drop(&mut self) { unsafe { sk_tbx_close(self.h) } } }

pub struct Counts { pub genotyped: u64, pub dropped_skipped: u64, pub low_mismatch: u64 }

/// ScantkCombine.genotype over one work interval: the stage-6 lines (unsorted against the indel calls).
pub fn genotype(contig: &str, iv: (i64, i64), cells: &mut [CellRecs], inside_indel: &dyn Fn(i64) -> bool,
                dropped_only: &dyn Fn(i64) -> bool, defs: &Defs, args: &CallArgs, rng: &mut JRandom,
                mut db: Option<&mut Dbsnp>, low_mmq: bool, counts: &mut Counts) -> R<Vec<(i64, String)>> {
    let mut out = Vec::new();
    let n = cells.len();
    loop {
        let mut p: Option<i64> = None;
        for c in cells.iter_mut() { if let Some(r) = c.recs.peek()? { p = Some(p.map_or(r.start, |q: i64| q.min(r.start))); } }
        let Some(p) = p else { break };
        let mut variant = false;
        for c in cells.iter_mut() {
            c.active.retain(|r| r.end >= p);
            if c.recs.peek()?.map_or(false, |r| r.start == p) { c.active.clear(); }
            let patch = c.patch.get(&p).cloned();
            while c.recs.peek()?.map_or(false, |r| r.start == p) {
                let r = c.recs.pop().unwrap();
                if patch.is_none() { variant |= r.real; c.active.push(r); }
            }
            if let Some(pt) = patch { variant |= pt.has_real_alt(); c.active.push(Rc::new(Lite::from_full(pt))); }
        }
        if !variant || p < iv.0 || inside_indel(p) { continue; }
        if dropped_only(p) { counts.dropped_skipped += 1; continue; }
        let mut here: Vec<(usize, Rc<GRec>)> = Vec::new();
        for (ci, c) in cells.iter().enumerate() {
            for r in &c.active { here.push((ci, r.full()?)); }
        }
        counts.genotyped += 1;
        let site = Site { contig, p, defs, args };
        let vc = call_region(&site, &here, false, rng, db.as_deref_mut())?;
        let Some(vc) = vc else { continue };
        if vc.alleles[1..].iter().all(|a| a == "*") { continue; } // isSpanningDeletionOnly
        let vc = if low_mmq {
            let mut r2 = rng.clone();
            let low = call_region(&site, &here, true, &mut r2, db.as_deref_mut())?;
            with_low(vc, low, &mut counts.low_mismatch)
        } else { vc };
        out.push((p, out_line(contig, p, &vc, n)?));
    }
    Ok(out)
}

// ---- step 2: stage 6 on Java's stage 1-5 results (SCANTK_COMBINE_FROM=DIR, a SCANTK_COMBINE_DUMP of Java) ----

/// A text file's lines (bgzipped or not) through htslib.
fn text_lines(path: &str, header_only: bool) -> R<Vec<String>> {
    use std::os::raw::{c_char, c_int, c_void};
    extern "C" { fn sk_text_open(path: *const c_char) -> *mut c_void; fn sk_text_getline(h: *mut c_void, out: *mut *const u8, len: *mut usize) -> c_int; fn sk_text_close(h: *mut c_void); }
    let c = std::ffi::CString::new(path).map_err(|_| "bad path")?;
    let h = unsafe { sk_text_open(c.as_ptr()) };
    if h.is_null() { return Err(format!("{}: cannot open it", path)); }
    let mut out = Vec::new();
    loop {
        let (mut o, mut n) = (std::ptr::null(), 0usize);
        if unsafe { sk_text_getline(h, &mut o, &mut n) } != 0 { break; }
        let l = String::from_utf8_lossy(unsafe { std::slice::from_raw_parts(o, n) }).into_owned();
        if header_only && !l.starts_with('#') { break; }
        out.push(l);
    }
    unsafe { sk_text_close(h) };
    Ok(out)
}

/// `over`: the Rust stage 4's overrides per cell (None: Java's, from the dump).
pub fn stage6_from(c: &crate::combine::Combine, dir: &str, over: Option<&[BTreeMap<i64, String>]>,
                   indel: Option<&[String]>) -> R<(String, Counts)> {
    use std::collections::BTreeSet;
    let rd = |n: &str| std::fs::read_to_string(format!("{}/stage5.{}", dir, n)).map_err(|e| format!("{}/stage5.{}: {}", dir, n, e));
    // union / dropped positions and indel intervals, as Java left them after stage 5
    let (mut kept, mut dropped): (BTreeSet<(String, i64)>, BTreeSet<(String, i64)>) = (BTreeSet::new(), BTreeSet::new());
    for l in rd("union.tsv")?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        let k = (f[0].to_string(), f[1].parse::<i64>().map_err(|_| "bad union pos")?);
        if f[4] == "dropped" { dropped.insert(k); } else { kept.insert(k); }
    }
    let mut ivs: Vec<(String, i64, i64)> = Vec::new();
    for l in rd("intervals.tsv")?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        ivs.push((f[0].to_string(), f[1].parse().map_err(|_| "bad interval")?, f[2].parse().map_err(|_| "bad interval")?));
    }
    let r: Vec<String> = rd("random.tsv")?.trim().split('\t').map(String::from).collect();
    let rng = JRandom { seed: r[0].parse().map_err(|_| "bad seed")?, next_g: if r[1] == "true" { Some(f64::from_bits(r[2].parse::<i64>().map_err(|_| "bad gaussian")? as u64)) } else { None } };
    let java_over: Vec<BTreeMap<i64, String>>;
    let over = match over {
        Some(o) => o,
        None => {
            let mut v = Vec::new();
            for cell in &c.cells {
                let t = rd(&format!("override.{}.vcf", cell.sample))?;
                v.push(t.lines().filter(|l| !l.starts_with('#')).enumerate().map(|(i, l)| (i as i64, l.to_string())).collect());
            }
            java_over = v; &java_over
        }
    };
    let indel_lines: Vec<String> = match indel {
        Some(v) => v.to_vec(),
        None => rd("indelcalls.vcf")?.lines().filter(|l| !l.starts_with('#')).map(String::from).collect(),
    };
    stage6_core(c, &kept, &dropped, &ivs, rng, over, &indel_lines)
}

/// Stage 6 from Rust's own stage 1-3 bookkeeping (union, dropped alleles, indel intervals; Java leaves them
/// unchanged through stages 4-5), GATK's generator at its initial seed, and stage 4-5's overrides and calls.
pub fn stage6(c: &crate::combine::Combine, over: &[BTreeMap<i64, String>], indel: &[String]) -> R<(String, Counts)> {
    use std::collections::BTreeSet;
    let (mut kept, mut dropped): (BTreeSet<(String, i64)>, BTreeSet<(String, i64)>) = (BTreeSet::new(), BTreeSet::new());
    let mut ivs: Vec<(String, i64, i64)> = Vec::new();
    for w in &c.works {
        for (p, al) in &w.union {
            let dr = w.dropped.get(p);
            if al.iter().any(|a| dr.map_or(true, |d| !d.contains(a))) { kept.insert((w.contig.clone(), *p)); }
        }
        for (p, al) in &w.dropped { if !al.is_empty() { dropped.insert((w.contig.clone(), *p)); } }
        for x in &w.indel_intervals { ivs.push((w.contig.clone(), x.0, x.1)); }
    }
    stage6_core(c, &kept, &dropped, &ivs, JRandom::new(47382911), over, indel)
}

fn stage6_core(c: &crate::combine::Combine, kept: &std::collections::BTreeSet<(String, i64)>,
               dropped: &std::collections::BTreeSet<(String, i64)>, ivs: &[(String, i64, i64)], mut rng: JRandom,
               over: &[BTreeMap<i64, String>], indel_lines: &[String]) -> R<(String, Counts)> {
    let mut defs = Defs::default();
    let mut hlines = Vec::new();
    for cell in &c.cells { let h = text_lines(&cell.gvcf, true)?; defs.add(&h); if hlines.is_empty() { hlines = h; } }
    let mut db = match &c.o.dbsnp { Some(p) => Some(Dbsnp::open(p)?), None => None };
    let args = CallArgs { snp_het: 0.001, indel_het: 1.25e-4, het_sd: 0.01, std_conf: 30.0, all_pls: false, emit_all_active: false,
                          emit_all_confident: false, keep_all: false, max_alt: 6, contig: 0 };
    let mut counts = Counts { genotyped: 0, dropped_skipped: 0, low_mismatch: 0 };
    let mut body: Vec<(i64, String)> = Vec::new();
    let mut contigs: Vec<String> = Vec::new();
    for w in &c.works {
        if !contigs.contains(&w.contig) { contigs.push(w.contig.clone()); }
        let mut a = args.clone();
        a.contig = 0x4000_0000 + contigs.iter().position(|x| *x == w.contig).unwrap() as i32;
        let mut cells: Vec<CellRecs> = Vec::new();
        for (ci, cell) in c.cells.iter().enumerate() {
            let recs = GvcfStream::open(&cell.gvcf, &w.contig, w.start, w.end)?;
            let mut patch = BTreeMap::new();
            for l in over[ci].values() {
                let g = GRec::parse(l)?;
                if l.split('\t').next() == Some(w.contig.as_str()) { patch.insert(g.start, Rc::new(g)); }
            }
            cells.push(CellRecs { recs, active: Vec::new(), patch });
        }
        let my_ivs: Vec<(i64, i64)> = ivs.iter().filter(|x| x.0 == w.contig).map(|x| (x.1, x.2)).collect();
        let inside = |p: i64| my_ivs.iter().any(|&(s, e)| s <= p && p <= e);
        let dropped_only = |p: i64| { let k = (w.contig.clone(), p); dropped.contains(&k) && !kept.contains(&k) };
        let mut out = genotype(&w.contig, (w.start, w.end), &mut cells, &inside, &dropped_only, &defs, &a, &mut rng, db.as_mut(),
                               c.o.low_mmq.is_some(), &mut counts)?;
        for l in indel_lines {
            let f: Vec<&str> = l.splitn(3, '\t').collect();
            let p: i64 = f[1].parse().map_err(|_| "bad indel call POS")?;
            if f[0] == w.contig && p >= w.start && p <= w.end { out.push((p, l.clone())); }
        }
        out.sort_by_key(|x| x.0);
        body.extend(out);
    }
    if let Some(f) = &c.o.indel_intervals_output {
        let t: String = ivs.iter().map(|x| format!("{}\t{}\t{}\n", x.0, x.1, x.2)).collect();
        std::fs::write(f, t).map_err(|e| format!("{}: {}", f, e))?;
    }
    let samples: Vec<String> = c.cells.iter().map(|x| x.sample.clone()).collect();
    let mut hl: Vec<String> = hlines.iter().filter(|l| l.starts_with("##")).cloned().collect();
    // the indel stage's INFO keys (ScantkCombine.NHAP, HAPCAP)
    hl.push("##INFO=<ID=SCANTK_NHAP,Number=1,Type=Integer,Description=\"scantk combine: non-reference haplotypes assembled in the joint-reassembly region of this call\">".into());
    hl.push("##INFO=<ID=SCANTK_HAPCAP,Number=0,Type=Flag,Description=\"scantk combine: the joint-reassembly region of this call reached --max-haplotypes\">".into());
    let mut text = crate::ggvcf::out_header_as(&hl, &samples.join("\t"), "ScantkCombine", &c.o.cmdline);
    for (_, l) in body { text.push_str(&l); text.push('\n'); }
    Ok((text, counts))
}

/// ScantkCombine.adOf: a one-sample record's [ref AD, the union allele's AD, DP (-1 if none)]; None without AD.
fn ad_of(line: Option<&String>, lr: &str, a: &str) -> Option<[i32; 3]> {
    let f: Vec<&str> = line?.split('\t').collect();
    if f.len() < 10 { return None; }
    let keys: Vec<&str> = f[8].split(':').collect();
    let vals: Vec<&str> = f[9].split(':').collect();
    let get = |k: &str| keys.iter().position(|x| *x == k).and_then(|i| vals.get(i)).copied().filter(|v| !v.is_empty() && *v != ".");
    let ad: Vec<i32> = get("AD")?.split(',').map(|x| x.parse::<i32>().unwrap_or(0)).collect();
    let vr = f[3];
    let mut alt = 0;
    for (i, x) in f[4].split(',').enumerate() {
        let i = i + 1;
        if i >= ad.len() { break; }
        let xn = if lr.len() >= vr.len() { Some(format!("{}{}", x, &lr[vr.len()..])) } else { None };
        if xn.as_deref() == Some(a) || (lr.len() < vr.len() && format!("{}{}", a, &vr[lr.len()..]) == x) { alt = ad[i]; }
    }
    let dp = get("DP").and_then(|x| x.parse::<i32>().ok()).unwrap_or(-1);
    Some([ad[0], alt, dp])
}

/// --locus-metrics (ScantkCombine.writeMetrics): one row per union allele, after stage 4.
pub fn write_metrics(c: &crate::combine::Combine, shared: &[Vec<crate::combine4::Shared>], per: &[Vec<(usize, usize, u64)>],
                     over: &[BTreeMap<i64, String>]) -> R<()> {
    let Some(path) = &c.o.locus_metrics else { return Ok(()) };
    let mut out = String::from("contig\tpos\tref\talt\ttype\tstatus\tgvcf_cells\tmax_gvcf_ad\talt_read_cells\tmax_cell_alt_reads\t\
        sum_cell_alt_reads\tbulk\tbulk_gvcf\tbulk_alt_reads\tbulk_depth\tlacking_cells\tbulk_lacking\tregion\tregion_start\tregion_end\t\
        region_loci\tasm_samples\tasm_finders\tasm_reads\tregion_reads\tasm_haplotypes\tasm_cap\tasm_ms\tscored_samples\tscored_reads\t\
        score_ms\tbulk_ref_after\tbulk_alt_after\tbulk_dp_after\tmax_lacking_cell_alt_after\n");
    let always: Vec<bool> = c.cells.iter().map(|x| c.o.always.contains(&x.sample)).collect();
    for (wi, w) in c.works.iter().enumerate() {
        let mut at: HashMap<i64, usize> = HashMap::new();
        for (i, s) in shared[wi].iter().enumerate() { for &p in &s.loci { at.insert(p, i); } }
        for s in &w.stats {
            let p = s.pos;
            let (mut lacking, mut max_after, mut bulk_lacking) = (0, -1, false);
            for (ci, cell) in c.cells.iter().enumerate() {
                let lacks = cell.lack.contains(&p) && !cell.holds(p, &s.rref, &s.alt) && (always[ci] || cell.support(p, &s.rref, &s.alt) > 0);
                if !lacks { continue; }
                if always[ci] { bulk_lacking |= s.bulk.map_or(false, |b| b.0 == ci); } else {
                    lacking += 1;
                    if let Some(ad) = ad_of(over[ci].get(&p), &s.rref, &s.alt) { max_after = max_after.max(ad[1]); }
                }
            }
            let r = at.get(&p).map(|&i| (&shared[wi][i], per[wi][i]));
            let inside = w.indel_intervals.iter().any(|&(a, b)| a <= p && p <= b);
            let status = s.status.unwrap_or(if inside { "indel_interval" } else if lacking == 0 && !bulk_lacking { "not_lacked" }
                                            else if r.is_some() { "rescored" } else { "lacked_not_rescored" });
            let na = ".".to_string();
            let mut row: Vec<String> = vec![w.contig.clone(), p.to_string(), s.rref.clone(), s.alt.clone(),
                (if s.rref.len() == s.alt.len() { "snv" } else { "indel" }).into(), status.into(),
                s.gvcf_cells.to_string(), s.max_gvcf_ad.to_string(), s.alt_cells.to_string(), s.max_alt.to_string(), s.sum_alt.to_string()];
            match s.bulk {
                None => row.extend([na.clone(), na.clone(), na.clone(), na.clone()]),
                Some((b, h, alt, dp)) => row.extend([c.cells[b].sample.clone(), (h as i32).to_string(), alt.to_string(), dp.to_string()]),
            }
            row.push(lacking.to_string());
            row.push((bulk_lacking as i32).to_string());
            match r {
                None => row.extend(std::iter::repeat(na.clone()).take(14)),
                Some((x, sc)) => {
                    let nh: i64 = x.rec.as_ref().map_or(-1, |h| h.haps.len() as i64);
                    row.extend([x.id.to_string(), x.span.0.to_string(), x.span.1.to_string(), x.loci.len().to_string(),
                                x.participants.len().to_string(), x.finders.len().to_string(), x.asm_reads.to_string(), x.all_reads.to_string(),
                                if nh < 0 { na.clone() } else { nh.to_string() },
                                if nh < 0 { na.clone() } else { ((nh + 1 >= c.o.max_haplotypes as i64) as i32).to_string() },
                                format!("{:.1}", x.asm_ns as f64 / 1e6), sc.0.to_string(), sc.1.to_string(), format!("{:.1}", sc.2 as f64 / 1e6)]);
                }
            }
            let b = s.bulk.and_then(|b| ad_of(over[b.0].get(&p), &s.rref, &s.alt));
            match b {
                None => row.extend([na.clone(), na.clone(), na.clone()]),
                Some(b) => row.extend([b[0].to_string(), b[1].to_string(), if b[2] < 0 { na.clone() } else { b[2].to_string() }]),
            }
            row.push(if max_after < 0 { na.clone() } else { max_after.to_string() });
            out.push_str(&row.join("\t"));
            out.push('\n');
        }
    }
    std::fs::write(path, out).map_err(|e| format!("{}: {}", path, e))
}
