//! `scantk-hc-rs genotype-gvcfs`: GATK 4.7.0.0 GenotypeGVCFs on one sample's GVCF (a donor's bulk), in
//! Rust. Only the path scantk uses is ported: one sample, a HaplotypeCaller GVCF, default arguments
//! (StandardAnnotation, --stand-call-conf 30, no --include-non-variant-sites, no dbSNP, no
//! --force-output-intervals, no allele-specific annotations, no DRAGstr). The output equals GATK's
//! record for record (docs/notes/genotype-gvcfs.md); the header carries the same definitions.
//!
//! GenotypeGVCFs walks the GVCF's records one at a time (by variant: no --include-non-variant-sites).
//! For each record with an alternate allele other than <NON_REF>:
//!   1. ReferenceConfidenceVariantContextMerger.merge of the one record: <NON_REF> is dropped from the
//!      alleles, PL and AD; the INFO values become numbers (Integer or Float as the header says; flags
//!      and strings are dropped); INFO DP is kept; AC, AF, AN, MLEAC, MLEAF and END are dropped.
//!   2. No INFO DP (or 0): no output. MinimalGenotypingEngine.calculateGenotypes (geno::calculate_genotypes
//!      with GenotypeGVCFs' settings): QUAL, the kept alleles, GT/GQ/PL from the PLs, MLEAC/MLEAF; sites
//!      below QUAL 30 or without a kept alternate allele (or only "*") give no output.
//!   3. RAW_MQandDP becomes MQ; the alleles are reverse-trimmed; Number=R/A FORMAT fields (AD_MMQ1)
//!      follow the kept alleles.
//!   4. Annotations: AC/AF/AN, FS and SOR from FORMAT SB (then dropped), QD (with GATK's jitter above 35:
//!      java.util.Random seeded 47382911, one draw per such site in order), ExcessHet. Rank sums, DP and
//!      other numbers carry over. PGT of a hom-var genotype becomes 1|1.
//! --forced also writes the non-reference sites without genotypes (what scantk-bulk-genotype made with
//! bcftools view --include 'GT="alt"' | bcftools view --drop-genotypes).
use crate::annot::{excess_het, jfmt};
use crate::geno::{self, CallArgs, NON_REF, SPAN_DEL};
use crate::vcf::{fmt_double, fmt_qual};
use std::collections::{BTreeMap, HashMap};
use std::ffi::CString;
use std::os::raw::{c_char, c_int, c_void};

extern "C" {
    fn sk_text_open(path: *const c_char) -> *mut c_void;
    fn sk_text_getline(h: *mut c_void, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_text_close(h: *mut c_void);
    fn sk_tbx_build_vcf(path: *const c_char) -> c_int;
    fn sk_bgzf_open(path: *const c_char) -> *mut c_void;
    fn sk_bgzf_write(h: *mut c_void, p: *const u8, n: usize) -> c_int;
    fn sk_bgzf_close(h: *mut c_void) -> c_int;
    fn sk_bgzf_tell(h: *mut c_void) -> u64;
    fn bgzf_flush(fp: *mut c_void) -> c_int;
    fn sk_tbx_idx_new(off0: u64) -> *mut c_void;
    fn sk_tbx_idx_push(idx: *mut c_void, tid: c_int, beg: i64, end: i64, off: u64) -> c_int;
    fn sk_tbx_idx_save(idx: *mut c_void, final_off: u64, names: *const c_char, l_nm: c_int, path: *const c_char) -> c_int;
}

type R<T> = Result<T, String>;

#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) enum Ty { Int, Float, Flag, Str }
#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) enum Cnt { A, R, G, Fixed(i32), Var }

/// One INFO or FORMAT definition: (Number, Type).
pub(crate) fn parse_def(line: &str) -> Option<(String, Cnt, Ty)> {
    let body = line.split_once("=<")?.1;
    let (mut id, mut cnt, mut ty) = (None, Cnt::Var, Ty::Str);
    for kv in body.split(',') {
        let (k, v) = match kv.split_once('=') { Some(x) => x, None => continue };
        match k {
            "ID" => id = Some(v.to_string()),
            "Number" => cnt = match v { "A" => Cnt::A, "R" => Cnt::R, "G" => Cnt::G, "." => Cnt::Var, n => n.parse().map(Cnt::Fixed).unwrap_or(Cnt::Var) },
            "Type" => { ty = match v { "Integer" => Ty::Int, "Float" => Ty::Float, "Flag" => Ty::Flag, _ => Ty::Str }; break; }
            _ => break,
        }
    }
    Some((id?, cnt, ty))
}

/// java.util.Random (seeded as GATK's Utils.getRandomGenerator) and its nextGaussian.
#[derive(Clone)]
pub(crate) struct JRandom { pub(crate) seed: i64, pub(crate) next_g: Option<f64> }
impl JRandom {
    pub(crate) fn new(s: i64) -> JRandom { JRandom { seed: (s ^ 0x5DEECE66D) & ((1i64 << 48) - 1), next_g: None } }
    fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(0x5DEECE66D).wrapping_add(0xB) & ((1i64 << 48) - 1);
        (self.seed >> (48 - bits)) as i32
    }
    fn next_double(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        (hi + self.next(27) as i64) as f64 * (1.0 / (1u64 << 53) as f64)
    }
    pub(crate) fn next_gaussian(&mut self) -> f64 {
        if let Some(g) = self.next_g.take() { return g; }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let m = (-2.0 * s.ln() / s).sqrt();
                self.next_g = Some(v2 * m);
                return v1 * m;
            }
        }
    }
}

// ---- FisherStrand (commons-math3 3.6.1 HypergeometricDistribution through SaddlePointExpansion) ----

const EXACT_STIRLING_ERRORS: [f64; 31] = [
    0.0, 0.1534264097200273452913848, 0.0810614667953272582196702, 0.0548141210519176538961390,
    0.0413406959554092940938221, 0.03316287351993628748511048, 0.02767792568499833914878929,
    0.02374616365629749597132920, 0.02079067210376509311152277, 0.01848845053267318523077934,
    0.01664469118982119216319487, 0.01513497322191737887351255, 0.01387612882307074799874573,
    0.01281046524292022692424986, 0.01189670994589177009505572, 0.01110455975820691732662991,
    0.010411265261972096497478567, 0.009799416126158803298389475, 0.009255462182712732917728637,
    0.008768700134139385462952823, 0.008330563433362871256469318, 0.007934114564314020547248100,
    0.007573675487951840794972024, 0.007244554301320383179543912, 0.006942840107209529865664152,
    0.006665247032707682442354394, 0.006408994188004207068439631, 0.006171712263039457647532867,
    0.005951370112758847735624416, 0.005746216513010115682023589, 0.005554733551962801371038690,
];

fn stirling_error(z: f64) -> R<f64> {
    if z < 15.0 {
        let z2 = 2.0 * z;
        if z2.floor() == z2 { Ok(EXACT_STIRLING_ERRORS[z2 as usize]) }
        else { Err("Stirling error of a non-integer (not ported)".into()) }
    } else {
        let z2 = z * z;
        Ok((0.083333333333333333333 - (0.00277777777777777777778 - (0.00079365079365079365079365
            - (0.000595238095238095238095238 - 0.0008417508417508417508417508 / z2) / z2) / z2) / z2) / z)
    }
}

fn deviance_part(x: f64, mu: f64) -> f64 {
    if (x - mu).abs() < 0.1 * (x + mu) {
        let d = x - mu;
        let mut v = d / (x + mu);
        let mut s1 = v * d;
        let mut s = f64::NAN;
        let mut ej = 2.0 * x * v;
        v *= v;
        let mut j = 1;
        while s1 != s {
            s = s1;
            ej *= v;
            s1 = s + ej / ((j * 2 + 1) as f64);
            j += 1;
        }
        s1
    } else {
        x * (x / mu).ln() + mu - x
    }
}

fn log_binomial(x: i32, n: i32, p: f64, q: f64) -> R<f64> {
    let (xf, nf) = (x as f64, n as f64);
    Ok(if x == 0 {
        if p < 0.1 { -deviance_part(nf, nf * q) - nf * p } else { nf * q.ln() }
    } else if x == n {
        if q < 0.1 { -deviance_part(nf, nf * p) - nf * q } else { nf * p.ln() }
    } else {
        let r = stirling_error(nf)? - stirling_error(xf)? - stirling_error(nf - xf)? - deviance_part(xf, nf * p) - deviance_part(nf - xf, nf * q);
        let f = (2.0 * std::f64::consts::PI * xf * (nf - xf)) / nf;
        -0.5 * f.ln() + r
    })
}

/// HypergeometricDistribution(N, K, n).logProbability(x)
fn hyper_logp(x: i32, pop: i32, succ: i32, samp: i32) -> R<f64> {
    let p = samp as f64 / pop as f64;
    let q = (pop - samp) as f64 / pop as f64;
    Ok(log_binomial(x, succ, p, q)? + log_binomial(samp - x, pop - succ, p, q)? - log_binomial(samp, pop, p, q)?)
}

/// GATK MathUtils.log10SumLog10 (sumLog10 of log10 values)
fn log10_sum_log10(v: &[f64]) -> f64 {
    if v.is_empty() { return f64::NEG_INFINITY; }
    let mut mi = 0;
    for i in 1..v.len() { if v[i] > v[mi] { mi = i; } }
    let mx = v[mi];
    if mx == f64::NEG_INFINITY { return mx; }
    let mut s = 1.0;
    for (i, &x) in v.iter().enumerate() { if i != mi && x != f64::NEG_INFINITY { s += 10f64.powf(x - mx); } }
    if s != 1.0 { mx + s.log10() } else { mx }
}

/// FisherExactTest.twoSidedPValue
fn fisher_two_sided(t: [[i32; 2]; 2]) -> R<f64> {
    let m = t[0][0] + t[0][1];
    let n = t[1][0] + t[1][1];
    let k = t[0][0] + t[1][0];
    let lo = 0.max(k - n);
    let hi = k.min(m);
    if hi + 1 - lo <= 1 { return Ok(1.0); }
    let logds: Vec<f64> = (lo..=hi).map(|x| hyper_logp(x, m + n, m, k)).collect::<R<_>>()?;
    let threshold = logds[(t[0][0] - lo) as usize] * (1.0 - 10e-7);
    let l10: Vec<f64> = logds.iter().filter(|&&d| d <= threshold).map(|&d| d * std::f64::consts::LOG10_E).collect();
    let p = 10f64.powf(log10_sum_log10(&l10));
    Ok(p.min(1.0))
}

pub(crate) fn fs_value(sb: [i32; 4]) -> R<String> {
    let d = if sb.iter().sum::<i32>() > 2 { sb } else { [0; 4] };
    let mut t = [[d[0], d[1]], [d[2], d[3]]];
    let sum = d[0] + d[1] + d[2] + d[3];
    if sum as f64 > 200.0 * 2.0 {
        let f = sum as f64 / 200.0;
        t = [[(t[0][0] as f64 / f) as i32, (t[0][1] as f64 / f) as i32], [(t[1][0] as f64 / f) as i32, (t[1][1] as f64 / f) as i32]];
    }
    let p = fisher_two_sided(t)?.max(1e-320);
    // QualityUtils.phredScaleErrorRate: abs(-10 * log10(p))
    Ok(jfmt((-10.0 * p.log10()).abs(), 3))
}

pub(crate) fn sor_value(sb: [i32; 4]) -> String {
    let d = if sb.iter().sum::<i32>() > 0 { sb } else { [0; 4] };
    let (t00, t01, t10, t11) = (d[0] as f64 + 1.0, d[1] as f64 + 1.0, d[2] as f64 + 1.0, d[3] as f64 + 1.0);
    let ratio = (t00 / t01) * (t11 / t10) + (t01 / t00) * (t10 / t11);
    let rr = t00.min(t01) / t00.max(t01);
    let ar = t10.min(t11) / t10.max(t11);
    jfmt(ratio.ln() + rr.ln() - ar.ln(), 3)
}

// ---- the records ----

struct Hdr { info: HashMap<String, (Cnt, Ty)>, format: HashMap<String, (Cnt, Ty)> }

struct State { rng: JRandom, args: CallArgs, contig: String, tid: i32, n_in: u64, n_var: u64, n_out: u64, n_forced: u64, n_jitter: u64 }

/// One GVCF record: its output line (and whether it goes to --forced), or None.
fn record(line: &str, h: &Hdr, st: &mut State) -> R<Option<(String, bool)>> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 10 { return Err(format!("a GVCF record with {} columns (one sample expected)", f.len())); }
    if f.len() > 10 { return Err("more than one sample: genotype-gvcfs genotypes one sample's GVCF".into()); }
    let alts: Vec<&str> = f[4].split(',').collect();
    if !alts.iter().any(|&a| a.as_bytes() != NON_REF) { return Ok(None); }
    st.n_var += 1;
    if f[0] != st.contig { st.contig = f[0].to_string(); st.tid += 1; st.args.contig = st.tid; }
    let pos: i64 = f[1].parse().map_err(|_| format!("bad POS {}", f[1]))?;
    // the merged alleles: <NON_REF> (last in a HaplotypeCaller GVCF) dropped
    let nr = alts.iter().position(|&a| a.as_bytes() == NON_REF);
    if let Some(i) = nr { if i != alts.len() - 1 { return Err(format!("{}:{}: <NON_REF> is not the last allele", f[0], pos)); } }
    for a in &alts { if a.starts_with('<') && a.as_bytes() != NON_REF { return Err(format!("{}:{}: symbolic allele {} (not ported)", f[0], pos, a)); } }
    let mut target: Vec<Vec<u8>> = vec![f[3].as_bytes().to_vec()];
    target.extend(alts.iter().filter(|a| a.as_bytes() != NON_REF).map(|a| a.as_bytes().to_vec()));
    let nt = target.len();
    // genotype fields
    let fk: Vec<&str> = f[8].split(':').collect();
    let fv: Vec<&str> = f[9].split(':').collect();
    let get = |k: &str| fk.iter().position(|&x| x == k).and_then(|i| fv.get(i).copied()).filter(|&v| v != ".");
    let ints = |v: &str| -> R<Vec<i32>> { v.split(',').map(|x| x.parse::<i32>().map_err(|_| format!("{}:{}: bad integer {}", f[0], pos, x))).collect() };
    let gt = fk.first().filter(|&&k| k == "GT").map(|_| fv[0]).unwrap_or("./.");
    let phased = gt.contains('|');
    let gdp: Option<i32> = get("DP").map(|v| v.parse().unwrap_or(0));
    let ggq: Option<i32> = get("GQ").map(|v| v.parse().unwrap_or(0));
    // INFO, as the merger keeps it
    let mut attrs: BTreeMap<String, String> = BTreeMap::new();
    let mut raw_mq: Option<String> = None;
    let mut info_dp: Option<i32> = None;
    if f[7] != "." {
        for kv in f[7].split(';') {
            let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
            match k {
                "AC" | "AF" | "AN" | "MLEAC" | "MLEAF" | "END" | "ECNT" | "ECNT_HAP" => continue,
                "RAW_MQandDP" => { raw_mq = Some(v.to_string()); continue; }
                _ => {}
            }
            if k == "DP" { info_dp = v.parse().ok(); }
            let ty = match h.info.get(k) { Some(&(_, t)) => t, None => if v.contains('.') { Ty::Float } else { Ty::Int } };
            if v.is_empty() || ty == Ty::Flag || ty == Ty::Str { continue; }
            if v.contains(',') { return Err(format!("{}:{}: INFO {} has several values (the merger's median is not ported)", f[0], pos, k)); }
            let out = match ty {
                Ty::Int => v.parse::<i32>().map_err(|_| format!("{}:{}: INFO {}={} is not an integer", f[0], pos, k, v))?.to_string(),
                _ => fmt_double(v.parse::<f64>().map_err(|_| format!("{}:{}: INFO {}={} is not a number", f[0], pos, k, v))?),
            };
            attrs.insert(k.to_string(), out);
        }
    }
    let depth = match info_dp { Some(d) => d, None => gdp.unwrap_or(0) };
    if depth > 0 { attrs.insert("DP".into(), depth.to_string()); }
    // regenotypeVC: only sites with depth; no likelihoods, or no data (makeGenotypeCall drops a GQ-0,
    // DP-0 hom-ref's PLs): nothing to call
    if depth <= 0 { return Ok(None); }
    let Some(pl) = get("PL") else { return Ok(None); };
    let pl = ints(pl)?;
    let no = nt + nr.is_some() as usize;
    if pl.len() != no * (no + 1) / 2 { return Err(format!("{}:{}: {} PLs for {} alleles", f[0], pos, pl.len(), no)); }
    let homref_or_nocall = gt.split(['/', '|']).all(|a| a == "0" || a == ".");
    if homref_or_nocall && ggq == Some(0) && gdp == Some(0) { return Ok(None); }
    // merged PLs: <NON_REF> last, so the genotypes of the other alleles come first
    let mpl: Vec<i32> = pl[..nt * (nt + 1) / 2].to_vec();
    let Some(call) = geno::calculate_genotypes(&target, &[mpl], &[], pos, &st.args)? else { return Ok(None) };
    let keep = &call.alleles;
    // isProperlyPolymorphic, isSpanningDeletionOnly
    if keep.len() < 2 || keep[1..].iter().all(|&i| target[i] == SPAN_DEL) { return Ok(None); }
    let (g0, g1, gq, npl) = call.gts[0].clone();
    // finalizeAnnotations: RAW_MQandDP -> MQ
    if let Some(r) = raw_mq {
        let v: Vec<f64> = r.split(',').map(|x| x.parse::<f64>().map_err(|_| format!("{}:{}: bad RAW_MQandDP {}", f[0], pos, r))).collect::<R<_>>()?;
        if v.len() != 2 { return Err(format!("{}:{}: RAW_MQandDP {} is not two numbers", f[0], pos, r)); }
        let (ssq, n) = (v[0].round() as i64, v[1].round() as i64);
        if n > 0 { attrs.insert("MQ".into(), jfmt((ssq as f64 / n as f64).sqrt(), 2)); }
    }
    attrs.insert("MLEAC".into(), call.mleac.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    attrs.insert("MLEAF".into(), call.mleaf.iter().map(|&x| fmt_double(x)).collect::<Vec<_>>().join(","));
    // reverseTrimAlleles
    let kal: Vec<Vec<u8>> = keep.iter().map(|&i| target[i].clone()).collect();
    let rt = geno::reverse_trim(&kal);
    let tal: Vec<Vec<u8>> = kal.iter().map(|a| if a == SPAN_DEL || rt == 0 { a.clone() } else { a[..a.len() - rt].to_vec() }).collect();
    // genotype: AD follows the kept alleles, Number=R/A fields too; SB is read, then dropped
    let mut gfields: BTreeMap<String, String> = BTreeMap::new();
    let mut ad: Option<Vec<i32>> = None;
    let mut sb: Option<[i32; 4]> = None;
    for (i, &k) in fk.iter().enumerate() {
        let Some(&v) = fv.get(i) else { continue };
        if v == "." && k != "GT" { continue; }
        match k {
            "GT" | "GQ" | "PL" => {}
            "DP" => { gfields.insert("DP".into(), v.to_string()); }
            "AD" => { let a = ints(v)?; ad = Some(keep.iter().map(|&j| a.get(j).copied().unwrap_or(0)).collect()); }
            "SB" => { let s = ints(v)?; if s.len() == 4 { sb = Some([s[0], s[1], s[2], s[3]]); } }
            "MIN_DP" => return Err(format!("{}:{}: MIN_DP (not ported)", f[0], pos)),
            _ => {
                let cnt = h.format.get(k).map(|x| x.0).unwrap_or(Cnt::Var);
                let list: Vec<&str> = v.split(',').collect();
                let out = match cnt {
                    Cnt::R => keep.iter().map(|&j| list.get(j).copied().unwrap_or(".")).collect::<Vec<_>>().join(","),
                    Cnt::A => keep[1..].iter().map(|&j| list.get(j - 1).copied().unwrap_or(".")).collect::<Vec<_>>().join(","),
                    _ => v.to_string(),
                };
                gfields.insert(k.to_string(), out);
            }
        }
    }
    let homvar = g0 > 0 && g0 == g1;
    if homvar && gfields.contains_key("PGT") { gfields.insert("PGT".into(), "1|1".into()); }
    if let Some(a) = &ad { gfields.insert("AD".into(), a.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")); }
    if ggq.is_some() { gfields.insert("GQ".into(), gq.min(99).to_string()); }
    gfields.insert("PL".into(), npl.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    // annotateContext: AC/AF/AN, FS, SOR, QD, ExcessHet
    let nalt = keep.len() - 1;
    let called: Vec<i32> = [g0, g1].into_iter().filter(|&g| g >= 0).collect();
    let an = called.len() as i32;
    let ac: Vec<i32> = (1..=nalt as i32).map(|a| called.iter().filter(|&&g| g == a).count() as i32).collect();
    attrs.insert("AN".into(), an.to_string());
    attrs.insert("AC".into(), ac.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    attrs.insert("AF".into(), ac.iter().map(|&c| fmt_double(if an == 0 { 0.0 } else { c as f64 / an as f64 })).collect::<Vec<_>>().join(","));
    if let Some(s) = sb {
        attrs.insert("FS".into(), fs_value(s)?);
        attrs.insert("SOR".into(), sor_value(s));
    }
    let qual = -10.0 * call.log10_err;
    let het_or_homvar = g0 >= 0 && g1 >= 0 && (g0 != g1 || g0 > 0);
    if het_or_homvar {
        let tot: i32 = ad.as_ref().map(|a| a.iter().sum()).unwrap_or(0);
        let d = if tot != 0 { tot } else { gdp.unwrap_or(0) };
        if d != 0 {
            let mut qd = qual / d as f64;
            if qd >= 35.0 { qd = 30.0 + st.rng.next_gaussian() * 3.0; st.n_jitter += 1; }
            attrs.insert("QD".into(), jfmt(qd, 2));
        }
    }
    if let Some(eh) = excess_het(&[(g0, g1, gq, npl.clone())], nalt) { attrs.insert("ExcessHet".into(), eh); }
    // the line
    let info = attrs.iter().map(|(k, v)| format!("{}={}", k, v)).collect::<Vec<_>>().join(";");
    let alt = tal[1..].iter().map(|a| String::from_utf8_lossy(a).into_owned()).collect::<Vec<_>>().join(",");
    let site = format!("{}\t{}\t.\t{}\t{}\t{}\t.\t{}", f[0], pos, String::from_utf8_lossy(&tal[0]), alt, fmt_qual(qual), if info.is_empty() { "." } else { &info });
    let sep = if phased { '|' } else { '/' };
    let a = |g: i32| if g < 0 { ".".to_string() } else { g.to_string() };
    let mut keys = vec!["GT".to_string()];
    let mut vals = vec![format!("{}{}{}", a(g0), sep, a(g1))];
    for (k, v) in &gfields { keys.push(k.clone()); vals.push(v.clone()); }
    let forced = g0 > 0 || g1 > 0;
    Ok(Some((format!("{}\t{}\t{}", site, keys.join(":"), vals.join(":")), forced)))
}

const TOOL_LINES: &[&str] = &[
    "##FILTER=<ID=LowQual,Description=\"Low quality\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">",
    "##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description=\"Unconditional reference genotype confidence, encoded as a phred quality -10*log10 p(genotype call is wrong)\">",
    "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
    "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
    "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">",
    "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">",
    "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">",
    "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
    "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">",
    "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">",
    "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">",
    "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">",
    "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">",
    "##source=GenotypeGVCFs",
];

/// The output header: the GVCF's lines less GVCFBlock, with GenotypeGVCFs' definitions (they replace the
/// GVCF's of the same ID) and this command line; sorted as htsjdk writes them (contigs in input order).
pub(crate) fn out_header(input: &[String], sample: &str, cmdline: &str) -> String { out_header_as(input, sample, "GenotypeGVCFs", cmdline) }

/// out_header as tool `id` writes it (##source and the command line's ID).
pub(crate) fn out_header_as(input: &[String], sample: &str, id: &str, cmdline: &str) -> String {
    let id_of = |l: &str| -> Option<String> {
        let (k, rest) = l.trim_start_matches("##").split_once("=<")?;
        let id = rest.split(',').next()?.strip_prefix("ID=")?;
        Some(format!("{}/{}", k, id.trim_end_matches('>')))
    };
    let tool: HashMap<String, &str> = TOOL_LINES.iter().filter_map(|l| id_of(l).map(|i| (i, *l))).collect();
    let mut lines: Vec<String> = Vec::new();
    for l in input {
        if l.starts_with("##fileformat") || l.starts_with("##GVCFBlock") { continue; }
        if let Some(i) = id_of(l) { if tool.contains_key(&i) { continue; } }
        if lines.iter().any(|x| x == l) { continue; }
        lines.push(l.clone());
    }
    for l in TOOL_LINES {
        let l = if l.starts_with("##source=") { format!("##source={}", id) } else { l.to_string() };
        if !lines.iter().any(|x| *x == l) { lines.push(l); }
    }
    lines.push(format!("##scantkCommandLine=<ID={},CommandLine=\"{}\",Version=\"{}\">", id, cmdline.replace('"', "\\\""), env!("CARGO_PKG_VERSION")));
    // htsjdk: VCFHeaderLine order is the text's, contig lines by their input order
    let (mut contigs, mut other): (Vec<(usize, String)>, Vec<String>) = (Vec::new(), Vec::new());
    for (i, l) in lines.into_iter().enumerate() { if l.starts_with("##contig=") { contigs.push((i, l)); } else { other.push(l); } }
    other.sort();
    let mut out = String::from("##fileformat=VCFv4.2\n");
    let mut placed = false;
    for l in &other {
        if !placed && l.as_str() > "##contig=" { for (_, c) in &contigs { out.push_str(c); out.push('\n'); } placed = true; }
        out.push_str(l); out.push('\n');
    }
    if !placed { for (_, c) in &contigs { out.push_str(c); out.push('\n'); } }
    out.push_str(&format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n", sample));
    out
}

struct Bgzf(*mut c_void, String);
impl Bgzf {
    fn create(path: &str) -> R<Bgzf> {
        let c = CString::new(path).map_err(|_| "bad path")?;
        let h = unsafe { sk_bgzf_open(c.as_ptr()) };
        if h.is_null() { return Err(format!("{}: cannot write", path)); }
        Ok(Bgzf(h, path.to_string()))
    }
    fn write(&mut self, s: &str) -> R<()> {
        if unsafe { sk_bgzf_write(self.0, s.as_ptr(), s.len()) } != 0 { return Err(format!("{}: write failed", self.1)); }
        Ok(())
    }
    fn finish(mut self) -> R<()> {
        let r = unsafe { sk_bgzf_close(self.0) };
        self.0 = std::ptr::null_mut();
        if r != 0 { return Err(format!("{}: close failed", self.1)); }
        let c = CString::new(self.1.as_str()).unwrap();
        if unsafe { sk_tbx_build_vcf(c.as_ptr()) } != 0 { return Err(format!("{}: cannot build its tabix index", self.1)); }
        Ok(())
    }
}
impl Drop for Bgzf { fn drop(&mut self) { if !self.0.is_null() { unsafe { sk_bgzf_close(self.0); } } } }

fn usage() -> ! {
    eprintln!("usage: scantk-hc-rs genotype-gvcfs -V SAMPLE.g.vcf.gz -O OUT.vcf.gz [--forced FORCED.vcf.gz] [-L CONTIG]\n\
               GATK 4.7.0.0 GenotypeGVCFs (default settings) on one sample's HaplotypeCaller GVCF.\n\
               --forced: also its non-reference sites without genotypes. -L: only this contig's records.\n\
               -R REF is accepted and ignored (the records carry their reference bases).");
    std::process::exit(2);
}

pub fn genotype_gvcfs_mode(args: &[String]) -> ! {
    let (mut inp, mut out, mut forced, mut contig) = (None, None, None, None);
    let mut i = 0;
    while i < args.len() {
        let v = args.get(i + 1).cloned();
        if v.is_none() && !matches!(args[i].as_str(), "-h" | "--help") { usage(); }
        match args[i].as_str() {
            "-V" | "--variant" => inp = v,
            "-O" | "--output" => out = v,
            "--forced" => forced = v,
            "-L" | "--intervals" => contig = v,
            "-R" | "--reference" => {}
            "-h" | "--help" => usage(),
            x => { eprintln!("scantk-hc-rs genotype-gvcfs: unknown argument {}", x); usage() }
        }
        i += 2;
    }
    let (Some(inp), Some(out)) = (inp, out) else { usage() };
    let cmdline = std::iter::once("scantk-hc-rs genotype-gvcfs".to_string()).chain(args.iter().cloned()).collect::<Vec<_>>().join(" ");
    match run(&inp, &out, forced.as_deref(), contig.as_deref(), &cmdline) {
        Ok(st) => {
            eprintln!("scantk genotype-gvcfs: {}: {} records, {} with alternate alleles, {} genotyped sites ({} non-reference; QD jittered at {})",
                      inp, st.n_in, st.n_var, st.n_out, st.n_forced, st.n_jitter);
            std::process::exit(0)
        }
        Err(e) => {
            eprintln!("scantk genotype-gvcfs: {}", e);
            let _ = std::fs::remove_file(&out);
            if let Some(f) = &forced { let _ = std::fs::remove_file(f); }
            std::process::exit(1)
        }
    }
}

/// Is this GVCF line (no newline) one genotyping looks at: an ALT other than <NON_REF> alone? (Cheap: for the
/// hc's workers, which set such lines aside while they write.)
pub fn wanted(line: &[u8]) -> bool {
    let mut it = line.splitn(6, |&c| c == b'\t');
    match it.nth(4) { Some(alt) => alt != NON_REF && !line.starts_with(b"#"), None => false }
}

/// Genotyping inside scantk hcpileup --is-bulk: the hc's writer hands it each contig's wanted lines in
/// output order, and at the contig's end it writes PREFIX+CONTIG.genotyped.vcf.gz and .forced.vcf.gz (with
/// their indexes; PREFIX is e.g. crevout:bulk/, so they go straight into the CREV). Per contig, as
/// scantk-bulk-genotype's one GenotypeGVCFs run per contig: QD's random draws restart, so the records
/// equal GATK's.
pub struct Stream { h: Hdr, header: String, st: State, g: String, f: String, prefix: String }

impl Stream {
    /// gvcf_header: the hc's header text (meta lines and #CHROM)
    pub fn new(gvcf_header: &str, prefix: &str, cmdline: &str) -> R<Stream> {
        let mut h = Hdr { info: HashMap::new(), format: HashMap::new() };
        let mut meta = Vec::new();
        let mut sample = None;
        for l in gvcf_header.lines() {
            if l.starts_with("##INFO=<") { if let Some((id, c, t)) = parse_def(l) { h.info.insert(id, (c, t)); } }
            if l.starts_with("##FORMAT=<") { if let Some((id, c, t)) = parse_def(l) { h.format.insert(id, (c, t)); } }
            if l.starts_with("##") { meta.push(l.to_string()); }
            if l.starts_with("#CHROM") {
                let c: Vec<&str> = l.split('\t').collect();
                if c.len() != 10 { return Err("the bulk's genotyping needs one sample".into()); }
                sample = Some(c[9].to_string());
            }
        }
        let sample = sample.ok_or("the GVCF header has no #CHROM line")?;
        Ok(Stream { header: out_header(&meta, &sample, cmdline), h, st: new_state(), g: String::new(), f: String::new(), prefix: prefix.to_string() })
    }
    /// wanted lines, newline-terminated, in output order
    pub fn lines(&mut self, text: &[u8]) -> R<()> {
        for l in text.split(|&c| c == b'\n').filter(|l| !l.is_empty()) {
            let l = std::str::from_utf8(l).map_err(|_| "a GVCF line is not UTF-8".to_string())?;
            self.st.n_in += 1;
            if let Some((rec, nonref)) = record(l, &self.h, &mut self.st)? {
                self.st.n_out += 1;
                self.g.push_str(&rec); self.g.push('\n');
                if nonref {
                    self.st.n_forced += 1;
                    let site: Vec<&str> = rec.splitn(9, '\t').take(8).collect();
                    self.f.push_str(&site.join("\t")); self.f.push('\n');
                }
            }
        }
        Ok(())
    }
    /// the contig is done: its two outputs written; a summary
    pub fn finish(&mut self, contig: &str) -> R<String> {
        let (g, f) = (std::mem::take(&mut self.g), std::mem::take(&mut self.f));
        write_indexed(&format!("{}{}.genotyped.vcf.gz", self.prefix, contig), &self.header, &g, contig)?;
        let fh = self.header.rsplit_once("\tFORMAT\t").map(|(a, _)| format!("{}\n", a)).ok_or("no #CHROM line")?;
        write_indexed(&format!("{}{}.forced.vcf.gz", self.prefix, contig), &fh, &f, contig)?;
        let m = format!("{}: {} genotyped sites, {} non-reference (QD jittered at {})", contig, self.st.n_out, self.st.n_forced, self.st.n_jitter);
        self.st = new_state();
        Ok(m)
    }
}

/// A BGZF VCF of one contig and its tabix index, as tbx_index_build makes it (each record pushed with the
/// offset a reader has after reading it; the header in its own blocks).
fn write_indexed(path: &str, header: &str, body: &str, contig: &str) -> R<()> {
    let c = CString::new(path).map_err(|_| "bad path")?;
    let w = unsafe { sk_bgzf_open(c.as_ptr()) };
    if w.is_null() { return Err(format!("{}: cannot write", path)); }
    let fail = |w| { unsafe { sk_bgzf_close(w); } format!("{}: write failed", path) };
    if unsafe { sk_bgzf_write(w, header.as_ptr(), header.len()) } != 0 || unsafe { bgzf_flush(w) } != 0 { return Err(fail(w)); }
    let idx = unsafe { sk_tbx_idx_new(sk_bgzf_tell(w)) };
    if idx.is_null() { return Err(fail(w)); }
    for l in body.split_inclusive('\n') {
        if unsafe { sk_bgzf_write(w, l.as_ptr(), l.len()) } != 0 { return Err(fail(w)); }
        let mut t = l.split('\t');
        let pos: i64 = t.nth(1).and_then(|x| x.parse().ok()).ok_or_else(|| format!("{}: bad record", path))?;
        let rl = t.nth(1).map_or(1, |x| x.len()) as i64;
        if unsafe { sk_tbx_idx_push(idx, 0, pos - 1, pos - 1 + rl, sk_bgzf_tell(w)) } != 0 { return Err(fail(w)); }
    }
    if unsafe { bgzf_flush(w) } != 0 { return Err(fail(w)); }
    let fin = unsafe { sk_bgzf_tell(w) };
    if unsafe { sk_bgzf_close(w) } != 0 { return Err(format!("{}: close failed", path)); }
    let mut names = contig.as_bytes().to_vec();
    names.push(0);
    if unsafe { sk_tbx_idx_save(idx, fin, names.as_ptr() as *const c_char, names.len() as c_int, c.as_ptr()) } != 0 {
        return Err(format!("{}: cannot write its index", path));
    }
    Ok(())
}

fn new_state() -> State {
    State { rng: JRandom::new(47382911),
        args: CallArgs { snp_het: 0.001, indel_het: 1.25e-4, het_sd: 0.01, std_conf: 30.0, all_pls: false, emit_all_active: false,
                         emit_all_confident: false, keep_all: false, max_alt: 6, contig: 0 },
        contig: String::new(), tid: RUN_BASE.fetch_add(1 << 20, std::sync::atomic::Ordering::Relaxed), n_in: 0, n_var: 0, n_out: 0, n_forced: 0, n_jitter: 0 }
}

/// Contig numbers for geno's per-thread deletion memory (GenotypingEngine.upstreamDeletionsLoc): unique over
/// the runs in one process, so a thread's next run never sees the last one's deletions.
static RUN_BASE: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(0);

fn run(inp: &str, out: &str, forced: Option<&str>, contig: Option<&str>, cmdline: &str) -> R<State> {
    let c = CString::new(inp).map_err(|_| "bad path")?;
    let th = unsafe { sk_text_open(c.as_ptr()) };
    if th.is_null() { return Err(format!("{}: cannot open", inp)); }
    struct Close(*mut c_void);
    impl Drop for Close { fn drop(&mut self) { unsafe { sk_text_close(self.0) } } }
    let _close = Close(th);
    let mut hlines: Vec<String> = Vec::new();
    let mut h = Hdr { info: HashMap::new(), format: HashMap::new() };
    let mut st = new_state();
    let (mut w, mut wf): (Option<Bgzf>, Option<Bgzf>) = (None, None);
    loop {
        let (mut p, mut n): (*const u8, usize) = (std::ptr::null(), 0);
        let r = unsafe { sk_text_getline(th, &mut p, &mut n) };
        if r < 0 { return Err(format!("{}: read error", inp)); }
        if r > 0 { break; }
        let line = std::str::from_utf8(unsafe { std::slice::from_raw_parts(p, n) }).map_err(|_| format!("{}: not UTF-8", inp))?;
        if let Some(l) = line.strip_prefix("##") {
            if l.starts_with("INFO=<") { if let Some((id, c, t)) = parse_def(line) { h.info.insert(id, (c, t)); } }
            if l.starts_with("FORMAT=<") { if let Some((id, c, t)) = parse_def(line) { h.format.insert(id, (c, t)); } }
            hlines.push(line.to_string());
            continue;
        }
        if line.starts_with("#CHROM") {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() != 10 { return Err(format!("{}: {} samples; genotype-gvcfs genotypes one sample's GVCF", inp, cols.len().saturating_sub(9))); }
            let hdr = out_header(&hlines, cols[9], cmdline);
            let mut o = Bgzf::create(out)?;
            o.write(&hdr)?;
            w = Some(o);
            if let Some(fp) = forced {
                let mut o = Bgzf::create(fp)?;
                let fh = hdr.replace(&format!("\tFORMAT\t{}\n", cols[9]), "\n");
                o.write(&fh)?;
                wf = Some(o);
            }
            continue;
        }
        let Some(o) = w.as_mut() else { return Err(format!("{}: records before the #CHROM line", inp)); };
        st.n_in += 1;
        if let Some(c) = contig { if line.split('\t').next() != Some(c) { continue; } }
        let res = record(line, &h, &mut st).map_err(|e| format!("{}: {}", inp, e))?;
        if let Some((l, nonref)) = res {
            st.n_out += 1;
            o.write(&l)?; o.write("\n")?;
            if nonref {
                st.n_forced += 1;
                if let Some(of) = wf.as_mut() {
                    let site: Vec<&str> = l.splitn(9, '\t').take(8).collect();
                    of.write(&site.join("\t"))?; of.write("\n")?;
                }
            }
        }
    }
    let Some(o) = w else { return Err(format!("{}: no #CHROM line", inp)); };
    o.finish()?;
    if let Some(of) = wf { of.finish()?; }
    Ok(st)
}
