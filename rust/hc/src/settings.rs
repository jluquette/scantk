//! 4g (iii): the settings and tables GATK's objects handed to Rust (rec.rs), computed in Rust for the options
//! scantk hc runs with, so that `scantk-hc-rs hc` needs no JVM and no recorded file. Values that come from
//! Math.log10/Math.pow are libm's plus jvm_math.rs's one-ulp corrections; the rest are GATK 4.7.0.0's
//! defaults and the formulas of the classes named below. `scantk-hc-rs settings-check FILE` compares the
//! result with a file recorded by a JVM run.
use crate::rec::{f64s, i32s, Recorded};
use std::collections::HashMap;

/// The options that change the settings (everything else is GATK's default as scantk hc runs it).
pub struct Opts {
    pub min_bq: i32,     // --min-base-quality-score
    pub call_mmq: i32,   // --call-mmq
    pub low_mmq: i32,    // --minimum-mapping-quality below --call-mmq (-1: no lower-MAPQ branch)
    pub pairs: bool,     // --count-pairs-once
    pub low_min: i32,    // --low-mmq-scoring-min (GATK's default: 20, --mapping-quality-threshold-for-genotyping)
    pub max_start: i32,  // --max-reads-per-alignment-start (GATK's default 50; 0: no downsampling)
}

fn bump(x: f64, d: i64) -> f64 { f64::from_bits((x.to_bits() as i64 + d) as u64) }

fn corrected(mut v: Vec<f64>, up: &[u32], down: &[u32]) -> Vec<f64> {
    for &i in up { v[i as usize] = bump(v[i as usize], 1); }
    for &i in down { v[i as usize] = bump(v[i as usize], -1); }
    v
}

/// Math.log10(i) for i < 2^17 (ReadThreadingAssembler's scores; Math.log10(0) = -Infinity).
pub fn log10_libm() -> Vec<f64> { (0..1usize << 17).map(|i| if i == 0 { f64::NEG_INFINITY } else { (i as f64).log10() }).collect() }
pub fn log10_table() -> Vec<f64> { corrected(log10_libm(), crate::jvm_math::LOG10_UP, crate::jvm_math::LOG10_DOWN) }

/// QualityUtils.qualToProbLog10 for 0..=254 (Math.log10(1 - Math.pow(10, q / -10.0))); 255 NaN (unused).
pub fn qprob_libm() -> Vec<f64> {
    (0..256).map(|q| if q > 254 { f64::NAN } else {
        let e = 10f64.powf(q as f64 / -10.0);
        let x = 1.0 - e;
        if x == 0.0 { f64::NEG_INFINITY } else { x.log10() }
    }).collect()
}
pub fn qprob_table() -> Vec<f64> { corrected(qprob_libm(), crate::jvm_math::QPROB_UP, crate::jvm_math::QPROB_DOWN) }

/// BandPassActivityProfile: (filter size, kernel) for max filter size 50, sigma 17, adaptive size (1e-5).
pub fn kernel() -> (i32, Vec<f64>) {
    let make = |fs: i32| -> Vec<f64> {
        let sd = 17.0f64;
        let root = (2.0 * std::f64::consts::PI).sqrt();
        let k: Vec<f64> = (0..2 * fs + 1).map(|i| {
            let x = i as f64 - fs as f64;
            (-x * x / (2.0 * sd * sd)).exp() / (sd * root)
        }).collect();
        let mut s = 0.0;
        for v in &k { s += *v; }
        k.iter().map(|v| v / s).collect()
    };
    let full = make(50);
    let middle = (full.len() - 1) / 2;
    let mut end = middle;
    while end > 0 {
        if full[end - 1] < 1e-5 { break; }
        end -= 1;
    }
    let fs = (middle - end) as i32;
    (fs, make(fs))
}

/// ReferenceConfidenceModel's indel PLs for ploidy 2 and 0..=40 informative reads (INDEL_QUAL 45).
pub fn indel_pls(q: &[f64]) -> Vec<f64> {
    let no_indel = q[45];
    let indel = 45.0 / -10.0;
    let den = -(2f64.log10());
    let mut d = vec![0.0; 3];
    for n in 1..=40 {
        d.push(n as f64 * no_indel);
        for alt in 1..=2 {
            let r = no_indel + ((2 - alt) as f64).log10();
            let a = indel + (alt as f64).log10();
            d.push(n as f64 * (crate::geno::approx_sum2(r, a) + den));
        }
    }
    d
}

/// Nucleotide.intersect(x, y) for all byte pairs.
pub fn intersect() -> Vec<u8> {
    let mask = |b: u8| -> u8 {
        match b.to_ascii_uppercase() {
            b'A' => 1, b'C' => 2, b'G' => 4, b'T' | b'U' => 8, b'R' => 5, b'Y' => 10, b'S' => 6, b'W' => 9, b'K' => 12,
            b'M' => 3, b'B' => 14, b'D' => 13, b'H' => 11, b'V' => 7, b'N' => 15, _ => 0,
        }
    };
    let mut t = vec![0u8; 65536];
    for x in 0..256usize { for y in 0..256usize { t[x * 256 + y] = (mask(x as u8) & mask(y as u8) != 0) as u8; } }
    t
}

const D: fn(f64) -> [i32; 2] = |x| { let b = x.to_bits(); [(b >> 32) as i32, b as i32] };

/// Every setting for `o` and the reads' header (read group ids -> sample 0), in rec.rs's layout.
pub fn build(o: &Opts, rg_ids: &[String]) -> Recorded {
    let mut m: HashMap<String, Vec<Vec<u8>>> = HashMap::new();
    let low = o.low_mmq >= 0;
    let (mins, maxs) = if low { (vec![o.call_mmq, o.low_mmq], vec![256, o.call_mmq]) } else { (vec![o.call_mmq], vec![256]) };
    m.insert("configure".into(), vec![i32s(&mins), i32s(&maxs), i32s(&[o.max_start])]);
    let q = qprob_table();
    let jac = crate::geno::jacobian();
    let mut d = q.clone();
    d.extend_from_slice(jac);
    // MAX_TOLERANCE, INV_STEP, LOG10_ONE_THIRD, log10(ploidy), log10(1), the isActive priors (default
    // heterozygosity; commons-math logGamma, taken as GATK computes them), alt multiplier, HQ soft clip mean
    d.extend_from_slice(&[8.0, 10000.0, -(3f64.log10()), 2f64.log10(), 0.0,
        f64::from_bits(0x40233286c49f86cc), f64::from_bits(0x401b6eebe634d3df), f64::from_bits(0x40163f1783a7242a), 1.0, 6.0]);
    m.insert("consts".into(), vec![f64s(&d), i32s(&[jac.len() as i32]), i32s(&[o.min_bq, 30, 28])]);
    let low_min = if low { o.low_min } else { 0 };
    m.insert("rc_consts".into(), vec![f64s(&indel_pls(&q)),
        i32s(&[o.min_bq - 1, 20, low_min, 20, 6, 10, 10, 1, o.pairs as i32, o.low_mmq]), intersect()]);
    let (fs, k) = kernel();
    m.insert("region_args".into(), vec![i32s(&[100, 50, 300, 50, fs]), f64s(&[0.002]), f64s(&k)]);
    let mut f: Vec<i32> = Vec::new();
    f.extend(D(-4.5));   // global mismatching rate (log10 of 45 / -10... as getGlobalMismatchingRateFromArgs)
    f.push(1);           // symmetrically normalize alleles to the reference
    f.extend(D(0.02));   // expected error rate per base
    f.push(0);           // dynamic read disqualification
    f.extend_from_slice(&[10, -15, -30, -5]);   // read-to-haplotype SW
    f.push(if low { o.low_min } else { -1 });          // the lower-MAPQ branch's scoring minimum
    f.extend_from_slice(&[20, 75, 75]);         // SNP / indel / STR padding for genotyping
    f.extend_from_slice(&[200, -150, -260, -11]);   // haplotype-to-reference SW
    f.extend_from_slice(&[0, 2, 1]);            // max MNP distance, informative read overlap margin, reference confidence on
    f.extend_from_slice(&[1, 0, 0, 1, 6]);      // all-site PLs (GVCF), emit all active, emit all confident, ref conf, max alt alleles
    f.extend(D(0.001));
    f.extend(D(1.25e-4));
    f.extend(D(0.01));
    f.extend(D(-0.0));   // standard confidence for calling (GVCF mode)
    f.extend_from_slice(&[20, 0, 1, o.pairs as i32]);   // min MAPQ, force-call filtered, samples, pairs
    m.insert("flow".into(), vec![i32s(&f)]);
    let mut ids = Vec::new();
    for r in rg_ids { ids.extend_from_slice(r.as_bytes()); ids.push(0); }
    m.insert("samples".into(), vec![ids, i32s(&vec![0; rg_ids.len()])]);
    m.insert("lik".into(), vec![i32s(&[18, 10, 1, 1]), vec![40, 40, 40, 40, 39, 39, 39, 39, 39, 38, 38, 38, 37, 37, 37, 36, 36, 35, 34, 33, 33]]);
    m.insert("asm".into(), vec![i32s(&[0, 0, o.min_bq, 2, 1, 0, 4, -1, 1, 128, 1, 25, -50, -110, -6, 200, -150, -260, -11, 2, 10, 25]),
        f64s(&log10_table())]);
    Recorded(m)
}

/// `scantk-hc-rs settings-check FILE [--emit-corrections] [--pairs] [--min-bq N] [--call-mmq N] [--low-mmq N]`:
/// compares build() with a recorded file, entry by entry; --emit-corrections prints jvm_math.rs instead.
pub fn check_mode(a: &[String]) -> ! {
    let die = |m: &str| -> ! { eprintln!("scantk-hc-rs settings-check: {}", m); std::process::exit(1) };
    let path = a.first().unwrap_or_else(|| die("a recorded settings file"));
    let r = Recorded::load(path).unwrap_or_else(|e| die(&e));
    let get = |k: &str, d: i32| a.iter().position(|x| x == k).and_then(|i| a.get(i + 1)).map(|v| v.parse().unwrap_or_else(|_| die(k))).unwrap_or(d);
    if a.iter().any(|x| x == "--emit-corrections") {
        let rl = r.doubles("asm", 1).unwrap_or_else(|e| die(&e));
        let rq: Vec<f64> = r.doubles("consts", 0).unwrap_or_else(|e| die(&e))[..256].to_vec();
        let diff = |rec: &[f64], mine: &[f64]| -> (Vec<u32>, Vec<u32>) {
            let (mut up, mut down) = (Vec::new(), Vec::new());
            for (i, (x, y)) in rec.iter().zip(mine).enumerate() {
                if x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()) { continue; }
                match x.to_bits() as i64 - y.to_bits() as i64 { 1 => up.push(i as u32), -1 => down.push(i as u32),
                    d => die(&format!("entry {}: {} ulps apart ({} vs {})", i, d, x, y)) }
            }
            (up, down)
        };
        let (lu, ld) = diff(&rl, &log10_libm());
        let (qu, qd) = diff(&rq, &qprob_libm());
        let list = |v: &[u32]| -> String {
            v.chunks(16).map(|c| format!("    {},", c.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", "))).collect::<Vec<_>>().join("\n")
        };
        println!("//! HotSpot's Math.log10/Math.pow results where they differ from libm's by one ulp (x86_64, JDK of the");
        println!("//! GATK 4.7.0.0 runs), for the tables settings.rs builds. Generated by `scantk-hc-rs settings-check FILE");
        println!("//! --emit-corrections` from a recorded settings file (rec.rs); do not edit by hand.");
        for (n, v) in [("LOG10_UP", &lu), ("LOG10_DOWN", &ld), ("QPROB_UP", &qu), ("QPROB_DOWN", &qd)] {
            println!("pub const {}: &[u32] = &[\n{}\n];", n, list(v));
        }
        std::process::exit(0);
    }
    let ids: Vec<String> = r.part("samples", 0).map(|p| p.split(|&c| c == 0).filter(|x| !x.is_empty())
        .map(|x| String::from_utf8_lossy(x).into_owned()).collect()).unwrap_or_default();
    let o = Opts { min_bq: get("--min-bq", 10), call_mmq: get("--call-mmq", 60), low_mmq: get("--low-mmq", 1), pairs: a.iter().any(|x| x == "--pairs"), low_min: get("--low-scoring-min", 20),
        max_start: get("--max-reads-per-alignment-start", 50) };
    let mine = build(&o, &ids);
    let mut bad = 0;
    let mut names: Vec<&String> = mine.0.keys().collect();
    names.sort();
    for n in names {
        let p = &mine.0[n];
        let Some(rp) = r.0.get(n) else { println!("{}: not recorded (not compared)", n); continue };
        if rp.len() != p.len() { println!("{}: {} parts recorded, {} built", n, rp.len(), p.len()); bad += 1; continue; }
        for (i, (x, y)) in rp.iter().zip(p).enumerate() {
            if x == y { continue; }
            bad += 1;
            let nd = x.len().min(y.len()) / 8;
            let first = (0..x.len().min(y.len())).find(|&j| x[j] != y[j]).unwrap_or(0);
            println!("{}[{}]: differs ({} vs {} bytes; first byte {}, double {} of {})", n, i, x.len(), y.len(), first, first / 8, nd);
        }
    }
    println!("settings-check: {}", if bad == 0 { "all equal".to_string() } else { format!("{} parts differ", bad) });
    std::process::exit(if bad == 0 { 0 } else { 1 })
}
