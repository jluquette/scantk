//! `scantk hcpileup` (docs/notes/ireads-plan.md, stage A): one sample's CREV from its CRAM in one process. The
//! hc runs first (its GVCF and I reads go to OUT.tmp.hc.g.vcf.gz and OUT.tmp.ireads.bam next to the output),
//! then pack's pass (c/tools/pack.c, linked in) reads the CRAM, keeps the I reads (scheme I: W's qualities,
//! XI/XE tags) and writes the CREV; the temporary files are removed. bin/scantk adds the hc's defaults and
//! turns each --bulk into --alleles (the bulk's forced sites, read in place).
//!
//! Options of its own (the rest go to the hc): -O OUT.crev; --bulk B.crev (repeatable: pack's -b); --is-bulk,
//! --donor ID, --pileup-min-alt N (pack's). -R, -I, -@ and --count-pairs-once go to both.
use std::ffi::{c_char, c_int, CString};

extern "C" {
    fn pack_main(argc: c_int, argv: *mut *mut c_char) -> c_int;
}

fn die(m: &str) -> ! { eprintln!("scantk hcpileup: {}", m); std::process::exit(1) }

pub fn hcpileup_mode(a: &[String]) -> ! {
    let (mut hc, mut pk): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    let (mut out, mut refp, mut input, mut threads) = (None, None, None, None);
    let mut i = 0;
    while i < a.len() {
        let k = a[i].as_str();
        let v = || a.get(i + 1).cloned().unwrap_or_else(|| die(&format!("{} needs a value", k)));
        match k {
            "-O" | "--output" => { out = Some(v()); i += 2; }
            "--bulk" => { pk.push("-b".into()); pk.push(v()); i += 2; }
            "--donor" | "--pileup-min-alt" => { pk.push(k.into()); pk.push(v()); i += 2; }
            "--is-bulk" => { pk.push(k.into()); i += 1; }
            "-R" | "--reference" => { refp = Some(v()); hc.push(k.into()); hc.push(v()); i += 2; }
            "-I" | "--input" => { input = Some(v()); hc.push(k.into()); hc.push(v()); i += 2; }
            "-@" | "--threads" => { threads = Some(v()); hc.push("--threads".into()); hc.push(v()); i += 2; }
            "--count-pairs-once" => { pk.push(k.into()); hc.push(k.into()); i += 1; }
            "--i-reads-output" => die("the I reads go into the CREV (no --i-reads-output)"),
            _ => { hc.push(k.into()); i += 1; }
        }
    }
    let out = out.unwrap_or_else(|| die("-O OUT.crev is required"));
    if !out.ends_with(".crev") { die(&format!("-O {}: the output is a CREV file (NAME.crev)", out)); }
    let refp = refp.unwrap_or_else(|| die("-R REF.fa is required"));
    let input = input.unwrap_or_else(|| die("-I SAMPLE.cram is required"));
    let gvcf = format!("{}.tmp.hc.g.vcf.gz", out);
    let ibam = format!("{}.tmp.ireads.bam", out);
    hc.extend(["-O".to_string(), gvcf.clone(), "--i-reads-output".to_string(), ibam.clone()]);
    crate::hcmain::hc_run(&hc, Some(format!("scantk-hc-rs hcpileup {}", a.join(" "))));

    let mut args: Vec<String> = vec!["pack".into(), "-T".into(), refp, "-g".into(), gvcf.clone(), "-o".into(), out.clone(),
                                     "-s".into(), "I".into(), "--i-reads".into(), ibam.clone(), "--remove-gvcfs".into()];
    if let Some(t) = threads { args.push("-@".into()); args.push(t); }
    args.extend(pk);
    args.push(input);
    let cs: Vec<CString> = args.iter().map(|s| CString::new(s.as_str()).unwrap_or_else(|_| die("an argument holds a NUL byte"))).collect();
    let mut ptrs: Vec<*mut c_char> = cs.iter().map(|c| c.as_ptr() as *mut c_char).collect();
    ptrs.push(std::ptr::null_mut());
    let r = unsafe { pack_main((ptrs.len() - 1) as c_int, ptrs.as_mut_ptr()) };
    if r == 0 {
        let _ = std::fs::remove_file(&ibam);   // pack --remove-gvcfs removed the GVCF after checking the CREV's copy
        std::process::exit(0)
    }
    // the hc's output is kept: it is the expensive part (a rerun of the pass alone is scantk-tools pack)
    die(&format!("the CREV was not written; the hc's output is kept: {}, {}", gvcf, ibam))
}
