//! `scantk hcpileup` (docs/notes/ireads-plan.md, stage A): one sample's CREV from its CRAM in one process. The
//! hc runs first (its GVCFs and I reads go to OUT.tmp.gvcf.CHROM.g.vcf.gz and OUT.tmp.ireads.bam next to the output),
//! then pack's pass (c/tools/pack.c, linked in) reads the CRAM, keeps the I reads (scheme I: W's qualities,
//! XI/XE tags) and writes the CREV; the temporary files are removed. bin/scantk adds the hc's defaults and
//! turns each --bulk into --alleles (the bulk's forced sites, read in place).
//!
//! Options of its own (the rest go to the hc): -O OUT.crev; --bulk B.crev (repeatable: pack's -b); --is-bulk,
//! --donor ID, --java-options S (the bulk's GenotypeGVCFs), --pileup-min-alt N (pack's). -R, -I, -@ and --count-pairs-once go to both.
use std::ffi::{c_char, c_int, c_void, CString};

extern "C" {
    fn pack_main(argc: c_int, argv: *mut *mut c_char) -> c_int;
    fn pk_scan_new(tool: *const c_char, refp: *const c_char, bulks: *const *const c_char, nbulk: c_int, pmin: c_int, nacc: c_int) -> *mut c_void;
    fn pk_scan_free(s: *mut c_void);
    fn pk_bytes(s: *const c_void) -> usize;
    static mut pack_prescanned: *mut c_void;
    static mut pack_gvcfs_from_hc: c_int;
}

fn die(m: &str) -> ! { eprintln!("scantk hcpileup: {}", m); std::process::exit(1) }

pub fn hcpileup_mode(a: &[String]) -> ! {
    let (mut hc, mut pk): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    let (mut out, mut refp, mut input, mut threads) = (None, None, None, None);
    let (mut bulks, mut pmin): (Vec<String>, c_int) = (Vec::new(), 2);
    let mut i = 0;
    while i < a.len() {
        let k = a[i].as_str();
        let v = || a.get(i + 1).cloned().unwrap_or_else(|| die(&format!("{} needs a value", k)));
        match k {
            "-O" | "--output" => { out = Some(v()); i += 2; }
            "--bulk" => { bulks.push(v()); pk.push("-b".into()); pk.push(v()); i += 2; }
            "--pileup-min-alt" => { pmin = v().parse().unwrap_or(0); pk.push(k.into()); pk.push(v()); i += 2; }
            "--donor" | "--java-options" => { pk.push(k.into()); pk.push(v()); i += 2; }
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
    // the hc's -O: with --per-contig-output, OUT.tmp.gvcf.CHROM.g.vcf.gz (not OUT.tmp.hc.*: pack's joined GVCFs)
    let gvcf = format!("{}.tmp.gvcf.g.vcf.gz", out);
    let ibam = format!("{}.tmp.ireads.bam", out);
    // one GVCF per contig (OUT.tmp.gvcf.CHROM.g.vcf.gz): pack links each as its member, without rewriting it
    hc.extend(["-O".to_string(), gvcf.clone(), "--i-reads-output".to_string(), ibam.clone(), "--per-contig-output".to_string(), "true".to_string()]);
    // stage B: pack's scan of the GVCF runs on the hc's lines as they are written (c/tools/pack_scan.c);
    // pack takes its result instead of reading the GVCF back. pmin < 1 is left to pack to refuse.
    let cstr = |x: &str| CString::new(x).unwrap_or_else(|_| die("an argument holds a NUL byte"));
    let (tool, rc) = (cstr("scantk hcpileup"), cstr(&refp));
    let bc: Vec<CString> = bulks.iter().map(|b| cstr(b)).collect();
    let bp: Vec<*const c_char> = bc.iter().map(|c| c.as_ptr()).collect();
    // SCANTK_PK=0 (tests): pack reads the GVCF back, as in stage A
    if std::env::var("SCANTK_PK").map_or(false, |v| v == "0") { pmin = 0; }
    let nacc = threads.as_deref().and_then(|t| t.parse::<c_int>().ok()).unwrap_or(1).max(1);
    let scan = if pmin >= 1 { unsafe { pk_scan_new(tool.as_ptr(), rc.as_ptr(), bp.as_ptr(), bp.len() as c_int, pmin, nacc) } } else { std::ptr::null_mut() };
    if pmin >= 1 && scan.is_null() { die("cannot start the pack scan"); }
    crate::hcmain::set_pack_scan(scan);
    crate::hcmain::hc_run(&hc, Some(format!("scantk-hc-rs hcpileup {}", a.join(" "))));
    crate::hcmain::set_pack_scan(std::ptr::null_mut());
    if !scan.is_null() {
        eprintln!("scantk hcpileup: positions to pile up held for pack: {:.1} MB", unsafe { pk_bytes(scan) } as f64 / 1e6);
        unsafe { pack_prescanned = scan; }
    }

    // the hc's per-contig GVCFs, as it wrote them
    let parts: Vec<String> = std::mem::take(&mut *crate::hcmain::WRITTEN.lock().unwrap());
    if parts.is_empty() { die("the hc wrote no GVCF"); }
    let gvcf = format!("{}.tmp.gvcf.*.g.vcf.gz", out);   // for messages
    let mut args: Vec<String> = vec!["pack".into(), "-T".into(), refp];
    for g in &parts { args.push("-g".into()); args.push(g.clone()); }
    args.extend(["-o".into(), out.clone(), "-s".into(), "I".into(), "--i-reads".into(), ibam.clone(), "--remove-gvcfs".into()]);
    if let Some(t) = threads { args.push("-@".into()); args.push(t); }
    args.extend(pk);
    args.push(input);
    let cs: Vec<CString> = args.iter().map(|s| CString::new(s.as_str()).unwrap_or_else(|_| die("an argument holds a NUL byte"))).collect();
    let mut ptrs: Vec<*mut c_char> = cs.iter().map(|c| c.as_ptr() as *mut c_char).collect();
    ptrs.push(std::ptr::null_mut());
    unsafe { pack_gvcfs_from_hc = 1; }   // the manifest names this command, not the temporary GVCFs
    let r = unsafe { pack_main((ptrs.len() - 1) as c_int, ptrs.as_mut_ptr()) };
    if !scan.is_null() { unsafe { pack_prescanned = std::ptr::null_mut(); pk_scan_free(scan); } }
    if r == 0 {
        let _ = std::fs::remove_file(&ibam);   // pack --remove-gvcfs removed the GVCF after checking the CREV's copy
        std::process::exit(0)
    }
    // the hc's output is kept: it is the expensive part (a rerun of the pass alone is scantk-tools pack)
    die(&format!("the CREV was not written; the hc's output is kept: {}, {}", gvcf, ibam))
}
