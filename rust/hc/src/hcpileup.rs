//! `scantk hcpileup` (docs/notes/ireads-plan.md): one sample's CREV from its CRAM in one process, one pass over
//! the reads. The hc's workers also do pack's pileup pass on every read they decode (c/tools/pack_scan.c: read
//! counts, depth, the pileups at the GVCF's positions); its writer writes each contig's members into the CREV
//! when the contig is done (GVCF, then depth, evidence and the I reads, scheme I: W's qualities, XI/XE tags);
//! pack (c/tools/pack.c, linked in) then reads no reads and adds the manifest and its small members. bin/scantk
//! adds the hc's defaults and turns each --bulk into --alleles (the bulk's forced sites, read in place).
//! One -L interval per contig. SCANTK_HCPILEUP_TWO_PASS=1 (tests; also with SCANTK_PK=0): the hc writes its I
//! reads to OUT.crev.tmp.ireads.bam and pack's pass reads the CRAM a second time, as before the single pass.
//!
//! The output is one file. While it runs: OUT.crev.tmp (the CREV being built; small members wait in memory
//! while another is written).
//! The hc writes its GVCFs (hc/CHROM.g.vcf.gz and .tbi, one per contig) straight into OUT.crev.tmp (the
//! "crevout:" scheme, c/crev/hfile_crevout.c); pack's scan of them ran on the hc's lines as they were written
//! (c/tools/pack_scan.c), and pack adds its members to the same file. On success it is renamed OUT.crev. If
//! pack (or a bulk's genotyping) fails, the hc's output is kept as one file, OUT.crev.partial (the GVCF members
//! and hc/ireads.bam); if the hc fails, nothing is left.
//! --is-bulk: the hc's writer genotypes the bulk as it writes the GVCF (ggvcf.rs: GATK GenotypeGVCFs ported; the
//! workers set aside the few non-reference lines, the writer genotypes them in order) and writes
//! bulk/CHROM.genotyped.vcf.gz and bulk/CHROM.forced.vcf.gz (with indexes) into the CREV when the contig's GVCF
//! member is closed. No temporary files.
//!
//! Options of its own (the rest go to the hc): -O OUT.crev; --bulk B.crev (repeatable: pack's -b); --is-bulk,
//! --donor ID, --pileup-min-alt N (pack's); --java-options S is accepted and unused (no JVM). -R, -I, -@ and
//! --count-pairs-once go to both.
use std::ffi::{c_char, c_int, c_void, CString};

extern "C" {
    fn pack_main(argc: c_int, argv: *mut *mut c_char) -> c_int;
    fn pk_scan_new(tool: *const c_char, refp: *const c_char, bulks: *const *const c_char, nbulk: c_int, pmin: c_int, nacc: c_int) -> *mut c_void;
    fn pk_scan_free(s: *mut c_void);
    fn pk_bytes(s: *const c_void) -> usize;
    fn pk_scan_single(s: *mut c_void, input: *const c_char, pairs_once: c_int) -> c_int;
    fn crevout_begin(path: *const c_char) -> c_int;
    fn crevout_finish() -> c_int;
    fn crev_zip_append(path: *const c_char) -> *mut c_void;
    fn crev_zip_add_file(z: *mut c_void, name: *const c_char, src: *const c_char) -> c_int;
    fn crev_zip_close(z: *mut c_void) -> c_int;
    fn atexit(f: extern "C" fn()) -> c_int;
    static mut pack_prescanned: *mut c_void;
    static mut pack_gvcfs_from_hc: c_int;
    static mut pack_gvcfs_in_crev: c_int;
    static mut pack_bulk_genotyped: c_int;
}

fn die(m: &str) -> ! { eprintln!("scantk hcpileup: {}", m); std::process::exit(1) }

/// Files removed if the process exits before they are handed on (the hc's die() exits from anywhere).
static CLEANUP: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());
extern "C" fn cleanup() {
    if let Ok(v) = CLEANUP.lock() { for f in v.iter() { let _ = std::fs::remove_file(f); } }
}
fn set_cleanup(files: &[&str]) { *CLEANUP.lock().unwrap() = files.iter().map(|s| s.to_string()).collect(); }

pub fn hcpileup_mode(a: &[String]) -> ! {
    let (mut hc, mut pk): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    let (mut out, mut refp, mut input, mut threads) = (None, None, None, None);
    let (mut bulks, mut pmin, mut is_bulk): (Vec<String>, c_int, bool) = (Vec::new(), 2, false);
    let mut pairs_once = false;
    let mut i = 0;
    while i < a.len() {
        let k = a[i].as_str();
        let v = || a.get(i + 1).cloned().unwrap_or_else(|| die(&format!("{} needs a value", k)));
        match k {
            "-O" | "--output" => { out = Some(v()); i += 2; }
            "--bulk" => { bulks.push(v()); pk.push("-b".into()); pk.push(v()); i += 2; }
            "--pileup-min-alt" => { pmin = v().parse().unwrap_or(0); pk.push(k.into()); pk.push(v()); i += 2; }
            "--donor" => { pk.push(k.into()); pk.push(v()); i += 2; }
            "--java-options" => { i += 2; }   // no JVM any more (the bulk's genotyping is in Rust)
            "--is-bulk" => { is_bulk = true; pk.push(k.into()); i += 1; }
            "-R" | "--reference" => { refp = Some(v()); hc.push(k.into()); hc.push(v()); i += 2; }
            "-I" | "--input" => { input = Some(v()); hc.push(k.into()); hc.push(v()); i += 2; }
            "-@" | "--threads" => { threads = Some(v()); hc.push("--threads".into()); hc.push(v()); i += 2; }
            "--count-pairs-once" => { pairs_once = true; pk.push(k.into()); hc.push(k.into()); i += 1; }
            "--i-reads-output" => die("the I reads go into the CREV (no --i-reads-output)"),
            _ => { hc.push(k.into()); i += 1; }
        }
    }
    let out = out.unwrap_or_else(|| die("-O OUT.crev is required"));
    if !out.ends_with(".crev") { die(&format!("-O {}: the output is a CREV file (NAME.crev)", out)); }
    let refp = refp.unwrap_or_else(|| die("-R REF.fa is required"));
    let input = input.unwrap_or_else(|| die("-I SAMPLE.cram is required"));
    let cstr = |x: &str| CString::new(x).unwrap_or_else(|_| die("an argument holds a NUL byte"));
    // the CREV being built (pack's crev_build names it OUT.tmp too, and renames it OUT at the end)
    let tmp = format!("{}.tmp", out);
    let partial = format!("{}.partial", out);
    let ibam = format!("{}.tmp.ireads.bam", out);
    let abs_tmp = std::path::absolute(&tmp).map(|p| p.to_string_lossy().into_owned()).unwrap_or_else(|e| die(&format!("{}: {}", tmp, e)));
    if abs_tmp.contains('!') { die(&format!("{}: the output's path cannot contain '!' (crev: URLs)", out)); }
    let _ = std::fs::remove_file(&partial);   // an earlier failed run's
    if unsafe { crevout_begin(cstr(&tmp).as_ptr()) } != 0 {
        die(&format!("cannot create {}: {}", tmp, std::io::Error::last_os_error()));
    }
    // one GVCF member per contig, written in place: crevout:hc/CHROM.g.vcf.gz (and .tbi)
    hc.extend(["-O".into(), "crevout:hc/.g.vcf.gz".into()]);
    // SCANTK_PK=0 (tests): pack reads the GVCFs back, so the reads too
    let pk_off = std::env::var("SCANTK_PK").map_or(false, |v| v == "0");
    let single = !pk_off && std::env::var("SCANTK_HCPILEUP_TWO_PASS").map_or(true, |v| v.is_empty() || v == "0");
    if !single { hc.extend(["--i-reads-output".to_string(), ibam.clone()]); }
    hc.extend(["--per-contig-output".to_string(), "true".to_string()]);
    set_cleanup(&[&tmp, &ibam]);
    unsafe { atexit(cleanup); }

    // pack's scan of the GVCF runs on the hc's lines as they are written (c/tools/pack_scan.c); pack takes its
    // result instead of reading the GVCF back. pmin < 1 is left to pack to refuse.
    let (tool, rc) = (cstr("scantk hcpileup"), cstr(&refp));
    let bc: Vec<CString> = bulks.iter().map(|b| cstr(b)).collect();
    let bp: Vec<*const c_char> = bc.iter().map(|c| c.as_ptr()).collect();
    if pk_off { pmin = 0; }
    let nacc = threads.as_deref().and_then(|t| t.parse::<c_int>().ok()).unwrap_or(1).max(1);
    let scan = if pmin >= 1 { unsafe { pk_scan_new(tool.as_ptr(), rc.as_ptr(), bp.as_ptr(), bp.len() as c_int, pmin, nacc) } } else { std::ptr::null_mut() };
    if pmin >= 1 && scan.is_null() { die("cannot start the pack scan"); }
    if single {
        if scan.is_null() { die(&format!("--pileup-min-alt {}: must be at least 1", pmin)); }
        if unsafe { pk_scan_single(scan, cstr(&input).as_ptr(), pairs_once as c_int) } != 0 { die("cannot start the pileup pass"); }
    }
    crate::hcmain::set_pack_scan(scan);
    crate::hcmain::set_single(single);
    // --is-bulk: the hc's writer genotypes the bulk as it writes (GATK GenotypeGVCFs ported, ggvcf.rs) and adds
    // bulk/CHROM.genotyped.vcf.gz and bulk/CHROM.forced.vcf.gz when each contig's GVCF member is done
    if is_bulk { crate::hcmain::set_bulk_geno(Some(("crevout:bulk/".into(), format!("scantk hcpileup --is-bulk (GenotypeGVCFs on each contig's GVCF as the hc writes it): {}", a.join(" "))))); }
    crate::hcmain::hc_run(&hc, Some(format!("scantk-hc-rs hcpileup {}", a.join(" "))));
    crate::hcmain::set_bulk_geno(None);
    crate::hcmain::set_single(false);
    crate::hcmain::set_pack_scan(std::ptr::null_mut());
    if !scan.is_null() {
        if !single { eprintln!("scantk hcpileup: positions to pile up held for pack: {:.1} MB", unsafe { pk_bytes(scan) } as f64 / 1e6); }
        unsafe { pack_prescanned = scan; }
    }
    if unsafe { crevout_finish() } != 0 {
        die(&format!("cannot finish the GVCF members of {}: {}", tmp, std::io::Error::last_os_error()));
    }

    // the hc's per-contig GVCFs, as it wrote them; pack reads the members in place (crev: URLs)
    let parts: Vec<String> = std::mem::take(&mut *crate::hcmain::WRITTEN.lock().unwrap());
    if parts.is_empty() { die("the hc wrote no GVCF"); }
    let members: Vec<&str> = parts.iter().map(|g| g.strip_prefix("crevout:").unwrap_or_else(|| die(&format!("the hc wrote {} outside the CREV", g)))).collect();
    let url = |m: &str| format!("crev:{t}!/{m}##idx##crev:{t}!/{m}.tbi", t = abs_tmp, m = m);
    let mut args: Vec<String> = vec!["pack".into(), "-T".into(), refp];
    for m in &members { args.push("-g".into()); args.push(url(m)); }
    args.extend(["-o".into(), out.clone(), "-s".into(), "I".into()]);
    if !single { args.extend(["--i-reads".into(), ibam.clone()]); }
    if let Some(t) = threads { args.push("-@".into()); args.push(t); }
    args.extend(pk);
    args.push(input);
    let cs: Vec<CString> = args.iter().map(|s| cstr(s)).collect();
    let mut ptrs: Vec<*mut c_char> = cs.iter().map(|c| c.as_ptr() as *mut c_char).collect();
    ptrs.push(std::ptr::null_mut());
    unsafe {
        pack_gvcfs_from_hc = 1;   // the manifest names this command, not the GVCFs' paths
        pack_gvcfs_in_crev = 1;
        pack_bulk_genotyped = is_bulk as c_int;
    }
    set_cleanup(&[]);   // from here the outcome below decides what stays
    let r = unsafe { pack_main((ptrs.len() - 1) as c_int, ptrs.as_mut_ptr()) };
    if !scan.is_null() { unsafe { pack_prescanned = std::ptr::null_mut(); pk_scan_free(scan); } }
    if r == 0 {
        let _ = std::fs::remove_file(&ibam);
        std::process::exit(0)
    }
    // pack put OUT.tmp back as the hc left it (its GVCF members)
    if single {
        if std::fs::rename(&tmp, &partial).is_ok() {
            die(&format!("the CREV was not written; the hc's output is kept in {} (its members so far)", partial))
        }
        die(&format!("the CREV was not written; the hc's output is kept: {}", tmp))
    }
    keep_partial(&tmp, &ibam, &partial)
}

/// The hc's output (OUT.tmp, its GVCF members) plus the I reads kept as one file, OUT.crev.partial.
fn keep_partial(tmp: &str, ibam: &str, partial: &str) -> ! {
    let cstr = |x: &str| CString::new(x).unwrap_or_else(|_| die("an argument holds a NUL byte"));
    let z = unsafe { crev_zip_append(cstr(tmp).as_ptr()) };
    let kept = !z.is_null()
        && unsafe { crev_zip_add_file(z, cstr("hc/ireads.bam").as_ptr(), cstr(ibam).as_ptr()) } == 0
        && unsafe { crev_zip_close(z) } == 0
        && std::fs::rename(tmp, partial).is_ok();
    if kept {
        let _ = std::fs::remove_file(ibam);
        die(&format!("the CREV was not written; the hc's output is kept in {} (hc/CHROM.g.vcf.gz with their indexes, hc/ireads.bam)", partial))
    }
    die(&format!("the CREV was not written; the hc's output is kept: {} (the GVCF members), {}", tmp, ibam))
}
