//! scantk hc in Rust, stage 1 prototype (docs/notes/rust-hc.md): reads a region with htslib on N
//! threads, unit by unit, and hands each unit's records (BAM-encoded) to the embedded JVM's
//! RegionServer. Measures the handoff and, with --compare, checks every record against htsjdk.
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int, c_long, c_void};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

mod activity;
mod bam;
mod downsample;
mod refconf;
mod regions;
mod source;
mod store;
mod asm;
mod lik;
mod realign;
mod geno;
mod annot;
mod dbsnp;
mod vcf;
mod prof;
mod rec;
mod hcmain;
mod settings;
mod jvm_math;
mod ireads;
mod progress;
mod hcpileup;
mod ggvcf;
mod combine;
mod combine4;
mod combine5;
mod combine6;

extern "C" {
    fn sk_reads_open(path: *const c_char, refp: *const c_char, threads: c_int) -> *mut c_void;
    fn sk_reads_header(r: *mut c_void, len: *mut usize) -> *const c_char;
    fn sk_reads_query(r: *mut c_void, region: *const c_char) -> c_int;
    fn sk_reads_next(r: *mut c_void, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_reads_close(r: *mut c_void);
    fn sk_jvm_start(opts: *const *const c_char, n: c_int) -> c_int;
    fn sk_jvm_server_init(h: *const c_char, hlen: usize, reads: *const c_char, refp: *const c_char) -> c_int;
    fn sk_jvm_region(region: *const c_char, recs: *const u8, len: usize, n: c_int) -> c_long;
    fn sk_jvm_register_reads() -> c_int;
    fn sk_jvm_run_main(main: *const c_char, args: *const *const c_char, n: c_int) -> c_int;
    fn sk_jvm_destroy();
}

/// `scantk-hc-rs java [JVM options] MAINCLASS [args]`: a java launcher (as bin/scantk runs java) whose JVM
/// has RustReads' natives (piece A: the Java hc reads through htslib). -cp/-classpath set the class path.
fn java_mode(a: &[String]) -> ! {
    let mut opts: Vec<String> = Vec::new();
    let mut i = 0;
    while i < a.len() && a[i].starts_with('-') {
        match a[i].as_str() {
            "-cp" | "-classpath" | "--class-path" => {
                opts.push(format!("-Djava.class.path={}", a.get(i + 1).unwrap_or_else(|| die("-cp needs a value"))));
                i += 2;
            }
            _ => { opts.push(a[i].clone()); i += 1; }
        }
    }
    let main = a.get(i).unwrap_or_else(|| die("java: no main class"));
    let co: Vec<CString> = opts.iter().map(|o| CString::new(o.as_str()).unwrap()).collect();
    let op: Vec<*const c_char> = co.iter().map(|c| c.as_ptr()).collect();
    if unsafe { sk_jvm_start(op.as_ptr(), op.len() as c_int) } != 0 { die("cannot start the JVM (bad option?)"); }
    if unsafe { sk_jvm_register_reads() } != 0 { die("cannot register RustReads' natives (class path?)"); }
    prof::start();
    let ca: Vec<CString> = a[i + 1..].iter().map(|x| CString::new(x.as_str()).unwrap()).collect();
    let ap: Vec<*const c_char> = ca.iter().map(|c| c.as_ptr()).collect();
    let m = CString::new(main.as_str()).unwrap();
    let rc = unsafe { sk_jvm_run_main(m.as_ptr(), ap.as_ptr(), ap.len() as c_int) };
    unsafe { sk_jvm_destroy() };
    std::process::exit(if rc == 0 { 0 } else { 1 })
}

struct Reads(*mut c_void);
unsafe impl Send for Reads {}
impl Drop for Reads { fn drop(&mut self) { unsafe { sk_reads_close(self.0) } } }
impl Reads {
    fn open(path: &str, refp: &str) -> Reads {
        let (p, f) = (CString::new(path).unwrap(), CString::new(refp).unwrap());
        let r = unsafe { sk_reads_open(p.as_ptr(), f.as_ptr(), 0) };
        if r.is_null() { die(&format!("cannot open {} (with its index)", path)); }
        Reads(r)
    }
    /// The unit's records, BAM-encoded and concatenated, and their count.
    fn unit(&mut self, region: &str, out: &mut Vec<u8>) -> usize {
        out.clear();
        let c = CString::new(region).unwrap();
        if unsafe { sk_reads_query(self.0, c.as_ptr()) } != 0 { die(&format!("bad region {}", region)); }
        let mut n = 0;
        loop {
            let (mut p, mut len): (*const u8, usize) = (std::ptr::null(), 0);
            match unsafe { sk_reads_next(self.0, &mut p, &mut len) } {
                1 => { out.extend_from_slice(unsafe { std::slice::from_raw_parts(p, len) }); n += 1; }
                0 => return n,
                e => die(&format!("{}: read error {}", region, e)),
            }
        }
    }
}

fn die(m: &str) -> ! { eprintln!("scantk-hc-rs: {}", m); std::process::exit(1) }

fn rss_kb() -> u64 {
    std::fs::read_to_string("/proc/self/status").ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).map(|l| l.split_whitespace().nth(1).unwrap_or("0").parse().unwrap_or(0)))
        .unwrap_or(0)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.get(1).map(|x| x.as_str()) == Some("java") { java_mode(&a[2..]); }
    if a.get(1).map(|x| x.as_str()) == Some("hc") { hcmain::hc_mode(&a[2..]); }
    if a.get(1).map(|x| x.as_str()) == Some("hcpileup") { hcpileup::hcpileup_mode(&a[2..]); }
    if a.get(1).map(|x| x.as_str()) == Some("genotype-gvcfs") { ggvcf::genotype_gvcfs_mode(&a[2..]); }
    if a.get(1).map(|x| x.as_str()) == Some("combine") { combine::combine_mode(&a[2..]); }
    if a.get(1).map(|x| x.as_str()) == Some("settings-check") { settings::check_mode(&a[2..]); }
    let get = |k: &str| a.iter().position(|x| x == k).and_then(|i| a.get(i + 1)).cloned();
    let reads = get("--reads").unwrap_or_else(|| die("--reads"));
    let refp = get("--ref").unwrap_or_else(|| die("--ref"));
    let region = get("--region").unwrap_or_else(|| die("--region CHR:START-END"));
    let unit: usize = get("--unit").map(|x| x.parse().unwrap()).unwrap_or(100_000);
    let threads: usize = get("--threads").map(|x| x.parse().unwrap()).unwrap_or(1);
    let cp = get("--classpath").unwrap_or_else(|| die("--classpath"));
    let compare = a.iter().any(|x| x == "--compare");
    let mut jopts = vec![format!("-Djava.class.path={}", cp), format!("-Dscantk.rs.compare={}", compare)];
    for (i, x) in a.iter().enumerate() { if x == "--jvm" { jopts.push(a[i + 1].clone()); } }

    let (chrom, se) = region.rsplit_once(':').unwrap_or_else(|| die("--region CHR:START-END"));
    let (s, e) = se.split_once('-').unwrap();
    let (s, e): (usize, usize) = (s.replace(',', "").parse().unwrap(), e.replace(',', "").parse().unwrap());
    let units: Vec<String> = (s..=e).step_by(unit).map(|b| format!("{}:{}-{}", chrom, b, (b + unit - 1).min(e))).collect();

    let t0 = Instant::now();
    let mut r0 = Reads::open(&reads, &refp);
    let mut hlen = 0usize;
    let h = unsafe { sk_reads_header(r0.0, &mut hlen) };
    let co: Vec<CString> = jopts.iter().map(|o| CString::new(o.as_str()).unwrap()).collect();
    let cp_ptrs: Vec<*const c_char> = co.iter().map(|c| c.as_ptr()).collect();
    if unsafe { sk_jvm_start(cp_ptrs.as_ptr(), cp_ptrs.len() as c_int) } != 0 { die("cannot start the JVM"); }
    let (cr, cf) = (CString::new(reads.as_str()).unwrap(), CString::new(refp.as_str()).unwrap());
    if unsafe { sk_jvm_server_init(h, hlen, cr.as_ptr(), cf.as_ptr()) } != 0 { die("RegionServer.init failed"); }
    let _ = unsafe { CStr::from_ptr(h) };
    let mut buf = Vec::new();
    r0.unit(&units[0], &mut buf); // warm the reader once
    drop(r0);
    let t_start = t0.elapsed().as_secs_f64();

    let next = AtomicUsize::new(0);
    let totals = Mutex::new((0usize, 0usize, 0f64, 0f64, 0usize)); // records, bytes, rust s, java s, failures
    let t1 = Instant::now();
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                let mut rd = Reads::open(&reads, &refp);
                let mut buf = Vec::with_capacity(1 << 20);
                let (mut nrec, mut nb, mut tr, mut tj, mut bad) = (0usize, 0usize, 0f64, 0f64, 0usize);
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= units.len() { break; }
                    let a = Instant::now();
                    let n = rd.unit(&units[i], &mut buf);
                    let b = Instant::now();
                    let reg = CString::new(units[i].as_str()).unwrap();
                    let v = unsafe { sk_jvm_region(reg.as_ptr(), buf.as_ptr(), buf.len(), n as c_int) };
                    tj += b.elapsed().as_secs_f64();
                    tr += (b - a).as_secs_f64();
                    if v != n as c_long { bad += 1; }
                    nrec += n; nb += buf.len();
                }
                let mut t = totals.lock().unwrap();
                t.0 += nrec; t.1 += nb; t.2 += tr; t.3 += tj; t.4 += bad;
            });
        }
    });
    let t = totals.lock().unwrap();
    println!("units {}  threads {}  records {}  MB {:.1}  startup s {:.2}  wall s {:.2}  htslib read s {:.2}  java s {:.2}  units differing {}  peak RSS MB {}",
             units.len(), threads, t.0, t.1 as f64 / 1e6, t_start, t1.elapsed().as_secs_f64(), t.2, t.3, t.4, rss_kb() / 1024);
    if t.4 > 0 { std::process::exit(2); }
}
