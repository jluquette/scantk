//! A development-only sampling profiler (no perf on O2's compute nodes): SCANTK_RS_PROF=FILE samples the
//! instruction pointer of whichever thread is on the CPU every millisecond of process CPU time (SIGPROF
//! from ITIMER_PROF) and, at exit (atexit), writes the samples and /proc/self/maps to FILE. scripts/rs_prof.py turns
//! them into per-function counts (addr2line). Native code only: JIT-compiled Java shows as anonymous memory.
//! Each sample also keeps up to D-1 "callers": words found above the stack pointer that point into this
//! executable's code (a stack scan, so a heuristic: stale return addresses show up too). Enough to see
//! which of our functions called malloc or memmove.
use std::os::raw::{c_int, c_void};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

// x86-64 Linux glibc layouts (this build has no libc crate)
#[repr(C)]
struct SigAction { handler: usize, mask: [u64; 16], flags: c_int, restorer: usize }
#[repr(C)]
#[derive(Clone, Copy)]
struct TimeVal { sec: i64, usec: i64 }
#[repr(C)]
struct ITimerVal { interval: TimeVal, value: TimeVal }
extern "C" {
    fn sigaction(sig: c_int, act: *const SigAction, old: *mut SigAction) -> c_int;
    fn setitimer(which: c_int, new: *const ITimerVal, old: *mut ITimerVal) -> c_int;
    fn atexit(f: extern "C" fn()) -> c_int;
}
const SIGPROF: c_int = 27;
const ITIMER_PROF: c_int = 2;
const SA_SIGINFO: c_int = 4;
const SA_RESTART: c_int = 0x1000_0000;
const UC_RIP_OFFSET: usize = 40 + 16 * 8;   // ucontext_t: flags, link, stack_t (24 bytes), then gregs[REG_RIP = 16]
const UC_RSP_OFFSET: usize = 40 + 15 * 8;   // gregs[REG_RSP = 15]

const N: usize = 1 << 20;
const D: usize = 6;          // the IP and up to 5 callers
const SCAN: usize = 256;     // words scanned above the stack pointer
static IPS: [AtomicU64; N * D] = [const { AtomicU64::new(0) }; N * D];
static NEXT: AtomicUsize = AtomicUsize::new(0);
static TEXT: [AtomicU64; 2] = [AtomicU64::new(0), AtomicU64::new(0)];   // this executable's code range

extern "C" fn on_prof(_sig: c_int, _info: *mut c_void, ctx: *mut c_void) {
    let ip = unsafe { *((ctx as *const u8).add(UC_RIP_OFFSET) as *const u64) };
    let sp = unsafe { *((ctx as *const u8).add(UC_RSP_OFFSET) as *const u64) } as *const u64;
    let i = NEXT.fetch_add(1, Ordering::Relaxed);
    if i >= N { return; }
    IPS[i * D].store(ip, Ordering::Relaxed);
    let (lo, hi) = (TEXT[0].load(Ordering::Relaxed), TEXT[1].load(Ordering::Relaxed));
    let mut k = 1;
    for w in 0..SCAN {
        if k == D { break; }
        let v = unsafe { std::ptr::read_volatile(sp.add(w)) };
        if v >= lo && v < hi { IPS[i * D + k].store(v, Ordering::Relaxed); k += 1; }
    }
}

/// This executable's code range from /proc/self/maps.
fn text_range() -> Option<(u64, u64)> {
    let exe = std::fs::read_link("/proc/self/exe").ok()?;
    let exe = exe.to_str()?;
    let maps = std::fs::read_to_string("/proc/self/maps").ok()?;
    for l in maps.lines() {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() >= 6 && f[1].contains('x') && f[5] == exe {
            let (a, b) = f[0].split_once('-')?;
            return Some((u64::from_str_radix(a, 16).ok()?, u64::from_str_radix(b, 16).ok()?));
        }
    }
    None
}

/// Starts sampling if SCANTK_RS_PROF is set.
pub fn start() {
    if std::env::var_os("SCANTK_RS_PROF").is_none() { return; }
    if let Some((a, b)) = text_range() { TEXT[0].store(a, Ordering::Relaxed); TEXT[1].store(b, Ordering::Relaxed); }
    unsafe {
        let sa = SigAction { handler: on_prof as extern "C" fn(c_int, *mut c_void, *mut c_void) as usize, mask: [0; 16], flags: SA_SIGINFO | SA_RESTART, restorer: 0 };
        sigaction(SIGPROF, &sa, std::ptr::null_mut());
        let ms = TimeVal { sec: 0, usec: 1000 };
        setitimer(ITIMER_PROF, &ITimerVal { interval: ms, value: ms }, std::ptr::null_mut());
        atexit(at_exit);   // the JVM's System.exit ends the process through exit()
    }
}

extern "C" fn at_exit() { finish(); }

/// Stops sampling and writes FILE: "maps" then /proc/self/maps, "samples" then one line per sample: the
/// IP and its callers, hex, space-separated.
pub fn finish() {
    let Some(path) = std::env::var_os("SCANTK_RS_PROF") else { return };
    unsafe {
        let z = TimeVal { sec: 0, usec: 0 };
        setitimer(ITIMER_PROF, &ITimerVal { interval: z, value: z }, std::ptr::null_mut());
    }
    let n = NEXT.load(Ordering::Relaxed).min(N);
    let mut s = String::from("maps\n");
    s.push_str(&std::fs::read_to_string("/proc/self/maps").unwrap_or_default());
    s.push_str("samples\n");
    for i in 0..n {
        let mut line = format!("{:x}", IPS[i * D].load(Ordering::Relaxed));
        for k in 1..D {
            let v = IPS[i * D + k].load(Ordering::Relaxed);
            if v == 0 { break; }
            line.push_str(&format!(" {:x}", v));
        }
        s.push_str(&line);
        s.push('\n');
    }
    if let Err(e) = std::fs::write(&path, s) { eprintln!("SCANTK_RS_PROF: {}", e); }
}
