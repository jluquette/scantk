//! Progress for scantk-hc-rs hc (stderr only; outputs are unaffected).
//!
//! On a terminal: a redrawn block, one overall line and one line per worker thread (the unit it is on,
//! how far into it, how long it has taken, its active regions and regions at the haplotype cap), so a
//! unit that stalls stands out. Otherwise: one line per finished unit that had non-reference evidence
//! (an active region); units without any are only counted, in a status line every minute.
use std::cell::RefCell;
use std::os::raw::{c_int, c_void};
use std::sync::atomic::{AtomicBool, AtomicI64, AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

extern "C" {
    fn isatty(fd: c_int) -> c_int;
    fn getrusage(who: c_int, r: *mut c_void) -> c_int;
}

const IDLE: i64 = -1;

#[derive(Default)]
struct Slot {
    unit: AtomicI64,     // unit index, or IDLE
    a: AtomicI64,        // the unit's span (1-based, inclusive)
    b: AtomicI64,
    pos: AtomicI64,      // end of the last region finished
    start_ms: AtomicU64, // since t0
    regions: AtomicU64,
    active: AtomicU64,
    capped: AtomicU64,
}

struct Progress {
    t0: Instant,
    tty: bool,
    label: String,
    threads: usize,
    positions: i64,
    done_positions: AtomicI64,
    units_total: AtomicUsize,
    units_done: AtomicUsize,
    quiet_units: AtomicUsize,
    capped_total: AtomicU64,
    contig: Mutex<String>,
    slots: Vec<Slot>,
    msgs: Mutex<Vec<String>>,
    stop: AtomicBool,
}

static CUR: Mutex<Option<Arc<Progress>>> = Mutex::new(None);
static THREAD: Mutex<Option<std::thread::JoinHandle<()>>> = Mutex::new(None);
thread_local! {
    // this worker's display and slot (no shared lock per region)
    static ME: RefCell<Option<(Arc<Progress>, usize)>> = const { RefCell::new(None) };
}

fn cur() -> Option<Arc<Progress>> { CUR.lock().unwrap().clone() }

/// Starts the display for one output: `positions` in all, `threads` worker slots.
pub fn start(label: &str, positions: i64, threads: usize) {
    stop();
    let slots = (0..threads.max(1)).map(|_| { let s = Slot::default(); s.unit.store(IDLE, Relaxed); s }).collect();
    let p = Arc::new(Progress {
        t0: Instant::now(), tty: unsafe { isatty(2) } == 1, label: label.to_string(), threads: threads.max(1), positions,
        done_positions: AtomicI64::new(0), units_total: AtomicUsize::new(0), units_done: AtomicUsize::new(0),
        quiet_units: AtomicUsize::new(0), capped_total: AtomicU64::new(0), contig: Mutex::new(String::new()),
        slots, msgs: Mutex::new(Vec::new()), stop: AtomicBool::new(false),
    });
    *CUR.lock().unwrap() = Some(p.clone());
    *THREAD.lock().unwrap() = Some(std::thread::spawn(move || display(p)));
}

/// Stops the display (drawing its last state away on a terminal) and prints pending messages.
pub fn stop() {
    let p = CUR.lock().unwrap().take();
    if let Some(p) = p { p.stop.store(true, Relaxed); }
    if let Some(h) = THREAD.lock().unwrap().take() { let _ = h.join(); }
}

/// A new contig with `units` units.
pub fn contig(name: &str, units: usize) {
    if let Some(p) = cur() {
        *p.contig.lock().unwrap() = name.to_string();
        p.units_total.fetch_add(units, Relaxed);
    }
}

/// This thread is worker `slot` from now on.
pub fn worker(slot: usize) { ME.with(|m| *m.borrow_mut() = cur().map(|p| (p, slot))); }

fn with_slot(f: impl FnOnce(&Progress, &Slot, usize)) {
    ME.with(|m| {
        if let Some((p, i)) = m.borrow().as_ref() {
            if p.stop.load(Relaxed) { return; }
            if let Some(s) = p.slots.get(*i) { f(p, s, *i); }
        }
    });
}

/// This worker starts unit `index`, covering a..=b.
pub fn unit_start(index: usize, a: i64, b: i64) {
    with_slot(|p, s, _| {
        s.a.store(a, Relaxed); s.b.store(b, Relaxed); s.pos.store(a - 1, Relaxed);
        for c in [&s.regions, &s.active, &s.capped] { c.store(0, Relaxed); }
        s.start_ms.store(p.t0.elapsed().as_millis() as u64, Relaxed);
        s.unit.store(index as i64, Relaxed);
    });
}

/// A region a..=e finished in the current unit.
pub fn region(e: i64, active: bool) {
    with_slot(|_, s, _| {
        s.pos.store(e, Relaxed);
        s.regions.fetch_add(1, Relaxed);
        if active { s.active.fetch_add(1, Relaxed); }
    });
}

/// An active region's assembly reached the haplotype cap (kbest returned the maximum number of paths).
pub fn capped() {
    with_slot(|p, s, _| { s.capped.fetch_add(1, Relaxed); p.capped_total.fetch_add(1, Relaxed); });
}

/// This worker finished its unit.
pub fn unit_done() {
    with_slot(|p, s, ci| {
        let (a, b) = (s.a.load(Relaxed), s.b.load(Relaxed));
        p.done_positions.fetch_add(b - a + 1, Relaxed);
        p.units_done.fetch_add(1, Relaxed);
        let (act, cap) = (s.active.load(Relaxed), s.capped.load(Relaxed));
        if act == 0 {
            p.quiet_units.fetch_add(1, Relaxed);
        } else if !p.tty {
            let secs = (p.t0.elapsed().as_millis() as u64).saturating_sub(s.start_ms.load(Relaxed)) as f64 / 1e3;
            let c = p.contig.lock().unwrap().clone();
            p.msgs.lock().unwrap().push(format!("scantk hc: thread {:>2}: {}:{}-{} done in {:.1} s: {} regions, {} active{}",
                ci + 1, c, commas(a), commas(b), secs, s.regions.load(Relaxed), act,
                if cap > 0 { format!(", {} at the haplotype cap", cap) } else { String::new() }));
        }
        s.unit.store(IDLE, Relaxed);
    });
}

fn commas(x: i64) -> String {
    let s = x.to_string();
    let mut o = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 { o.push(','); }
        o.push(c);
    }
    o
}
fn hms(d: Duration) -> String {
    let s = d.as_secs();
    if s >= 3600 { format!("{}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60) } else { format!("{}:{:02}", s / 60, s % 60) }
}
fn bar(f: f64, w: usize) -> String {
    let k = (f.clamp(0.0, 1.0) * w as f64).round() as usize;
    format!("[{}{}]", "#".repeat(k), ".".repeat(w - k))
}
/// CPU seconds of this process: getrusage(RUSAGE_SELF), user + system.
fn cpu_s() -> f64 {
    // struct rusage starts with two struct timevals (16 bytes each on 64-bit Linux and macOS)
    let mut r = [0i64; 32];
    if unsafe { getrusage(0, r.as_mut_ptr() as *mut c_void) } != 0 { return 0.0; }
    let us = |x: i64| (x & 0xffff_ffff) as f64 / 1e6;
    r[0] as f64 + us(r[1]) + r[2] as f64 + us(r[3])
}

fn overall(p: &Progress) -> (f64, String) {
    let part: i64 = p.slots.iter().filter(|s| s.unit.load(Relaxed) != IDLE)
        .map(|s| (s.pos.load(Relaxed) - s.a.load(Relaxed) + 1).clamp(0, s.b.load(Relaxed) - s.a.load(Relaxed) + 1)).sum();
    let f = if p.positions > 0 { (p.done_positions.load(Relaxed) + part) as f64 / p.positions as f64 } else { 0.0 };
    let el = p.t0.elapsed();
    let eta = if f > 0.02 { hms(Duration::from_secs_f64(el.as_secs_f64() * (1.0 - f) / f)) } else { "?".into() };
    let cap = p.capped_total.load(Relaxed);
    (f, format!("scantk hc {} {} {:3.0}%  {}/{} units  elapsed {}  left ~{}  {} threads  CPU {:.0} s{}",
        p.label.replace("{contig}", &p.contig.lock().unwrap()), bar(f, 30), f * 100.0, p.units_done.load(Relaxed), p.units_total.load(Relaxed), hms(el), eta, p.threads,
        cpu_s(), if cap > 0 { format!("  {} regions at the haplotype cap", cap) } else { String::new() }))
}

fn display(p: Arc<Progress>) {
    let mut drawn = 0usize;
    let mut last_status = Instant::now();
    loop {
        let fin = p.stop.load(Relaxed);
        let pending: Vec<String> = std::mem::take(&mut *p.msgs.lock().unwrap());
        let mut out = String::new();
        if p.tty {
            if drawn > 0 { out.push_str(&format!("\x1b[{}F\x1b[J", drawn)); }
            for m in &pending { out.push_str(m); out.push('\n'); }
            drawn = 0;
            if !fin {
                out.push_str(&overall(&p).1); out.push('\n'); drawn += 1;
                let c = p.contig.lock().unwrap().clone();
                let now = p.t0.elapsed().as_millis() as u64;
                for (i, s) in p.slots.iter().enumerate() {
                    let u = s.unit.load(Relaxed);
                    if u == IDLE {
                        out.push_str(&format!("  thread {:>2}  waiting\n", i + 1));
                    } else {
                        let (a, b, pos) = (s.a.load(Relaxed), s.b.load(Relaxed), s.pos.load(Relaxed));
                        let f = if b >= a { (pos - a + 1) as f64 / (b - a + 1) as f64 } else { 0.0 };
                        let el = Duration::from_millis(now.saturating_sub(s.start_ms.load(Relaxed)));
                        let cap = s.capped.load(Relaxed);
                        out.push_str(&format!("  thread {:>2}  {}:{}-{} {} {:3.0}%  {}  {} active{}\n", i + 1, c, commas(a), commas(b),
                            bar(f, 20), f.clamp(0.0, 1.0) * 100.0, hms(el), s.active.load(Relaxed),
                            if cap > 0 { format!("  {} at the haplotype cap", cap) } else { String::new() }));
                    }
                    drawn += 1;
                }
            }
        } else {
            for m in &pending { out.push_str(m); out.push('\n'); }
            if !fin && last_status.elapsed() >= Duration::from_secs(60) {
                out.push_str(&overall(&p).1);
                let q = p.quiet_units.load(Relaxed);
                if q > 0 { out.push_str(&format!("; {} units without non-reference evidence not listed", q)); }
                out.push('\n');
                last_status = Instant::now();
            }
        }
        if !out.is_empty() { eprint!("{}", out); }
        if fin { break; }
        std::thread::sleep(Duration::from_millis(if p.tty { 250 } else { 1000 }));
    }
}
