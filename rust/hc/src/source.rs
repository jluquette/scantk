//! The reads source behind RustReads (Java): htslib reads (through the C shim), handed to Java as
//! BAM-encoded batches, with each branch's filters and downsampling run in Rust alongside, so Java
//! can check them (piece B, docs/notes/rust-hc.md).
use crate::bam::{hc_standard_filters, java_hash, Rec};
use crate::downsample::Positional;
use std::os::raw::{c_char, c_int, c_void};

extern "C" {
    fn sk_reads_open(path: *const c_char, refp: *const c_char, threads: c_int) -> *mut c_void;
    fn sk_reads_close(r: *mut c_void);
    fn sk_reads_query_multi(r: *mut c_void, regs: *mut *mut c_char, n: u32) -> c_int;
    fn sk_reads_batch(r: *mut c_void, want: usize, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_reads_ncontigs(r: *mut c_void) -> c_int;
    fn sk_reads_contig_len(r: *mut c_void, tid: c_int) -> i64;
}

/// A branch: reads with min <= MAPQ < max that pass HaplotypeCaller's standard filters, downsampled.
struct Branch {
    min: u8,
    max: u16,
    ds: Option<Positional>,
    kept: Vec<u32>,   // without downsampling
}

impl Branch {
    fn out(&self) -> &[u32] { match &self.ds { Some(d) => &d.out, None => &self.kept } }
}

pub struct Source {
    c: *mut c_void,
    contig_len: Vec<i64>,
    branches: Vec<Branch>,
    n: u32,                 // records handed out in this query
    pub error: Option<String>,
}

impl Source {
    fn reset(&mut self) {
        self.n = 0;
        for b in &mut self.branches {
            b.kept.clear();
            if let Some(d) = &mut b.ds { *d = Positional::new_like(d); }
        }
    }

    fn see(&mut self, batch: &[u8]) {
        let mut o = 0;
        while o < batch.len() {
            let (r, len) = Rec::at(&batch[o..]);
            o += len;
            let idx = self.n;
            self.n += 1;
            if self.branches.is_empty() { continue; }
            let mq = r.mapq();
            let mut pass: Option<bool> = None;
            for b in &mut self.branches {
                if mq < b.min || mq as u16 >= b.max { continue; }
                let p = *pass.get_or_insert_with(|| hc_standard_filters(&r, &self.contig_len));
                if !p { continue; }
                match &mut b.ds {
                    Some(d) => {
                        if let Err(e) = d.submit(idx, r.tid(), r.start(), java_hash(r.name())) {
                            self.error.get_or_insert(e);
                        }
                    }
                    None => b.kept.push(idx),
                }
            }
        }
    }

    fn end(&mut self) {
        for b in &mut self.branches {
            if let Some(d) = &mut b.ds { d.end(); }
        }
    }
}

impl Positional {
    fn new_like(d: &Positional) -> Positional { Positional::new(d.target()) }
}

#[no_mangle]
pub extern "C" fn rs_open(path: *const c_char, refp: *const c_char) -> *mut Source {
    let c = unsafe { sk_reads_open(path, refp, 0) };
    if c.is_null() { return std::ptr::null_mut(); }
    let n = unsafe { sk_reads_ncontigs(c) };
    let contig_len = (0..n).map(|t| unsafe { sk_reads_contig_len(c, t) }).collect();
    Box::into_raw(Box::new(Source { c, contig_len, branches: Vec::new(), n: 0, error: None }))
}

/// Branches k = 0..n: MAPQ in [min[k], max[k]); target 0: no downsampling.
#[no_mangle]
pub extern "C" fn rs_configure(s: *mut Source, n: c_int, min: *const c_int, max: *const c_int, target: c_int) {
    let s = unsafe { &mut *s };
    let (min, max) = unsafe { (std::slice::from_raw_parts(min, n as usize), std::slice::from_raw_parts(max, n as usize)) };
    s.branches = (0..n as usize).map(|k| Branch {
        min: min[k].clamp(0, 255) as u8,
        max: max[k].clamp(0, 256) as u16,
        ds: if target > 0 { Some(Positional::new(target as usize)) } else { None },
        kept: Vec::new(),
    }).collect();
}

#[no_mangle]
pub extern "C" fn rs_query_multi(s: *mut Source, regs: *mut *mut c_char, n: u32) -> c_int {
    let s = unsafe { &mut *s };
    s.reset();
    unsafe { sk_reads_query_multi(s.c, regs, n) }
}

/// The query's next records (BAM-encoded, concatenated): count, 0 at the end (branches then finalized).
#[no_mangle]
pub extern "C" fn rs_batch(s: *mut Source, want: usize, out: *mut *const u8, len: *mut usize) -> c_int {
    let s = unsafe { &mut *s };
    let n = unsafe { sk_reads_batch(s.c, want, out, len) };
    if n > 0 {
        let b = unsafe { std::slice::from_raw_parts(*out, *len) };
        s.see(b);
    } else if n == 0 {
        s.end();
    }
    n
}

/// Branch k's kept reads (indices in this query, in GATK's order) from `from` on: pointer and count.
#[no_mangle]
pub extern "C" fn rs_kept(s: *mut Source, k: c_int, from: c_int, out: *mut *const u32) -> c_int {
    let s = unsafe { &mut *s };
    let v = s.branches[k as usize].out();
    let f = (from as usize).min(v.len());
    unsafe { *out = v[f..].as_ptr(); }
    (v.len() - f) as c_int
}

/// The first error seen (NUL-terminated, valid until close), or null.
#[no_mangle]
pub extern "C" fn rs_error(s: *mut Source) -> *const c_char {
    let s = unsafe { &mut *s };
    match &mut s.error {
        Some(e) => { if !e.ends_with('\0') { e.push('\0'); } e.as_ptr() as *const c_char }
        None => std::ptr::null(),
    }
}

#[no_mangle]
pub extern "C" fn rs_close(s: *mut Source) {
    if s.is_null() { return; }
    let s = unsafe { Box::from_raw(s) };
    unsafe { sk_reads_close(s.c) };
}
