//! scantk combine in Rust (docs/notes/combine-rust.md): collate's joint reassembly, ported from
//! java/hc/src/io/github/jluquette/scantk/hc/ScantkCombine.java, exact. Only collate's s0-s2 path is
//! ported (--rescore-assembly shared, --gatk-accuracy default).
//!
//! Step 1: stages 1-3 (candidates, pileup, filter, lacking positions, indel intervals and their
//! screens). `scantk-hc-rs combine` takes the arguments collate passes to Java combine and, with
//! SCANTK_COMBINE_DUMP=DIR, writes DIR/stage3.* as Java does (tools/combine_cmp.py compares them).
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::ffi::CString;
use std::os::raw::{c_char, c_int, c_void};

use crate::bam::{self, Rec};

extern "C" {
    fn sk_set_ftz();
    fn sk_reads_open(path: *const c_char, refp: *const c_char, threads: c_int) -> *mut c_void;
    fn sk_reads_header(r: *mut c_void, len: *mut usize) -> *const c_char;
    fn sk_reads_query(r: *mut c_void, region: *const c_char) -> c_int;
    fn sk_reads_next(r: *mut c_void, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_reads_close(r: *mut c_void);
    fn sk_reads_ncontigs(r: *mut c_void) -> c_int;
    fn sk_reads_contig_len(r: *mut c_void, tid: c_int) -> i64;
    fn sk_reads_tid(r: *mut c_void, name: *const c_char) -> c_int;
    fn sk_tbx_open(path: *const c_char) -> *mut c_void;
    fn sk_tbx_fetch(h: *mut c_void, contig: *const c_char, beg: i64, end: i64, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_tbx_close(h: *mut c_void);
}

pub(crate) type R<T> = Result<T, String>;

/// ScantkCombine's constants and collate's settings (--gatk-accuracy default).
const INDEL_SUPPORT_WINDOW: i64 = 10;
const MIN_PILEUP_BQ: u8 = 10;
const INDEL_PADDING: i64 = 50;
const WINDOW_PADDING: i64 = 25;
const MIN_FINDER_PL: f64 = 20.0;
const CARRIER_MIN_ALT: i32 = 2;

fn cstr(s: &str) -> R<CString> { CString::new(s).map_err(|_| format!("{}: holds a NUL byte", s)) }

/// The options collate gives combine (rust/collate/src/reassembly.rs), s0-s2 only.
pub struct Opts {
    pub gvcfs: Vec<String>,
    pub reads: Vec<String>,
    pub mmq: i32,
    pub low_mmq: Option<i32>,
    pub max_haplotypes: i32,
    pub rescore_finders: i32,
    pub min_cell_alt_reads: i32,
    pub always: Vec<String>,
    pub panel: Vec<String>,
    pub extra_alleles: Option<String>,
    pub locus_metrics: Option<String>,
    pub indel_intervals_output: Option<String>,
    pub hc_args: String,
    pub dbsnp: Option<String>,
    pub intervals: Vec<(String, i64, i64)>,
    pub reference: String,
    pub output: String,
    /// the command line, for the output header
    pub cmdline: String,
    /// worker threads (--threads; output independent of it)
    pub threads: usize,
}

fn parse_interval(s: &str) -> R<(String, i64, i64)> {
    let (c, r) = s.rsplit_once(':').ok_or_else(|| format!("-L {}: give CONTIG:START-END", s))?;
    let (a, b) = r.split_once('-').ok_or_else(|| format!("-L {}: give CONTIG:START-END", s))?;
    let p = |x: &str| x.replace(',', "").parse::<i64>().map_err(|_| format!("-L {}: bad position {}", s, x));
    Ok((c.to_string(), p(a)?, p(b)?))
}

pub fn parse(a: &[String]) -> R<Opts> {
    let mut o = Opts { gvcfs: vec![], reads: vec![], mmq: 20, low_mmq: None, max_haplotypes: 32, rescore_finders: 0,
                       min_cell_alt_reads: 0, always: vec![], panel: vec![], extra_alleles: None, locus_metrics: None,
                       indel_intervals_output: None, hc_args: "--dont-use-soft-clipped-bases --min-base-quality-score 10".into(),
                       dbsnp: None, intervals: vec![], reference: String::new(), output: String::new(),
                       threads: 1, cmdline: std::iter::once("scantk-hc-rs combine".to_string()).chain(a.iter().map(|x| if x.contains(' ') { format!("'{}'", x) } else { x.clone() })).collect::<Vec<_>>().join(" ") };
    let mut rescore_assembly = String::from("none");
    let mut i = 0;
    while i < a.len() {
        let k = a[i].as_str();
        let v = || a.get(i + 1).cloned().ok_or_else(|| format!("{} needs a value", k));
        let num = |x: String| x.parse::<i32>().map_err(|_| format!("{}: not a number: {}", k, x));
        match k {
            "--gvcf" => o.gvcfs.push(v()?),
            "--cell-reads" => o.reads.push(v()?),
            "--mmq" => o.mmq = num(v()?)?,
            "--low-mmq" => o.low_mmq = Some(num(v()?)?),
            "--max-haplotypes" => o.max_haplotypes = num(v()?)?,
            "--rescore-assembly" => rescore_assembly = v()?,
            "--rescore-finders" => o.rescore_finders = num(v()?)?,
            "--min-cell-alt-reads" => o.min_cell_alt_reads = num(v()?)?,
            "--always-sample" => o.always.push(v()?),
            "--panel-sample" => o.panel.push(v()?),
            "--extra-alleles" => o.extra_alleles = Some(v()?),
            "--locus-metrics" => o.locus_metrics = Some(v()?),
            "--indel-intervals-output" => o.indel_intervals_output = Some(v()?),
            "--hc-args" => o.hc_args = v()?,
            "--dbsnp" => o.dbsnp = Some(v()?),
            "-L" | "--intervals" => o.intervals.push(parse_interval(&v()?)?),
            "-R" | "--reference" => o.reference = v()?,
            "-O" | "--output" => o.output = v()?,
            "--java-options" => {}
            "--threads" | "-@" => o.threads = (num(v()?)? as usize).max(1),
            _ => return Err(format!("{}: not supported by the Rust combine (collate's s0-s2 path only; \
                                     the Java combine keeps the other options)", k)),
        }
        i += 2;
    }
    if rescore_assembly != "shared" { return Err(format!("--rescore-assembly {}: the Rust combine does shared only", rescore_assembly)); }
    if o.gvcfs.is_empty() { return Err("give each sample's GVCF with --gvcf".into()); }
    if o.reads.len() != o.gvcfs.len() { return Err("--cell-reads: give one per --gvcf, in the same order".into()); }
    if o.intervals.is_empty() { return Err("give the region with -L".into()); }
    if o.reference.is_empty() || o.output.is_empty() { return Err("-R and -O are needed".into()); }
    Ok(o)
}

/// A GVCF record's real alternate alleles at one position (ScantkCombine.Cand).
#[derive(Clone)]
pub struct Cand { pub rref: String, pub alts: Vec<String>, pub pl0: i32, pub ads: Vec<i32> }

/// One sample (ScantkCombine.Cell).
pub struct Cell {
    pub sample: String,
    pub gvcf: String,
    pub reads: String,
    pub cands: BTreeMap<i64, Cand>,
    /// position -> allele key (base, +L, -L) -> reads
    pub pile: HashMap<i64, HashMap<String, i32>>,
    pub lack: BTreeSet<i64>,
    pub windows: Vec<(i64, i64)>,
    pub read_events: HashSet<(i64, i64)>,
}

impl Cell {
    /// Reads in this cell showing ref>alt at p (indels: same type and length within 10 bp).
    pub fn support(&self, p: i64, rref: &str, alt: &str) -> i32 {
        let (mut r, mut a) = (rref.as_bytes(), alt.as_bytes());
        while r.len() > 1 && a.len() > 1 && r[r.len() - 1] == a[a.len() - 1] { r = &r[..r.len() - 1]; a = &a[..a.len() - 1]; }
        if r.len() == a.len() {
            if r.len() == 1 {
                let k = (a[0] as char).to_ascii_uppercase().to_string();
                return self.pile.get(&p).and_then(|m| m.get(&k)).copied().unwrap_or(0);
            }
            return self.indel_reads(p, None);
        }
        let want = if r.len() == 1 { Some(format!("+{}", a.len() - 1)) } else if a.len() == 1 { Some(format!("-{}", r.len() - 1)) } else { None };
        self.indel_reads(p, want.as_deref())
    }

    fn indel_reads(&self, p: i64, key: Option<&str>) -> i32 {
        let mut n = 0;
        for q in p - INDEL_SUPPORT_WINDOW..=p + INDEL_SUPPORT_WINDOW {
            if let Some(m) = self.pile.get(&q) {
                for (k, v) in m {
                    let c = k.as_bytes()[0];
                    if (c == b'+' || c == b'-') && key.map_or(true, |x| x == k) { n += v; }
                }
            }
        }
        n
    }

    fn held(&self, p: i64, lr: &str, a: &str) -> Option<i32> {
        let k = self.cands.get(&p)?;
        for (i, x) in k.alts.iter().enumerate() {
            if lr.len() >= k.rref.len() && format!("{}{}", x, &lr[k.rref.len()..]) == a {
                return Some(k.ads.get(i).copied().unwrap_or(0));
            }
        }
        None
    }
    pub fn holds(&self, p: i64, lr: &str, a: &str) -> bool { self.held(p, lr, a).is_some() }
    /// GVCF AD for a union allele (0 if the cell's GVCF does not call it)
    pub fn ad_for(&self, p: i64, lr: &str, a: &str) -> i32 { self.held(p, lr, a).unwrap_or(0) }
    /// GVCF AD for a union allele (-1 if the cell's GVCF does not call it)
    pub fn held_ad(&self, p: i64, lr: &str, a: &str) -> i32 { self.held(p, lr, a).unwrap_or(-1) }
}

/// One reads file's stage 2 tables for one sample (merged into its Cell).
#[derive(Default)]
struct Acc { pile: HashMap<i64, HashMap<String, i32>>, read_events: HashSet<(i64, i64)> }

/// What stages 1-3 found in one interval (ScantkCombine.Work).
pub struct Work {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub refs: BTreeMap<i64, String>,
    pub union: BTreeMap<i64, BTreeSet<String>>,
    pub dropped: BTreeMap<i64, BTreeSet<String>>,
    pub indel_intervals: Vec<(i64, i64)>,
    pub screen: Vec<BTreeSet<String>>,
    /// --locus-metrics: one row per union allele, in filter order
    pub stats: Vec<Stat>,
}

/// --locus-metrics: what stages 1-3 saw and did at one union allele (ScantkCombine.Stat).
pub struct Stat {
    pub pos: i64,
    pub rref: String,
    pub alt: String,
    pub status: Option<&'static str>,
    pub gvcf_cells: i32,
    pub max_gvcf_ad: i32,
    pub alt_cells: i32,
    pub max_alt: i32,
    pub sum_alt: i32,
    /// the first always-sample: (cell, its GVCF calls the allele, its pileup alt reads, its pileup depth)
    pub bulk: Option<(usize, bool, i32, i32)>,
}

pub(crate) fn real_alt(a: &str) -> bool { !a.starts_with('<') && a != "*" && !a.contains('[') && !a.contains(']') && a != "." }

fn ints(field: &str) -> Option<Vec<i32>> {
    if field.is_empty() || field == "." { return None; }
    field.split(',').map(|x| x.parse::<i32>().ok()).collect()
}

/// A tabix-indexed file's lines overlapping contig:beg-end (1-based, inclusive).
pub(crate) fn tbx_lines(path: &str, contig: &str, beg: i64, end: i64) -> R<Vec<String>> {
    let p = cstr(path)?;
    let h = unsafe { sk_tbx_open(p.as_ptr()) };
    if h.is_null() { return Err(format!("{}: cannot open it with its tabix index", path)); }
    let (mut out, mut len) = (std::ptr::null(), 0usize);
    let c = cstr(contig)?;
    let n = unsafe { sk_tbx_fetch(h, c.as_ptr(), beg - 1, end, &mut out, &mut len) };
    let text = if n > 0 { String::from_utf8_lossy(unsafe { std::slice::from_raw_parts(out, len) }).into_owned() } else { String::new() };
    unsafe { sk_tbx_close(h) };
    if n < 0 { return Err(format!("{}: cannot read {}:{}-{}", path, contig, beg, end)); }
    Ok(text.lines().map(String::from).collect())
}

/// Each line of a tabix-indexed file starting in contig:beg-end (1-based, inclusive; the first window also
/// gives the lines overlapping beg), fetched 100 kb at a time so the region's text is never held whole.
pub(crate) fn tbx_each(path: &str, contig: &str, beg: i64, end: i64, each: &mut dyn FnMut(&str) -> R<()>) -> R<()> {
    let p = cstr(path)?;
    let h = unsafe { sk_tbx_open(p.as_ptr()) };
    if h.is_null() { return Err(format!("{}: cannot open it with its tabix index", path)); }
    let c = cstr(contig)?;
    let r = (|| -> R<()> {
        let mut at = beg;
        while at <= end {
            let e = (at + 100_000 - 1).min(end);
            let (mut out, mut len) = (std::ptr::null(), 0usize);
            let n = unsafe { sk_tbx_fetch(h, c.as_ptr(), at - 1, e, &mut out, &mut len) };
            if n < 0 { return Err(format!("{}: cannot read {}:{}-{}", path, contig, at, e)); }
            if n > 0 && len > 0 {
                let b = unsafe { std::slice::from_raw_parts(out, len) };
                let lossy;
                let text = match std::str::from_utf8(b) { Ok(t) => t, Err(_) => { lossy = String::from_utf8_lossy(b).into_owned(); lossy.as_str() } };
                for l in text.lines() {
                    if at > beg {
                        // later windows: only the lines starting in them (the others came with an earlier window)
                        let pos: i64 = l.split('\t').nth(1).and_then(|x| x.parse().ok()).unwrap_or(i64::MAX);
                        if pos < at { continue; }
                    }
                    each(l)?;
                }
            }
            at = e + 1;
        }
        Ok(())
    })();
    unsafe { sk_tbx_close(h) };
    r
}

/// f(0..n) on up to `threads` threads, results in index order.
pub(crate) fn par_map<T: Send>(n: usize, threads: usize, f: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let nt = threads.min(n).max(1);
    if nt <= 1 { return (0..n).map(f).collect(); }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let slots: Vec<std::sync::Mutex<Option<T>>> = (0..n).map(|_| std::sync::Mutex::new(None)).collect();
    std::thread::scope(|sc| {
        for _ in 0..nt {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= n { break; }
                let r = f(i);
                *slots[i].lock().unwrap() = Some(r);
            });
        }
    });
    slots.into_iter().map(|m| m.into_inner().unwrap().expect("par_map: every index runs")).collect()
}

/// The sample a one-sample GVCF holds.
fn gvcf_sample(path: &str) -> R<String> {
    // the header, read through htslib (bgzipped)
    let p = cstr(path)?;
    extern "C" { fn sk_text_open(path: *const c_char) -> *mut c_void; fn sk_text_getline(h: *mut c_void, out: *mut *const u8, len: *mut usize) -> c_int; fn sk_text_close(h: *mut c_void); }
    let h = unsafe { sk_text_open(p.as_ptr()) };
    if h.is_null() { return Err(format!("{}: cannot open it", path)); }
    let mut found = Err(format!("{}: no #CHROM line", path));
    loop {
        let (mut o, mut n) = (std::ptr::null(), 0usize);
        if unsafe { sk_text_getline(h, &mut o, &mut n) } != 0 { break; }
        let l = unsafe { std::slice::from_raw_parts(o, n) };
        if l.starts_with(b"#CHROM") {
            let f: Vec<&str> = std::str::from_utf8(l).unwrap_or("").split('\t').collect();
            found = if f.len() == 10 { Ok(f[9].to_string()) } else { Err(format!("{}: expected one sample, found {}", path, f.len().saturating_sub(9))) };
            break;
        }
        if !l.starts_with(b"#") { break; }
    }
    unsafe { sk_text_close(h) };
    found
}

/// A reads file: its records over a region, each with the sample of its read group.
pub(crate) struct Reads { h: *mut c_void, pub rg_sample: HashMap<Vec<u8>, String>, pub contig_len: Vec<i64> }

impl Reads {
    pub fn open(path: &str, reference: &str) -> R<Reads> {
        let (p, r) = (cstr(path)?, cstr(reference)?);
        let h = unsafe { sk_reads_open(p.as_ptr(), r.as_ptr(), 1) };
        if h.is_null() { return Err(format!("{}: cannot open the reads", path)); }
        let mut n = 0usize;
        let hp = unsafe { sk_reads_header(h, &mut n) };
        let text = String::from_utf8_lossy(unsafe { std::slice::from_raw_parts(hp as *const u8, n) }).into_owned();
        let mut rg_sample = HashMap::new();
        for l in text.lines().filter(|l| l.starts_with("@RG\t")) {
            let (mut id, mut sm) = (None, None);
            for f in l.split('\t').skip(1) {
                if let Some(x) = f.strip_prefix("ID:") { id = Some(x.to_string()); }
                if let Some(x) = f.strip_prefix("SM:") { sm = Some(x.to_string()); }
            }
            if let (Some(i), Some(s)) = (id, sm) { rg_sample.insert(i.into_bytes(), s); }
        }
        let nc = unsafe { sk_reads_ncontigs(h) };
        let contig_len = (0..nc).map(|t| unsafe { sk_reads_contig_len(h, t) }).collect();
        Ok(Reads { h, rg_sample, contig_len })
    }
    /// The contig's index in the header.
    pub fn tid(&self, contig: &str) -> Option<usize> {
        let c = CString::new(contig).ok()?;
        let t = unsafe { sk_reads_tid(self.h, c.as_ptr()) };
        if t < 0 { None } else { Some(t as usize) }
    }
    /// Starts a query of contig:beg-end (1-based); records come from next().
    pub fn query(&mut self, contig: &str, beg: i64, end: i64) -> R<()> {
        let q = cstr(&format!("{{{}}}:{}-{}", contig, beg, end))?;
        if unsafe { sk_reads_query(self.h, q.as_ptr()) } != 0 { return Err(format!("cannot query the reads at {}:{}-{}", contig, beg, end)); }
        Ok(())
    }
    /// The query's next record (BAM-encoded, valid until the next call), None at its end.
    pub fn next(&mut self) -> R<Option<&[u8]>> {
        let (mut p, mut n) = (std::ptr::null(), 0usize);
        let r = unsafe { sk_reads_next(self.h, &mut p, &mut n) };
        if r == 0 { return Ok(None); }
        if r < 0 { return Err("error reading the reads".into()); }
        Ok(Some(unsafe { std::slice::from_raw_parts(p, n) }))
    }
    /// Calls f on each record overlapping contig:beg-end (1-based).
    fn each(&mut self, contig: &str, beg: i64, end: i64, mut f: impl FnMut(&Rec, Option<&str>)) -> R<()> {
        let q = cstr(&format!("{{{}}}:{}-{}", contig, beg, end))?;
        if unsafe { sk_reads_query(self.h, q.as_ptr()) } != 0 { return Err(format!("cannot query the reads at {}:{}-{}", contig, beg, end)); }
        loop {
            let (mut p, mut n) = (std::ptr::null(), 0usize);
            let r = unsafe { sk_reads_next(self.h, &mut p, &mut n) };
            if r == 0 { break; }
            if r < 0 { return Err(format!("error reading the reads at {}:{}-{}", contig, beg, end)); }
            let b = unsafe { std::slice::from_raw_parts(p, n) };
            let (rec, _) = Rec::at(b);
            let sm = match rec.aux(b"RG") {
                Some((b'Z', v)) => { let v = v.strip_suffix(&[0u8]).unwrap_or(v); self.rg_sample.get(v).map(|s| s.as_str()) }
                _ => None,
            };
            f(&rec, sm);
        }
        Ok(())
    }
}
impl Drop for Reads { fn drop(&mut self) { unsafe { sk_reads_close(self.h) } } }

/// 1-based alignment end (htsjdk getAlignmentEnd: start + reference length - 1).
pub(crate) fn align_end(r: &Rec) -> i64 {
    let rl: i64 = r.cigar().filter(|&(op, _)| matches!(op, bam::M | bam::D | bam::N | bam::EQ | bam::X)).map(|(_, l)| l as i64).sum();
    r.start() + rl - 1
}

pub struct Combine {
    pub o: Opts,
    pub cells: Vec<Cell>,
    pub works: Vec<Work>,
    extra: Option<BTreeMap<i64, Vec<(String, String)>>>,
    pub extra_added: i64,
    pub locus_dropped: i64,
    pub carriers_added: i64,
}

impl Combine {
    pub fn new(o: Opts) -> R<Combine> {
        let mut cells = Vec::new();
        for (g, r) in o.gvcfs.iter().zip(&o.reads) {
            cells.push(Cell { sample: gvcf_sample(g)?, gvcf: g.clone(), reads: r.clone(), cands: BTreeMap::new(), pile: HashMap::new(),
                              lack: BTreeSet::new(), windows: vec![], read_events: HashSet::new() });
        }
        // in sample-name order, as CombineGVCFs merges its inputs
        cells.sort_by(|a, b| a.sample.cmp(&b.sample));
        let works = o.intervals.iter().map(|(c, s, e)| Work { contig: c.clone(), start: *s, end: *e, refs: BTreeMap::new(),
            union: BTreeMap::new(), dropped: BTreeMap::new(), indel_intervals: vec![], screen: vec![], stats: vec![] }).collect();
        Ok(Combine { o, cells, works, extra: None, extra_added: 0, locus_dropped: 0, carriers_added: 0 })
    }

    fn always(&self, s: &str) -> bool { self.o.always.iter().any(|x| x == s) }
    fn panel(&self, s: &str) -> bool { self.o.panel.iter().any(|x| x == s) }

    /// --extra-alleles inside [s, e] (loaded on first use).
    fn extra_in(&mut self, s: i64, e: i64) -> R<BTreeMap<i64, Vec<(String, String)>>> {
        let Some(path) = self.o.extra_alleles.clone() else { return Ok(BTreeMap::new()) };
        if self.extra.is_none() {
            let mut m: BTreeMap<i64, Vec<(String, String)>> = BTreeMap::new();
            for l in std::fs::read_to_string(&path).map_err(|x| format!("{}: {}", path, x))?.lines() {
                if l.is_empty() || l.starts_with('#') { continue; }
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() < 5 { return Err(format!("--extra-alleles: a record with {} columns: {}", f.len(), l)); }
                let p: i64 = f[1].parse().map_err(|_| format!("--extra-alleles: bad position {}", f[1]))?;
                for alt in f[4].split(',') { m.entry(p).or_default().push((f[3].to_string(), alt.to_string())); }
            }
            self.extra = Some(m);
        }
        Ok(self.extra.as_ref().unwrap().range(s..=e).map(|(k, v)| (*k, v.clone())).collect())
    }

    /// Stage 1: candidates.
    fn candidates(&mut self, wi: usize) -> R<()> {
        let (contig, s, e) = { let w = &self.works[wi]; (w.contig.clone(), w.start, w.end) };
        // each cell's GVCF read on its own thread; merged in cell order, as one after another
        let gvcfs: Vec<String> = self.cells.iter().map(|x| x.gvcf.clone()).collect();
        let found = par_map(gvcfs.len(), self.o.threads, &|ci: usize| -> R<Vec<(i64, Cand)>> {
            let gvcf = &gvcfs[ci];
            let mut v = Vec::new();
            tbx_each(gvcf, &contig, s, e, &mut |l: &str| -> R<()> {
                // most lines are reference blocks: look at ALT before splitting the rest
                let Some(alt) = l.splitn(6, '\t').nth(4) else { return Ok(()) };
                if !alt.split(',').any(real_alt) { return Ok(()); }
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() < 10 { return Ok(()); }
                let pos: i64 = f[1].parse().map_err(|_| format!("{}: bad POS {}", gvcf, f[1]))?;
                let all_alts: Vec<&str> = f[4].split(',').collect();
                if !all_alts.iter().any(|a| real_alt(a)) || pos < s { return Ok(()); }
                let fmt: Vec<&str> = f[8].split(':').collect();
                let g: Vec<&str> = f[9].split(':').collect();
                let get = |k: &str| fmt.iter().position(|x| *x == k).and_then(|i| g.get(i).copied()).unwrap_or(".");
                let pl = ints(get("PL"));
                let gad = ints(get("AD"));
                let mut ads = Vec::new();
                for (i, a) in all_alts.iter().enumerate() {
                    if real_alt(a) { ads.push(gad.as_ref().and_then(|v| v.get(i + 1).copied()).unwrap_or(0)); }
                }
                let alts: Vec<String> = all_alts.iter().filter(|a| real_alt(a)).map(|a| a.to_string()).collect();
                v.push((pos, Cand { rref: f[3].to_string(), alts, pl0: pl.as_ref().and_then(|v| v.first().copied()).unwrap_or(0), ads }));
                Ok(())
            })?;
            Ok(v)
        });
        for (ci, v) in found.into_iter().enumerate() {
            for (pos, k) in v? {
                let w = &mut self.works[wi];
                let longer = w.refs.get(&pos).map_or(true, |x| k.rref.len() > x.len());
                if longer { w.refs.insert(pos, k.rref.clone()); }
                self.cells[ci].cands.insert(pos, k);
            }
        }
        let ex = self.extra_in(s, e)?;
        {
            let w = &mut self.works[wi];
            for (p, v) in &ex {
                for (r, _) in v {
                    if w.refs.get(p).map_or(true, |x| r.len() > x.len()) { w.refs.insert(*p, r.clone()); }
                }
            }
        }
        for c in &self.cells {
            let w = &mut self.works[wi];
            for (p, k) in c.cands.range(s..=e) {
                let lr = w.refs.get(p).cloned().unwrap_or_default();
                let u = w.union.entry(*p).or_default();
                for a in &k.alts { u.insert(format!("{}{}", a, &lr[k.rref.len().min(lr.len())..])); }
            }
        }
        let w = &mut self.works[wi];
        for (p, v) in &ex {
            let lr = w.refs.get(p).cloned().unwrap_or_default();
            let u = w.union.entry(*p).or_default();
            for (r, a) in v {
                if lr.starts_with(r.as_str()) && u.insert(format!("{}{}", a, &lr[r.len()..])) { self.extra_added += 1; }
            }
        }
        Ok(())
    }

    /// Stage 2: pileup of every sample's reads at the candidates, and indel evidence windows from read CIGARs.
    fn pileup(&mut self, wi: usize, reads: &mut [Reads]) -> R<()> {
        let w = &self.works[wi];
        let mut snv_at: HashSet<i64> = HashSet::new();
        let mut indel_at: HashSet<i64> = HashSet::new();
        for (p, al) in &w.union {
            snv_at.insert(*p);
            if w.refs[p].len() > 1 || al.iter().any(|a| a.len() != 1) {
                for q in p - INDEL_SUPPORT_WINDOW..=p + INDEL_SUPPORT_WINDOW { indel_at.insert(q); }
            }
        }
        let by_sample: HashMap<String, usize> = self.cells.iter().enumerate().map(|(i, c)| (c.sample.clone(), i)).collect();
        for c in self.cells.iter_mut() { c.read_events.clear(); }
        let max_ref = w.refs.values().map(|x| x.len() as i64).max().unwrap_or(1);
        let margin = INDEL_PADDING + WINDOW_PADDING + max_ref + 1;
        let ev_mapq: u8 = if self.o.mmq >= 60 { 60 } else { 1 };
        let mmq = self.o.mmq;
        let (contig, s, e) = (w.contig.clone(), w.start, w.end);
        // each reads file on its own thread, into its own tables; merged after (sums and set unions, so the
        // same as one file after another)
        let paths: Vec<String> = self.cells.iter().map(|x| x.reads.clone()).collect();
        let reference = self.o.reference.clone();
        let _ = &reads;
        let got = par_map(paths.len(), self.o.threads, &|fi: usize| -> R<HashMap<usize, Acc>> {
            let mut rd = Reads::open(&paths[fi], &reference)?;
            let mut acc: HashMap<usize, Acc> = HashMap::new();
            let clen = rd.contig_len.clone();
            rd.each(&contig, (s - margin).max(1), e + margin, |r, sm| {
                let Some(&ci) = sm.and_then(|x| by_sample.get(x)) else { return };
                let c = acc.entry(ci).or_default();
                let fl = r.flag();
                if fl & (bam::FLAG_UNMAPPED | bam::FLAG_SECONDARY | bam::FLAG_QCFAIL | bam::FLAG_DUP) == 0 && r.tid() >= 0 && r.start() != 0
                    && r.mapq() >= ev_mapq {
                    let mut rf = r.start();
                    for (op, n) in r.cigar() {
                        let n = n as i64;
                        match op {
                            bam::M | bam::EQ | bam::X | bam::N => rf += n,
                            bam::D => { c.read_events.insert((rf - WINDOW_PADDING, rf + n - 1 + WINDOW_PADDING)); rf += n; }
                            bam::I => { c.read_events.insert((rf - WINDOW_PADDING, rf - 1 + WINDOW_PADDING)); }
                            _ => {}
                        }
                    }
                }
                if align_end(r) < s || r.start() > e { return; }
                if !(r.mapq() as i32 >= mmq && bam::hc_standard_filters(r, &clen)) { return; }
                let q = r.qual();
                let (mut rf, mut rd) = (r.start(), 0usize);
                for (op, n) in r.cigar() {
                    let n = n as usize;
                    match op {
                        bam::M | bam::EQ | bam::X => {
                            for i in 0..n {
                                let p = rf + i as i64;
                                if snv_at.contains(&p) && q[rd + i] >= MIN_PILEUP_BQ {
                                    let k = (r.base(rd + i) as char).to_ascii_uppercase().to_string();
                                    *c.pile.entry(p).or_default().entry(k).or_insert(0) += 1;
                                }
                            }
                            rf += n as i64;
                            rd += n;
                        }
                        bam::I => {
                            if rd > 0 && indel_at.contains(&(rf - 1)) && q[rd - 1] >= MIN_PILEUP_BQ {
                                *c.pile.entry(rf - 1).or_default().entry(format!("+{}", n)).or_insert(0) += 1;
                            }
                            rd += n;
                        }
                        bam::D => {
                            if rd > 0 && indel_at.contains(&(rf - 1)) && q[rd - 1] >= MIN_PILEUP_BQ {
                                *c.pile.entry(rf - 1).or_default().entry(format!("-{}", n)).or_insert(0) += 1;
                            }
                            rf += n as i64;
                        }
                        bam::N => rf += n as i64,
                        bam::S => rd += n,
                        _ => {}
                    }
                }
            })?;
            Ok(acc)
        });
        for acc in got {
            for (ci, a) in acc? {
                let c = &mut self.cells[ci];
                c.read_events.extend(a.read_events);
                for (p, m) in a.pile {
                    let t = c.pile.entry(p).or_default();
                    for (k, v) in m { *t.entry(k).or_insert(0) += v; }
                }
            }
        }
        Ok(())
    }

    fn load_windows(&mut self) {
        for c in self.cells.iter_mut() {
            c.windows.clear();
            c.windows.extend(c.read_events.iter().copied());
            for (p, k) in &c.cands {
                if k.alts.iter().any(|a| a.len() != k.rref.len()) {
                    c.windows.push((p - WINDOW_PADDING, p + k.rref.len() as i64 + WINDOW_PADDING));
                }
            }
        }
    }

    /// Stage 3: the allele filters, then each cell's lacking positions, the indel intervals and their screens.
    fn filter(&mut self, wi: usize) {
        let positions: Vec<i64> = self.works[wi].union.keys().copied().collect();
        for p in positions {
            let lr = self.works[wi].refs[&p].clone();
            let alleles: Vec<String> = self.works[wi].union[&p].iter().cloned().collect();
            let mut keep = BTreeSet::new();
            for a in alleles {
                let st = if self.o.locus_metrics.is_some() { let x = self.stat(p, &lr, &a); self.works[wi].stats.push(x); Some(self.works[wi].stats.len() - 1) } else { None };
                if self.o.min_cell_alt_reads > 0 {
                    let (mut bulk_holds, mut most) = (false, 0);
                    for c in &self.cells {
                        if self.always(&c.sample) { bulk_holds |= c.holds(p, &lr, &a); }
                        else { most = most.max(if c.holds(p, &lr, &a) { c.ad_for(p, &lr, &a) } else { c.support(p, &lr, &a) }); }
                    }
                    if !bulk_holds && most < self.o.min_cell_alt_reads {
                        self.locus_dropped += 1;
                        self.works[wi].dropped.entry(p).or_default().insert(a);
                        if let Some(i) = st { self.works[wi].stats[i].status = Some("dropped_cell_alt_reads"); }
                        continue;
                    }
                }
                // the finder-PL filter (--min-qual-bound is off in collate's presets)
                let mut pl0: i64 = 0;
                let mut other_support = false;
                for c in &self.cells {
                    if c.holds(p, &lr, &a) { pl0 += c.cands[&p].pl0 as i64; } else if c.support(p, &lr, &a) > 0 { other_support = true; }
                }
                if (pl0 as f64) < MIN_FINDER_PL && !other_support {
                    if let Some(i) = st { self.works[wi].stats[i].status = Some("dropped_finder_filter"); }
                    continue;
                }
                keep.insert(a);
            }
            if keep.is_empty() { self.works[wi].union.remove(&p); } else { self.works[wi].union.insert(p, keep); }
        }
        self.lack_and_intervals(wi);
    }

    /// --locus-metrics: the activity counts of union allele a at p, before any filter.
    fn stat(&self, p: i64, lr: &str, a: &str) -> Stat {
        let mut s = Stat { pos: p, rref: lr.to_string(), alt: a.to_string(), status: None, gvcf_cells: 0, max_gvcf_ad: 0,
                           alt_cells: 0, max_alt: 0, sum_alt: 0, bulk: None };
        for (ci, c) in self.cells.iter().enumerate() {
            let sup = c.support(p, lr, a);
            let h = c.holds(p, lr, a);
            if self.always(&c.sample) {
                if s.bulk.is_none() {
                    let dp: i32 = c.pile.get(&p).map_or(0, |m| m.iter().filter(|(k, _)| !k.starts_with('+') && !k.starts_with('-')).map(|(_, v)| *v).sum());
                    s.bulk = Some((ci, h, sup, dp));
                }
                continue;
            }
            if h { s.gvcf_cells += 1; s.max_gvcf_ad = s.max_gvcf_ad.max(c.ad_for(p, lr, a)); }
            if sup > 0 { s.alt_cells += 1; s.max_alt = s.max_alt.max(sup); s.sum_alt += sup; }
        }
        s
    }

    fn lack_and_intervals(&mut self, wi: usize) {
        let w = &self.works[wi];
        let always: Vec<bool> = self.cells.iter().map(|c| self.always(&c.sample)).collect();
        let panel: Vec<bool> = self.cells.iter().map(|c| self.panel(&c.sample)).collect();
        for (ci, c) in self.cells.iter_mut().enumerate() {
            for (p, al) in &w.union {
                let lr = &w.refs[p];
                if al.iter().any(|a| !c.holds(*p, lr, a) && (always[ci] || c.support(*p, lr, a) > 0)) { c.lack.insert(*p); }
            }
        }
        let mut spans: Vec<(i64, i64)> = Vec::new();
        for (p, al) in &w.union {
            let lr = &w.refs[p];
            if al.iter().any(|a| a.len() != lr.len()) { spans.push((p - INDEL_PADDING, p + lr.len() as i64 + INDEL_PADDING)); }
        }
        // mergeSpans: a stable sort by start, then joined where they overlap
        spans.sort_by_key(|x| x.0);
        let mut iv: Vec<(i64, i64)> = Vec::new();
        let (mut a, mut b) = (-1i64, -1i64);
        for (s0, s1) in spans {
            if a >= 0 && s0 <= b { b = b.max(s1); } else {
                if a >= 0 { iv.push((a, b)); }
                a = s0.max(1);
                b = s1;
            }
        }
        if a >= 0 { iv.push((a, b)); }
        let mut screens = Vec::new();
        for &(x0, x1) in &iv {
            let mut keep: BTreeSet<String> = BTreeSet::new();
            for c in &self.cells {
                if c.windows.iter().any(|y| y.0 <= x1 && y.1 >= x0) { keep.insert(c.sample.clone()); }
            }
            for (p, al) in w.union.range(x0..=x1) {
                let lr = &w.refs[p];
                for (ci, c) in self.cells.iter().enumerate() {
                    if !keep.contains(&c.sample) && !panel[ci] && al.iter().any(|a| c.held_ad(*p, lr, a) >= CARRIER_MIN_ALT) {
                        keep.insert(c.sample.clone());
                        self.carriers_added += 1;
                    }
                }
            }
            screens.push(keep);
        }
        let w = &mut self.works[wi];
        w.indel_intervals = iv;
        w.screen = screens;
    }

    /// Stages 1-3 over every work interval.
    pub fn stages123(&mut self) -> R<()> {
        let mut reads: Vec<Reads> = self.cells.iter().map(|c| Reads::open(&c.reads, &self.o.reference)).collect::<R<_>>()?;
        let mut t = [0f64; 3];
        for wi in 0..self.works.len() {
            let t0 = std::time::Instant::now();
            self.candidates(wi)?;
            let t1 = std::time::Instant::now();
            self.pileup(wi, &mut reads)?;
            let t2 = std::time::Instant::now();
            self.load_windows();
            self.filter(wi);
            t[0] += (t1 - t0).as_secs_f64(); t[1] += (t2 - t1).as_secs_f64(); t[2] += t2.elapsed().as_secs_f64();
        }
        eprintln!("scantk-hc-rs combine: stages 1-3: candidates {:.1} s, pileup {:.1} s, filter {:.1} s", t[0], t[1], t[2]);
        Ok(())
    }

    /// SCANTK_COMBINE_DUMP's tables, as ScantkCombine.dump writes them.
    pub fn dump(&self, stage: &str) -> R<()> {
        let Ok(dir) = std::env::var("SCANTK_COMBINE_DUMP") else { return Ok(()) };
        std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {}", dir, e))?;
        let d = format!("{}/{}", dir, stage);
        let (mut u, mut iv, mut sh) = (String::from("contig\tpos\tref\talt\tstatus\n"), String::from("contig\tstart\tend\tassemblers\n"),
            String::from("contig\tid\tstart\tend\tpad_start\tpad_end\tloci\tparticipants\tfinders\tscored\tfallback\n"));
        for w in &self.works {
            let ps: BTreeSet<i64> = w.union.keys().chain(w.dropped.keys()).copied().collect();
            for p in ps {
                let empty = BTreeSet::new();
                let dr = w.dropped.get(&p).unwrap_or(&empty);
                let all: BTreeSet<&String> = w.union.get(&p).unwrap_or(&empty).iter().chain(dr.iter()).collect();
                for a in all {
                    u.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", w.contig, p, w.refs.get(&p).map_or(".", |x| x.as_str()), a,
                                        if dr.contains(a) { "dropped" } else { "kept" }));
                }
            }
            for (i, x) in w.indel_intervals.iter().enumerate() {
                let s = w.screen.get(i).map_or(".".to_string(), |k| k.iter().cloned().collect::<Vec<_>>().join(","));
                iv.push_str(&format!("{}\t{}\t{}\t{}\n", w.contig, x.0, x.1, s));
            }
        }
        let _ = &mut sh;
        let mut cl = String::from("sample\tkind\tpos\tvalue\n");
        for c in &self.cells {
            for (p, k) in &c.cands {
                cl.push_str(&format!("{}\tcand\t{}\t{}:{}:{}:{}\n", c.sample, p, k.rref, k.alts.join(","), k.pl0,
                                     k.ads.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")));
            }
            let mut ps: Vec<&i64> = c.pile.keys().collect();
            ps.sort();
            for p in ps {
                let m: BTreeMap<&String, &i32> = c.pile[p].iter().collect();
                cl.push_str(&format!("{}\tpile\t{}\t{}\n", c.sample, p, m.iter().map(|(k, v)| format!("{}={}", k, v)).collect::<Vec<_>>().join(",")));
            }
            for p in &c.lack { cl.push_str(&format!("{}\tlack\t{}\t.\n", c.sample, p)); }
            let mut ws = c.windows.clone();
            ws.sort();
            for x in ws { cl.push_str(&format!("{}\twindow\t{}\t{}\n", c.sample, x.0, x.1)); }
        }
        for (name, text) in [("union", &u), ("intervals", &iv), ("shared", &sh), ("cells", &cl)] {
            let f = format!("{}.{}.tsv", d, name);
            std::fs::write(&f, text).map_err(|e| format!("{}: {}", f, e))?;
        }
        Ok(())
    }
}

/// `scantk-hc-rs combine ARGS` (development: the arguments collate gives Java combine).
pub fn combine_mode(a: &[String]) -> ! {
    let die = |m: String| -> ! { eprintln!("scantk-hc-rs combine: {}", m); std::process::exit(1) };
    let o = parse(a).unwrap_or_else(|e| die(e));
    let mut c = Combine::new(o).unwrap_or_else(|e| die(e));
    unsafe { sk_set_ftz() };   // PairHMM under flush-to-zero, as GKL's init sets it for GATK (and scantk hc does)
    crate::geno::set_lik_threads(c.o.threads);
    c.stages123().unwrap_or_else(|e| die(e));
    c.dump("stage3").unwrap_or_else(|e| die(e));
    if let Ok(dir) = std::env::var("SCANTK_COMBINE_FROM") {
        // step 3b: the shared rescoring's pooled assemblies, checked against Java's recorded haplotypes
        let t0 = std::time::Instant::now();
        let e = crate::combine4::Engine::new(&c).unwrap_or_else(|e| die(e));
        if std::env::var("SCANTK_COMBINE_STAGE5").ok().as_deref() == Some("regions") {
            // step 4b: the indel stage's regions and screens against Java's
            let (n, d) = crate::combine5::check_regions(&c, &e, &format!("{}/stage5.indelregions.tsv", dir)).unwrap_or_else(|e| die(e));
            eprintln!("scantk-hc-rs combine: stage 5 regions: {} regions, {} differences from Java; {:.1} s", n, d, t0.elapsed().as_secs_f64());
            std::process::exit(if d == 0 { 0 } else { 1 });
        }
        if std::env::var("SCANTK_COMBINE_STAGE5").ok().as_deref() == Some("calls") {
            // step 4d: the indel stage's calls against Java's
            let (n, same, d) = crate::combine5::check_indel_calls(&c, &e, &dir).unwrap_or_else(|e| die(e));
            eprintln!("scantk-hc-rs combine: stage 5 calls: {} kept; {} identical, {} differ; {:.1} s", n, same, d, t0.elapsed().as_secs_f64());
            std::process::exit(if d == 0 { 0 } else { 1 });
        }
        if std::env::var("SCANTK_COMBINE_STAGE5").ok().as_deref() == Some("haps") {
            // step 4c: the indel stage's screened assemblies against Java's
            let (a, same, d) = crate::combine5::check_indel_haps(&c, &e, &dir).unwrap_or_else(|e| die(e));
            eprintln!("scantk-hc-rs combine: stage 5 assemblies: {} assembled; regions {} identical, {} differ; {:.1} s", a, same, d, t0.elapsed().as_secs_f64());
            std::process::exit(if d == 0 { 0 } else { 1 });
        }
        let (shared, st) = crate::combine4::assemble_all(&c, &e).unwrap_or_else(|e| die(e));
        let pc: Vec<u64> = crate::asm::PRUNE_COUNTS.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
        eprintln!("scantk-hc-rs combine: stage 4 assembly: {} regions, {} shared, {} recorded, {} haplotypes; merge ties {}, \
                   downsampled away {}; branch prune: graphs {}, chains {}, pruned {}; {:.1} s",
                  st.regions, st.shared, st.recorded, st.haps, st.ties, st.discarded, pc[0], pc[1], pc[2], t0.elapsed().as_secs_f64());
        match crate::combine4::check_haps(&c, &shared, &format!("{}/stage5.haps.tsv", dir)) {
            Ok(m) => eprintln!("scantk-hc-rs combine: stage 4 vs Java: {}", m),
            Err(e) => eprintln!("scantk-hc-rs combine: stage 4 check: {}", e),
        }
        // step 3c: each lacking cell scored against the recorded haplotypes
        let t1 = std::time::Instant::now();
        let (over, sst) = crate::combine4::score_all(&c, &shared).unwrap_or_else(|e| die(e));
        eprintln!("scantk-hc-rs combine: stage 4 scoring: {} scorings, {} overrides; {:.1} s", sst.scorings, sst.overrides, t1.elapsed().as_secs_f64());
        match crate::combine4::check_overrides(&c, &over, &dir) {
            Ok(m) => eprintln!("scantk-hc-rs combine: stage 4 vs Java: {}", m),
            Err(e) => eprintln!("scantk-hc-rs combine: stage 4 check: {}", e),
        }
        // step 4: the indel stage (GATK's generator as stage 4 starts: its initial seed; no draws before)
        let t2 = std::time::Instant::now();
        let mut rng = crate::ggvcf::JRandom::new(47382911);
        let indel: Vec<String> = crate::combine5::indel_calls(&c, &e, &mut rng).unwrap_or_else(|e| die(e)).into_iter().flatten().collect();
        let java_indel: Vec<String> = std::fs::read_to_string(format!("{}/stage5.indelcalls.vcf", dir)).unwrap_or_default()
            .lines().filter(|l| !l.starts_with('#')).map(String::from).collect();
        let same = indel.iter().zip(&java_indel).filter(|(a, b)| a == b).count();
        eprintln!("scantk-hc-rs combine: stage 5: {} indel calls; vs Java: {} identical of {}; {:.1} s", indel.len(), same, java_indel.len(), t2.elapsed().as_secs_f64());
        // stage 6 on Java's stage 1-3 bookkeeping, with Rust's stage 4 overrides and stage 5 calls
        // (SCANTK_COMBINE_JAVA_OVERRIDES=1 / SCANTK_COMBINE_JAVA_INDELS=1: Java's)
        let java_over = std::env::var("SCANTK_COMBINE_JAVA_OVERRIDES").ok().as_deref() == Some("1");
        let java_ind = std::env::var("SCANTK_COMBINE_JAVA_INDELS").ok().as_deref() == Some("1");
        let (text, n) = crate::combine6::stage6_from(&c, &dir, if java_over { None } else { Some(&over) },
                                                     if java_ind { None } else { Some(&indel) }).unwrap_or_else(|e| die(e));
        std::fs::write(&c.o.output, text).unwrap_or_else(|e| die(format!("{}: {}", c.o.output, e)));
        eprintln!("scantk-hc-rs combine: stage 6 from {}: {} positions genotyped, {} skipped (alleles all dropped), low-pass allele mismatches {}",
                  dir, n.genotyped, n.dropped_skipped, n.low_mismatch);
        std::process::exit(0)
    }
    // stages 4-6 from Rust's own state
    let t0 = std::time::Instant::now();
    let e = crate::combine4::Engine::new(&c).unwrap_or_else(|e| die(e));
    let (shared, st) = crate::combine4::assemble_all(&c, &e).unwrap_or_else(|e| die(e));
    let (over, sst) = crate::combine4::score_all(&c, &shared).unwrap_or_else(|e| die(e));
    crate::combine6::write_metrics(&c, &shared, &sst.per, &over).unwrap_or_else(|e| die(e));
    drop(shared);
    eprintln!("scantk-hc-rs combine: stage 4: {} regions, {} shared; {} scorings, {} overrides; {:.1} s",
              st.regions, st.shared, sst.scorings, sst.overrides, t0.elapsed().as_secs_f64());
    let t2 = std::time::Instant::now();
    let mut rng = crate::ggvcf::JRandom::new(47382911);
    let indel: Vec<String> = crate::combine5::indel_calls(&c, &e, &mut rng).unwrap_or_else(|e| die(e)).into_iter().flatten().collect();
    drop(e);
    eprintln!("scantk-hc-rs combine: stage 5: {} indel calls; {:.1} s", indel.len(), t2.elapsed().as_secs_f64());
    let t3 = std::time::Instant::now();
    let (text, n) = crate::combine6::stage6(&c, &over, &indel).unwrap_or_else(|e| die(e));
    std::fs::write(&c.o.output, text).unwrap_or_else(|e| die(format!("{}: {}", c.o.output, e)));
    eprintln!("scantk-hc-rs combine: stage 6: {} positions genotyped, {} skipped (alleles all dropped), low-pass allele mismatches {}; {:.1} s",
              n.genotyped, n.dropped_skipped, n.low_mismatch, t3.elapsed().as_secs_f64());
    std::process::exit(0)
}
