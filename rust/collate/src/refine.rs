//! `scantk refine`: step 3 for one cell, every chromosome, without reads; results go into the
//! cell's CREV (refine/ members). For each chromosome of the collate run (its CHROM.json from
//! collate gather) it builds the site table and CIGAR tables in memory (the same columns as scantk
//! hc-sites and count-cigars) and runs hc-score's computation on them in this process
//! (hc_score_run(), c/rough/hc_score_core.c): AB model fit, AB estimates, mutation-model p-values,
//! excess CIGAR scores and SCAN2's static filters. Then the genome-wide step, r-scan2's own
//! functions in R (libexec/scantk-refine-genome.R): FDR priors and FDR, calls, burdens.
//!
//! Threads: -@ N threads in all. Several chromosomes run at once, largest first, each with a
//! share of the N threads (one chromosome uses ~8 threads well: the AB fit's last stage runs 5
//! starts in parallel); once nothing is left to start, freed threads go to the chromosomes still
//! running. Results do not depend on N. Progress goes to stderr: a redrawn display on a terminal,
//! else a line per finished chromosome and a status line every minute.
//!
//! The CREV is locked (CREV.lock) for the whole run and gets every refine/ member in one commit,
//! replacing an earlier refine's; on any failure it is cut back to its old end. Intermediate files
//! sit next to it (CREV.refine.tmp.*) and are removed at the end.
//!
//! Rows, as hc-sites: every phased germline site (training sites and other phased sites), and every
//! catalog allele with at least one alt read in the cell (MNVs left out, as hc-sites does).
//! Columns, from the collate files:
//!   dbsnp, phased.gt          gathered/sites.tsv.gz
//!   scref, scalt              the cell's block (ref, alt; MAPQ 60); a row whose counts are NA is left out
//!   sc.gt                     "NA" (the matrix holds counts, not genotypes; hc-score passes it through)
//!   sc.allele / bulk.allele   1 when the counts are the sample's GVCF's own or joint reassembly's, 2 otherwise (pileup)
//!   bulk.gt                   0/1 or 1/1 where the bulk genotypes the allele (gathered bulk_gt), else
//!                             0/0 when the bulk is covered, ./. when not
//!   bref, balt, balt.lowmq    the bulks' blocks summed (ref, alt, alt1)
//!   bulk.indel.near           largest bulk alt count of any catalog indel within --indel-window bases
//!   training.site             phased 0|1 or 1|0 (haploid chromosomes not handled yet)
//! CIGAR tables: the cell's and the bulks' cig_* columns at the rows' positions.

use std::ffi::{c_char, c_int, c_void, CStr, CString};
use std::sync::atomic::{AtomicBool, AtomicI32, AtomicU32, AtomicU8, Ordering::Relaxed};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crate::block::{Block, NA};
use crate::ffi::{bgzf_read_all, member_url, zip_read, BgzfWriter, ZipWriter, R};
use crate::json::{parse, J};
use crate::view;

const USAGE: &str = "Usage: scantk refine --collate DIR --crev CELL.crev --genome hs37d5|hg38 [-@ N] [--amp PTA|MDA --ref FASTA] [options]\n\
\n\
Step 3 for one cell, without reads; the results go into the cell's CREV (refine/ members; see them\n\
with scantk crev inspect). For every chromosome of the collate run (DIR/CHROM.json, from scantk\n\
collate gather): the site table from the collate files, then hc-score's AB fit, mutation models,\n\
CIGAR scores and static filters. Then the genome-wide step (r-scan2's functions, in R): FDR priors\n\
and FDR, calls, burdens. The cell is the CREV's sample. Progress goes to stderr.\n\
\n\
  -@ INT                 threads in all (default 1); several chromosomes run at once\n\
  --genome hs37d5|hg38   for the burden's genome size\n\
  --amp PTA|MDA          amplification (default PTA); MDA needs --ref FASTA (indel artifact test)\n\
  --mutsigs-bcftools BCFTOOLS   bcftools with the +mutsigs plugin (default $MUTSIGS_BCFTOOLS_DIR/bcftools,\n\
                         else bcftools on PATH)\n\
  --target-fdr FLOAT     (default 0.01)\n\
  --panel PANEL.tab.gz   cross-sample panel (make_panel.R's table) for csf.test\n\
  --indel-window INT     bulk.indel.near window (default 10)\n\
  --snv-min-sc-alt, --snv-min-sc-dp, --snv-min-bulk-dp, --snv-max-bulk-alt,\n\
  --indel-min-sc-alt, --indel-min-sc-dp, --indel-min-bulk-dp, --indel-max-bulk-alt\n\
                         SCAN2's defaults 2, 6, 11, 0 and 2, 10, 11, 0\n\
  --cigar-q FLOAT        CIGAR score quantile cutoff (default 0.05)\n\
  --seed INT, --search thorough|fast   AB fit random starts and search size, as r-scan2\n\
  --keep-dbsnp           do not exclude dbSNP sites from candidate\n\
Environment: SCANTK_RSCRIPT, an Rscript whose library has scan2 (default Rscript on PATH).\n\
Testing:\n\
  --chrom CHROM          only this chromosome (repeatable)\n\
  --keep-tables DIR      also write the site and CIGAR tables hc-score reads, per chromosome\n\
  --hex                  numbers as exact C hex floats (identity checks)";

#[repr(C)]
struct HcScoreOpts {
    chrom: *const c_char,
    amp: *const c_char,
    nthreads: c_int, seed: c_int, nrandom: c_int, nbest: c_int, nruns: c_int, keepdb: c_int, hex: c_int,
    min_alt: [f64; 2], min_dp: [f64; 2], min_bdp: [f64; 2], max_balt: [f64; 2], cigq: f64,
    live_threads: *const c_int,
    progress: Option<extern "C" fn(*mut c_void, c_int, f64)>,
    progress_ctx: *mut c_void,
}

extern "C" {
    fn hc_score_opts_init(o: *mut HcScoreOpts, chrom: *const c_char, amp: *const c_char);
    fn hc_score_run(o: *const HcScoreOpts, sites: *const c_char, sites_len: usize, cell_cigars: *const c_char, cell_cigars_len: usize,
                    bulk_cigars: *const *const c_char, bulk_cigars_len: *const usize, nbulk: c_int, out_path: *const c_char,
                    fit_tsv: *mut *mut c_char, summary: *mut *mut c_char, stage_cpu: *mut f64, err: *mut c_char, errlen: usize) -> c_int;
    fn isatty(fd: c_int) -> c_int;
    fn getrusage(who: c_int, usage: *mut c_void) -> c_int;
    fn free(p: *mut c_void);
}

/// Options hc-score takes, as refine options.
#[derive(Clone)]
struct ScoreOpts {
    amp: String, seed: i32, search_fast: bool, keepdb: bool, hex: bool, cigq: f64,
    min_alt: [f64; 2], min_dp: [f64; 2], min_bdp: [f64; 2], max_balt: [f64; 2],
}

fn col<'a>(b: &'a Block, name: &str) -> R<&'a Vec<u32>> {
    b.columns.iter().find(|(n, _)| n == name).map(|(_, v)| v).ok_or_else(|| format!("block {} has no column {}", b.sample, name))
}
fn s(x: u32) -> String { if x == NA { "NA".into() } else { x.to_string() } }

/// One chromosome's tables, in memory.
struct Tables { sites: String, cell_cigars: String, bulk_cigars: String, annot: String, depth: String, nrows: usize, ntrain: usize }

/// The site and CIGAR tables of one chromosome for `cell`, from the collate gather file `json`.
fn build_tables(json: &str, doc: &crate::json::J, chrom: &str, cell: &str, window: u32) -> R<Tables> {
    let samples: Vec<(String, String)> = doc.get("samples").and_then(|x| x.arr()).unwrap_or(&[]).iter()
        .map(|s| (s.get("name").and_then(|x| x.str()).unwrap_or("").to_string(), s.get("role").and_then(|x| x.str()).unwrap_or("").to_string())).collect();
    if !samples.iter().any(|(n, r)| *n == cell && r == "cell") { return Err(format!("{}: no cell named {}", json, cell)); }
    let bulks: Vec<&String> = samples.iter().filter(|x| x.1 == "bulk").map(|x| &x.0).collect();
    let mut tab = String::from("#chr\tpos\tdbsnp\trefnt\taltnt\tmuttype\tsc.gt\tscref\tscalt\tsc.allele\tbulk.gt\tbref\tbalt\tbalt.lowmq\tbulk.allele\tbulk.indel.near\tphased.gt\ttraining.site\n");
    let mut cc = String::from("#chr\tpos\tM.cigars\tID.cigars\tHS.cigars\tother.cigars\tdp.cigars\n");
    let mut bc = cc.clone();
    let (mut nrows, mut ntrain) = (0usize, 0usize);
    let mut annot = String::from("#chr\tpos\trefnt\taltnt\ttalt\tunique.cells\n");
    let mut depth: std::collections::BTreeMap<(u32, u32), u64> = Default::default();
    for reg in doc.get("regions").and_then(|x| x.arr()).unwrap_or(&[]) {
        let path = reg.get("file").and_then(|x| x.str()).ok_or_else(|| format!("{}: region without a file", json))?;
        let r = view::open(path)?;
        if reg.get("site_keys_sha256").and_then(|x| x.str()) != Some(r.sha.as_str()) {
            return Err(format!("{}: its site block is not the one {} was gathered from", path, json));
        }
        let g = String::from_utf8(bgzf_read_all(&member_url(path, "gathered/sites.tsv.gz"))?).map_err(|_| format!("{}: gathered table is not UTF-8", path))?;
        let hv = |k: &str| g.lines().take_while(|l| l.starts_with("##")).find_map(|l| l.strip_prefix(k)).map(String::from);
        if hv("##n_sites=").as_deref() != Some(&r.n.to_string()) || hv("##site_keys_sha256=").as_deref() != Some(&r.sha) {
            return Err(format!("{}: gathered/sites.tsv.gz was written for another site block", path));
        }
        let grows: Vec<Vec<&str>> = g.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
        {
            let d = String::from_utf8(bgzf_read_all(&member_url(path, &format!("depth/{}.tsv.gz", cell)))?)
                .map_err(|_| format!("{}: depth table is not UTF-8", path))?;
            for l in d.lines().filter(|l| !l.starts_with('#')) {
                let v: Vec<u64> = l.split('\t').map(|x| x.parse().unwrap_or(0)).collect();
                if v.len() == 3 { *depth.entry((v[0] as u32, v[1] as u32)).or_insert(0) += v[2]; }
            }
        }
        let c = r.block(cell)?;
        let bl: Vec<Block> = bulks.iter().map(|b| r.block(b)).collect::<R<_>>()?;
        let get = |b: &Block, k: &str| col(b, k).cloned();
        let (cref, calt, csrc) = (get(&c, "ref")?, get(&c, "alt")?, get(&c, "src")?);
        let ccig: Vec<Vec<u32>> = ["cig_m", "cig_id", "cig_hs", "cig_other", "cig_dp"].iter().map(|k| get(&c, k)).collect::<R<_>>()?;
        let n = r.n as usize;
        let sum = |k: &str| -> R<Vec<u32>> {
            let mut v = vec![NA; n];
            for b in &bl { for (x, y) in v.iter_mut().zip(col(b, k)?) { if *y != NA { *x = if *x == NA { *y } else { *x + *y }; } } }
            Ok(v)
        };
        let (bref, balt, balt1, bsrc) = (sum("ref")?, sum("alt")?, sum("alt1")?, bl.first().map(|b| get(b, "src")).transpose()?.unwrap_or(vec![0; n]));
        // the bulk's genotype from joint reassembly (src 4; one bulk), where the region job has it
        let bgt4: Option<Vec<u32>> = if bl.len() == 1 { col(&bl[0], "gt").ok().cloned() } else { None };
        let bcig: Vec<Vec<u32>> = ["cig_m", "cig_id", "cig_hs", "cig_other", "cig_dp"].iter().map(|k| sum(k)).collect::<R<_>>()?;
        let site: Vec<Vec<&str>> = r.sites.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
        // catalog indels with their bulk alt counts, for bulk.indel.near
        let indels: Vec<(u32, u32)> = site.iter().enumerate().filter(|(_, f)| f[4] == "indel")
            .map(|(j, f)| (f[1].parse().unwrap_or(0), if balt[j] == NA { 0 } else { balt[j] })).collect();
        for j in 0..n {
            let f = &site[j];
            let (mt, gr) = (f[4], &grows[j]);
            if mt == "mnv" { continue; }
            let phased = gr[4] != "NA";
            if !phased && (calt[j] == NA || calt[j] == 0) { continue; }
            if cref[j] == NA || calt[j] == NA { continue; }
            let pos: u32 = f[1].parse().unwrap_or(0);
            let near = if mt == "indel" {
                indels.iter().filter(|(p, _)| p.abs_diff(pos) <= window).map(|x| x.1).max().unwrap_or(0)
            } else { 0 };
            let joint = if bsrc[j] == 4 { bgt4.as_ref().map(|v| v[j]).unwrap_or(NA) } else { NA };
            let bgt = match joint {
                // as SCAN2: the joint call's genotype
                1 => "0/0", 2 => "0/1", 3 => "1/1",
                _ => match gr[3] { "het" => "0/1", "homalt" => "1/1", _ => if bref[j] == NA { "./." } else { "0/0" } },
            };
            let training = gr[4] == "0|1" || gr[4] == "1|0";
            if training { ntrain += 1; }
            let allele = |src: u32| if src == 1 || src == 4 { 1 } else { 2 };
            tab.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\tNA\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                f[0], pos, gr[0], f[2], f[3], mt, cref[j], calt[j], allele(csrc[j]), bgt,
                if bref[j] == NA { 0 } else { bref[j] }, if balt[j] == NA { 0 } else { balt[j] }, s(balt1[j]),
                allele(bsrc[j]), near, gr[4], if training { "TRUE" } else { "FALSE" }));
            let cg = |v: &Vec<Vec<u32>>| v.iter().map(|x| s(x[j])).collect::<Vec<_>>().join("\t");
            cc.push_str(&format!("{}\t{}\t{}\n", f[0], pos, cg(&ccig)));
            bc.push_str(&format!("{}\t{}\t{}\n", f[0], pos, cg(&bcig)));
            // r-scan2's talt and unique.cells count the bulk too
            let b = if balt[j] == NA { 0 } else { balt[j] } as u64;
            let (ca, at): (u64, u64) = (f[7].parse().unwrap_or(0), f[8].parse().unwrap_or(0));
            annot.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\n", f[0], pos, f[2], f[3], at + b, ca + (b > 0) as u64));
            nrows += 1;
        }
    }
    let mut dt = format!("##chrom={}\n##clamp=500\n#cell_dp\tbulk_dp\tpositions\n", chrom);
    for ((c, b), n) in &depth { dt.push_str(&format!("{}\t{}\t{}\n", c, b, n)); }
    Ok(Tables { sites: tab, cell_cigars: cc, bulk_cigars: bc, annot, depth: dt, nrows, ntrain })
}

// ---- progress ----

const ST_PENDING: u8 = 0;
const ST_TABLES: u8 = 1;
const ST_SCORING: u8 = 2;
const ST_DONE: u8 = 3;
const ST_FAILED: u8 = 4;
const STAGE_NAMES: [&str; 6] = ["loading", "AB fit", "AB estimates", "mutation models", "CIGAR scores, output", "done"];
// share of a chromosome's work in each part (chr1: tables ~0.5%, AB fit ~26%, mutation models ~72%)
const W_TABLES: f64 = 0.005;
const W_STAGE: [f64; 5] = [0.002, 0.26, 0.002, 0.72, 0.011];

/// One chromosome's state, shared with its worker and the C progress callback.
struct Slot {
    chrom: String, json: String, weight: f64,
    state: AtomicU8, stage: AtomicI32, frac: AtomicU32 /* x 1e6 */,
    threads: AtomicI32,   // its share of -@; grows when others finish (read by hc_score_run between slices)
    start: Mutex<Option<Instant>>,
    result: Mutex<Option<(String, String)>>,   // (fit table, summary line) when done
}

impl Slot {
    /// Fraction of this chromosome's work done.
    fn done_frac(&self) -> f64 {
        match self.state.load(Relaxed) {
            ST_PENDING => 0.0,
            ST_TABLES => 0.0,
            ST_DONE => 1.0,
            ST_FAILED => 0.0,
            _ => {
                let st = self.stage.load(Relaxed).clamp(0, 5) as usize;
                let f = self.frac.load(Relaxed) as f64 / 1e6;
                let tot = W_TABLES + W_STAGE.iter().sum::<f64>();
                (W_TABLES + W_STAGE[..st.min(5)].iter().sum::<f64>() + if st < 5 { W_STAGE[st] * f } else { 0.0 }) / tot
            }
        }
    }
}

extern "C" fn on_progress(ctx: *mut c_void, stage: c_int, frac: f64) {
    let slot = unsafe { &*(ctx as *const Slot) };
    slot.stage.store(stage, Relaxed);
    slot.frac.store((frac.clamp(0.0, 1.0) * 1e6) as u32, Relaxed);
}

fn hms(d: Duration) -> String {
    let s = d.as_secs();
    if s >= 3600 { format!("{}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60) } else { format!("{}:{:02}", s / 60, s % 60) }
}
fn bar(f: f64, w: usize) -> String {
    let k = ((f.clamp(0.0, 1.0)) * w as f64).round() as usize;
    format!("[{}{}]", "#".repeat(k), ".".repeat(w - k))
}
/// CPU seconds of this process and its finished children (the R step): getrusage(), user + system.
fn cpu_s() -> f64 {
    // struct rusage starts with two struct timevals (ru_utime, ru_stime), 16 bytes each on 64-bit
    // Linux and macOS; tv_usec is below 10^6, so its low 32 bits are the value on either
    let one = |who: c_int| -> f64 {
        let mut r = [0i64; 32];
        if unsafe { getrusage(who, r.as_mut_ptr() as *mut c_void) } != 0 { return 0.0; }
        let us = |x: i64| (x & 0xffff_ffff) as f64 / 1e6;
        r[0] as f64 + us(r[1]) + r[2] as f64 + us(r[3])
    };
    one(0) + one(-1)   // RUSAGE_SELF, RUSAGE_CHILDREN
}

/// The overall line: fraction done (by work), chromosomes done, elapsed, estimate of time left.
fn overall(slots: &[Arc<Slot>], t0: Instant, nthreads: usize) -> (f64, String) {
    let tot: f64 = slots.iter().map(|s| s.weight).sum();
    let f = if tot > 0.0 { slots.iter().map(|s| s.weight * s.done_frac()).sum::<f64>() / tot } else { 0.0 };
    let done = slots.iter().filter(|s| s.state.load(Relaxed) == ST_DONE).count();
    let el = t0.elapsed();
    let eta = if f > 0.02 { hms(Duration::from_secs_f64(el.as_secs_f64() * (1.0 - f) / f)) } else { "?".into() };
    (f, format!("refine {} {:3.0}%  {}/{} chromosomes  elapsed {}  left ~{}  {} threads  CPU {:.0} s",
        bar(f, 30), f * 100.0, done, slots.len(), hms(el), eta, nthreads, cpu_s()))
}

/// Draws progress until `stop`: on a terminal a redrawn block (overall line, one line per running
/// chromosome) under the finished-chromosome messages; otherwise the messages and a status line
/// every minute.
fn display(slots: Vec<Arc<Slot>>, msgs: Arc<Mutex<Vec<String>>>, stop: Arc<AtomicBool>, genome: Arc<Mutex<Option<Instant>>>, t0: Instant, nthreads: usize) {
    let tty = unsafe { isatty(2) } == 1;
    let mut drawn = 0usize;
    let mut last_status = Instant::now();
    loop {
        let fin = stop.load(Relaxed);
        let pending: Vec<String> = std::mem::take(&mut *msgs.lock().unwrap());
        let mut out = String::new();
        if tty {
            if drawn > 0 { out.push_str(&format!("\x1b[{}F\x1b[J", drawn)); }
            for m in &pending { out.push_str(m); out.push('\n'); }
            drawn = 0;
            if !fin {
                out.push_str(&overall(&slots, t0, nthreads).1);
                out.push('\n'); drawn += 1;
                if let Some(g) = *genome.lock().unwrap() {
                    out.push_str(&format!("  genome-wide step (FDR, calls, burdens; R, 1 thread)  {}\n", hms(g.elapsed())));
                    drawn += 1;
                }
                for s in slots.iter().filter(|s| matches!(s.state.load(Relaxed), ST_TABLES | ST_SCORING)) {
                    let el = s.start.lock().unwrap().map(|t| hms(t.elapsed())).unwrap_or_default();
                    let (what, f) = if s.state.load(Relaxed) == ST_TABLES { ("site tables".to_string(), 0.0) } else {
                        let st = s.stage.load(Relaxed).clamp(0, 5) as usize;
                        (STAGE_NAMES[st].to_string(), if st == 3 { s.frac.load(Relaxed) as f64 / 1e6 } else { s.done_frac() })
                    };
                    out.push_str(&format!("  chr {:<6} {:>2} threads  {:<21} {} {:3.0}%  {}\n", s.chrom, s.threads.load(Relaxed), what, bar(f, 20), f * 100.0, el));
                    drawn += 1;
                }
            }
        } else {
            for m in &pending { out.push_str(m); out.push('\n'); }
            if !fin && last_status.elapsed() >= Duration::from_secs(60) {
                out.push_str(&overall(&slots, t0, nthreads).1);
                if let Some(g) = *genome.lock().unwrap() { out.push_str(&format!("; genome-wide step (R) running for {}", hms(g.elapsed()))); }
                out.push('\n');
                last_status = Instant::now();
            }
        }
        if !out.is_empty() { eprint!("{}", out); }
        if fin { break; }
        std::thread::sleep(Duration::from_millis(if tty { 500 } else { 1000 }));
    }
}

// ---- scoring one chromosome ----

/// Scores one chromosome: writes {tmp}CHROM.score.tsv.gz (+ .tbi), .annot.tsv.gz and .depth.tsv.gz,
/// and returns (fit table, summary line).
fn score_chrom(slot: &Slot, cell: &str, window: u32, so: &ScoreOpts, nthreads: usize, tmp: &str, keep: &Option<String>) -> R<(String, String)> {
    let json = &slot.json;
    let doc = parse(&std::fs::read_to_string(json).map_err(|e| format!("{}: {}", json, e))?).map_err(|e| format!("{}: {}", json, e))?;
    let t = build_tables(json, &doc, &slot.chrom, cell, window)?;
    let chrom = &slot.chrom;
    if let Some(k) = keep {
        std::fs::create_dir_all(k).map_err(|e| format!("{}: {}", k, e))?;
        for (name, text) in [("sites.tsv", &t.sites), ("cell.cigars.tsv", &t.cell_cigars), ("bulk.cigars.tsv", &t.bulk_cigars)] {
            let p = format!("{}/{}.{}", k, chrom, name);
            std::fs::write(&p, text).map_err(|e| format!("{}: {}", p, e))?;
        }
    }
    for (name, text) in [("annot.tsv.gz", &t.annot), ("depth.tsv.gz", &t.depth)] {
        let mut w = BgzfWriter::create(&format!("{}{}.{}", tmp, chrom, name))?;
        w.write(text.as_bytes())?;
        w.finish()?;
    }
    slot.state.store(ST_SCORING, Relaxed);
    let (cchrom, camp) = (CString::new(chrom.as_str()).map_err(|e| e.to_string())?, CString::new(so.amp.as_str()).map_err(|e| e.to_string())?);
    let mut o: HcScoreOpts = unsafe { std::mem::zeroed() };
    unsafe { hc_score_opts_init(&mut o, cchrom.as_ptr(), camp.as_ptr()) };
    o.nthreads = nthreads as c_int; o.seed = so.seed; o.keepdb = so.keepdb as c_int; o.hex = so.hex as c_int; o.cigq = so.cigq;
    if so.search_fast { o.nrandom = 64; o.nbest = 3; o.nruns = 3; }
    o.min_alt = so.min_alt; o.min_dp = so.min_dp; o.min_bdp = so.min_bdp; o.max_balt = so.max_balt;
    o.live_threads = &slot.threads as *const AtomicI32 as *const c_int;   // AtomicI32 has i32's layout
    o.progress = Some(on_progress);
    o.progress_ctx = slot as *const Slot as *mut c_void;
    let out = CString::new(format!("{}{}.score.tsv.gz", tmp, chrom)).map_err(|e| e.to_string())?;
    let bp = [t.bulk_cigars.as_ptr() as *const c_char];
    let bl = [t.bulk_cigars.len()];
    let (mut fit, mut summary): (*mut c_char, *mut c_char) = (std::ptr::null_mut(), std::ptr::null_mut());
    let mut err = vec![0 as c_char; 1024];
    let rc = unsafe {
        hc_score_run(&o, t.sites.as_ptr() as *const c_char, t.sites.len(), t.cell_cigars.as_ptr() as *const c_char, t.cell_cigars.len(),
                     bp.as_ptr(), bl.as_ptr(), 1, out.as_ptr(), &mut fit, &mut summary, std::ptr::null_mut(), err.as_mut_ptr(), err.len())
    };
    if rc != 0 {
        return Err(format!("chromosome {}: {}", chrom, unsafe { CStr::from_ptr(err.as_ptr()) }.to_string_lossy()));
    }
    let (fit_s, sum_s) = unsafe { (CStr::from_ptr(fit).to_string_lossy().into_owned(), CStr::from_ptr(summary).to_string_lossy().into_owned()) };
    unsafe { free(fit as *mut c_void); free(summary as *mut c_void); }
    Ok((fit_s, format!("{} ({} site-table rows, {} training sites)", sum_s, t.nrows, t.ntrain)))
}

/// The chromosomes of a collate run: DIR/*.json gather files, largest (most sites) first.
fn collate_chroms(dir: &str, only: &[String]) -> R<Vec<(String, String, f64)>> {
    let mut v = vec![];
    for e in std::fs::read_dir(dir).map_err(|e| format!("{}: {}", dir, e))? {
        let p = e.map_err(|e| e.to_string())?.path();
        if p.extension().and_then(|x| x.to_str()) != Some("json") { continue; }
        let ps = p.to_string_lossy().into_owned();
        let doc = parse(&std::fs::read_to_string(&p).map_err(|e| format!("{}: {}", ps, e))?).map_err(|e| format!("{}: {}", ps, e))?;
        if doc.get("format").and_then(|x| x.str()) != Some("scantk-collate-chromosome") { continue; }
        let chrom = doc.get("chrom").and_then(|x| x.str()).unwrap_or("").to_string();
        if !only.is_empty() && !only.contains(&chrom) { continue; }
        let n: f64 = doc.get("regions").and_then(|x| x.arr()).unwrap_or(&[]).iter()
            .map(|r| r.get("n_sites").and_then(|x| x.u64()).unwrap_or(0) as f64).sum();
        v.push((chrom, ps, n));
    }
    for c in only { if !v.iter().any(|x| &x.0 == c) { return Err(format!("{}: no gather file for chromosome {}", dir, c)); } }
    if v.is_empty() { return Err(format!("{}: no collate gather files (CHROM.json)", dir)); }
    v.sort_by(|a, b| b.2.partial_cmp(&a.2).unwrap().then(a.0.cmp(&b.0)));
    Ok(v)
}

/// Karyotype order: numbered chromosomes by number, then the rest by name ("chr" prefix ignored).
fn chrom_key(c: &str) -> (u8, u64, String) {
    let b = c.strip_prefix("chr").unwrap_or(c);
    match b.parse::<u64>() { Ok(n) => (0, n, String::new()), Err(_) => (1, 0, b.to_string()) }
}

/// The cell's name, from the CREV's meta/sample.json.
fn crev_sample(crev: &str) -> R<String> {
    let m = zip_read(crev, "meta/sample.json").map_err(|_| format!("{}: no meta/sample.json (not a CREV written by scantk pack?)", crev))?;
    let doc = parse(&String::from_utf8_lossy(&m)).map_err(|e| format!("{}: meta/sample.json: {}", crev, e))?;
    doc.get("sample").and_then(|x| x.str()).map(String::from).ok_or_else(|| format!("{}: meta/sample.json has no sample", crev))
}

fn unix_time() -> u64 { std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0) }

pub fn run(args: &[String]) -> R<()> {
    let (mut collate, mut crev, mut threads, mut window, mut keep) = (String::new(), String::new(), 1usize, 10u32, None::<String>);
    let mut only: Vec<String> = vec![];
    let mut so = ScoreOpts { amp: "PTA".into(), seed: 1, search_fast: false, keepdb: false, hex: false, cigq: 0.05,
        min_alt: [2.0, 2.0], min_dp: [6.0, 10.0], min_bdp: [11.0, 11.0], max_balt: [0.0, 0.0] };
    let (mut genome, mut target_fdr, mut panel, mut fasta, mut mutsigs) = (String::new(), "0.01".to_string(), None::<String>, None::<String>, None::<String>);
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        let mut val = || -> R<String> { i += 1; args.get(i).cloned().ok_or_else(|| format!("{} needs a value", a)) };
        let num = |v: String| -> R<f64> { v.parse::<f64>().map_err(|_| format!("{}: not a number: {}", a, v)) };
        match a {
            "--collate" => collate = val()?,
            "--crev" => crev = val()?,
            "-@" | "--threads" => threads = val()?.parse().map_err(|_| "-@: not a number")?,
            "--amp" => so.amp = val()?,
            "--genome" => genome = val()?,
            "--target-fdr" => { let v = val()?; num(v.clone())?; target_fdr = v; }
            "--panel" => panel = Some(val()?),
            "--ref" => fasta = Some(val()?),
            "--mutsigs-bcftools" => mutsigs = Some(val()?),
            "--indel-window" => window = val()?.parse().map_err(|_| "--indel-window: not a number")?,
            "--chrom" => only.push(val()?),
            "--keep-tables" => keep = Some(val()?),
            "--seed" => so.seed = val()?.parse().map_err(|_| "--seed: not a number")?,
            "--search" => so.search_fast = match val()?.as_str() { "fast" => true, "thorough" => false, _ => return Err("--search: thorough or fast".into()) },
            "--keep-dbsnp" => so.keepdb = true,
            "--hex" => so.hex = true,
            "--cigar-q" => so.cigq = num(val()?)?,
            "--snv-min-sc-alt" => so.min_alt[0] = num(val()?)?,
            "--snv-min-sc-dp" => so.min_dp[0] = num(val()?)?,
            "--snv-min-bulk-dp" => so.min_bdp[0] = num(val()?)?,
            "--snv-max-bulk-alt" => so.max_balt[0] = num(val()?)?,
            "--indel-min-sc-alt" => so.min_alt[1] = num(val()?)?,
            "--indel-min-sc-dp" => so.min_dp[1] = num(val()?)?,
            "--indel-min-bulk-dp" => so.min_bdp[1] = num(val()?)?,
            "--indel-max-bulk-alt" => so.max_balt[1] = num(val()?)?,
            "-h" | "--help" => { println!("{}", USAGE); return Ok(()); }
            x => return Err(format!("unknown argument {}\n{}", x, USAGE)),
        }
        i += 1;
    }
    if collate.is_empty() || crev.is_empty() || genome.is_empty() { return Err(format!("--collate, --crev and --genome are required\n{}", USAGE)); }
    if so.amp != "PTA" && so.amp != "MDA" { return Err("--amp: PTA or MDA".into()); }
    if so.amp == "MDA" && fasta.is_none() { return Err("--amp MDA needs --ref FASTA (the MDA indel artifact test's mutation signature channels)".into()); }
    let threads = threads.max(1);
    let cell = crev_sample(&crev)?;
    let chroms = collate_chroms(&collate, &only)?;
    let exe = std::fs::canonicalize(std::env::current_exe().map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let root = exe.parent().and_then(|p| p.parent()).ok_or("cannot find scantk's directory")?.to_path_buf();
    let rscript_path = root.join("libexec/scantk-refine-genome.R");

    // the CREV stays locked from here on: one writer; any failure cuts it back to its old end
    let mut z = ZipWriter::append(&crev)?;
    let tmp = format!("{}.refine.tmp.", crev);
    let temps: Arc<Mutex<Vec<String>>> = Arc::new(Mutex::new(vec![]));
    let t0 = Instant::now();
    let res = (|| -> R<()> {
        let slots: Vec<Arc<Slot>> = chroms.into_iter().map(|(c, j, w)| Arc::new(Slot {
            chrom: c, json: j, weight: w.max(1.0), state: AtomicU8::new(ST_PENDING), stage: AtomicI32::new(0),
            frac: AtomicU32::new(0), threads: AtomicI32::new(0), start: Mutex::new(None), result: Mutex::new(None) })).collect();
        {
            let mut t = temps.lock().unwrap();
            for s in &slots { for x in ["score.tsv.gz", "score.tsv.gz.tbi", "annot.tsv.gz", "depth.tsv.gz"] { t.push(format!("{}{}.{}", tmp, s.chrom, x)); } }
            for x in ["calls.tsv", "burden.tsv", "summary.tsv", "table.tsv.gz", "objects.rds"] { t.push(format!("{}genome.{}", tmp, x)); }
        }
        // workers: ~4 threads per chromosome; a chromosome starting later takes a fair share of the free threads
        let nworkers = slots.len().min((threads / 4).max(1));
        struct Sched { next: usize, free: usize, idle: usize, failed: bool }
        let sched = Arc::new(Mutex::new(Sched { next: 0, free: threads, idle: nworkers, failed: false }));
        let msgs: Arc<Mutex<Vec<String>>> = Arc::new(Mutex::new(vec![]));
        let errors: Arc<Mutex<Vec<String>>> = Arc::new(Mutex::new(vec![]));
        let stop = Arc::new(AtomicBool::new(false));
        let genome_start: Arc<Mutex<Option<Instant>>> = Arc::new(Mutex::new(None));
        msgs.lock().unwrap().push(format!("scantk refine {}: {} chromosomes, {} threads ({} chromosomes at a time)", cell, slots.len(), threads, nworkers));
        let disp = { let (sl, m, st, g) = (slots.clone(), msgs.clone(), stop.clone(), genome_start.clone()); std::thread::spawn(move || display(sl, m, st, g, t0, threads)) };
        let mut hs = vec![];
        for _ in 0..nworkers {
            let (slots, sched, msgs, errors, cell, so, tmp, keep) =
                (slots.clone(), sched.clone(), msgs.clone(), errors.clone(), cell.clone(), so.clone(), tmp.clone(), keep.clone());
            hs.push(std::thread::spawn(move || loop {
                let (k, nt) = {
                    let mut s = sched.lock().unwrap();
                    if s.failed || s.next >= slots.len() { s.idle -= 1; break; }
                    let rem = slots.len() - s.next;
                    let nt = (s.free / rem.min(s.idle).max(1)).max(1);
                    let k = s.next;
                    s.next += 1; s.free = s.free.saturating_sub(nt); s.idle -= 1;
                    (k, nt)
                };
                let slot = &slots[k];
                slot.threads.store(nt as i32, Relaxed);
                *slot.start.lock().unwrap() = Some(Instant::now());
                slot.state.store(ST_TABLES, Relaxed);
                let r = score_chrom(slot, &cell, window, &so, nt, &tmp, &keep);
                let el = slot.start.lock().unwrap().map(|t| hms(t.elapsed())).unwrap_or_default();
                match r {
                    Ok((fit, sum)) => {
                        msgs.lock().unwrap().push(format!("  done {} ({} threads at the start, {} at the end; {}): {}", slot.chrom, nt, slot.threads.load(Relaxed), el, sum));
                        *slot.result.lock().unwrap() = Some((fit, sum));
                        slot.state.store(ST_DONE, Relaxed);
                    }
                    Err(e) => { slot.state.store(ST_FAILED, Relaxed); errors.lock().unwrap().push(e.clone()); msgs.lock().unwrap().push(format!("  FAILED {}: {}", slot.chrom, e)); sched.lock().unwrap().failed = true; }
                }
                let mut s = sched.lock().unwrap();
                s.free += slot.threads.load(Relaxed).max(0) as usize; s.idle += 1;
                if s.next >= slots.len() && !s.failed {
                    // nothing left to start: the free threads go to the chromosomes still running
                    let running: Vec<&Arc<Slot>> = slots.iter().filter(|x| matches!(x.state.load(Relaxed), ST_TABLES | ST_SCORING)).collect();
                    if !running.is_empty() {
                        let (each, mut extra) = (s.free / running.len(), s.free % running.len());
                        for r in running {
                            let add = each + if extra > 0 { extra -= 1; 1 } else { 0 };
                            r.threads.fetch_add(add as i32, Relaxed);
                        }
                        s.free = 0;
                    }
                }
            }));
        }
        for h in hs { let _ = h.join(); }
        let errs = errors.lock().unwrap().clone();
        let mut genome_out = String::new();
        let gres = if !errs.is_empty() { Err(errs.join("; ")) } else {
            // the genome-wide step: r-scan2's FDR, calls and burdens on all chromosomes (R)
            *genome_start.lock().unwrap() = Some(Instant::now());
            let mut order: Vec<&Arc<Slot>> = slots.iter().collect();
            order.sort_by(|a, b| chrom_key(&a.chrom).cmp(&chrom_key(&b.chrom)));
            let mut cmd = std::process::Command::new(std::env::var("SCANTK_RSCRIPT").unwrap_or_else(|_| "Rscript".into()));
            cmd.arg(&rscript_path).args(["--cell", &cell, "--genome", &genome, "--out", &format!("{}genome", tmp), "--target-fdr", &target_fdr, "--amp", &so.amp]);
            for (t, mt) in ["snv", "indel"].iter().enumerate() {
                cmd.args([format!("--{}-min-sc-alt", mt), so.min_alt[t].to_string(), format!("--{}-min-sc-dp", mt), so.min_dp[t].to_string(),
                          format!("--{}-min-bulk-dp", mt), so.min_bdp[t].to_string(), format!("--{}-max-bulk-alt", mt), so.max_balt[t].to_string()]);
            }
            if let Some(p) = &panel { cmd.args(["--panel", p]); }
            if let Some(f) = &fasta { cmd.args(["--ref", f]); }
            if let Some(b) = &mutsigs { cmd.args(["--mutsigs-bcftools", b]); }
            for s in &order { cmd.arg(format!("{c}:{t}{c}.score.tsv.gz:{t}{c}.annot.tsv.gz:{t}{c}.depth.tsv.gz", c = s.chrom, t = tmp)); }
            match cmd.output() {
                Err(e) => Err(format!("cannot run Rscript ({}); set SCANTK_RSCRIPT to an Rscript whose library has scan2", e)),
                Ok(o) => {
                    genome_out = format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr)).trim_end().to_string();
                    let el = genome_start.lock().unwrap().map(|t| hms(t.elapsed())).unwrap_or_default();
                    if o.status.success() {
                        msgs.lock().unwrap().push(format!("  done genome-wide step ({}): {}", el, genome_out.replace('\n', "\n    ")));
                        Ok(())
                    } else { Err(format!("genome-wide step (R) failed:\n{}", genome_out)) }
                }
            }
        };
        *genome_start.lock().unwrap() = None;
        stop.store(true, Relaxed);
        let _ = disp.join();
        gres?;

        // the CREV's refine/ members: replaced as a whole
        let dropped = z.remove_prefix("refine/")?;
        let mut chrom_docs = vec![];
        let mut order: Vec<&Arc<Slot>> = slots.iter().collect();
        order.sort_by(|a, b| chrom_key(&a.chrom).cmp(&chrom_key(&b.chrom)));
        for s in &order {
            let c = &s.chrom;
            for x in ["score.tsv.gz", "score.tsv.gz.tbi", "annot.tsv.gz", "depth.tsv.gz"] { z.add_file(&format!("refine/{}.{}", c, x), &format!("{}{}.{}", tmp, c, x))?; }
            let (fit, sum) = s.result.lock().unwrap().clone().unwrap_or_default();
            z.add_bytes(&format!("refine/{}.fit.tsv", c), fit.as_bytes())?;
            chrom_docs.push(J::obj(vec![("chrom", J::s(c)), ("summary", J::s(&sum))]));
        }
        for (m, x) in [("calls.tsv", "calls.tsv"), ("burden.tsv", "burden.tsv"), ("summary.tsv", "summary.tsv"), ("genome.tsv.gz", "table.tsv.gz"), ("genome.rds", "objects.rds")] {
            z.add_file(&format!("refine/{}", m), &format!("{}genome.{}", tmp, x))?;
        }
        let collate_abs = std::fs::canonicalize(&collate).map(|p| p.to_string_lossy().into_owned()).unwrap_or(collate.clone());
        let mut opts = vec![("amp", J::s(&so.amp)), ("genome", J::s(&genome)), ("target_fdr", J::s(&target_fdr)),
            ("indel_window", J::n(window as u64)), ("seed", J::n(so.seed.max(0) as u64)), ("search", J::s(if so.search_fast { "fast" } else { "thorough" })),
            ("cigar_q", J::Num(so.cigq)), ("keep_dbsnp", J::Bool(so.keepdb))];
        for (t, mt) in ["snv", "indel"].iter().enumerate() {
            opts.push((if t == 0 { "snv_min_sc_alt" } else { "indel_min_sc_alt" }, J::Num(so.min_alt[t])));
            opts.push((if t == 0 { "snv_min_sc_dp" } else { "indel_min_sc_dp" }, J::Num(so.min_dp[t])));
            opts.push((if t == 0 { "snv_min_bulk_dp" } else { "indel_min_bulk_dp" }, J::Num(so.min_bdp[t])));
            opts.push((if t == 0 { "snv_max_bulk_alt" } else { "indel_max_bulk_alt" }, J::Num(so.max_balt[t])));
            let _ = mt;
        }
        if let Some(p) = &panel { opts.push(("panel", J::s(p))); }
        if let Some(f) = &fasta { opts.push(("ref", J::s(f))); }
        let man = J::obj(vec![
            ("format", J::s("scantk-refine")), ("cell", J::s(&cell)), ("collate", J::s(&collate_abs)),
            ("finished_unix", J::n(unix_time())), ("wall_s", J::Num((t0.elapsed().as_secs_f64() * 10.0).round() / 10.0)),
            ("cpu_s", J::Num(cpu_s().round())), ("threads", J::n(threads as u64)), ("options", J::obj(opts)),
            ("chromosomes", J::Arr(chrom_docs)), ("genome_step", J::s(&genome_out)),
            ("members", J::s("CHROM.{score.tsv.gz,score.tsv.gz.tbi,fit.tsv,annot.tsv.gz,depth.tsv.gz}; calls.tsv, burden.tsv, summary.tsv; genome.tsv.gz (the genome-wide step's columns, keyed by chr, pos, refnt, altnt); genome.rds (FDR prior data, burden objects; R)")),
        ]);
        z.add_bytes("refine/manifest.json", man.write().as_bytes())?;
        if dropped > 0 { eprintln!("scantk refine {}: replacing the {} refine/ members of an earlier refine", cell, dropped); }
        Ok(())
    })();
    let fin = match res { Ok(()) => z.finish(), Err(e) => { drop(z); Err(e) } };
    for t in temps.lock().unwrap().iter() { let _ = std::fs::remove_file(t); }
    fin?;
    eprintln!("scantk refine {}: done in {} ({:.0} CPU s); results in {} (refine/; scantk crev inspect)", cell, hms(t0.elapsed()), cpu_s(), crev);
    Ok(())
}
