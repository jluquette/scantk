//! 4g (iii): `scantk-hc-rs hc`: the hc without a JVM, single-threaded, one interval. The settings and tables
//! GATK's objects hand to Rust come from a file recorded by a JVM run (SCANTK_CONSTS_DUMP, rec.rs) until Rust
//! computes them itself; the run must use the same settings (options) as the recording.
use std::ffi::CString;
use std::os::raw::{c_char, c_int, c_void};
use crate::rec::Recorded;
use crate::source::*;

extern "C" {
    fn sk_bgzf_open(path: *const c_char) -> *mut c_void;
    fn sk_bgzf_write(h: *mut c_void, p: *const u8, n: usize) -> c_int;
    fn sk_bgzf_close(h: *mut c_void) -> c_int;
    fn sk_set_ftz();
    fn sk_bgzf_compress(dst: *mut c_void, dlen: *mut usize, src: *const c_void, slen: usize) -> c_int;
    fn mallopt(param: c_int, value: c_int) -> c_int;
    fn bgzf_raw_write(fp: *mut c_void, data: *const c_void, length: usize) -> isize;
    fn bgzf_flush(fp: *mut c_void) -> c_int;
    fn sk_bgzf_tell(h: *mut c_void) -> u64;
    fn sk_tbx_idx_new(off0: u64) -> *mut c_void;
    fn sk_tbx_idx_push(idx: *mut c_void, tid: c_int, beg: i64, end: i64, off: u64) -> c_int;
    fn sk_tbx_idx_save(idx: *mut c_void, final_off: u64, names: *const c_char, l_nm: c_int, path: *const c_char) -> c_int;
    fn pk_unit_new(s: *mut c_void) -> *mut c_void;
    fn pk_unit_line(u: *mut c_void, line: *const u8, len: usize) -> c_int;
    fn pk_unit_done(u: *mut c_void) -> c_int;
    fn pk_commit(s: *mut c_void, u: *mut c_void) -> c_int;
    fn pk_unit_free(u: *mut c_void);
    fn pk_contig_close(s: *mut c_void, chrom: *const c_char, ireads: *const u8, len: usize) -> c_int;
}

/// scantk hcpileup: pack's scan of the GVCF lines (c/tools/pack_scan.c), run on each unit's final lines as
/// the workers write them, the units committed in output order by the writer; null for a plain hc
static PK: std::sync::atomic::AtomicPtr<c_void> = std::sync::atomic::AtomicPtr::new(std::ptr::null_mut());
pub fn set_pack_scan(s: *mut c_void) { PK.store(s, std::sync::atomic::Ordering::SeqCst); }

/// scantk hcpileup's single pass (pk_scan_single): the workers also give every read of their units to the
/// unit's pileup pass, and the writer closes each contig in the scan after its GVCF member (pk_contig_close:
/// depth, evidence and the I reads into the CREV) instead of writing --i-reads-output
static SINGLE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub fn set_single(on: bool) { SINGLE.store(on, std::sync::atomic::Ordering::SeqCst); }

/// scantk hcpileup --is-bulk: genotype the bulk as the GVCF is written (ggvcf::Stream): workers set aside the
/// lines genotyping looks at, the writer genotypes them in order and, when a contig's GVCF is closed, writes
/// PREFIX+CONTIG.genotyped.vcf.gz and .forced.vcf.gz (PREFIX crevout:bulk/: into the CREV). (prefix, command)
static GENO: std::sync::Mutex<Option<(String, String)>> = std::sync::Mutex::new(None);
static GENO_ON: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub fn set_bulk_geno(g: Option<(String, String)>) {
    GENO_ON.store(g.is_some(), std::sync::atomic::Ordering::SeqCst);
    *GENO.lock().unwrap() = g;
}

/// a unit's scan (pk_unit_t), moved from its worker to the writer
struct PkUnit(*mut c_void);
unsafe impl Send for PkUnit {}
impl Default for PkUnit { fn default() -> Self { PkUnit(std::ptr::null_mut()) } }
impl Drop for PkUnit { fn drop(&mut self) { if !self.0.is_null() { unsafe { pk_unit_free(self.0) } } } }
impl PkUnit {
    fn new() -> PkUnit {
        let s = PK.load(std::sync::atomic::Ordering::SeqCst);
        if s.is_null() { return PkUnit::default(); }
        let u = unsafe { pk_unit_new(s) };
        if u.is_null() { die("out of memory (the pack scan)"); }
        PkUnit(u)
    }
    /// in output order (the writer)
    fn commit(&mut self) -> Result<(), String> {
        if self.0.is_null() { return Ok(()); }
        let u = std::mem::replace(&mut self.0, std::ptr::null_mut());
        if unsafe { pk_commit(PK.load(std::sync::atomic::Ordering::SeqCst), u) } != 0 { return Err("the pack scan failed".into()); }
        Ok(())
    }
}

fn put_varint(v: &mut Vec<u8>, mut x: u64) {
    while x >= 0x80 { v.push((x as u8) | 0x80); x >>= 7; }
    v.push(x as u8);
}
fn get_varint(v: &[u8], at: &mut usize) -> u64 {
    let (mut x, mut sh) = (0u64, 0);
    loop { let b = v[*at]; *at += 1; x |= ((b & 0x7f) as u64) << sh; if b < 0x80 { return x; } sh += 7; }
}
fn zz(x: i64) -> u64 { ((x << 1) ^ (x >> 63)) as u64 }
fn unzz(x: u64) -> i64 { ((x >> 1) as i64) ^ -((x & 1) as i64) }

/// Tabix's interval for the line buf[ls..le]: tbx_parse1's VCF rule (htslib 1.25 tbx.c; not exported), as
/// tbx_index_build parses it: begin POS - 1; end the largest of begin + len(REF) and INFO END (when past
/// begin). SVLEN in INFO, and LEN in FORMAT with a <NON_REF> or <*> allele, also move the end in htslib;
/// the hc never writes them, so such a line is refused rather than guessed.
fn parse_line(buf: &mut [u8], ls: usize, le: usize) -> Result<(i64, i64), String> {
    let line = &buf[ls..le];
    let bad = || format!("cannot index the GVCF line {}", String::from_utf8_lossy(line));
    let mut f: [&[u8]; 9] = [&[]; 9];
    let mut nf = 0;
    for x in line.splitn(10, |&c| c == b'\t') { if nf == 9 { break; } f[nf] = x; nf += 1; }
    if nf < 2 { return Err(bad()); }
    let f = &f[..nf];
    let num = |x: &[u8]| -> Option<i64> {
        let n = x.iter().take_while(|c| c.is_ascii_digit()).count();
        if n == 0 || (x[0] == b'0' && x.len() > 1) { return None; }   // (strtoll base 0: no leading zeros here)
        std::str::from_utf8(&x[..n]).ok()?.parse().ok()
    };
    let mut beg = num(f[1]).ok_or_else(bad)? - 1;
    if beg < 0 { beg = 0; }
    let mut end = 1i64;
    let reflen = f.get(3).map_or(0, |r| r.len() as i64);
    if reflen > 0 { end = beg + reflen; }
    let getlen = f.get(4).is_some_and(|a| a.split(|&c| c == b',').any(|x| x == b"<NON_REF>" || x == b"<*>"));
    if let Some(info) = f.get(7) {
        let at = if info.starts_with(b"END=") { Some(4) } else { info.windows(5).position(|w| w == b";END=").map(|i| i + 5) };
        if let Some(i) = at {
            if info.get(i) != Some(&b'.') {
                let e = num(&info[i..]).ok_or_else(bad)?;
                if e > beg { end = e; }
            }
        }
        if info.starts_with(b"SVLEN=") || info.windows(7).any(|w| w == b";SVLEN=") { return Err(bad()); }
    }
    if getlen && f.get(8).is_some_and(|fm| fm.split(|&c| c == b':').any(|k| k == b"LEN")) { return Err(bad()); }
    end = end.max(beg + reflen);
    Ok((beg, end))
}

/// The output after the header, and its tabix index built while writing: GzOut pieces are written raw, and
/// every record is pushed with the virtual offset a reader has after reading it (tbx_index_build's pushes;
/// a line that ends a block starts the next one), so the .tbi matches a rebuilt one byte for byte. Lines
/// are pushed once the block holding their end has been written.
struct Ix {
    idx: *mut c_void, tid: i32, contig: String, names: Vec<u8>,
    addr: u64,                                  // where the next block goes
    blocks: std::collections::VecDeque<(u64, u64, u64)>,   // written blocks not yet passed: address, first byte, length
    uw: u64,                                    // uncompressed bytes written
    lines: Vec<u8>, at: usize, pending: usize,  // GzOut line varints not yet pushed
    beg: i64, u: u64,                           // the last pushed line's begin and end byte
    plain: Option<std::fs::File>,               // uncompressed output (a name without .gz, as GATK): no index
}

impl Ix {
    /// after the header (flushed: the first record starts a block at `addr`)
    fn new(addr: u64) -> Ix {
        let idx = unsafe { sk_tbx_idx_new(addr << 16) };
        if idx.is_null() { die("cannot start the tabix index"); }
        Ix { idx, tid: -1, contig: String::new(), names: Vec::new(), addr, blocks: Default::default(), uw: 0,
             lines: Vec::new(), at: 0, pending: 0, beg: 0, u: 0, plain: None }
    }
    /// uncompressed output (the header already written to `f`): text only, no index
    fn plain(f: std::fs::File) -> Ix {
        Ix { idx: std::ptr::null_mut(), tid: -1, contig: String::new(), names: Vec::new(), addr: 0, blocks: Default::default(), uw: 0,
             lines: Vec::new(), at: 0, pending: 0, beg: 0, u: 0, plain: Some(f) }
    }
    /// writes `g` at `addr` and pushes the lines it completes; `fresh`: g starts a new Gz (begins restart)
    fn feed(&mut self, w: *mut c_void, contig: &str, mut g: GzOut, fresh: bool, geno: &mut Option<crate::ggvcf::Stream>) -> Result<(), String> {
        if let Some(s) = geno.as_mut() { s.lines(&std::mem::take(&mut g.geno)).map_err(|e| format!("the bulk's genotyping: {}", e))?; }
        if let Some(f) = self.plain.as_mut() {
            use std::io::Write;
            return f.write_all(&g.bytes).map_err(|e| e.to_string());
        }
        if unsafe { bgzf_raw_write(w, g.bytes.as_ptr() as *const c_void, g.bytes.len()) } != g.bytes.len() as isize { return Err("write failed".into()); }
        for &(c, n) in &g.blocks {
            self.blocks.push_back((self.addr, self.uw, n as u64));
            self.addr += c as u64;
            self.uw += n as u64;
        }
        if fresh {
            if self.pending != 0 { return Err("tabix index: lines left from the previous piece".into()); }
            self.beg = 0;
        }
        self.lines.extend_from_slice(&g.lines);
        self.pending += g.nlines;
        while self.pending > 0 {
            let (at0, beg0) = (self.at, self.beg);
            let b = self.beg + unzz(get_varint(&self.lines, &mut self.at));
            let e = b + unzz(get_varint(&self.lines, &mut self.at));
            let ue = self.u + get_varint(&self.lines, &mut self.at);
            if ue > self.uw { self.at = at0; self.beg = beg0; break; }
            while let Some(&(_, s, n)) = self.blocks.front() { if ue >= s + n { self.blocks.pop_front(); } else { break; } }
            let voff = match self.blocks.front() { Some(&(a, s, _)) => (a << 16) | (ue - s), None => self.addr << 16 };
            self.beg = b;
            self.u = ue;
            self.pending -= 1;
            if self.tid < 0 || self.contig != contig {
                self.tid += 1;
                self.contig = contig.to_string();
                self.names.extend_from_slice(contig.as_bytes());
                self.names.push(0);
            }
            if unsafe { sk_tbx_idx_push(self.idx, self.tid, b, e, voff) } != 0 { return Err(format!("tabix index: cannot add {}:{}", contig, b + 1)); }
        }
        self.lines.drain(..self.at);
        self.at = 0;
        Ok(())
    }
    fn save(mut self, path: &str) {
        if let Some(f) = self.plain.take() {
            drop(f);
            return;
        }
        if self.pending != 0 { die("tabix index: lines left unwritten"); }
        let c = CString::new(path).unwrap();
        // the reader's offset at the end: the start of the EOF block, written at `addr`
        if unsafe { sk_tbx_idx_save(self.idx, self.addr << 16, self.names.as_ptr() as *const c_char, self.names.len() as c_int, c.as_ptr()) } != 0 {
            die(&format!("cannot write the index of {}", path));
        }
    }
}

const BGZF_BLOCK_SIZE: usize = 0xff00;
const BGZF_MAX_BLOCK_SIZE: usize = 0x10000;
/// finished units' bytes the threaded writer lets wait (beyond 4 x threads units ahead)
const WINDOW_BYTES: usize = 256 << 20;
/// a finished unit's memory while it waits for the writer
fn unit_bytes(o: &UnitOut, g: &GzOut) -> usize {
    g.bytes.capacity() + g.lines.capacity() + 8 * g.blocks.capacity() + o.ireads.bytes() + 24 * (o.head.len() + o.tail.len()) + 256
}

/// A worker's BGZF blocks (htslib's bgzf_compress at the writer's default level: sk_bgzf_compress), so the writer only copies
/// compressed bytes and no unit's text is held whole.
/// Also each line's tabix interval (parsed here, in the worker) and length, for the writer's index.
#[derive(Default)]
struct Gz { text: Vec<u8>, comp: usize, scanned: usize, last_beg: i64, out: GzOut, pk: PkUnit }

/// the current output is uncompressed (set per output, before its traversal)
static PLAIN: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// A unit's BGZF blocks: bytes, each block's (compressed, uncompressed) size, and per line the varints
/// zigzag(begin - previous begin), zigzag(end - begin), length with the newline.
#[derive(Default)]
struct GzOut { bytes: Vec<u8>, blocks: Vec<(u32, u32)>, lines: Vec<u8>, nlines: usize, pk: PkUnit,
              /// with GENO_ON: the lines the bulk's genotyping looks at (ggvcf::wanted), newline-terminated
              geno: Vec<u8> }

impl Gz {
    fn push(&mut self, t: &str) -> Result<(), String> {
        self.text.extend_from_slice(t.as_bytes());
        let n = self.text.len();
        while let Some(i) = self.text[self.scanned..n].iter().position(|&c| c == b'\n') {
            let le = self.scanned + i;
            if !self.pk.0.is_null() && unsafe { pk_unit_line(self.pk.0, self.text[self.scanned..].as_ptr(), le - self.scanned) } != 0 {
                return Err("the pack scan failed".into());
            }
            if GENO_ON.load(std::sync::atomic::Ordering::Relaxed) && crate::ggvcf::wanted(&self.text[self.scanned..le]) {
                self.out.geno.extend_from_slice(&self.text[self.scanned..=le]);
            }
            let (b, e) = parse_line(&mut self.text, self.scanned, le)?;
            put_varint(&mut self.out.lines, zz(b - self.last_beg));
            put_varint(&mut self.out.lines, zz(e - b));
            put_varint(&mut self.out.lines, (le + 1 - self.scanned) as u64);
            self.out.nlines += 1;
            self.last_beg = b;
            self.scanned = le + 1;
        }
        while self.text.len() - self.comp >= BGZF_BLOCK_SIZE {
            self.block(self.comp, BGZF_BLOCK_SIZE)?;
            self.comp += BGZF_BLOCK_SIZE;
        }
        let d = self.comp.min(self.scanned);
        self.text.drain(..d);
        self.comp -= d;
        self.scanned -= d;
        Ok(())
    }
    fn block(&mut self, at: usize, n: usize) -> Result<(), String> {
        if PLAIN.load(std::sync::atomic::Ordering::Relaxed) {
            self.out.bytes.extend_from_slice(&self.text[at..at + n]);
            self.out.blocks.push((n as u32, n as u32));
            return Ok(());
        }
        let o = self.out.bytes.len();
        self.out.bytes.resize(o + BGZF_MAX_BLOCK_SIZE, 0);
        let mut dlen = BGZF_MAX_BLOCK_SIZE;
        let r = unsafe { sk_bgzf_compress(self.out.bytes[o..].as_mut_ptr() as *mut c_void, &mut dlen, self.text[at..].as_ptr() as *const c_void, n) };
        if r != 0 { return Err("BGZF compression failed".into()); }
        self.out.bytes.truncate(o + dlen);
        self.out.blocks.push((dlen as u32, n as u32));
        Ok(())
    }
    fn finish(mut self) -> Result<GzOut, String> {
        if self.scanned != self.text.len() { return Err("a unit's text does not end with a newline".into()); }
        if self.text.len() > self.comp { let (a, n) = (self.comp, self.text.len() - self.comp); self.block(a, n)?; }
        if !self.pk.0.is_null() { unsafe { pk_unit_done(self.pk.0) }; }
        let mut o = std::mem::take(&mut self.out);
        o.pk = std::mem::take(&mut self.pk);
        Ok(o)
    }
}

fn die(m: &str) -> ! { eprintln!("scantk-hc-rs hc: {}", m); std::process::exit(1) }

const USAGE: &str = "scantk-hc-rs hc -R REF.fa -I READS [-L CHROM[:START-END]|FILE ...] -O OUT.g.vcf.gz --dont-use-soft-clipped-bases \
  --emit-ref-confidence BP_RESOLUTION [--min-base-quality-score N] [--minimum-mapping-quality N] [--call-mmq N] \
  [--count-pairs-once] [--low-mmq-scoring-min N] [--max-reads-per-alignment-start N] [--disable-sequence-dictionary-validation] [--mmq-output MMQ:OUT.g.vcf.gz ...] [--dbsnp VCF] [--alleles VCF ...] [-@ THREADS] [--unit-size N] \
  [--i-reads-output OUT.bam] [--unit-random-cuts SEED] [--per-contig-random-state true] [--settings RECORDED]";

/// The header as ScantkHC writes it (meta lines in htsjdk's order), for one sample.
fn header(refp: &str, sample: &str, low_mmq: i32, dbsnp: bool, cmd: &str) -> Result<String, String> {
    let mut h = String::from("##fileformat=VCFv4.2\n");
    h.push_str("##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">\n");
    h.push_str("##FILTER=<ID=LowQual,Description=\"Low quality\">\n");
    h.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">\n");
    if low_mmq >= 0 {
        h.push_str(&format!("##FORMAT=<ID=AD_MMQ{0},Number=R,Type=Integer,Description=\"Allelic depths as AD, also counting reads with mapping quality {0} and up, scored against the haplotypes but not used for assembly or genotypes\">\n", low_mmq));
    }
    h.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">\n");
    if low_mmq >= 0 {
        h.push_str(&format!("##FORMAT=<ID=DP_MMQ{0},Number=1,Type=Integer,Description=\"Depth as DP, also counting reads with mapping quality {0} and up, scored against the haplotypes but not used for assembly or genotypes\">\n", low_mmq));
    }
    for l in [
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles\">",
        "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">",
        "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">",
        "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">",
        "##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.\">",
        "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">",
    ] { h.push_str(l); h.push('\n'); }
    if dbsnp { h.push_str("##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP Membership\">\n"); }
    for l in [
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
        "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">",
        "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">",
        "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">",
        "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">",
        "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">",
        "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">",
        "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">",
        "##INFO=<ID=SCANTK_HC_NHAP,Number=1,Type=Integer,Description=\"Non-reference haplotypes this sample's own assembly gave the region, as scored by the pair-HMM (variant records only)\">",
    ] { h.push_str(l); h.push('\n'); }
    let fai = std::fs::read_to_string(format!("{}.fai", refp)).map_err(|e| format!("{}.fai: {}", refp, e))?;
    for l in fai.lines().filter(|l| !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 2 { return Err(format!("{}.fai: a malformed line", refp)); }
        h.push_str(&format!("##contig=<ID={},length={}>\n", f[0], f[1]));
    }
    h.push_str(&format!("##scantkCommandLine=<ID=ScantkHC,CommandLine=\"{}\">\n", cmd.replace('"', "'")));
    h.push_str("##source=ScantkHC\n");
    h.push_str(&format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n", sample));
    Ok(h)
}

/// A reader with every setting given (as ScantkHC gives them, in its order).
pub(crate) fn open_source(reads: &str, refp: &str, r: &Recorded, dbsnp: Option<&str>, alleles: Option<&str>, ireads: bool) -> Result<*mut Source, String> {
    let cs = |x: &str| CString::new(x).map_err(|e| e.to_string());
    let (cr, cf) = (cs(reads)?, cs(refp)?);
    let sp = rs_open(cr.as_ptr(), cf.as_ptr());
    if sp.is_null() { return Err(format!("cannot open {} with {}", reads, refp)); }
    let s = unsafe { &mut *sp };
    let (mn, mx, tg) = (r.ints("configure", 0)?, r.ints("configure", 1)?, r.ints("configure", 2)?);
    rs_configure(s, mn.len() as c_int, mn.as_ptr(), mx.as_ptr(), tg[0]);
    let (d, nj, b) = (r.doubles("consts", 0)?, r.ints("consts", 1)?, r.ints("consts", 2)?);
    rs_set_consts(s, d.as_ptr(), d.len() as c_int, nj[0], b.as_ptr());
    let (d, b, t) = (r.doubles("rc_consts", 0)?, r.ints("rc_consts", 1)?, r.part("rc_consts", 2)?.to_vec());
    if b.len() != 10 || t.len() != 65536 { return Err("settings: rc_consts malformed".into()); }
    rs_set_rc_consts(s, d.as_ptr(), d.len() as c_int, b.as_ptr(), t.as_ptr());
    let (b, th, k) = (r.ints("region_args", 0)?, r.doubles("region_args", 1)?, r.doubles("region_args", 2)?);
    rs_set_region_args(s, b.as_ptr(), th[0], k.as_ptr(), k.len() as c_int);
    if let Some(p) = dbsnp {
        let c = cs(p)?;
        if rs_set_dbsnp(s, c.as_ptr()) != 0 { return Err(format!("--dbsnp {}: cannot open", p)); }
    }
    let fl = r.ints("flow", 0)?;
    let ca = cs(alleles.unwrap_or(""))?;
    if rs_set_flow(s, fl.as_ptr(), fl.len() as c_int, ca.as_ptr()) != 0 { return Err(format!("flow settings: {:?}", s_error(s))); }
    let (ids, idx) = (r.part("samples", 0)?.to_vec(), r.ints("samples", 1)?);
    rs_set_samples(s, ids.as_ptr(), ids.len(), idx.as_ptr(), idx.len() as c_int);
    let (lk, lc) = (r.ints("lik", 0)?, r.part("lik", 1)?.to_vec());
    if crate::lik::rs_lik_init(lk.as_ptr(), lc.as_ptr(), lc.len() as c_int) < 0 { return Err("no usable PairHMM kernel".into()); }
    let (ai, al) = (r.ints("asm", 0)?, r.doubles("asm", 1)?);
    if crate::asm::rs_asm_init(ai.as_ptr(), ai.len() as i32, al.as_ptr(), al.len() as i32) != 0 { return Err("assembler settings malformed".into()); }
    if ireads { s.iread_hi = Some(Vec::new()); }
    Ok(sp)
}

pub fn hc_mode(a: &[String]) -> ! {
    hc_run(a, None);
    std::process::exit(0)
}

/// The hc: runs to the end, or exits the process on an error (die). scantk hcpileup runs pack's pass after it.
/// `cmd`: the command line the GVCF header records (None: this hc's own)
pub fn hc_run(a: &[String], cmd: Option<String>) {
    let t0 = std::time::Instant::now();
    // glibc malloc: keep freed heap tops (16 MB pad, trim above 256 MB) and a fixed 32 MB mmap threshold
    // (setting any of these turns off the dynamic one). With the defaults every arena's heap kept shrinking
    // and growing again: whole chr22 at 32 threads 28 s of system time (3.8 M page faults) -> 3.4 s, 547 ->
    // 516 CPU s, peak RSS 2.4 -> 3.2 GB. GLIBC_TUNABLES, when set, decides instead.
    if std::env::var_os("GLIBC_TUNABLES").is_none() {
        const M_TRIM_THRESHOLD: c_int = -1;
        const M_TOP_PAD: c_int = -2;
        const M_MMAP_THRESHOLD: c_int = -3;
        unsafe {
            mallopt(M_MMAP_THRESHOLD, 32 << 20);
            mallopt(M_TOP_PAD, 16 << 20);
            mallopt(M_TRIM_THRESHOLD, 256 << 20);
        }
    }
    crate::prof::start();
    unsafe { sk_set_ftz() };   // as GKL's PairHMM init sets it for GATK (per thread)
    let (mut settings, mut refp, mut reads, mut outp, mut dbsnp, mut alleles) = (None, None, None, None, None, None);
    let mut per_contig = false;
    let mut iout: Option<String> = None;
    let mut mmq_outs: Vec<String> = Vec::new();
    let mut ivals: Vec<String> = Vec::new();
    let (mut min_bq, mut base_mmq, mut call_mmq, mut pairs, mut no_soft, mut erc) = (10, 20, None, false, false, String::new());
    let (mut threads, mut unit_size) = (1usize, 0i64);
    let mut low_min = -1;
    let mut max_start = 50;
    let mut dict_check = true;
    let mut unit_seed: Option<i64> = None;
    let num = |v: &str, k: &str| -> i32 { v.parse().unwrap_or_else(|_| die(&format!("{}: not a number: {}", k, v))) };
    let mut i = 0;
    while i < a.len() {
        // flags, also as GATK writes them ("--dont-use-soft-clipped-bases true")
        let flag = |i: usize| -> (bool, usize) {
            match a.get(i + 1).map(|x| x.as_str()) { Some("true") => (true, 2), Some("false") => (false, 2), _ => (true, 1) }
        };
        match a[i].as_str() {
            "--count-pairs-once" => { let (v, n) = flag(i); pairs = v; i += n; continue; }
            "--dont-use-soft-clipped-bases" => { let (v, n) = flag(i); no_soft = v; i += n; continue; }
            // each contig starts from the state a run of it alone would have: the Rust hc keeps no random
            // state (non-random downsampling only), so only the default is possible
            // GATK's check that the reference and the reads name the same contigs with the same lengths
            "--disable-sequence-dictionary-validation" => { let (v, n) = flag(i); dict_check = !v; i += n; continue; }
            "--per-contig-random-state" => {
                let (v, n) = flag(i);
                if !v { die("the Rust hc supports only --per-contig-random-state true"); }
                i += n; continue;
            }
            _ => {}
        }
        let v = a.get(i + 1).cloned().unwrap_or_else(|| die(&format!("{} needs a value\n{}", a[i], USAGE)));
        match a[i].as_str() {
            "--min-base-quality-score" | "-mbq" => min_bq = num(&v, &a[i]),
            "-@" | "--threads" => threads = num(&v, &a[i]).max(1) as usize,
            "--unit-size" => unit_size = num(&v, &a[i]) as i64,
            "--unit-random-cuts" => unit_seed = Some(v.parse().unwrap_or_else(|_| die(&format!("--unit-random-cuts: not a number: {}", v)))),
            "--minimum-mapping-quality" => base_mmq = num(&v, &a[i]),
            "--call-mmq" => call_mmq = Some(num(&v, &a[i])),
            "--low-mmq-scoring-min" => low_min = num(&v, &a[i]),
            "--max-reads-per-alignment-start" => max_start = num(&v, &a[i]).max(0),
            "--emit-ref-confidence" | "-ERC" => erc = v,
            "--settings" => settings = Some(v),
            "-R" | "--reference" => refp = Some(v),
            "-I" | "--input" => reads = Some(v),
            "-L" | "--intervals" => ivals.push(v),
            "-O" | "--output" => outp = Some(v),
            "--dbsnp" | "-D" => dbsnp = Some(v),
            "--alleles" => alleles = Some(match alleles { Some(a) => format!("{}\n{}", a, v), None => v }),   // repeatable: the union
            "--i-reads-output" => iout = Some(v),
            "--mmq-output" => mmq_outs.push(v),
            // scantk hcpileup: one GVCF per contig, OUT.CHROM.g.vcf.gz (pack then links each as its member)
            "--per-contig-output" => per_contig = v == "true",
            x => die(&format!("unknown option {}\n{}", x, USAGE)),
        }
        i += 2;
    }
    let need = |x: Option<String>, n: &str| x.unwrap_or_else(|| die(&format!("{} is required\n{}", n, USAGE)));
    let (refp, reads, outp) = (need(refp, "-R"), need(reads, "-I"), need(outp, "-O"));
    // the setup the Rust hc implements (ScantkHC.rustRefConsts' checks)
    if !no_soft { die("the Rust hc needs --dont-use-soft-clipped-bases"); }
    if erc != "BP_RESOLUTION" { die("the Rust hc needs --emit-ref-confidence BP_RESOLUTION"); }
    if pairs && call_mmq.is_none() { die("--count-pairs-once needs --call-mmq"); }
    if let Some(c) = call_mmq { if c <= base_mmq { die(&format!("--call-mmq {} must be above --minimum-mapping-quality {}", c, base_mmq)); } }
    if unit_seed.is_some() && unit_size <= 0 { die("--unit-random-cuts needs --unit-size"); }
    let contigs = intervals(&ivals, &refp).unwrap_or_else(|e| die(&e));
    let positions: i64 = contigs.iter().flat_map(|c| c.1.iter()).map(|&(a, b)| b - a + 1).sum();
    let opts = crate::settings::Opts { min_bq, call_mmq: call_mmq.unwrap_or(base_mmq), low_mmq: if call_mmq.is_some() { base_mmq } else { -1 }, pairs,
        low_min: if low_min >= 0 { low_min } else { 20 }, max_start };
    let g = |x: Result<Vec<i32>, String>| x.unwrap_or_else(|e| die(&e));
    let cs = |x: &str| CString::new(x).unwrap();
    let hdr = {
        let (cr, cf) = (cs(&reads), cs(&refp));
        let sp = rs_open(cr.as_ptr(), cf.as_ptr());
        if sp.is_null() { die(&format!("cannot open {} with {}", reads, refp)); }
        let h = reads_header(unsafe { &*sp });
        rs_close(sp);
        h
    };
    if dict_check {
        let cram = reads.ends_with(".cram") || reads.ends_with("!/reads.cram");
        check_dict(&hdr, &refp, cram).unwrap_or_else(|e| die(&format!("{}\n(--disable-sequence-dictionary-validation true skips this check)", e)));
    }
    let rg_ids: Vec<String> = hdr.lines().filter(|l| l.starts_with("@RG\t"))
        .filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("ID:")).map(|x| x.to_string())).collect();
    // the settings GATK's objects gave Rust: computed (settings.rs), or replayed from a recorded file (tests)
    // --mmq-output MMQ:PATH: also call at MAPQ MMQ and up. ScantkHC does it in the same pass over the reads,
    // each output identical to a separate run at --minimum-mapping-quality MMQ; here each output is its own
    // traversal. I reads come from the first output only (as ScantkHC's first branch).
    let mut jobs: Vec<(crate::settings::Opts, String, Option<String>)> = vec![(opts, outp.clone(), iout.clone())];
    for spec in &mmq_outs {
        if call_mmq.is_some() { die("--call-mmq cannot be combined with --mmq-output"); }
        let (m, path) = spec.split_once(':').unwrap_or_else(|| die(&format!("--mmq-output must be MMQ:PATH, got '{}'", spec)));
        let m: i32 = m.parse().unwrap_or_else(|_| die(&format!("--mmq-output must be MMQ:PATH, got '{}'", spec)));
        if m < base_mmq { die(&format!("--mmq-output {}: MMQ {} is below --minimum-mapping-quality {}", spec, m, base_mmq)); }
        if path.is_empty() || jobs.iter().any(|j| j.1 == path) { die(&format!("--mmq-output {}: missing or repeated output path", spec)); }
        jobs.push((crate::settings::Opts { min_bq, call_mmq: m, low_mmq: -1, pairs: false, low_min: 20, max_start }, path.to_string(), None));
    }
    if jobs.len() > 1 && settings.is_some() { die("--settings cannot be combined with --mmq-output"); }
    let many = jobs.len() > 1;
    for (opts, outp, iout) in jobs {
        // one draw sequence per output, as the JVM's branches share one set of units
        let mut unit_random = unit_seed.map(crate::source::JavaRandom::new);
    let t0 = if many { std::time::Instant::now() } else { t0 };
    let r = match &settings {
        Some(p) => Recorded::load(p).unwrap_or_else(|e| die(&e)),
        None => crate::settings::build(&opts, &rg_ids),
    };
    let low_mmq = g(r.ints("rc_consts", 1))[9];
    let force_filtered = g(r.ints("flow", 0))[35] != 0;
    let padding = g(r.ints("region_args", 0))[0] as i64;
    // the sample: the reads' read groups' SM (one sample)
    let mut samples: Vec<String> = Vec::new();
    for l in hdr.lines().filter(|l| l.starts_with("@RG\t")) {
        if let Some(sm) = l.split('\t').find_map(|f| f.strip_prefix("SM:")) {
            if !samples.iter().any(|x| x == sm) { samples.push(sm.to_string()); }
        }
    }
    if samples.len() != 1 { die(&format!("{} samples in the reads' header (the Rust-only hc takes one)", samples.len())); }
    let cmd = cmd.clone().unwrap_or_else(|| format!("scantk-hc-rs hc {}", a.join(" ")));
    let h = header(&refp, &samples[0], low_mmq, dbsnp.is_some(), &cmd).unwrap_or_else(|e| die(&e));
    // as GATK (htsjdk's writer by extension): .gz/.bgz block-compressed with a tabix index, anything else
    // plain text (GATK would add a Tribble .idx, which nothing in scantk reads; not written)
    let plain = !(outp.ends_with(".gz") || outp.ends_with(".bgz"));
    if outp.ends_with(".bcf") { die(&format!("{}: BCF output is not supported (use .g.vcf.gz)", outp)); }
    if per_contig && (plain || many) { die("--per-contig-output needs one .g.vcf.gz output"); }
    PLAIN.store(plain, std::sync::atomic::Ordering::Relaxed);
    // OUT.CHROM.g.vcf.gz; a stem ending in '/' (scantk hcpileup's crevout:hc/.g.vcf.gz) gives STEM/CHROM.g.vcf.gz
    let contig_path = |c: &str| {
        let stem = outp.trim_end_matches(".gz").trim_end_matches(".bgz").trim_end_matches(".g.vcf").trim_end_matches(".vcf");
        format!("{}{}{}.g.vcf.gz", stem, if stem.ends_with('/') { "" } else { "." }, c)
    };
    let open_out = |outp: &str| -> (*mut c_void, Ix) { if plain {
        use std::io::Write;
        let mut f = std::fs::File::create(&outp).unwrap_or_else(|e| die(&format!("cannot write {}: {}", outp, e)));
        f.write_all(h.as_bytes()).unwrap_or_else(|e| die(&format!("writing {} failed: {}", outp, e)));
        (std::ptr::null_mut(), Ix::plain(f))
    } else {
        let co = cs(&outp);
        let w = unsafe { sk_bgzf_open(co.as_ptr()) };
        if w.is_null() { die(&format!("cannot write {}", outp)); }
        if unsafe { sk_bgzf_write(w, h.as_ptr(), h.len()) } != 0 { die(&format!("writing {} failed", outp)); }
        // the header in whole blocks; from here the writer knows the true file offset (Ix.addr), which bgzf's
        // own stops tracking once workers' blocks are copied in raw
        if unsafe { bgzf_flush(w) } != 0 { die(&format!("writing {} failed", outp)); }
        let a = unsafe { sk_bgzf_tell(w) } >> 16;
        (w, Ix::new(a))
    } };
    let mut cur: Option<(*mut c_void, Ix)> = if per_contig { None } else { Some(open_out(&outp)) };
    let mut geno: Option<crate::ggvcf::Stream> = match GENO.lock().unwrap().clone() {
        Some((prefix, cmd)) => {
            if !per_contig || plain { die("the bulk's genotyping needs --per-contig-output and a .g.vcf.gz output"); }
            Some(crate::ggvcf::Stream::new(&h, &prefix, &cmd).unwrap_or_else(|e| die(&e)))
        }
        None => None,
    };
    // --i-reads-output: BAM through the same BGZF writer (no index, as ScantkHC)
    let iw = iout.as_ref().map(|p| {
        let c = cs(p);
        let w = unsafe { sk_bgzf_open(c.as_ptr()) };
        if w.is_null() { die(&format!("cannot write {}", p)); }
        let b = crate::ireads::bam_header(&hdr).unwrap_or_else(|e| die(&e));
        if unsafe { sk_bgzf_write(w, b.as_ptr(), b.len()) } != 0 { die(&format!("writing {} failed", p)); }
        w
    });
    let single = SINGLE.load(std::sync::atomic::Ordering::SeqCst);
    if single && (!per_contig || iout.is_some() || PK.load(std::sync::atomic::Ordering::SeqCst).is_null()) {
        die("the single pass needs --per-contig-output, the pack scan and no --i-reads-output");
    }
    let mut icounts = [0u64; 16];
    let mut ibuf: Vec<u8> = Vec::new();
    // the single pass: the contig's I reads, handed to pk_contig_close after its GVCF member
    let iblob = std::cell::RefCell::new(Vec::<u8>::new());
    let mut iflush = |ir: &mut crate::ireads::IReads| {
        if single {
            let mut b = iblob.borrow_mut();
            b.clear();
            ir.flush_single(&mut b, &mut icounts).unwrap_or_else(|e| die(&e));
        } else if let Some(w) = iw {
            ibuf.clear();
            ir.flush(&mut ibuf, &mut icounts);
            if unsafe { sk_bgzf_write(w, ibuf.as_ptr(), ibuf.len()) } != 0 { die("writing the I reads failed"); }
        }
    };
    let t1 = std::time::Instant::now();
    // per-contig output: the label names the file being written now ({contig} is filled in by the progress line)
    let plabel = if per_contig { contig_path("{contig}") } else { outp.clone() };
    crate::progress::start(&if many { format!("{} (MAPQ {}+)", plabel, opts.call_mmq) } else { plabel }, positions, threads);
    let mut total = DriveStats::default();
    let mut nu_all = 0;
    let mut forced_reader = alleles.as_ref().map(|p| crate::dbsnp::Forced::open(p).unwrap_or_else(|e| die(&e)));
    let contig_close = |contig: &str, blob: &[u8]| if single {
        let c = cs(contig);
        if unsafe { pk_contig_close(PK.load(std::sync::atomic::Ordering::SeqCst), c.as_ptr(), blob.as_ptr(), blob.len()) } != 0 {
            die(&format!("{}: the pileup pass failed", contig));
        }
    };
    for (contig, civs) in &contigs {
        if single && civs.len() != 1 { die(&format!("{}: scantk hcpileup takes one interval per contig (-L)", contig)); }
        let outp = if per_contig { contig_path(contig) } else { outp.clone() };
        if per_contig { cur = Some(open_out(&outp)); }
        let (w, ix) = { let c = cur.as_mut().unwrap(); (c.0, &mut c.1) };
        // forced-allele spans (ScantkHC.rustShard / forcedSpans)
        let (lo, hi) = (civs[0].0, civs[civs.len() - 1].1);
        let forced = match forced_reader.as_mut() {
            Some(f) => f.spans(contig, lo, hi, force_filtered).unwrap_or_else(|e| die(&e)),
            None => Vec::new(),
        };
        let units = if threads > 1 || unit_size > 0 { make_units(civs, threads, unit_size, padding, unit_random.as_mut()) } else { vec![Unit::new(0, lo, lo, civs, padding)] };
        let nu = units.len();
        nu_all += nu;
        crate::progress::contig(contig, nu);
        // a unit's span for progress: from its start to the next unit's
        let uspan = |i: usize| (units[i].a.max(lo), units.get(i + 1).map_or(hi, |n| n.a - 1));
        let add = |t: &mut DriveStats, o: &DriveStats| { t.regions += o.regions; t.active += o.active; t.lines += o.lines; };
        if threads == 1 && nu == 1 {
            // one unit: its text straight to the writer
            let sp = open_source(&reads, &refp, &r, dbsnp.as_deref(), alleles.as_deref(), iout.is_some() || single).unwrap_or_else(|e| die(&e));
            // streamed: blocks compressed here and written raw as they fill (about 1 MB at a time)
            let mut gz = Gz { pk: PkUnit::new(), ..Default::default() };
            let pk = if single { gz.pk.0 } else { std::ptr::null_mut() };
            let mut fresh = true;
            let mut f = |t: &str| {
                gz.push(t).unwrap_or_else(|e| die(&e));
                if gz.out.bytes.len() >= 1 << 20 {
                    ix.feed(w, contig, std::mem::take(&mut gz.out), fresh, &mut geno).unwrap_or_else(|e| die(&format!("writing {}: {}", outp, e)));
                    fresh = false;
                }
            };
            crate::progress::worker(0);
            crate::progress::unit_start(0, lo, hi);
            let mut o = drive_unit(unsafe { &mut *sp }, contig, &units[0], None, &forced, Some(&mut f), pk).unwrap_or_else(|e| die(&e));
            crate::progress::unit_done();
            let mut g = gz.finish().unwrap_or_else(|e| die(&e));
            g.pk.commit().unwrap_or_else(|e| die(&e));
            ix.feed(w, contig, g, fresh, &mut geno).unwrap_or_else(|e| die(&format!("writing {}: {}", outp, e)));
            rs_close(sp);
            iflush(&mut o.ireads);
            add(&mut total, &o.stats);
            if per_contig { let (w, ix) = cur.take().unwrap(); close_out(w, ix, &outp); geno_finish(&mut geno, contig); contig_close(contig, &iblob.borrow()); }
            continue;
        }
        // workers take units in order, at most 4 x threads ahead of the writer, or up to 64 x threads ahead
        // while the finished units waiting for the writer hold under 256 MB (so one slow unit, e.g. the one
        // that crosses a long N run before its first cut, does not idle the others); the writer checks
        // each handover
        let next = std::sync::atomic::AtomicUsize::new(0);
        let held = std::sync::atomic::AtomicUsize::new(0);
        let may_start = |i: usize, written: usize| i < written + 4 * threads
            || (i < written + 64 * threads && held.load(std::sync::atomic::Ordering::SeqCst) < WINDOW_BYTES);
        let state = std::sync::Mutex::new((0usize, (0..nu).map(|_| None).collect::<Vec<Option<Result<(UnitOut, GzOut), String>>>>()));
        let cv = std::sync::Condvar::new();
        // SCANTK_HC_UNIT_TIMES=FILE (tests): per unit, the worker, when its source opened, the window wait
        // before it, and its start and end (wall seconds since the run began)
        let utimes = std::env::var("SCANTK_HC_UNIT_TIMES").ok();
        let times = std::sync::Mutex::new(Vec::<(usize, usize, f64, f64, f64, f64)>::new());
        let wid = std::sync::atomic::AtomicUsize::new(0);
        std::thread::scope(|sc| {
            for _ in 0..threads.min(nu) {
                sc.spawn(|| {
                    let me = wid.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    crate::progress::worker(me);
                    unsafe { sk_set_ftz() };
                    let sp = open_source(&reads, &refp, &r, dbsnp.as_deref(), alleles.as_deref(), iout.is_some() || single).unwrap_or_else(|e| die(&e));
                    let s = unsafe { &mut *sp };
                    let opened = t0.elapsed().as_secs_f64();
                    loop {
                        let w0 = t0.elapsed().as_secs_f64();
                        {
                            let mut g = state.lock().unwrap();
                            while !may_start(next.load(std::sync::atomic::Ordering::SeqCst), g.0) { g = cv.wait(g).unwrap(); }
                        }
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                        if i >= nu { break; }
                        let u0 = t0.elapsed().as_secs_f64();
                        let mut gz = Gz { pk: PkUnit::new(), ..Default::default() };
                        let pk = if single { gz.pk.0 } else { std::ptr::null_mut() };
                        let mut gerr: Option<String> = None;
                        let mut f = |t: &str| if let Err(e) = gz.push(t) { gerr.get_or_insert(e); };
                        let (pa, pb) = uspan(i);
                        crate::progress::unit_start(i, pa, pb);
                        let res = drive_unit(s, contig, &units[i], units.get(i + 1), &forced, Some(&mut f), pk)
                            .and_then(|o| match gerr.take() { Some(e) => Err(e), None => gz.finish().map(|b| (o, b)) });
                        crate::progress::unit_done();
                        let failed = res.is_err();
                        if let Ok((o, b)) = &res { held.fetch_add(unit_bytes(o, b), std::sync::atomic::Ordering::SeqCst); }
                        if utimes.is_some() { times.lock().unwrap().push((i, me, opened, u0 - w0, u0, t0.elapsed().as_secs_f64())); }
                        state.lock().unwrap().1[i] = Some(res);
                        cv.notify_all();
                        if failed { break; }
                    }
                    rs_close(sp);
                });
            }
            let mut prev: Option<UnitOut> = None;
            let mut cir = crate::ireads::IReads::default();
            for i in 0..nu {
                let o = {
                    let mut g = state.lock().unwrap();
                    loop {
                        if let Some(x) = g.1[i].take() { break x; }
                        g = cv.wait(g).unwrap();
                    }
                };
                let (mut o, mut gzb) = o.unwrap_or_else(|e| die(&e));
                gzb.pk.commit().unwrap_or_else(|e| die(&e));
                held.fetch_sub(unit_bytes(&o, &gzb), std::sync::atomic::Ordering::SeqCst);
                if let Some(p) = &prev { check_handover(p, &o, &units[i], contig).unwrap_or_else(|e| die(&e)); }
                cir.merge(std::mem::take(&mut o.ireads));
                ix.feed(w, contig, gzb, true, &mut geno).unwrap_or_else(|e| die(&format!("writing {}: {}", outp, e)));
                add(&mut total, &o.stats);
                prev = Some(UnitOut { text: String::new(), ..o });
                state.lock().unwrap().0 = i + 1;
                cv.notify_all();
            }
            iflush(&mut cir);
        });
        if let Some(f) = &utimes {
            let mut t = times.into_inner().unwrap();
            t.sort_by_key(|x| x.0);
            let txt: String = t.iter().map(|x| format!("{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\n", contig, x.0, units[x.0].s, x.1, x.2, x.3, x.4, x.5)).collect();
            use std::io::Write;
            let mut o = std::fs::OpenOptions::new().create(true).append(true).open(f).unwrap_or_else(|e| die(&format!("{}: {}", f, e)));
            o.write_all(txt.as_bytes()).unwrap_or_else(|e| die(&format!("{}: {}", f, e)));
        }
        if per_contig { let (w, ix) = cur.take().unwrap(); close_out(w, ix, &outp); geno_finish(&mut geno, contig); contig_close(contig, &iblob.borrow()); }
    }
    if single {
        let c: Vec<String> = (1..16).map(|k| format!("{}={}", k, icounts[k])).collect();
        eprintln!("scantk-hc-rs hc: I reads by XI flags (1 hap indel, 2 informative, 4 CIGAR indel, 8 companion): {}", c.join(" "));
    }
    if let (Some(w), Some(p)) = (iw, iout.as_ref()) {
        if unsafe { sk_bgzf_close(w) } != 0 { die(&format!("closing {} failed", p)); }
        let c: Vec<String> = (1..16).map(|k| format!("{}={}", k, icounts[k])).collect();
        eprintln!("scantk-hc-rs hc: I reads by XI flags (1 hap indel, 2 informative, 4 CIGAR indel, 8 companion): {}", c.join(" "));
    }
    let names: Vec<&str> = contigs.iter().map(|c| c.0.as_str()).collect();
    let label = if many { format!("{} (MAPQ {}+: {})", names.join(","), opts.call_mmq, outp) } else { names.join(",") };
    crate::progress::stop();
    if let Some((w, ix)) = cur.take() { close_out(w, ix, &outp); }
    report(&label, nu_all, total, t0, t1, positions);
    }
}

/// GATK's sequence dictionary validation of the reads against the reference (SequenceDictionaryUtils, as
/// HaplotypeCaller runs it): the contigs both name must have the same lengths and the same relative order,
/// there must be at least one, and for CRAM the reference must hold every contig of the reads' header.
fn check_dict(hdr: &str, refp: &str, cram: bool) -> Result<(), String> {
    let fai = std::fs::read_to_string(format!("{}.fai", refp)).map_err(|e| format!("{}.fai: {}", refp, e))?;
    let rf: Vec<(&str, i64)> = fai.lines().filter_map(|l| { let mut t = l.split('\t'); Some((t.next()?, t.next()?.parse().ok()?)) }).collect();
    let rd: Vec<(&str, i64)> = hdr.lines().filter(|l| l.starts_with("@SQ\t")).filter_map(|l| {
        let sn = l.split('\t').find_map(|f| f.strip_prefix("SN:"))?;
        let ln = l.split('\t').find_map(|f| f.strip_prefix("LN:"))?.parse().ok()?;
        Some((sn, ln))
    }).collect();
    let rix: std::collections::HashMap<&str, (usize, i64)> = rf.iter().enumerate().map(|(i, &(n, l))| (n, (i, l))).collect();
    let mut last: Option<(usize, &str)> = None;
    let mut common = 0;
    for &(n, l) in &rd {
        match rix.get(n) {
            Some(&(i, rl)) => {
                if rl != l { return Err(format!("the reads and the reference disagree on {}'s length ({} vs {}): a different reference?", n, l, rl)); }
                if let Some((j, m)) = last { if i < j { return Err(format!("the reads' contigs {} and {} are in the other order in the reference", m, n)); } }
                last = Some((i, n));
                common += 1;
            }
            None if cram => return Err(format!("CRAM input: the reference has no contig {} (the reads' header names it)", n)),
            None => {}
        }
    }
    if common == 0 && !rd.is_empty() { return Err("the reads and the reference share no contig".into()); }
    Ok(())
}

/// The -L intervals by contig, in the reference's order, each contig's merged where they overlap or abut
/// (GATK's default interval merging). As GATK takes them: CHROM, CHROM:POS, CHROM:START-END, CHROM:START+
/// (1-based, inclusive), or a file: .bed (0-based starts), .interval_list / .picard (Picard's, 1-based, @
/// header), .list / .intervals (one interval as above per line). No -L: every contig of the reference.
fn intervals(ivals: &[String], refp: &str) -> Result<Vec<(String, Vec<(i64, i64)>)>, String> {
    let fai = std::fs::read_to_string(format!("{}.fai", refp)).map_err(|e| format!("{}.fai: {}", refp, e))?;
    let dict: Vec<(String, i64)> = fai.lines().filter(|l| !l.is_empty()).map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        (f[0].to_string(), f.get(1).and_then(|x| x.parse().ok()).unwrap_or(0))
    }).collect();
    let mut by: Vec<Vec<(i64, i64)>> = vec![Vec::new(); dict.len()];
    if ivals.is_empty() {
        for (i, d) in dict.iter().enumerate() { by[i].push((1, d.1)); }
    }
    let contig = |c: &str, what: &str| dict.iter().position(|d| d.0 == c).ok_or_else(|| format!("-L {}: {} is not a contig of the reference", what, c));
    let mut add = |i: usize, a: i64, b: i64, what: &str| -> Result<(), String> {
        let len = dict[i].1;
        if a < 1 || b > len || a > b { return Err(format!("-L {}: {}:{}-{} is outside {} (1-{})", what, dict[i].0, a, b, dict[i].0, len)); }
        by[i].push((a, b));
        Ok(())
    };
    // GenomeLocParser.parseGenomeLoc
    let parse = |v: &str| -> Result<(usize, i64, i64), String> {
        if let Some(i) = dict.iter().position(|d| d.0 == v) { return Ok((i, 1, dict[i].1)); }
        let (c, se) = v.rsplit_once(':').ok_or_else(|| format!("-L {}: not a contig of the reference", v))?;
        let i = contig(c, v)?;
        let p = |x: &str| x.replace(',', "").parse::<i64>().map_err(|_| format!("-L {}: bad position", v));
        let (a, b) = match se.strip_suffix('+') {
            Some(a) => (p(a)?, dict[i].1),
            None => match se.split_once('-') { Some((a, b)) => (p(a)?, p(b)?), None => (p(se)?, p(se)?) },
        };
        Ok((i, a, b))
    };
    for v in ivals {
        let path = std::path::Path::new(v);
        if !path.is_file() {
            let (i, a, b) = parse(v)?;
            add(i, a, b, v)?;
            continue;
        }
        let text = std::fs::read_to_string(path).map_err(|e| format!("-L {}: {}", v, e))?;
        let lower = v.to_ascii_lowercase();
        let mut n = 0;
        if lower.ends_with(".bed") {
            for l in text.lines() {
                let t = l.trim_end();
                if t.is_empty() || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") { continue; }
                let f: Vec<&str> = t.split('\t').collect();
                if f.len() < 3 { return Err(format!("-L {}: a BED line with fewer than 3 columns", v)); }
                let num = |x: &str| x.parse::<i64>().map_err(|_| format!("-L {}: bad BED position {}", v, x));
                add(contig(f[0], v)?, num(f[1])? + 1, num(f[2])?, v)?;
                n += 1;
            }
        } else if lower.ends_with(".interval_list") || lower.ends_with(".picard") {
            for l in text.lines() {
                let t = l.trim_end();
                if t.is_empty() || t.starts_with('@') { continue; }
                let f: Vec<&str> = t.split('\t').collect();
                if f.len() < 3 { return Err(format!("-L {}: an interval list line with fewer than 3 columns", v)); }
                let num = |x: &str| x.parse::<i64>().map_err(|_| format!("-L {}: bad position {}", v, x));
                add(contig(f[0], v)?, num(f[1])?, num(f[2])?, v)?;
                n += 1;
            }
        } else if lower.ends_with(".list") || lower.ends_with(".intervals") {
            for l in text.lines() {
                let t = l.trim();
                if t.is_empty() { continue; }
                let (i, a, b) = parse(t)?;
                add(i, a, b, v)?;
                n += 1;
            }
        } else {
            return Err(format!("-L {}: a file, but not .bed, .interval_list, .picard, .list or .intervals (the Rust hc reads only these)", v));
        }
        if n == 0 { return Err(format!("-L {}: no intervals", v)); }
    }
    let mut out = Vec::new();
    for (i, mut v) in by.into_iter().enumerate() {
        if v.is_empty() { continue; }
        v.sort();
        let mut m: Vec<(i64, i64)> = Vec::new();
        for (a, b) in v {
            match m.last_mut() { Some(x) if a <= x.1 + 1 => { if b > x.1 { x.1 = b; } } _ => m.push((a, b)) }
        }
        out.push((dict[i].0.clone(), m));
    }
    Ok(out)
}

/// Closes and indexes the output and reports.
#[allow(clippy::too_many_arguments)]
/// the outputs written, in order (scantk hcpileup takes its per-contig GVCFs from here)
pub static WRITTEN: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// the bulk's genotyping: the contig's outputs, after its GVCF member is closed
fn geno_finish(geno: &mut Option<crate::ggvcf::Stream>, contig: &str) {
    if let Some(s) = geno.as_mut() {
        let m = s.finish(contig).unwrap_or_else(|e| die(&format!("the bulk's genotyping: {}", e)));
        eprintln!("scantk hcpileup: the bulk's genotyping: {}", m);
    }
}

fn close_out(w: *mut c_void, ix: Ix, outp: &str) {
    if !w.is_null() && unsafe { sk_bgzf_close(w) } != 0 { die(&format!("closing {} failed", outp)); }
    ix.save(outp);   // hts_idx_save_as adds .tbi (none for plain output)
    WRITTEN.lock().unwrap().push(outp.to_string());
}

fn report(contig: &str, nu: usize, total: DriveStats, t0: std::time::Instant, t1: std::time::Instant, positions: i64) {
    eprintln!("scantk-hc-rs hc: {} in {} units, {} regions ({} active), {} lines; setup {:.2} s, traversal {:.2} s (wall)",
        contig, nu, total.regions, total.active, total.lines, (t1 - t0).as_secs_f64(), t1.elapsed().as_secs_f64());
    if total.lines as i64 != positions { die(&format!("{} lines for {} positions", total.lines, positions)); }
}
