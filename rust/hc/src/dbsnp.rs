//! 4e: dbSNP rsIDs (GATK's VariantOverlapAnnotator.annotateRsID and the DB flag, annotateOverlaps) from
//! the --dbsnp VCF through htslib's tabix. Only POS, ID, REF, ALT and FILTER are read.
//!
//! GATK (4.7.0.0): the dbSNP records starting at the call's position that are not filtered; each record
//! and the call are split into biallelic events (splitVariantContextToEvents: a biallelic record as is, a
//! multiallelic one per alternate allele, trimmed by trimAlleles); a record's ID is added once if any of
//! its events equals one of the call's (start, REF and ALT). ID: the matching IDs joined by ';'; DB: set
//! when there is one.

use std::ffi::{c_char, c_int, c_void, CString};

extern "C" {
    fn sk_tbx_open(path: *const c_char) -> *mut c_void;
    fn sk_tbx_fetch(h: *mut c_void, contig: *const c_char, beg: i64, end: i64, out: *mut *const u8, len: *mut usize) -> c_int;
    fn sk_tbx_close(h: *mut c_void);
}

/// One dbSNP record: position, ID, and its events (start, ref, alt).
struct DbRec {
    pos: i64,
    id: String,
    events: Vec<(i64, Vec<u8>, Vec<u8>)>,
}

pub struct Dbsnp {
    h: *mut c_void,
    contig: String,
    win: (i64, i64), // cached: records starting in [win.0, win.1) (1-based)
    recs: Vec<DbRec>,
}

/// The lookahead of one fetch (as the Java FeatureCache setting, docs/notes/rust-hc.md).
const WINDOW: i64 = 50_000;

fn symbolic(a: &[u8]) -> bool {
    a.first() == Some(&b'<') || a.last() == Some(&b'>') || a.contains(&b'[') || a.contains(&b']')
}

/// GATKVariantContextUtils.splitVariantContextToEvents(vc, trimLeft = true, ...): alleles[0] is REF.
pub fn events(start: i64, alleles: &[&[u8]]) -> Vec<(i64, Vec<u8>, Vec<u8>)> {
    let refa = alleles[0];
    let alts = &alleles[1..];
    if alts.is_empty() {
        return Vec::new(); // not a variant
    }
    // Event's constructor: makeMinimalRepresentation (the common suffix) of each biallelic piece
    if alts.len() == 1 {
        return vec![minimal(start, refa, alts[0])];
    }
    alts.iter().map(|alt| { let (p, r, a) = trim(start, refa, alt, true); minimal(p, &r, &a) }).collect()
}

/// Event.makeMinimalRepresentation: unless either allele has length 1 or their last bases differ, the
/// common suffix removed.
fn minimal(start: i64, refa: &[u8], alt: &[u8]) -> (i64, Vec<u8>, Vec<u8>) {
    if refa.len() == 1 || alt.len() == 1 || refa.last() != alt.last() {
        return (start, refa.to_vec(), alt.to_vec());
    }
    let min = refa.len().min(alt.len());
    let mut k = 0;
    while k < min && refa[refa.len() - 1 - k] == alt[alt.len() - 1 - k] { k += 1; }
    (start, refa[..refa.len() - k].to_vec(), alt[..alt.len() - k].to_vec())
}

/// trimAlleles(vc, fwd, true) on a biallelic (REF, ALT).
pub fn trim(start: i64, refa: &[u8], alt: &[u8], fwd: bool) -> (i64, Vec<u8>, Vec<u8>) {
    let span_del = |a: &[u8]| a == b"*";
    // any allele of length 1 (not the spanning deletion): unchanged. A symbolic allele's length is its
    // display string's, so it never counts as 1.
    if (refa.len() == 1 && !span_del(refa)) || (alt.len() == 1 && !span_del(alt)) {
        return (start, refa.to_vec(), alt.to_vec());
    }
    let seqs: Vec<&[u8]> = [refa, alt].into_iter().filter(|a| !symbolic(a) && !span_del(a)).collect();
    if seqs.is_empty() {
        return (start, refa.to_vec(), alt.to_vec());
    }
    // AlignmentUtils.normalizeAlleles(seqs, ranges, 0, true): the common suffix, then the common prefix
    let mut b: Vec<(usize, usize)> = seqs.iter().map(|s| (0, s.len())).collect();
    let mut min = seqs.iter().map(|s| s.len()).min().unwrap();
    let mut end_trim = 0usize;
    while min > 0 && seqs.iter().zip(&b).all(|(s, r)| s[r.1 - 1] == seqs[0][b[0].1 - 1]) {
        for r in b.iter_mut() { r.1 -= 1; }
        min -= 1;
        end_trim += 1;
    }
    let mut start_trim = 0usize;
    while min > 0 && seqs.iter().zip(&b).all(|(s, r)| s[r.0] == seqs[0][b[0].0]) {
        for r in b.iter_mut() { r.0 += 1; }
        min -= 1;
        start_trim += 1;
    }
    let empty = b.iter().any(|r| r.0 == r.1);
    let end_clip = if empty && start_trim == 0 { end_trim - 1 } else { end_trim };
    let start_clip = if !fwd { 0 } else if empty && start_trim > 0 { start_trim - 1 } else { start_trim };
    if start_clip == 0 && end_clip == 0 {
        return (start, refa.to_vec(), alt.to_vec());
    }
    let cut = |a: &[u8]| -> Vec<u8> {
        if symbolic(a) || span_del(a) { a.to_vec() } else { a[start_clip..a.len() - end_clip].to_vec() }
    };
    (start + start_clip as i64, cut(refa), cut(alt))
}

impl Dbsnp {
    pub fn open(path: &str) -> Result<Dbsnp, String> {
        let c = CString::new(path).map_err(|e| e.to_string())?;
        let h = unsafe { sk_tbx_open(c.as_ptr()) };
        if h.is_null() {
            return Err(format!("cannot open {} with its tabix index", path));
        }
        Ok(Dbsnp { h, contig: String::new(), win: (0, 0), recs: Vec::new() })
    }

    fn fill(&mut self, contig: &str, pos: i64) -> Result<(), String> {
        let c = CString::new(contig).map_err(|e| e.to_string())?;
        let (mut p, mut n) = (std::ptr::null(), 0usize);
        // records starting in [pos, pos + WINDOW): tabix returns those overlapping [pos - 1, pos - 1 + WINDOW)
        // (0-based), which includes every one starting there
        let r = unsafe { sk_tbx_fetch(self.h, c.as_ptr(), pos - 1, pos - 1 + WINDOW, &mut p, &mut n) };
        if r < 0 {
            return Err(format!("dbSNP: reading {}:{} failed", contig, pos));
        }
        let text = if n == 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(p, n) } };
        self.recs.clear();
        for line in text.split(|&b| b == b'\n') {
            if line.is_empty() {
                continue;
            }
            let mut f = line.splitn(8, |&b| b == b'\t');
            let (_, Some(ps), Some(id), Some(refa), Some(alt), _, Some(filt)) =
                (f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next()) else {
                return Err("dbSNP: a line with fewer than 7 columns".into());
            };
            let rp: i64 = std::str::from_utf8(ps).ok().and_then(|x| x.parse().ok())
                .ok_or_else(|| "dbSNP: bad POS".to_string())?;
            if rp < pos || rp >= pos + WINDOW {
                continue;
            }
            // VariantContext.isFiltered: a FILTER other than "." and "PASS"
            if filt != b"." && filt != b"PASS" {
                continue;
            }
            let mut al: Vec<&[u8]> = vec![refa];
            if alt != b"." {
                al.extend(alt.split(|&b| b == b','));
            }
            self.recs.push(DbRec { pos: rp, id: String::from_utf8_lossy(id).into_owned(), events: events(rp, &al) });
        }
        self.contig = contig.to_string();
        self.win = (pos, pos + WINDOW);
        Ok(())
    }

    /// annotateRsID for a call at start with alleles (REF first; <NON_REF> may be among them): the ID to
    /// set, or None (no DB).
    pub fn rsid(&mut self, contig: &str, start: i64, alleles: &[&[u8]]) -> Result<Option<String>, String> {
        if contig != self.contig || start < self.win.0 || start >= self.win.1 {
            self.fill(contig, start)?;
        }
        let mine = events(start, alleles);
        let mut ids: Vec<&str> = Vec::new();
        for r in self.recs.iter().filter(|r| r.pos == start) {
            if r.events.iter().any(|e| mine.contains(e)) {
                ids.push(&r.id);
            }
        }
        Ok(if ids.is_empty() { None } else { Some(ids.join(";")) })
    }
}

impl Drop for Dbsnp {
    fn drop(&mut self) {
        unsafe { sk_tbx_close(self.h) };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn trims() {
        // biallelic: as is
        assert_eq!(events(10, &[b"AT", b"A"]), vec![(10, b"AT".to_vec(), b"A".to_vec())]);
        // biallelic: the minimal representation (Event's constructor)
        assert_eq!(events(10, &[b"AAAATTAAATT", b"AAAATT"]), vec![(10, b"AAAATT".to_vec(), b"A".to_vec())]);
        assert_eq!(events(10, &[b"CTT", b"CT"]), vec![(10, b"CT".to_vec(), b"C".to_vec())]);
        // multiallelic, a length-1 allele: as is
        assert_eq!(events(10, &[b"A", b"C", b"G"])[1], (10, b"A".to_vec(), b"G".to_vec()));
        // ATT -> AT, ATT -> A: (ATT, AT) trims to (AT, A)
        assert_eq!(events(10, &[b"ATT", b"AT", b"A"])[0], (10, b"AT".to_vec(), b"A".to_vec()));
        // (AC, GC) -> (A, G)
        assert_eq!(events(10, &[b"AC", b"GC", b"A"])[0], (10, b"A".to_vec(), b"G".to_vec()));
        // (CA, CG) -> (A, G) at 11
        assert_eq!(events(10, &[b"CA", b"CG", b"C"])[0], (11, b"A".to_vec(), b"G".to_vec()));
    }
}

/// 4g: the --alleles (force-call) VCF: GATK's callRegion given alleles for a region. Records overlapping the
/// padded span (FeatureContext over the padded span), unfiltered unless --force-call-filtered-alleles, split
/// by splitVariantContextToEvents(vc, trimLeft = false, ...), as Events (upper case, minimal), kept when they
/// start inside the region's span; in file order.
pub struct Forced {
    hs: Vec<*mut c_void>,   // one per --alleles file (several: e.g. one per bulk and chromosome)
    contig: String,
    win: (i64, i64),   // cached: records overlapping [win.0, win.1)
    recs: Vec<(i64, i64, bool, Vec<u8>, Vec<Vec<u8>>)>,   // start, end, filtered, REF, ALTs
}

impl Forced {
    /// paths: one or more --alleles VCFs, joined by '\n' (a file, or a CREV member crev:BULK.crev!/bulk/CHROM.forced.vcf.gz
    /// read in place with its stored index). Several are read as their union: records sorted by position, at one
    /// position the files' records in the order the files were given (each file's in its own order), and a record
    /// with the same POS, REF and ALT list as one already kept dropped.
    pub fn open(paths: &str) -> Result<Forced, String> {
        let mut f = Forced { hs: Vec::new(), contig: String::new(), win: (0, 0), recs: Vec::new() };
        for path in paths.split('\n').filter(|p| !p.is_empty()) {
            let c = CString::new(path).map_err(|e| e.to_string())?;
            let h = unsafe { sk_tbx_open(c.as_ptr()) };
            if h.is_null() { return Err(format!("cannot open {} with its tabix index", path)); }
            f.hs.push(h);
        }
        Ok(f)
    }

    /// Records held in memory (one contig; start, end, filtered, REF, ALTs in position order), no files.
    pub fn from_records(contig: &str, recs: Vec<(i64, i64, bool, Vec<u8>, Vec<Vec<u8>>)>) -> Forced {
        Forced { hs: Vec::new(), contig: contig.to_string(), win: (i64::MIN, i64::MAX), recs }
    }

    fn fill(&mut self, contig: &str, from: i64, to: i64) -> Result<(), String> {
        if self.hs.is_empty() {
            // in memory: every record is there (another contig: none)
            if contig != self.contig { self.recs.clear(); self.contig = contig.to_string(); }
            self.win = (i64::MIN, i64::MAX);
            return Ok(());
        }
        let c = CString::new(contig).map_err(|e| e.to_string())?;
        self.recs.clear();
        for &h in &self.hs {
            let (mut p, mut n) = (std::ptr::null(), 0usize);
            let r = unsafe { sk_tbx_fetch(h, c.as_ptr(), from - 1, to - 1, &mut p, &mut n) };
            if r < 0 { return Err(format!("--alleles: reading {}:{} failed", contig, from)); }
            let text = if n == 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(p, n) } };
            for line in text.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
                let f: Vec<&[u8]> = line.splitn(8, |&b| b == b'\t').collect();
                if f.len() < 7 { return Err("--alleles: a line with fewer than 7 columns".into()); }
                let pos: i64 = std::str::from_utf8(f[1]).ok().and_then(|x| x.parse().ok()).ok_or("--alleles: bad POS")?;
                let alts: Vec<Vec<u8>> = if f[4] == b"." { Vec::new() } else { f[4].split(|&b| b == b',').map(|a| a.to_vec()).collect() };
                let filtered = f[6] != b"." && f[6] != b"PASS";
                self.recs.push((pos, pos + f[3].len() as i64 - 1, filtered, f[3].to_vec(), alts));
            }
        }
        if self.hs.len() > 1 {
            // the union: by position (stable: file order, then each file's order), exact duplicates dropped
            self.recs.sort_by_key(|r| r.0);
            let mut keep: Vec<(i64, i64, bool, Vec<u8>, Vec<Vec<u8>>)> = Vec::with_capacity(self.recs.len());
            let mut at = 0;   // keep[at..]: the records kept at the current position
            for r in self.recs.drain(..) {
                if keep.last().map_or(true, |k| k.0 != r.0) { at = keep.len(); }
                if !keep[at..].iter().any(|k| k.3 == r.3 && k.4 == r.4) { keep.push(r); }
            }
            self.recs = keep;
        }
        self.contig = contig.to_string();
        self.win = (from, to);
        Ok(())
    }

    /// 4g (iii): the (start, end) of the records overlapping [s, e] that the traversal forces active (unfiltered
    /// unless force_filtered), in file order (ScantkHC.rustShard / forcedSpans).
    pub fn spans(&mut self, contig: &str, s: i64, e: i64, force_filtered: bool) -> Result<Vec<(i64, i64)>, String> {
        self.fill(contig, s, e + 1)?;
        let v = self.recs.iter().filter(|r| r.1 >= s && r.0 <= e && (!r.2 || force_filtered)).map(|r| (r.0, r.1)).collect();
        self.contig.clear();   // the window was not filled the way events() expects
        Ok(v)
    }

    pub fn events(&mut self, contig: &str, ps: i64, pe: i64, span_start: i64, force_filtered: bool)
                  -> Result<Vec<crate::geno::Event>, String> {
        if contig != self.contig || ps < self.win.0 || pe >= self.win.1 {
            self.fill(contig, ps, (pe + 1).max(ps + WINDOW))?;
        }
        let mut out = Vec::new();
        for (st, en, filt, refa, alts) in &self.recs {
            if *en < ps || *st > pe || (*filt && !force_filtered) || alts.is_empty() { continue; }
            let pairs: Vec<(i64, Vec<u8>, Vec<u8>)> = if alts.len() == 1 {
                vec![(*st, refa.clone(), alts[0].clone())]
            } else {
                alts.iter().map(|a| trim(*st, refa, a, false)).collect()
            };
            for (s0, r, a) in pairs {
                let e = crate::geno::Event::new(s0, r, a)?;
                if e.start >= span_start { out.push(e); }
            }
        }
        Ok(out)
    }
}

impl Drop for Forced {
    fn drop(&mut self) { for &h in &self.hs { unsafe { sk_tbx_close(h) }; } }
}
