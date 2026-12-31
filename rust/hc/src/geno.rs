//! Stage 4: genotyping in Rust (docs/notes/rust-hc.md, "Stage 4 plan"). Piece 4a: haplotype event maps
//! (GATK 4.7.0.0 EventMap.fromHaplotype / addEvent / makeCompoundEvents).
use crate::asm::sw::Cig;
use std::cell::RefCell;
use std::os::raw::c_int;

/// One variant event: 1-based start, reference and alternate bases (GATK's Event).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Event { pub start: i64, pub refb: Vec<u8>, pub alt: Vec<u8> }

impl Event {
    pub fn end(&self) -> i64 { self.start + self.refb.len() as i64 - 1 }
    pub fn is_snp(&self) -> bool { self.refb.len() == 1 && self.alt.len() == 1 }
    pub fn is_simple_insertion(&self) -> bool { self.refb.len() == 1 && self.alt.len() > 1 }
    pub fn is_simple_deletion(&self) -> bool { self.refb.len() > 1 && self.alt.len() == 1 }
}

/// BaseUtils.isRegularBase: ACGT in either case, and '*' (counted as an A).
fn regular(b: u8) -> bool { matches!(b, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'*') }

/// EventMap.getEvents: the haplotype's proposed events in CIGAR order.
fn proposed(hap: &[u8], cigar: &Cig, align_start: i64, refb: &[u8], ref_start: i64, max_mnp: i64) -> Result<Vec<Event>, String> {
    let mut out = Vec::new();
    if align_start < 0 { return Ok(out); }
    let mut rp = align_start as usize;
    let mut ap = 0usize;
    let n = cigar.len();
    let rget = |i: usize| refb.get(i).copied().ok_or_else(|| "haplotype runs past the reference".to_string());
    for (ci, &(op, len)) in cigar.iter().enumerate() {
        let len = len as usize;
        match op {
            b'I' => {
                if rp > 0 && ci > 0 && ci < n - 1 {
                    let rb = rget(rp - 1)?;
                    let mut ins = vec![rb];
                    ins.extend_from_slice(hap.get(ap..ap + len).ok_or("insertion past the haplotype")?);
                    if ins.iter().all(|&b| regular(b)) {
                        out.push(Event { start: ref_start + rp as i64 - 1, refb: vec![rb], alt: ins });
                    }
                }
                ap += len;
            }
            b'S' => ap += len,
            b'D' => {
                if rp > 0 {
                    // Arrays.copyOfRange: zero bytes past the reference's end (never regular: no event)
                    if rp - 1 > refb.len() { return Err("deletion past the reference".into()); }
                    let rb = rget(rp - 1)?;
                    let del = refb[rp - 1..(rp + len).min(refb.len())].to_vec();
                    if rp + len <= refb.len() && regular(rb) && del.iter().all(|&b| regular(b)) {
                        out.push(Event { start: ref_start + rp as i64 - 1, refb: del, alt: vec![rb] });
                    }
                }
                rp += len;
            }
            b'M' | b'=' | b'X' => {
                let r = refb.get(rp..rp + len).ok_or("match past the reference")?;
                let a = hap.get(ap..ap + len).ok_or("match past the haplotype")?;
                let mm: Vec<usize> = (0..len).filter(|&o| r[o] != a[o] && regular(r[o]) && regular(a[o])).collect();
                let mut i = 0;
                while i < mm.len() {
                    let s = mm[i];
                    let mut e = s;
                    i += 1;
                    while i < mm.len() && (mm[i] - e) as i64 <= max_mnp { e = mm[i]; i += 1; }
                    out.push(Event { start: ref_start + (rp + s) as i64, refb: r[s..=e].to_vec(), alt: a[s..=e].to_vec() });
                }
                rp += len;
                ap += len;
            }
            _ => return Err(format!("Unsupported cigar operator created during SW alignment: {}", op as char)),
        }
    }
    Ok(out)
}

/// EventMap.makeCompoundEvents
fn compound(e1: &Event, e2: &Event) -> Result<Event, String> {
    if e1.is_snp() || e2.is_snp() {
        if e1.is_snp() && e2.is_snp() { return Err("Trying to put two overlapping SNPs in one EventMap.  This could be a CIGAR bug.".into()); }
        let (snp, indel) = if e1.is_snp() { (e1, e2) } else { (e2, e1) };
        if snp.refb == indel.refb {
            let mut alt = snp.alt.clone();
            alt.extend_from_slice(&indel.alt[1..]);
            Ok(Event { start: snp.start, refb: snp.refb.clone(), alt })
        } else {
            Ok(Event { start: snp.start, refb: indel.refb.clone(), alt: snp.alt.clone() })
        }
    } else {
        let ok = (e1.is_simple_deletion() && e2.is_simple_insertion()) || (e1.is_simple_insertion() && e2.is_simple_deletion());
        if !ok { return Err("Can only merge single insertion with deletion (or vice versa)".into()); }
        let (ins, del) = if e1.is_simple_insertion() { (e1, e2) } else { (e2, e1) };
        Ok(Event { start: e1.start, refb: del.refb.clone(), alt: ins.alt.clone() })
    }
}

/// EventMap.fromHaplotype: events by start (a TreeMap in GATK; events at one start compounded).
pub fn event_map(hap: &[u8], cigar: &Cig, align_start: i64, refb: &[u8], ref_start: i64, max_mnp: i64) -> Result<Vec<Event>, String> {
    let mut m: Vec<Event> = Vec::new();
    for e in proposed(hap, cigar, align_start, refb, ref_start, max_mnp)? {
        match m.binary_search_by_key(&e.start, |x| x.start) {
            Ok(i) => { let c = compound(&m[i], &e)?; m[i] = c; }
            Err(i) => m.insert(i, e),
        }
    }
    Ok(m)
}

const OPS: &[u8; 9] = b"MIDNSHP=X";

/// ints: [nhap, refStart, maxMnp, refLen, per haplotype: len, alignmentStartHapwrtRef, ncig, cig...];
/// bytes: reference, haplotypes. Output per haplotype: n (-1: GATK would throw), per event: start,
/// ref length, alt length, then the ref and alt bases one per int.
fn events(ints: &[i32], bytes: &[u8], out: &mut Vec<i32>) -> Result<(), String> {
    let get = |i: usize| ints.get(i).copied().ok_or_else(|| "events: short ints".to_string());
    let (nh, ref_start, max_mnp, rl) = (get(0)? as usize, get(1)? as i64, get(2)? as i64, get(3)? as usize);
    let refb = bytes.get(..rl).ok_or("events: short bytes")?;
    let (mut i, mut bo) = (4usize, rl);
    for _ in 0..nh {
        let (len, st, nc) = (get(i)? as usize, get(i + 1)? as i64, get(i + 2)? as usize);
        let cig: Cig = ints.get(i + 3..i + 3 + nc).ok_or("events: short ints")?.iter()
            .map(|&x| (OPS[(x & 0xf) as usize % 9], (x as u32) >> 4)).collect();
        i += 3 + nc;
        let hap = bytes.get(bo..bo + len).ok_or("events: short bytes")?;
        bo += len;
        match event_map(hap, &cig, st, refb, ref_start, max_mnp) {
            Ok(m) => {
                out.push(m.len() as i32);
                for e in &m {
                    out.extend_from_slice(&[e.start as i32, e.refb.len() as i32, e.alt.len() as i32]);
                    out.extend(e.refb.iter().chain(e.alt.iter()).map(|&b| b as i32));
                }
            }
            Err(_) => out.push(-1),
        }
    }
    Ok(())
}

thread_local! { static OUT: RefCell<Vec<i32>> = const { RefCell::new(Vec::new()) }; }

/// FFI: see events. *out stays valid until this thread's next call. Returns 0, or -2 after printing.
#[no_mangle]
pub extern "C" fn rs_events(ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int, out: *mut *const i32,
                            len: *mut usize) -> c_int {
    let ints = if nints <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ints, nints as usize) } };
    let bytes = if nbytes <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(bytes, nbytes as usize) } };
    let r = OUT.with(|o| {
        let mut o = o.borrow_mut();
        o.clear();
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| events(ints, bytes, &mut o)));
        unsafe { *out = o.as_ptr(); *len = o.len(); }
        r
    });
    match r {
        Ok(Ok(())) => 0,
        Ok(Err(e)) => { eprintln!("scantk rs_events: {}", e); -2 }
        Err(_) => { eprintln!("scantk rs_events: panic"); -2 }
    }
}
