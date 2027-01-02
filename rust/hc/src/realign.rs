//! Stage 3, piece C: AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype's per-read work
//! (AlignmentUtils.createReadAlignedToRef, GATK 4.7.0.0) in Rust. Java still picks each read's best
//! haplotype (bestAllelesBreakingTies), copies the read and sets the HC tag; Rust gives the new start
//! and CIGAR. Reads GATK would treat in an unusual way (clips next to an indel, odd clip layouts) and
//! every case where GATK would throw come back as "use GATK" so Java runs GATK's own code for them.
use crate::asm::sw::{self, Builder, Cig, Overhang, SwParams};
use std::cell::RefCell;
use std::os::raw::c_int;

/// BAM CIGAR operator codes.
const OPS: &[u8; 9] = b"MIDNSHP=X";

pub const REALIGNED: i32 = 0;
pub const ORIGINAL: i32 = 1;
pub const USE_GATK: i32 = 2;

fn cig_from(v: &[i32]) -> Result<Cig, String> {
    v.iter().map(|&x| {
        let op = (x & 0xf) as usize;
        if op >= OPS.len() { return Err(format!("bad CIGAR op {}", op)); }
        Ok((OPS[op], (x as u32) >> 4))
    }).collect()
}

fn cig_to(c: &Cig, out: &mut Vec<i32>) {
    out.push(c.len() as i32);
    for &(op, len) in c {
        let code = OPS.iter().position(|&o| o == op).unwrap() as u32;
        out.push(((len << 4) | code) as i32);
    }
}

fn is_clip(op: u8) -> bool { op == b'S' || op == b'H' }

/// ReadClipper.hardClipSoftClippedBases' remaining bases, for the layouts where they are just the
/// bases between the soft clips: H* S? core S? H*, the core free of clips and not starting or ending
/// with an indel next to a soft clip (ClippingOp would clip the indel too). None: let GATK do it.
fn core_bases(c: &Cig, read_len: usize) -> Option<(usize, usize)> {
    let mut a = 0;
    while a < c.len() && c[a].0 == b'H' { a += 1; }
    let mut b = c.len();
    while b > a && c[b - 1].0 == b'H' { b -= 1; }
    let (mut from, mut to) = (0usize, read_len);
    let left_s = a < b && c[a].0 == b'S';
    if left_s { from = c[a].1 as usize; a += 1; }
    let right_s = b > a && c[b - 1].0 == b'S';
    if right_s { to = read_len.checked_sub(c[b - 1].1 as usize)?; b -= 1; }
    if a >= b || c[a..b].iter().any(|e| is_clip(e.0) || e.1 == 0) { return None; }
    let indel = |op: u8| op == b'I' || op == b'D';
    if (left_s && indel(c[a].0)) || (right_s && indel(c[b - 1].0)) { return None; }
    if from >= to || sw::read_len(c) as usize != read_len { return None; }
    Some((from, to))
}

/// AlignmentUtils.readStartOnReferenceHaplotype
fn read_start_on_ref_hap(c: &Cig, start_on_hap: i64) -> Option<i64> {
    if start_on_hap == 0 { return Some(0); }
    let (mut refc, mut hapc) = (0i64, 0i64);
    for &(op, len) in c {
        if sw::consumes_ref(op) { refc += len as i64; }
        if sw::consumes_read(op) { hapc += len as i64; }
        if hapc >= start_on_hap {
            let excess = if sw::consumes_ref(op) { hapc - start_on_hap } else { 0 };
            return Some(refc - excess);
        }
    }
    None
}

/// AlignmentUtils.applyCigarToCigar, one run at a time instead of one base at a time (CigarBuilder
/// merges equal neighbours and moves a deletion before an insertion whether it gets one element of
/// length k or k elements of length 1, so the result is the same).
fn apply_cigar_to_cigar(c12: &Cig, c23: &Cig) -> Result<Cig, String> {
    fn class(op: u8) -> Option<usize> {
        match op { b'M' | b'=' | b'X' => Some(0), b'I' | b'S' => Some(1), b'D' => Some(2), _ => None }
    }
    // [op12 class][op23 class] -> (op13, advance12, advance23), GATK's cigarPairTransformers
    const T: [[(u8, u32, u32); 3]; 3] = [
        [(b'M', 1, 1), (b'I', 1, 1), (b'D', 0, 1)],
        [(b'I', 1, 0), (b'I', 1, 0), (b'I', 1, 0)],
        [(b'D', 1, 1), (0, 1, 1), (b'D', 0, 1)],
    ];
    let mut b = Builder::new();
    let (mut i12, mut i23, mut e12, mut e23) = (0usize, 0usize, 0u32, 0u32);
    while i12 < c12.len() && i23 < c23.len() {
        let (o12, l12) = c12[i12];
        let (o23, l23) = c23[i23];
        if l12 == 0 || l23 == 0 { return Err("zero-length CIGAR element".into()); }
        let (Some(x), Some(y)) = (class(o12), class(o23)) else {
            return Err(format!("No transformer for operators {} and {}", o12 as char, o23 as char));
        };
        let (op13, a12, a23) = T[x][y];
        let mut k = u32::MAX;
        if a12 > 0 { k = k.min(l12 - e12); }
        if a23 > 0 { k = k.min(l23 - e23); }
        if op13 != 0 { b.add(op13, k)?; }
        e12 += a12 * k;
        e23 += a23 * k;
        if e12 == l12 { i12 += 1; e12 = 0; }
        if e23 == l23 { i23 += 1; e23 = 0; }
    }
    Ok(b.make()?.0)
}

/// AlignmentUtils.appendClippedElementsFromCigarToCigar
fn append_clipped(core: &Cig, orig: &Cig) -> Cig {
    let mut first = 0usize;
    let mut last = orig.len() - 1;
    let mut out: Cig = Vec::with_capacity(core.len() + 4);
    while is_clip(orig[first].0) && first != last { out.push(orig[first]); first += 1; }
    out.extend_from_slice(core);
    let mut end: Cig = Vec::new();
    while is_clip(orig[last].0) && first != last { end.push(orig[last]); last -= 1; }
    end.reverse();
    out.extend(end);
    out
}

pub struct Hap<'a> { pub bases: &'a [u8], pub start_wrt_ref: i64, pub cigar: Cig }

/// createReadAlignedToRef for one read: Ok(Some((start, cigar))), Ok(None) for "keep the original",
/// Err for "let GATK do it" (GATK would take another path or throw).
fn one(read: &[u8], rc: &Cig, hap: &Hap, padded: &Cig, ref_hap: &[u8], ref_start: i64, p: &SwParams)
       -> Result<Option<(i64, Cig)>, String> {
    if hap.bases.is_empty() { return Err("empty haplotype".into()); }
    let Some((from, to)) = core_bases(rc, read.len()) else { return Err("clip layout".into()) };
    let core = &read[from..to];
    let soft = (read.len() - core.len()) as u32;
    let a = sw::align_raw(hap.bases, core, p, Overhang::SoftClip);
    if a.offset == -1 { return Ok(None); }
    let mut b = Builder::new();
    for &(op, len) in &a.cigar { b.add(op, len)?; }
    let swc = b.make()?.0;
    let off = a.offset as i64;
    let start_on_ref_hap = read_start_on_ref_hap(padded, off).ok_or("Cigar doesn't reach the read start")?;
    let start_on_ref = ref_start + hap.start_wrt_ref + start_on_ref_hap;
    let hap_to_ref = sw::trim_cigar_by_bases(padded, off, sw::read_len(padded) as i64 - 1)?.0;
    let read_to_ref = apply_cigar_to_cigar(&swc, &hap_to_ref)?;
    let (la, lead, _) = sw::left_align_indels(&read_to_ref, ref_hap, core, start_on_ref_hap)?;
    if sw::read_len(&la) + soft != read.len() as u32 { return Err("read length".into()); }
    Ok(Some((start_on_ref + lead as i64, append_clipped(&la, rc))))
}

/// ints: [nhap, nread, referenceStart, match, mismatch, open, extend, refHapLen,
///        per haplotype: len, alignmentStartHapwrtRef, ncig, cig...,
///        per read: hap index, len, ncig, cig...]; bytes: reference haplotype, haplotypes, reads.
/// Output per read: status (REALIGNED: then start, ncig, cig...; ORIGINAL; USE_GATK).
fn realign(ints: &[i32], bytes: &[u8], out: &mut Vec<i32>) -> Result<(), String> {
    let get = |i: usize| ints.get(i).copied().ok_or_else(|| "realign: short ints".to_string());
    let (nh, nr, ref_start) = (get(0)? as usize, get(1)? as usize, get(2)? as i64);
    let p = SwParams { w_match: get(3)?, w_mismatch: get(4)?, w_open: get(5)?, w_extend: get(6)? };
    let ref_len = get(7)? as usize;
    let mut i = 8;
    let mut bo = ref_len;
    let ref_hap = bytes.get(..ref_len).ok_or("realign: short bytes")?;
    let mut haps = Vec::with_capacity(nh);
    let mut padded = Vec::with_capacity(nh);
    for _ in 0..nh {
        let (len, st, nc) = (get(i)? as usize, get(i + 1)? as i64, get(i + 2)? as usize);
        let cigar = cig_from(ints.get(i + 3..i + 3 + nc).ok_or("realign: short ints")?)?;
        i += 3 + nc;
        // Haplotype.getConsolidatedPaddedCigar(1000): CigarBuilder (leading deletions dropped) + 1000M
        let mut b = Builder::new();
        for &(op, l) in &cigar { b.add(op, l)?; }
        b.add(b'M', 1000)?;
        padded.push(b.make().map(|x| x.0));
        haps.push(Hap { bases: bytes.get(bo..bo + len).ok_or("realign: short bytes")?, start_wrt_ref: st, cigar });
        bo += len;
    }
    for _ in 0..nr {
        let (h, len, nc) = (get(i)? as usize, get(i + 1)? as usize, get(i + 2)? as usize);
        let rc = cig_from(ints.get(i + 3..i + 3 + nc).ok_or("realign: short ints")?)?;
        i += 3 + nc;
        let read = bytes.get(bo..bo + len).ok_or("realign: short bytes")?;
        bo += len;
        let hap = haps.get(h).ok_or("realign: bad haplotype index")?;
        let r = match &padded[h] {
            Ok(pc) if !hap.cigar.is_empty() && !rc.is_empty() => one(read, &rc, hap, pc, ref_hap, ref_start, &p),
            _ => Err("haplotype".into()),
        };
        match r {
            Ok(Some((start, c))) => { out.push(REALIGNED); out.push(start as i32); cig_to(&c, out); }
            Ok(None) => out.push(ORIGINAL),
            Err(_) => out.push(USE_GATK),
        }
    }
    Ok(())
}

thread_local! { static OUT: RefCell<Vec<i32>> = const { RefCell::new(Vec::new()) }; }

/// FFI: see realign. *out stays valid until this thread's next call. Returns 0, or -2 after printing.
#[no_mangle]
pub extern "C" fn rs_realign(ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int, out: *mut *const i32,
                             len: *mut usize) -> c_int {
    let ints = if nints <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ints, nints as usize) } };
    let bytes = if nbytes <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(bytes, nbytes as usize) } };
    let t0 = std::time::Instant::now();
    let r = OUT.with(|o| {
        let mut o = o.borrow_mut();
        o.clear();
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| realign(ints, bytes, &mut o)));
        unsafe { *out = o.as_ptr(); *len = o.len(); }
        r
    });
    crate::asm::TIMES[14].fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    match r {
        Ok(Ok(())) => 0,
        Ok(Err(e)) => { eprintln!("scantk rs_realign: {}", e); -2 }
        Err(_) => { eprintln!("scantk rs_realign: panic"); -2 }
    }
}

/// createReadAlignedToRef for one read against one haplotype (the Rust-data path, stage 4): as `realign`'s
/// per-read step, haplotype padding included.
pub fn realign_read(read: &[u8], rc: &Cig, hap: &Hap, ref_hap: &[u8], ref_start: i64, p: &SwParams)
                    -> Result<Option<(i64, Cig)>, String> {
    let mut b = Builder::new();
    for &(op, l) in &hap.cigar { b.add(op, l)?; }
    b.add(b'M', 1000)?;
    let pc = b.make()?.0;
    if hap.cigar.is_empty() || rc.is_empty() { return Err("haplotype".into()); }
    one(read, rc, hap, &pc, ref_hap, ref_start, p)
}
