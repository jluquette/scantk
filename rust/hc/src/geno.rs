//! Stage 4: genotyping in Rust (docs/notes/rust-hc.md, "Stage 4 plan"). Piece 4a: haplotype event maps
//! (GATK 4.7.0.0 EventMap.fromHaplotype / addEvent / makeCompoundEvents).
use crate::asm::sw::{self, Cig, SwParams, Overhang, consumes_read, consumes_ref};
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
    pub fn is_indel(&self) -> bool { self.refb.len() != self.alt.len() }

    /// new Event(contig, start, Allele.create(ref, true), Allele.create(alt)): alleles upper-cased (htsjdk
    /// SimpleAllele), then Event.makeMinimalRepresentation (a shared suffix removed).
    pub fn new(start: i64, mut refb: Vec<u8>, mut alt: Vec<u8>) -> Result<Event, String> {
        refb.make_ascii_uppercase();
        alt.make_ascii_uppercase();
        if refb.len() == 1 || alt.len() == 1 || refb.last() != alt.last() {
            return Ok(Event { start, refb, alt });
        }
        if refb == alt { return Err("ref and alt alleles are identical".into()); }
        let mut k = 0;
        while k < refb.len().min(alt.len()) && refb[refb.len() - 1 - k] == alt[alt.len() - 1 - k] { k += 1; }
        refb.truncate(refb.len() - k);
        alt.truncate(alt.len() - k);
        Ok(Event { start, refb, alt })
    }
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
                        out.push(Event::new(ref_start + rp as i64 - 1, vec![rb], ins)?);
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
                        out.push(Event::new(ref_start + rp as i64 - 1, del, vec![rb])?);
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
                    out.push(Event::new(ref_start + (rp + s) as i64, r[s..=e].to_vec(), a[s..=e].to_vec())?);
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
            Event::new(snp.start, snp.refb.clone(), alt)
        } else {
            Event::new(snp.start, indel.refb.clone(), snp.alt.clone())
        }
    } else {
        let ok = (e1.is_simple_deletion() && e2.is_simple_insertion()) || (e1.is_simple_insertion() && e2.is_simple_deletion());
        if !ok { return Err("Can only merge single insertion with deletion (or vice versa)".into()); }
        let (ins, del) = if e1.is_simple_insertion() { (e1, e2) } else { (e2, e1) };
        Event::new(e1.start, del.refb.clone(), ins.alt.clone())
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

// ---- 4b: variation events and AssemblyRegionTrimmer ----

/// AssemblyResultSet.getVariationEvents + callRegion's additions: every haplotype's events, then the given
/// alleles, in a TreeSet ordered by HAPLOTYPE_EVENT_COMPARATOR (start, ref length, alt bases); the first
/// event added under a key is kept.
pub fn variation_events(maps: &[Vec<Event>], given: &[Event]) -> Vec<Event> {
    let mut m: std::collections::BTreeMap<(i64, usize, Vec<u8>), Event> = std::collections::BTreeMap::new();
    for e in maps.iter().flatten().chain(given.iter()) {
        m.entry((e.start, e.refb.len(), e.alt.clone())).or_insert_with(|| e.clone());
    }
    m.into_values().collect()
}

/// GATKVariantContextUtils.findRepeatedSubstring: the shortest unit the bases are whole copies of
/// (1 for empty input, whose unit is then a zero byte).
fn repeated_substring(b: &[u8]) -> usize {
    for rl in 1..=b.len() {
        if (rl..b.len()).step_by(rl).all(|st| st + rl <= b.len() && b[st..st + rl] == b[..rl]) { return rl; }
    }
    if b.is_empty() { 1 } else { b.len() }
}

/// findNumberOfRepetitions(unit, s, leadingRepeats = true): whole copies of unit at s's start.
fn leading_repeats(unit: &[u8], s: &[u8]) -> i64 {
    let mut n = 0;
    let mut st = 0;
    while st + unit.len() <= s.len() {
        if s[st..st + unit.len()] != *unit { break; }
        n += 1;
        st += unit.len();
    }
    n
}

/// TandemRepeat.getNumTandemRepeatUnits(ReferenceContext, Event) reduced to what the trimmer uses:
/// Some(most repeats * unit length), or None (not a tandem expansion of the context).
fn tandem_span(e: &Event, ctx: &[u8], ctx_start: i64) -> Result<Option<i64>, String> {
    if e.alt.len() == e.refb.len() { return Ok(None); }
    let si = e.start + 1 - ctx_start;
    if si < 0 || si as usize > ctx.len() { return Err(format!("tandem repeat: event at {} outside the reference window", e.start)); }
    let rem = &ctx[si as usize..];
    let (r, a) = (&e.refb[1..], &e.alt[1..]);
    let long = if a.len() > r.len() { a } else { r };
    let ul = repeated_substring(long);
    let mut unit = long[..ul.min(long.len())].to_vec();
    unit.resize(ul, 0);
    let in_ref = leading_repeats(&unit, r);
    let cat = |x: &[u8]| { let mut v = x.to_vec(); v.extend_from_slice(rem); v };
    let c0 = leading_repeats(&unit, &cat(r)) - in_ref;
    let c1 = leading_repeats(&unit, &cat(a)) - in_ref;
    if c0 == 0 || c1 == 0 { return Ok(None); }
    Ok(Some(c0.max(c1) * ul as i64))
}

pub struct TrimArgs { pub snp_pad: i64, pub indel_pad: i64, pub str_pad: i64 }

/// AssemblyRegionTrimmer.trim (non-legacy): None if no event overlaps the region, else
/// (variantSpan, paddedVariantSpan) as inclusive 1-based intervals.
pub fn trim_spans(events: &[Event], region: (i64, i64), padded: (i64, i64), ctx: &[u8], ctx_start: i64, a: &TrimArgs)
        -> Result<Option<((i64, i64), (i64, i64))>, String> {
    let ev: Vec<&Event> = events.iter().filter(|e| e.start <= region.1 && e.end() >= region.0).collect();
    if ev.is_empty() { return Ok(None); }
    let mut min_start = ev.iter().map(|e| e.start).min().unwrap();
    let mut max_end = ev.iter().map(|e| e.end()).max().unwrap();
    let variant = (min_start.max(region.0), max_end.min(region.1));
    for e in &ev {
        let mut pad = a.snp_pad;
        if e.is_indel() {
            pad = match tandem_span(e, ctx, ctx_start)? { Some(l) => a.str_pad + l, None => a.indel_pad };
        }
        min_start = min_start.min((e.start - pad).max(1));
        max_end = max_end.max(e.end() + pad);
    }
    let pv = (min_start.max(padded.0), max_end.min(padded.1));
    if pv.0 > pv.1 || pv.0 > variant.0 || pv.1 < variant.1 { return Err("the padded span must include the variant span".into()); }
    Ok(Some((variant, pv)))
}

// ---- 4b: AssemblyResultSet.trimTo and addGivenAlleles ----

/// A haplotype as AssemblyResultSet holds it.
#[derive(Clone, Debug)]
pub struct Hap { pub bases: Vec<u8>, pub cig: Cig, pub st: i64, pub is_ref: bool, pub loc: (i64, i64), pub score: f64 }

/// Double.compare
fn jcmp(a: f64, b: f64) -> std::cmp::Ordering {
    let key = |x: f64| { let b = if x.is_nan() { 0x7ff8000000000000u64 as i64 } else { x.to_bits() as i64 }; if b < 0 { b ^ i64::MAX } else { b } };
    key(a).cmp(&key(b))
}

/// AlignmentUtils.getBasesCoveringRefInterval(refStart, refEnd, bases, 0, cigar); None: the interval starts
/// or ends in a deletion.
fn bases_covering(rs: i64, re: i64, bases: &[u8], cig: &Cig) -> Result<Option<Vec<u8>>, String> {
    if rs < 0 || re < rs { return Err(format!("Bad start {} and/or stop {}", rs, re)); }
    if bases.len() as u32 != sw::read_len(cig) { return Err("Mismatch in length between reference bases and cigar length".into()); }
    let (mut rp, mut bp, mut bs, mut be) = (0i64, 0i64, -1i64, -1i64);
    'outer: for &(op, len) in cig {
        match op {
            b'I' => bp += len as i64,
            b'M' | b'X' | b'=' => {
                for _ in 0..len {
                    if rp == rs { bs = bp; }
                    if rp == re { be = bp; break 'outer; }
                    rp += 1;
                    bp += 1;
                }
            }
            b'D' => {
                for _ in 0..len {
                    if rp == re || rp == rs { return Ok(None); }
                    rp += 1;
                }
            }
            _ => return Err(format!("Unsupported operator {}", op as char)),
        }
    }
    if bs == -1 || be == -1 { return Err(format!("Never found start {} or stop {}", bs, be)); }
    Ok(Some(bases[bs as usize..=be as usize].to_vec()))
}

/// Haplotype.setCigar: CigarBuilder(false), and the read length must be the haplotype's.
fn set_cigar(c: &[(u8, u32)], n: usize) -> Result<Cig, String> {
    let mut b = sw::Builder::keep();
    for &(op, l) in c { b.add(op, l)?; }
    let (c, _, _) = b.make()?;
    if sw::read_len(&c) as usize != n { return Err("Read length not equal to the read length of the cigar".into()); }
    Ok(c)
}

/// Haplotype.trim(span, ignoreRefState = true): bases, cigar and alignment start, or None.
fn hap_trim(h: &Hap, span: (i64, i64)) -> Result<Option<(Vec<u8>, Cig, i64)>, String> {
    if !(h.loc.0 <= span.0 && span.1 <= h.loc.1) { return Err("Can only trim a Haplotype to a containing span".into()); }
    let ns = span.0 - h.loc.0;
    let ne = ns + span.1 - span.0;
    let nb = match bases_covering(ns, ne, &h.bases, &h.cig)? { Some(b) if !b.is_empty() => b, _ => return Ok(None) };
    let (nc, _, _) = sw::trim_cigar_by_reference(&h.cig, ns, ne)?;
    let lead = !consumes_ref(nc[0].0);
    let trail = !consumes_ref(nc[nc.len() - 1].0);
    let (first, last) = (lead as usize, nc.len() - trail as usize);
    if last <= first { return Ok(None); }
    let c = set_cigar(&nc[first..last], nb.len())?;
    Ok(Some((nb, c, ns + h.st)))
}

/// AssemblyResultSet.trimTo(region with padded span `span`): the trimmed haplotypes in SIZE_AND_BASE_ORDER,
/// each reference if its kept original was.
pub fn trim_to(haps: &[Hap], span: (i64, i64)) -> Result<Vec<Hap>, String> {
    let mut m: std::collections::HashMap<Vec<u8>, Hap> = std::collections::HashMap::new();
    for h in haps {
        match hap_trim(h, span)? {
            Some((b, c, st)) => {
                let t = Hap { bases: b.clone(), cig: c, st, is_ref: h.is_ref, loc: span, score: h.score };
                if m.contains_key(&b) {
                    if h.is_ref { m.insert(b, t); }
                } else {
                    m.insert(b, t);
                }
            }
            None if h.is_ref => return Err("trimming eliminates the reference haplotype".into()),
            None => {}
        }
    }
    let mut v: Vec<Hap> = m.into_values().collect();
    v.sort_by(|a, b| a.bases.len().cmp(&b.bases.len()).then_with(|| a.bases.cmp(&b.bases)));
    if !v.iter().any(|h| h.is_ref) { return Err("missing reference haplotype in the trimmed set".into()); }
    Ok(v)
}

/// ReadUtils.getReadIndexForReferenceCoordinate(alignmentStart, cigar, refCoord)
fn read_index_for_ref(start: i64, cig: &Cig, coord: i64) -> Option<(i64, u8)> {
    if coord < start { return None; }
    let (mut lr, mut lf) = (0i64, start);
    for &(op, len) in cig {
        let (fr, ff) = (lr, lf);
        lr += if consumes_read(op) { len as i64 } else { 0 };
        lf += if consumes_ref(op) || op == b'S' { len as i64 } else { 0 };
        if ff <= coord && coord < lf {
            return Some((fr + if consumes_read(op) { coord - ff } else { 0 }, op));
        }
    }
    None
}

/// Haplotype.insertAllele(ref, alt, location): the new bases, or None.
fn insert_allele(h: &Hap, refa: &[u8], alt: &[u8], at: i64) -> Option<Vec<u8>> {
    if refa.len() > alt.len() && at == h.loc.0 - 1 {
        let d = refa.len() - alt.len();
        return if d > h.bases.len() { None } else { Some(h.bases[d..].to_vec()) };
    }
    let (i, op) = read_index_for_ref(h.loc.0, &h.cig, at)?;
    if !consumes_read(op) { return None; }
    let i = i as usize;
    if i + refa.len() > h.bases.len() { return None; }
    let mut v = h.bases[..i].to_vec();
    v.extend_from_slice(alt);
    v.extend_from_slice(&h.bases[i + refa.len()..]);
    Some(v)
}

/// AssemblyResultSet.isSymbolic for a given allele's alt.
fn symbolic(alt: &[u8]) -> bool {
    alt.is_empty() || alt == b"." || alt == b"*" || alt.iter().any(|&b| matches!(b, b'<' | b'>' | b'[' | b']'))
        || (alt.len() > 1 && (alt[0] == b'.' || alt[alt.len() - 1] == b'.'))
}

/// AssemblyResultSet.addGivenAlleles (NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO = 5).
pub fn add_given(haps: &mut Vec<Hap>, given: &[Event], refb: &[u8], ref_start: i64, max_mnp: i64, p: &SwParams) -> Result<(), String> {
    if given.is_empty() { return Ok(()); }
    let maps: Vec<Vec<Event>> = haps.iter().map(|h| event_map(&h.bases, &h.cig, h.st, refb, ref_start, max_mnp))
        .collect::<Result<_, _>>()?;
    let mut base: Vec<usize> = (0..haps.len()).collect();
    base.sort_by(|&a, &b| haps[b].is_ref.cmp(&haps[a].is_ref).then_with(|| jcmp(haps[b].score, haps[a].score)));
    base.truncate(5);
    let rh = haps.iter().find(|h| h.is_ref).ok_or("no reference haplotype")?.clone();
    for g in given {
        if maps.iter().flatten().any(|e| e == g) || symbolic(&g.alt) { continue; }
        for &bi in &base {
            if maps[bi].iter().any(|e| e.start <= g.end() && g.start <= e.end()) { continue; }
            let nb = match insert_allele(&haps[bi], &g.refb, &g.alt, g.start) { Some(b) => b, None => continue };
            let c = sw::calculate_cigar(&rh.bases, &nb, p, Overhang::Indel)?.ok_or("calculateCigar: SW failure")?;
            let c = set_cigar(&c, nb.len())?;
            if haps.iter().any(|h| !h.is_ref && h.bases == nb) { continue; }
            haps.push(Hap { bases: nb, cig: c, st: rh.st, is_ref: false, loc: rh.loc, score: f64::NAN });
        }
    }
    Ok(())
}

// ---- 4d (i): merged alleles and the allele -> haplotype map at each event start ----

/// EventMap.getOverlappingEvents(loc) (events in start order).
fn overlapping(m: &[Event], loc: i64) -> Vec<&Event> {
    let v: Vec<&Event> = m.iter().filter(|e| e.start <= loc && e.end() >= loc).collect();
    if v.iter().any(|e| e.is_simple_insertion()) {
        v.into_iter().filter(|e| !(e.is_simple_deletion() && e.end() == loc)).collect()
    } else { v }
}

pub const SPAN_DEL: &[u8] = b"*";

/// One event start's genotyping alleles: the reference allele, the alternates in merge order (span
/// deletion "*" included), and per allele (the map's key order: reference, non-symbolic alternates, then
/// "*" if first added by a haplotype) the haplotype indices.
pub struct Site { pub loc: i64, pub refa: Vec<u8>, pub alts: Vec<Vec<u8>>, pub map: Vec<(Vec<u8>, bool, Vec<usize>)> }

/// GATKVariantContextUtils.createAlleleMapping for one alternate: extended by the longer reference's
/// extra bases ("*" unchanged).
fn extend(alt: &[u8], refa: &[u8], inref: usize) -> Vec<u8> {
    if alt == SPAN_DEL { return alt.to_vec(); }
    let mut v = alt.to_vec();
    v.extend_from_slice(&refa[inref..]);
    v.make_ascii_uppercase();
    v
}

/// assignGenotypeLikelihoods' loop head for every event start in [win.0, win.1]: getVariantsFromActiveHaplotypes
/// (spanning events included), replaceSpanDels, makeMergedVariantContext (simpleMerge: longest reference,
/// alleles extended to it, reference first), createAlleleMapper (emitSpanningDels).
pub fn sites(maps: &[Vec<Event>], refb: &[u8], ref_start: i64, win: (i64, i64)) -> Result<Vec<Site>, String> {
    let starts: std::collections::BTreeSet<i64> = maps.iter().flatten().map(|e| e.start).collect();
    let mut out = Vec::new();
    for &loc in &starts {
        if loc < win.0 || loc > win.1 { continue; }
        // getVariantsFromActiveHaplotypes: distinct events (start, ref, alt) in first-seen order
        let mut evs: Vec<&Event> = Vec::new();
        for m in maps {
            for e in overlapping(m, loc) {
                if !evs.iter().any(|x| x.start == e.start && x.refb == e.refb && x.alt == e.alt) { evs.push(e); }
            }
        }
        if evs.is_empty() { continue; }
        let rb = *refb.get((loc - ref_start) as usize).ok_or("site outside the reference")?;
        // replaceSpanDels: (ref, alt) per variant context
        let vcs: Vec<(Vec<u8>, Vec<u8>)> = evs.iter().map(|e| if e.start == loc { (e.refb.clone(), e.alt.clone()) }
            else { (vec![rb.to_ascii_uppercase()], SPAN_DEL.to_vec()) }).collect();
        // determineReferenceAllele
        let mut refa: Vec<u8> = Vec::new();
        for (r, _) in &vcs {
            if refa.is_empty() || refa.len() < r.len() { refa = r.clone(); }
            else if r.len() == refa.len() && *r != refa { return Err(format!("inconsistent reference alleles at {}", loc)); }
        }
        // alleles in LinkedHashSet order (the reference is moved first by VariantContext)
        let mut alts: Vec<Vec<u8>> = Vec::new();
        for (r, a) in &vcs {
            let x = if *r == refa { a.clone() } else { extend(a, &refa, r.len()) };
            if !alts.contains(&x) { alts.push(x); }
        }
        // createAlleleMapper
        let mut map: Vec<(Vec<u8>, bool, Vec<usize>)> = vec![(refa.clone(), true, Vec::new())];
        for a in &alts { if !symbolic(a) || a == SPAN_DEL { map.push((a.clone(), false, Vec::new())); } }
        for (hi, m) in maps.iter().enumerate() {
            let ov = overlapping(m, loc);
            if ov.is_empty() { map[0].2.push(hi); continue; }
            for e in ov {
                if e.start == loc {
                    let key = if e.refb.len() == refa.len() { e.alt.clone() }
                        else if e.refb.len() < refa.len() { extend(&e.alt, &refa, e.refb.len()) }
                        else { continue };
                    if let Some(k) = map.iter_mut().skip(1).find(|k| k.0 == key) { k.2.push(hi); }
                } else {
                    match map.iter_mut().skip(1).find(|k| k.0 == SPAN_DEL) {
                        Some(k) => k.2.push(hi),
                        None => map.push((SPAN_DEL.to_vec(), false, vec![hi])),
                    }
                    break;
                }
            }
        }
        out.push(Site { loc, refa, alts, map });
    }
    Ok(out)
}

/// 4d (i) check. ints: [nhap, refStart, maxMnp, refLen, winStart, winEnd, per haplotype: len, alignStart,
/// ncig, cig...]; bytes: reference, haplotypes. Output per site: loc, nalts, ref length, ref bases, per alt:
/// length, bases; nmap, per entry: length, bases, n, haplotype indices. [-1]: GATK would throw.
fn sites_ffi(ints: &[i32], bytes: &[u8], out: &mut Vec<i32>) -> Result<(), String> {
    let get = |i: usize| ints.get(i).copied().ok_or_else(|| "sites: short ints".to_string());
    let (nh, ref_start, max_mnp, rl) = (get(0)? as usize, get(1)? as i64, get(2)? as i64, get(3)? as usize);
    let win = (get(4)? as i64, get(5)? as i64);
    let refb = bytes.get(..rl).ok_or("sites: short bytes")?;
    let (mut i, mut bo) = (6usize, rl);
    let haps = read_haps(ints, bytes, &mut i, &mut bo, nh)?;
    let mut maps = Vec::with_capacity(nh);
    for (h, st, cig) in &haps {
        match event_map(h, cig, *st, refb, ref_start, max_mnp) { Ok(m) => maps.push(m), Err(_) => { out.push(-1); return Ok(()); } }
    }
    let ss = match sites(&maps, refb, ref_start, win) { Ok(s) => s, Err(_) => { out.push(-1); return Ok(()); } };
    let put = |o: &mut Vec<i32>, b: &[u8]| { o.push(b.len() as i32); o.extend(b.iter().map(|&x| x as i32)); };
    for st in &ss {
        out.push(st.loc as i32);
        out.push(st.alts.len() as i32);
        put(out, &st.refa);
        for a in &st.alts { put(out, a); }
        out.push(st.map.len() as i32);
        for (a, _, hs) in &st.map {
            put(out, a);
            out.push(hs.len() as i32);
            out.extend(hs.iter().map(|&h| h as i32));
        }
    }
    Ok(())
}

/// FFI: see sites_ffi.
#[no_mangle]
pub extern "C" fn rs_sites(ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int, out: *mut *const i32,
                           len: *mut usize) -> c_int {
    ffi("rs_sites", sites_ffi, ints, nints, bytes, nbytes, out, len)
}

// ---- 4d (ii)-(iii): marginal likelihoods, <NON_REF>, genotype likelihoods and PLs ----

/// GATK's MathUtils.JacobianLogTable, bit-identical to HotSpot's (see rust/hc/tools/README.md).
pub(crate) fn jacobian() -> &'static [f64] {
    static T: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let d = include_bytes!("jacobian_delta.bin");
        (0..=80000usize).map(|k| {
            let r = (1.0 + 10f64.powf(-(k as f64) * 0.0001)).log10();
            f64::from_bits((r.to_bits() as i64 + d[k] as i8 as i64) as u64)
        }).collect()
    })
}

/// MathUtils.approximateLog10SumLog10(a, b)
pub(crate) fn approx_sum2(a: f64, b: f64) -> f64 {
    if a > b { return approx_sum2(b, a); }
    if a == f64::NEG_INFINITY { return b; }
    let diff = b - a;
    const INV_STEP: f64 = 1.0 / 0.0001;
    if diff < 8.0 {
        let x = diff * INV_STEP;
        let i = if x > 0.0 { (x + 0.5) as i32 } else { (x - 0.5) as i32 };
        b + jacobian()[i as usize]
    } else { b + 0.0 }
}

/// Math.max (NaN if either is NaN)
fn jmax(a: f64, b: f64) -> f64 { if a.is_nan() || b.is_nan() { f64::NAN } else if a >= b { if a == 0.0 && b == 0.0 && a.is_sign_negative() { b } else { a } } else { b } }

/// (int) Math.round(Math.min(x, Integer.MAX_VALUE))
pub fn pl_round(x: f64) -> i32 {
    let m = if x.is_nan() { f64::NAN } else if x < i32::MAX as f64 { x } else { i32::MAX as f64 };
    if m.is_nan() { return 0; }
    let f = m.floor();
    let r = if m - f >= 0.5 { f + 1.0 } else { f };
    (r as i64) as i32
}

/// GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods, ploidy 2 (lk: [allele][read]).
pub fn genotype_gls(lk: &[Vec<f64>], nreads: usize) -> Vec<f64> {
    let n = lk.len();
    let log10_2 = 2f64.log10();
    let mut out = Vec::with_capacity(n * (n + 1) / 2);
    for b in 0..n {
        for a in 0..=b {
            if a == b {
                let mut s = 0.0;
                for r in 0..nreads { s += lk[a][r]; }
                out.push(s);
            } else {
                let mut s = 0.0;
                for r in 0..nreads { s += approx_sum2(lk[a][r] + 0.0, lk[b][r] + 0.0); }
                out.push(s - nreads as f64 * log10_2);
            }
        }
    }
    out
}

/// htsjdk GenotypeLikelihoods.getAsPLs
pub fn gls_to_pls(gl: &[f64]) -> Vec<i32> {
    let mut adj = f64::NEG_INFINITY;
    for &l in gl { adj = jmax(adj, l); }
    gl.iter().map(|&g| pl_round(-10.0 * (g - adj))).collect()
}

/// Apache commons-math3 Median (Percentile 50, LEGACY estimation) of v.
fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 { return f64::NAN; }
    if n == 1 { return v[0]; }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let pos = 50.0 * (n as f64 + 1.0) / 100.0;
    let fpos = pos.floor();
    let ip = fpos as usize;
    let dif = pos - fpos;
    if pos < 1.0 { return v[0]; }
    if pos >= n as f64 { return v[n - 1]; }
    let (lo, hi) = (v[ip - 1], v[ip]);
    lo + dif * (hi - lo)
}

/// One sample's reads for genotyping: realigned [start, end] and the read x haplotype log10 likelihoods.
/// With Rust's own reads (4d (vi)) also the reads themselves for the annotations (4e): the realigned kept
/// reads (parallel to span) and the reads filterNonPassingReads removed.
pub struct SampleLk {
    pub span: Vec<(i64, i64)>, pub lk: Vec<Vec<f64>> /* [hap][read] */,
    pub reads: Vec<crate::annot::ARead>, pub filt: Vec<crate::annot::ARead>,
    pub wreads: Vec<crate::refconf::WRead>,   // the realigned reads themselves (4f: reference records)
}

/// For one site and sample: marginalize (max over the allele's haplotypes), keep reads overlapping
/// [s0, s1], optionally add <NON_REF> (AlleleLikelihoods.updateNonRefAlleleLikelihoods) and return
/// (reads kept, PLs).
pub fn site_pls(site: &Site, smp: &SampleLk, s0: i64, s1: i64, non_ref: bool) -> (usize, Vec<i32>) {
    let (keep, lk) = site_lk(site, smp, s0, s1, non_ref);
    (keep.len(), gls_to_pls(&genotype_gls(&lk, keep.len())))
}

/// site_pls' reads kept (indices into smp) and their allele likelihoods [allele][read] (<NON_REF> last).
pub fn site_lk(site: &Site, smp: &SampleLk, s0: i64, s1: i64, non_ref: bool) -> (Vec<usize>, Vec<Vec<f64>>) {
    let keep: Vec<usize> = (0..smp.span.len()).filter(|&r| smp.span[r].0 <= s1 && s0 <= smp.span[r].1).collect();
    let mut lk: Vec<Vec<f64>> = site.map.iter().map(|(_, _, hs)| keep.iter().map(|&r| {
        let mut m = f64::NEG_INFINITY;
        let mut any = false;
        for &h in hs { m = if any { jmax(m, smp.lk[h][r]) } else { smp.lk[h][r] }; any = true; }
        m
    }).collect()).collect();
    if non_ref {
        let na = lk.len() + 1;
        let mut nr = vec![f64::NEG_INFINITY; keep.len()];
        for r in 0..keep.len() {
            let mut best = lk[0][r];
            for a in 1..lk.len() { if lk[a][r] > best { best = lk[a][r]; } }
            if f64::NEG_INFINITY > best { best = f64::NEG_INFINITY; }
            let mut q: Vec<f64> = (0..lk.len()).map(|a| lk[a][r]).filter(|&x| x < best && !x.is_nan()).collect();
            let m = median(&mut q);
            nr[r] = if !m.is_nan() { m } else if na - 1 <= 1 { f64::NAN } else { best };
        }
        lk.push(nr);
    }
    (keep, lk)
}

/// AlleleLikelihoods.updateNonRefAlleleLikelihoods(callAlleles): in lk ([allele][read], <NON_REF> last),
/// the <NON_REF> likelihood becomes the median of the call's other alleles' likelihoods below the read's best.
pub fn update_non_ref(lk: &mut [Vec<f64>], in_call: &[bool]) {
    let na = lk.len();
    let nr_i = na - 1;
    let nreads = if na > 0 { lk[0].len() } else { 0 };
    for r in 0..nreads {
        // searchBestAllele(canBeReference, no priorities): the first maximum
        let mut best = lk[0][r];
        for a in 1..na { if lk[a][r] > best { best = lk[a][r]; } }
        let mut q: Vec<f64> = (0..na).filter(|&a| a != nr_i && in_call[a]).map(|a| lk[a][r])
            .filter(|&x| x < best && !x.is_nan()).collect();
        let m = median(&mut q);
        lk[nr_i][r] = if !m.is_nan() { m } else if na - 1 <= 1 { f64::NAN } else { best };
    }
}

// ---- 4d (iv): GenotypingEngine.calculateGenotypes (ploidy 2) ----

pub const NON_REF: &[u8] = b"<NON_REF>";

/// htsjdk Allele.isSymbolic for an allele's bases.
fn hts_symbolic(a: &[u8]) -> bool {
    a.len() > 1 && (a[0] == b'<' || a[a.len() - 1] == b'>' || a.iter().any(|&b| b == b'[' || b == b']')
        || a[0] == b'.' || a[a.len() - 1] == b'.')
}

/// htsjdk Allele.length: 0 for symbolic alleles.
fn allele_len(a: &[u8]) -> usize { if hts_symbolic(a) { 0 } else { a.len() } }

/// Diploid genotypes in GATK's likelihood index order: (a, b), a <= b, index b(b+1)/2 + a.
pub fn diploid(n: usize) -> Vec<(usize, usize)> {
    let mut v = Vec::with_capacity(n * (n + 1) / 2);
    for b in 0..n { for a in 0..=b { v.push((a, b)); } }
    v
}
pub fn gidx(a: usize, b: usize) -> usize { let (a, b) = if a <= b { (a, b) } else { (b, a) }; b * (b + 1) / 2 + a }

/// Math.min(a, b)
fn jmin(a: f64, b: f64) -> f64 {
    if a.is_nan() { return a; }
    if a == 0.0 && b == 0.0 && b.is_sign_negative() { return b; }
    if a <= b { a } else { b }
}

/// MathUtils.maxElementIndex (first maximum)
fn max_index(v: &[f64]) -> usize {
    let mut m = 0;
    for i in 1..v.len() { if v[i] > v[m] { m = i; } }
    m
}

/// MathUtils.log10SumLog10(a, b)
fn log10_sum2(a: f64, b: f64) -> f64 {
    if a > b { a + (1.0 + 10f64.powf(b - a)).log10() } else { b + (1.0 + 10f64.powf(a - b)).log10() }
}

/// MathUtils.log10SumLog10(double[])
fn log10_sum(v: &[f64]) -> Result<f64, String> {
    if v.is_empty() { return Ok(f64::NEG_INFINITY); }
    let mi = max_index(v);
    let mx = v[mi];
    if mx == f64::NEG_INFINITY { return Ok(mx); }
    let mut s = 1.0;
    for (i, &x) in v.iter().enumerate() {
        if i == mi || x == f64::NEG_INFINITY { continue; }
        s += 10f64.powf(x - mx);
    }
    if s.is_nan() || s == f64::INFINITY { return Err("log10SumLog10: non-finite".into()); }
    Ok(mx + if s != 1.0 { s.log10() } else { 0.0 })
}

/// MathUtils.log10OneMinusPow10 (NaturalLogUtils.log1mexp)
fn log10_one_minus_pow10(a: f64) -> f64 {
    if a > 0.0 { return f64::NAN; }
    if a == 0.0 { return f64::NEG_INFINITY; }
    let b = a * 10f64.ln();
    let l = if b < 0.5f64.ln() { (-b.exp()).ln_1p() } else { (-b.exp_m1()).ln() };
    l * (1.0 / 10f64.ln())
}

/// Genotyping settings (GenotypeCalculationArgumentCollection, StandardCallerArgumentCollection, HC's
/// reference-confidence mode).
#[derive(Clone)]
pub struct CallArgs {
    pub snp_het: f64, pub indel_het: f64, pub het_sd: f64, pub std_conf: f64,
    pub all_pls: bool, pub emit_all_active: bool, pub emit_all_confident: bool, pub keep_all: bool,
    pub max_alt: usize, pub contig: i32,
}

/// AFCalculationResult
struct AfResult { mle: Vec<i32> /* per alt */, p_no_var: f64, p_absent: Vec<f64> /* per allele, [0] unused */ }

/// AlleleFrequencyCalculator.calculate for diploid samples with likelihoods (gls: per sample, PL/-10).
fn af_calc(alleles: &[Vec<u8>], gls: &[Vec<f64>], a: &CallArgs) -> Result<AfResult, String> {
    let n = alleles.len();
    let pairs = diploid(n);
    let ref_pc = a.snp_het / (a.het_sd * a.het_sd);
    let (snp_pc, indel_pc) = (a.snp_het * ref_pc, a.indel_het * ref_pc);
    let rl = alleles[0].len();
    let prior: Vec<f64> = alleles.iter().enumerate()
        .map(|(i, x)| if i == 0 { ref_pc } else if allele_len(x) == rl { snp_pc } else { indel_pc }).collect();
    let comb_het = std::f64::consts::LN_2 * std::f64::consts::LOG10_E;
    let log10_2 = 2f64.log10();
    let post = |f: &[f64], gl: &[f64]| -> Result<Vec<f64>, String> {
        let mut p: Vec<f64> = pairs.iter().enumerate().map(|(k, &(x, y))| if x == y { 0.0 + gl[k] + (0.0 + 2.0 * f[x]) }
            else { comb_het + gl[k] + ((0.0 + f[x]) + f[y]) }).collect();
        let s = log10_sum(&p)?;
        for x in p.iter_mut() { *x -= s; }
        Ok(p)
    };
    let mut counts = vec![0.0f64; n];
    let flat = -(n as f64).log10();
    let mut f = vec![flat; n];
    loop {
        let mut r = vec![f64::NEG_INFINITY; n];
        for gl in gls {
            let p = post(&f, gl)?;
            for (k, &(x, y)) in pairs.iter().enumerate() {
                if x == y { r[x] = log10_sum2(r[x], p[k] + log10_2); }
                else { r[x] = log10_sum2(r[x], p[k] + 0.0); r[y] = log10_sum2(r[y], p[k] + 0.0); }
            }
        }
        let newc: Vec<f64> = r.iter().map(|&x| 10f64.powf(x)).collect();
        let mut d = (counts[0] - newc[0]).abs();
        for i in 1..n { d = jmax(d, (counts[i] - newc[i]).abs()); }
        counts = newc;
        let pc: Vec<f64> = (0..n).map(|i| prior[i] + counts[i]).collect();
        let mut sum = 0.0;
        for &x in &pc { sum += x; }
        f = pc.iter().map(|&x| (x / sum).log10()).collect();
        if !(d > 0.1) { break; }
    }
    let sd = alleles.iter().position(|x| x == SPAN_DEL);
    let mut p0 = vec![0.0f64; n];
    let mut pnv = 0.0f64;
    for gl in gls {
        let p = post(&f, gl)?;
        match sd {
            None => pnv += p[0],
            Some(s) => pnv += jmin(0.0, log10_sum(&[p[0], p[gidx(0, s)], p[gidx(s, s)]])?),
        }
        if n == 2 && sd.is_none() { continue; }
        let mut bufs: Vec<Vec<f64>> = vec![Vec::new(); n];
        for (k, &(x, y)) in pairs.iter().enumerate() {
            for (al, b) in bufs.iter_mut().enumerate() { if al != x && al != y { b.push(p[k]); } }
        }
        for al in 0..n { p0[al] += jmin(0.0, log10_sum(&bufs[al])?); }
    }
    if n == 2 && sd.is_none() { p0[1] = pnv; }
    Ok(AfResult { mle: (1..n).map(|i| pl_round(counts[i])).collect(), p_no_var: pnv, p_absent: p0 })
}

/// AlleleSubsettingUtils: likelihoods of the kept alleles' genotypes (keep: increasing indices, 0 first),
/// scaled to a maximum of 0.
fn subset_gls(gl: &[f64], keep: &[usize]) -> Vec<f64> {
    let mut v: Vec<f64> = diploid(keep.len()).iter().map(|&(x, y)| gl[gidx(keep[x], keep[y])]).collect();
    let mut mx = v[0];
    for &x in &v[1..] { mx = jmax(mx, x); }
    for x in v.iter_mut() { *x -= mx; }
    v
}

/// htsjdk GenotypeLikelihoods.getGQLog10FromLikelihoods for the best genotype.
fn gq_log10(i: usize, lk: &[f64]) -> Result<f64, String> {
    let mut q = f64::NEG_INFINITY;
    for (j, &x) in lk.iter().enumerate() { if j != i && x >= q { q = x; } }
    let q = lk[i] - q;
    if q < 0.0 { return Err("GQ of a genotype that is not the best".into()); }
    Ok(-1.0 * q)
}

/// AssemblyBasedCallerUtils.allelesAreConsistent
fn consistent(r1: &[u8], a1: &[u8], r2: &[u8], a2: &[u8]) -> bool {
    if hts_symbolic(a1) || hts_symbolic(a2) { return false; }
    let (l1, l2) = (allele_len(a1), allele_len(a2));
    (l1 as i64 - allele_len(r1) as i64) == (l2 as i64 - allele_len(r2) as i64)
        && if l1 < l2 { a1 == &a2[..l1] } else { a2 == &a1[..l2] }
}

/// One called site: output alleles (indices into the site's alleles, reference first), log10 of the
/// error probability (QUAL/-10), LowQual, per sample (GT allele indices into the output alleles, -1 for
/// no-call; GQ; PLs), MLEAC and MLEAF.
pub struct Call {
    pub alleles: Vec<usize>, pub log10_err: f64, pub low_qual: bool,
    pub gts: Vec<(i32, i32, i32, Vec<i32>)>, pub mleac: Vec<i32>, pub mleaf: Vec<f64>,
}

thread_local! {
    /// GenotypingEngine.upstreamDeletionsLoc (contig, [start, end] of emitted deletions)
    static UPSTREAM_DELS: RefCell<(i32, Vec<(i64, i64)>)> = const { RefCell::new((-1, Vec::new())) };
    /// 4g (ii): the last region's VCF text (region mode)
    static LAST_LINES: RefCell<Option<String>> = const { RefCell::new(None) };
    /// combine's indel stage: the last region's calls (region mode, any number of samples)
    static LAST_CALLS: RefCell<Vec<VCall>> = const { RefCell::new(Vec::new()) };
}

thread_local! {
    /// profiling (combine's indel stage): finalize, flow before genotyping, genotyping reads, likelihoods
    /// (high, low), sites and calls
    pub static PROF: RefCell<[f64; 6]> = const { RefCell::new([0.0; 6]) };
}
pub fn prof_add(i: usize, t: std::time::Instant) { PROF.with(|p| p.borrow_mut()[i] += t.elapsed().as_secs_f64()); }

/// One call of a region (combine's joint VCF-mode engine builds its records from these): start, alleles
/// (reverse-trimmed), log10 error, genotypes (GT, GQ, PL), MLEAC/MLEAF, and annotate_call's string.
pub struct VCall {
    pub start: i64, pub alleles: Vec<Vec<u8>>, pub log10_err: f64,
    pub gts: Vec<(i32, i32, i32, Vec<i32>)>, pub mleac: Vec<i32>, pub mleaf: Vec<f64>, pub an: String,
}

/// The last region's calls (emptied).
pub fn take_last_calls() -> Vec<VCall> { LAST_CALLS.with(|l| std::mem::take(&mut *l.borrow_mut())) }

/// GenotypingEngine.calculateGenotypes (HC: forceKeepAllele, USE_PLS_TO_ASSIGN, no posteriors, ploidy 2).
/// alleles: the merged site's alleles (reference first, <NON_REF> last if present); pls: per sample.
pub fn calculate_genotypes(alleles: &[Vec<u8>], pls: &[Vec<i32>], given: &[Event], start: i64, a: &CallArgs)
        -> Result<Option<Call>, String> {
    let o: Vec<Option<&[i32]>> = pls.iter().map(|p| Some(p.as_slice())).collect();
    calculate_genotypes_opt(alleles, &o, &vec![false; pls.len()], given, start, a)
}

/// calculate_genotypes with samples that may lack likelihoods (None: left out of the allele-frequency
/// calculation, a no-call; GenotypeGVCFs' merged genotypes) and no-data samples (nodata[i]: the merged
/// genotype had GQ 0 and DP 0, so makeGenotypeCall leaves a bare no-call). Such samples get GT -1/-1, GQ -1
/// and no PLs in Call.gts.
pub fn calculate_genotypes_opt(alleles: &[Vec<u8>], pls: &[Option<&[i32]>], nodata: &[bool], given: &[Event], start: i64,
                               a: &CallArgs) -> Result<Option<Call>, String> {
    let n = alleles.len();
    if n > 50 || pls.iter().all(|p| p.is_none()) { return Ok(None); }
    for p in pls.iter().flatten() { if p.len() != n * (n + 1) / 2 { return Err("PLs do not match the alleles".into()); } }
    let all_gls: Vec<Option<Vec<f64>>> = pls.iter().map(|p| p.map(|p| p.iter().map(|&x| x as f64 / -10.0).collect())).collect();
    let gls: Vec<Vec<f64>> = all_gls.iter().flatten().cloned().collect();
    let nonref = alleles.iter().position(|x| x == NON_REF);
    // maxAlternateAlleles: calculateMostLikelyAlleles (likelihood sums; samples in name order ignored)
    let mut red: Vec<usize> = (0..n).collect();
    if a.max_alt < n - 1 && a.max_alt < n - if nonref.is_some() { 2 } else { 1 } {
        let mut sums = vec![0.0f64; n];
        for gl in &gls {
            let b = max_index(gl);
            let diff = (gl[b] - gl[0]).abs();
            let (x, y) = diploid(n)[b];
            for al in 1..n { if al == x || al == y { sums[al] += diff; } }
        }
        let mut alts: Vec<usize> = (1..n).filter(|&i| Some(i) != nonref).collect();
        alts.sort_by(|&i, &j| jcmp(sums[j], sums[i]));
        alts.truncate(a.max_alt);
        red = (0..n).filter(|&i| i == 0 || Some(i) == nonref || alts.contains(&i)).collect();
    }
    let ral: Vec<Vec<u8>> = red.iter().map(|&i| alleles[i].clone()).collect();
    let rgls: Vec<Vec<f64>> = if red.len() == n { gls.clone() } else {
        gls.iter().map(|gl| gls_to_pls(&subset_gls(gl, &red)).iter().map(|&x| x as f64 / -10.0).collect()).collect()
    };
    let af = af_calc(&ral, &rgls, a)?;
    // allelesConsistentWithGivenAlleles (against the unreduced alternates)
    let forced: Vec<usize> = (1..n).filter(|&i| given.iter().any(|g| consistent(&g.refb, &g.alt, &alleles[0], &alleles[i]))).collect();
    // calculateOutputAlleleSubset
    let covered = UPSTREAM_DELS.with(|u| { let u = u.borrow(); u.0 == a.contig && u.1.iter().any(|&(s, e)| s < start && start <= e) });
    let thresh = a.std_conf * -0.1;
    let (mut out, mut mle, mut mono) = (Vec::new(), Vec::new(), true);
    for (ri, &i) in red.iter().enumerate().skip(1) {
        let al = &alleles[i];
        let lone_nonref = red.len() == 2 && al == NON_REF;
        let plausible = af.p_absent[ri] + 1.0e-10 < thresh;
        let spurious = al == SPAN_DEL && !covered;
        let keep = (plausible || al == NON_REF || a.keep_all || lone_nonref || forced.contains(&i)) && !spurious;
        mono &= !(plausible && !spurious);
        if keep { out.push(i); mle.push(af.mle[ri - 1]); }
    }
    let log10_conf = if !mono || a.all_pls { af.p_no_var + 0.0 } else { log10_one_minus_pow10(af.p_no_var) + 0.0 };
    let phred = (-10.0 * log10_conf) + 0.0;
    let passes_call = phred >= a.std_conf;
    let passes_emit = (a.emit_all_confident || !mono) && passes_call;
    if !passes_emit && !a.emit_all_active && out.first().map_or(true, |&i| alleles[i] != NON_REF) && forced.is_empty() {
        return Ok(None);
    }
    if !a.emit_all_active && out.len() == 1 && alleles[out[0]] == SPAN_DEL { return Ok(None); }
    let mut keep = vec![0usize];
    keep.extend_from_slice(&out);
    // recordDeletions
    UPSTREAM_DELS.with(|u| {
        let mut u = u.borrow_mut();
        if u.0 != a.contig { u.0 = a.contig; u.1.clear(); }
        u.1.retain(|&(_, e)| e >= start);
        let rl = alleles[0].len() as i64;
        for &i in &keep {
            let d = rl - allele_len(&alleles[i]) as i64;
            if d > 0 { u.1.push((start, start + d)); }
        }
    });
    if keep.len() == 1 { return Err("reference-only call (subsetToRefOnly) not ported".into()); }
    // AlleleSubsettingUtils.subsetAlleles + makeGenotypeCall (USE_PLS_TO_ASSIGN)
    let np = diploid(keep.len());
    let mut gts = Vec::with_capacity(all_gls.len());
    let mut an = 0i64;
    for (si, gl) in all_gls.iter().enumerate() {
        let Some(gl) = gl.as_ref().filter(|_| !nodata[si]) else { gts.push((-1, -1, -1, Vec::new())); continue };
        let g = assign_pls(alleles, gl, &keep, &np)?;
        if g.0 >= 0 { an += 2; }
        gts.push(g);
    }
    let mleaf = mle.iter().map(|&c| jmin(1.0, c as f64 / an as f64)).collect();
    Ok(Some(Call { alleles: keep, log10_err: log10_conf, low_qual: !passes_call, gts, mleac: mle, mleaf }))
}

/// AlleleSubsettingUtils.subsetAlleles + makeGenotypeCall (USE_PLS_TO_ASSIGN) for one sample: its likelihoods
/// (PL / -10 over `alleles`) subset to `keep`; (GT, GT, GQ, PL).
fn assign_pls(alleles: &[Vec<u8>], gl: &[f64], keep: &[usize], np: &[(usize, usize)]) -> Result<(i32, i32, i32, Vec<i32>), String> {
    let lk = subset_gls(gl, keep);
    let mut pl = gls_to_pls(&lk);
    let b = max_index(&lk);
    let (x, y) = np[b];
    let gq = gq_log10(b, &lk)?;
    let (g0, g1) = if alleles[keep[x]] == NON_REF || alleles[keep[y]] == NON_REF {
        pl = vec![0; pl.len()];
        (0, 0)
    } else if b == 0 && gq > -0.1 { (-1, -1) } else { (x as i32, y as i32) };
    Ok((g0, g1, pl_round(gq * -10.0), pl))
}

thread_local! {
    /// scantk combine --panel-sample: per sample index of the joint engine, whether it is a panel sample
    static PANEL: RefCell<Vec<bool>> = const { RefCell::new(Vec::new()) };
}

/// Sets the joint engine's panel samples (empty: none).
pub fn set_panel(v: Vec<bool>) { PANEL.with(|p| *p.borrow_mut() = v); }

/// ScantkPanel.call: with both run and panel samples, the call (QUAL, surviving alleles, MLEAC/MLEAF) from the
/// run samples alone; the panel samples then genotyped at its alleles from their PLs.
pub fn calculate_genotypes_panel(alleles: &[Vec<u8>], pls: &[Vec<i32>], given: &[Event], start: i64, a: &CallArgs)
        -> Result<Option<Call>, String> {
    let panel = PANEL.with(|p| p.borrow().clone());
    if panel.len() != pls.len() || !panel.iter().any(|&x| x) || panel.iter().all(|&x| x) {
        return calculate_genotypes(alleles, pls, given, start, a);
    }
    let run: Vec<Vec<i32>> = pls.iter().zip(&panel).filter(|x| !*x.1).map(|x| x.0.clone()).collect();
    let Some(mut c) = calculate_genotypes(alleles, &run, given, start, a)? else { return Ok(None) };
    let np = diploid(c.alleles.len());
    let mut gts = Vec::with_capacity(pls.len());
    let mut ri = 0;
    for (p, &pan) in pls.iter().zip(&panel) {
        if pan {
            let gl: Vec<f64> = p.iter().map(|&x| x as f64 / -10.0).collect();
            gts.push(assign_pls(alleles, &gl, &c.alleles, &np)?);
        } else {
            gts.push(c.gts[ri].clone());
            ri += 1;
        }
    }
    c.gts = gts;
    Ok(Some(c))
}

// ---- 4d (v): reverse allele trimming and physical phasing ----

/// GATKVariantContextUtils.reverseTrimAlleles (via trimAlleles and AlignmentUtils.normalizeAlleles):
/// the number of shared trailing bases to clip from every allele but symbolic ones and "*".
pub fn reverse_trim(alleles: &[Vec<u8>]) -> usize {
    if alleles.len() <= 1 || alleles.iter().any(|a| allele_len(a) == 1 && a != SPAN_DEL) { return 0; }
    let seqs: Vec<&Vec<u8>> = alleles.iter().filter(|a| !hts_symbolic(a) && *a != SPAN_DEL).collect();
    if seqs.is_empty() { return 0; }
    let mut r: Vec<(usize, usize)> = seqs.iter().map(|s| (0, s.len())).collect();
    let mut min = r.iter().map(|x| x.1 - x.0).min().unwrap();
    let mut end = 0;
    while min > 0 && seqs.iter().zip(&r).all(|(s, x)| s[x.1 - 1] == seqs[0][r[0].1 - 1]) {
        for x in r.iter_mut() { x.1 -= 1; }
        min -= 1;
        end += 1;
    }
    let mut start = 0;
    while min > 0 && seqs.iter().zip(&r).all(|(s, x)| s[x.0] == seqs[0][r[0].0]) {
        for x in r.iter_mut() { x.0 += 1; }
        min -= 1;
        start += 1;
    }
    let empty = r.iter().any(|x| x.1 == x.0);
    if empty && start == 0 { end - 1 } else { end }
}

/// One emitted call for phasing: start, (trimmed) alleles, per-sample GT (indices, -1 no-call).
pub struct PhaseCall { pub start: i64, pub alleles: Vec<Vec<u8>>, pub gts: Vec<(i32, i32)> }

/// Phasing result per call: PhaseGroup is 0|1, phase set id (the first call's start), the group's first
/// call (PID: its "start_ref_alt") and the new GTs.
pub struct Phased { pub pgt01: bool, pub ps: i64, pub first: usize, pub gts: Vec<(i32, i32)> }

fn site_specific(a: &[u8], i: usize) -> bool { i > 0 && a != NON_REF && a != SPAN_DEL }

/// AssemblyBasedCallerUtils.phaseCalls. called: canonical indices of the called haplotypes; maps: event
/// map per canonical haplotype.
pub fn phase_calls(calls: &[PhaseCall], called: &[usize], maps: &[&Vec<Event>]) -> Vec<Option<Phased>> {
    // constructHaplotypeMapping
    let hm: Vec<Vec<usize>> = calls.iter().map(|c| {
        let ss: Vec<usize> = (1..c.alleles.len()).filter(|&i| site_specific(&c.alleles[i], i)).collect();
        if ss.len() != 1 { return Vec::new(); }
        let alt = &c.alleles[ss[0]];
        let mut v: Vec<usize> = called.iter().copied()
            .filter(|&h| maps[h].iter().any(|e| e.start == c.start && e.alt == *alt)).collect();
        v.sort_unstable();
        v.dedup();
        v
    }).collect();
    // constructPhaseSetMapping
    let mut all: Vec<usize> = hm.iter().flatten().copied().collect();
    all.sort_unstable();
    all.dedup();
    let total = all.len();
    let contains_all = |a: &[usize], b: &[usize]| b.iter().all(|x| a.binary_search(x).is_ok());
    let mut psm: Vec<Option<(usize, bool)>> = vec![None; calls.len()];
    let mut counter = 0usize;
    let n = calls.len();
    'outer: for i in 0..n.saturating_sub(1) {
        let wc = &hm[i];
        if wc.is_empty() { continue; }
        let call_all = wc.len() == total;
        let mut avail = wc.clone();
        for j in i + 1..n {
            let wp = &hm[j];
            if wp.is_empty() { continue; }
            let comp_all = wp.len() == total;
            if (wc.len() == wp.len() && contains_all(wc, wp)) || (call_all && contains_all(&avail, wp)) || comp_all {
                if psm[i].is_none() {
                    if psm[j].is_some() { psm.iter_mut().for_each(|x| *x = None); counter = 0; break 'outer; }
                    psm[i] = Some((counter, true));
                    psm[j] = Some((counter, true));
                    avail.retain(|x| wp.binary_search(x).is_ok());
                    counter += 1;
                } else if psm[j].is_none() {
                    psm[j] = psm[i];
                }
            } else if wc.len() + wp.len() == total && !wc.iter().any(|x| wp.binary_search(x).is_ok()) {
                if psm[i].is_none() {
                    if psm[j].is_some() { psm.iter_mut().for_each(|x| *x = None); counter = 0; break 'outer; }
                    psm[i] = Some((counter, true));
                    psm[j] = Some((counter, false));
                    counter += 1;
                } else if psm[j].is_none() {
                    let (c, p) = psm[i].unwrap();
                    psm[j] = Some((c, !p));
                }
            }
        }
    }
    // constructPhaseGroups
    let mut out: Vec<Option<Phased>> = (0..n).map(|_| None).collect();
    for count in 0..counter {
        let idx: Vec<usize> = (0..n).filter(|&k| psm[k].map_or(false, |x| x.0 == count)).collect();
        let first = &calls[idx[0]];
        for &k in &idx {
            let p01 = psm[k].unwrap().1;
            let alt_idx = if p01 { 1 } else { 0 };
            let c = &calls[k];
            let gts = c.gts.iter().map(|&(a, b)| {
                let het = a >= 0 && b >= 0 && a != b;
                let at = if alt_idx == 1 { b } else { a } as usize;
                if het && !site_specific(&c.alleles[at], at) { (b, a) } else { (a, b) }
            }).collect();
            out[k] = Some(Phased { pgt01: p01, ps: first.start, first: idx[0], gts });
        }
    }
    out
}

/// 4d (ii)-(iii) check. ints: [nhap, refStart, maxMnp, refLen, winStart, winEnd, margin, contigLen,
/// nonRef (0/1), nsamples, per haplotype: len, alignStart, ncig, cig...; per sample: nreads, per read: start,
/// end]; bytes: reference, haplotypes, then the likelihoods as little-endian f64, per sample [hap][read].
/// Optional 4d (iv) section after the samples: [contig index, annotateAllSitesWithPLs, emitAllActiveSites,
/// EMIT_ALL_CONFIDENT_SITES, reference-confidence mode on, maxAlternateAlleles, snpHet, indelHet, hetSD,
/// standardConfidenceForCalling (each double as hi, lo int bits), ngiven, per given allele: ref length, alt
/// length]; the given alleles' bases follow the likelihoods in bytes.
/// Output per site: loc, per sample: reads kept, nPL, PLs; with the 4d (iv) section then the call: -2
/// (Rust error), 0 (no call) or 1, nalleles, allele indices, QUAL/-10 (hi, lo), LowQual, per sample: GT
/// (two allele indices, -1 no-call), GQ, nPL, PLs; nMLEAC, per alternate: MLEAC, MLEAF (hi, lo).
/// [-1]: GATK would throw.
fn gls_ffi(ints: &[i32], bytes: &[u8], out: &mut Vec<i32>) -> Result<(), String> { gls_impl(ints, bytes, out, None) }

/// Rust's own reads for a region (4d (vi)): the kept genotyping reads, filterNonPassingReads' reads and,
/// with ScantkLowMq (4f), the lower-MAPQ reads that pass its filter; each with its sample index.
pub struct RegionReads<'a> {
    pub geno: &'a [(i32, crate::refconf::WRead)], pub filt: &'a [(i32, crate::refconf::WRead)],
    pub low: Option<&'a [(i32, crate::refconf::WRead)]>, pub p: &'a RegionParams,
    pub recs: Option<RecCtx<'a>>,
    pub db: Option<(&'a std::cell::RefCell<crate::dbsnp::Dbsnp>, &'a str)>,   // 4e: dbSNP and the contig
}

/// 4f (ii): what the region's output records need besides the calls (one sample): the reference model's
/// constants, the original region (span, padded span, padded reference), its finalized reads, the
/// genotyping MAPQ minimum, the region padding and contig length (flank trimming), the genotyping
/// region's padded span, and the lower-MAPQ reads finalized and through ScantkLowMq's filter.
pub struct RecCtx<'a> {
    pub contig: &'a str,
    pub c: &'a crate::activity::Consts, pub kc: &'a crate::refconf::RcConsts,
    pub span: (i64, i64), pub pad: (i64, i64), pub refb: &'a [u8],
    pub fin: &'a [crate::refconf::WRead], pub min_mq: i32, pub padding: i64, pub contig_len: i64,
    pub gpad: (i64, i64), pub low_all: Option<&'a [crate::refconf::WRead]>,
}

/// 4f (ii): the region's records after callRegion and ScantkLowMq.finish, one per position of the region
/// span: [n, per position: pos, 1 (a call starts here) or 0 and AD ref, AD non-ref, DP, GQ, PL x3,
/// lower-MAPQ AD x2 (i32::MIN twice without ScantkLowMq; with pairs the values may be negative)].
fn region_records(x: &RecCtx, calls: &[PhaseCall], win: (i64, i64), hi: &[crate::refconf::WRead],
                  low: Option<&[crate::refconf::WRead]>, out: &mut Vec<i32>) -> Result<(), String> {
    use crate::refconf::{compare, ref_confidence, trim_reads, RefRec, WRead};
    let any_called = calls.iter().any(|c| c.gts.iter().any(|g| g.0 >= 0));
    let refb_at = |ps: i64, pe: i64| -> Result<&[u8], String> {
        x.refb.get((ps - x.pad.0) as usize..(pe - x.pad.0 + 1) as usize).ok_or_else(|| "records: reference span".to_string())
    };
    // filterNonPassingReads on a region's reads
    let passing = |v: Vec<WRead>| -> Vec<WRead> {
        let mut v: Vec<WRead> = v.into_iter().filter(|w| !(w.unclipped_len() < 10 || (w.mapq as i32) < x.min_mq
            || !w.mate_same_contig_or_unmapped())).collect();
        v.sort_by(compare);
        v
    };
    // referenceModelForNoVariation over a (trimmed) region of the finalized reads
    let no_variation = |s: i64, e: i64, ps: i64, pe: i64, reads: Vec<WRead>, recs: &mut Vec<RefRec>| -> Result<(), String> {
        let mut r = passing(reads);
        ref_confidence(&mut r, s, e, ps, refb_at(ps, pe)?, x.c, x.kc, true, recs)
    };
    let flank = |s: i64, e: i64, recs: &mut Vec<RefRec>| -> Result<(), String> {
        let ps = (s - x.padding).max(1).max(x.pad.0);
        let pe = (e + x.padding).min(x.contig_len).min(x.pad.1);
        let tr = trim_reads(x.fin, ps, pe)?;
        let reads: Vec<WRead> = tr.into_iter().map(|(i, c)| c.unwrap_or_else(|| x.fin[i].clone())).collect();
        no_variation(s, e, ps, pe, reads, recs)
    };
    let mut recs: Vec<RefRec> = Vec::with_capacity((x.span.1 - x.span.0 + 1) as usize);
    if !any_called {
        no_variation(x.span.0, x.span.1, x.pad.0, x.pad.1, x.fin.to_vec(), &mut recs)?;
    } else {
        if x.span.0 < win.0 { flank(x.span.0, win.0 - 1, &mut recs)?; }
        let mut r = hi.to_vec();
        r.sort_by(compare);
        ref_confidence(&mut r, win.0, win.1, x.gpad.0, refb_at(x.gpad.0, x.gpad.1)?, x.c, x.kc, true, &mut recs)?;
        if win.1 < x.span.1 { flank(win.1 + 1, x.span.1, &mut recs)?; }
    }
    // ScantkLowMq.finish: realigned lower-MAPQ reads inside the genotyping window when the region has a
    // variant record, the unaligned ones elsewhere
    let has_variant = any_called && calls.iter().any(|c| c.alleles.iter().skip(1).any(|a| a != NON_REF));
    let mut lrecs: Option<Vec<RefRec>> = None;
    if let Some(la) = x.low_all {
        let mut un = la.to_vec();
        let mut v: Vec<RefRec> = Vec::new();
        ref_confidence(&mut un, x.span.0, x.span.1, x.pad.0, x.refb, x.c, x.kc, false, &mut v)?;
        if has_variant {
            if let Some(l) = low {
                let mut r = l.to_vec();
                r.sort_by(compare);
                let mut w: Vec<RefRec> = Vec::new();
                ref_confidence(&mut r, win.0, win.1, x.gpad.0, refb_at(x.gpad.0, x.gpad.1)?, x.c, x.kc, false, &mut w)?;
                for (i, rr) in w.into_iter().enumerate() { v[(win.0 - x.span.0) as usize + i] = rr; }
            }
        }
        lrecs = Some(v);
    }
    let n = (x.span.1 - x.span.0 + 1) as usize;
    if recs.len() != n { return Err(format!("records: {} reference records for {} positions", recs.len(), n)); }
    // ScantkLowMq.addRefPairs (--count-pairs-once): the calling-MAPQ pileup from the realigned genotyping
    // reads in the window (with a variant record), else the finalized region reads through ScantkLowMq's
    // filter; the lower-MAPQ pileup chosen as above
    if let (true, Some(la)) = (x.kc.pairs, x.low_all) {
        let mut hout: Vec<WRead> = x.fin.iter().filter(|w| !(w.unclipped_len() < 10 || (w.mapq as i32) < x.kc.low_scoring_min
            || !w.mate_same_contig_or_unmapped())).cloned().collect();
        hout.sort_by(compare);
        let mut pr = crate::refconf::pair_ref(&hout, Some(la), x.span.0, x.span.1, x.pad.0, x.refb, x.c, x.kc);
        if has_variant {
            let mut hw = hi.to_vec();
            hw.sort_by(compare);
            let mut lw: Option<Vec<WRead>> = low.map(|l| l.to_vec());
            if let Some(v) = lw.as_mut() { v.sort_by(compare); }
            let w = crate::refconf::pair_ref(&hw, lw.as_deref(), win.0, win.1, x.gpad.0, refb_at(x.gpad.0, x.gpad.1)?, x.c, x.kc);
            for (i, p) in w.into_iter().enumerate() { pr[(win.0 - x.span.0) as usize + i] = p; }
        }
        let l = lrecs.get_or_insert_with(Vec::new);
        l.clear();
        for (r, p) in recs.iter_mut().zip(&pr) {
            let add = crate::refconf::apply_pairs(r, p);
            l.push(RefRec { ad: add, ..Default::default() });
        }
    }
    out.push(n as i32);
    for i in 0..n {
        let pos = x.span.0 + i as i64;
        out.push(pos as i32);
        if any_called && calls.iter().any(|c| c.start == pos) { out.push(1); continue; }
        let r = &recs[i];
        out.extend_from_slice(&[0, r.ad[0], r.ad[1], r.dp, r.gq, r.pl[0], r.pl[1], r.pl[2]]);
        match &lrecs { Some(l) => out.extend_from_slice(&[l[i].ad[0], l[i].ad[1]]), None => out.extend_from_slice(&[i32::MIN, i32::MIN]) }   // (pairs: bu - b may be negative)
    }
    Ok(())
}

/// Settings for the Rust-data path (region_lik): log10 global read mismapping rate, symmetric
/// normalization, expected error rate per base, read-to-haplotype Smith-Waterman parameters.
pub struct RegionParams { pub mismap: f64, pub symmetric: bool, pub err_rate: f64, pub sw: SwParams }

/// Stage 4d (vi): the genotyping engine's inputs from Rust's own reads (4c's kept reads, per sample in
/// order): PairHMM likelihoods (lik.rs), normalizeLikelihoods, filterPoorlyModeledEvidence (non-dynamic),
/// realignment to each read's best haplotype (bestAllelesBreakingTies, realign.rs). Writes, per sample:
/// nkept, per read: name length, name, start, end, ncig, cig (len << 4 | BAM op)..., likelihood bits (hi,
/// lo) per haplotype; nfiltered, per read: name length, name. None: not possible in Rust (realignment
/// would take GATK's path).
fn region_lik(haps: &[(&[u8], i64, Cig)], is_ref: &[bool], reads: &[Vec<&crate::refconf::WRead>],
              filtered: Option<&[Vec<&crate::refconf::WRead>]>, p: &RegionParams,
              ref_start: i64, out: Option<&mut Vec<i32>>) -> Result<Option<Vec<SampleLk>>, String> {
    let mut sink = Vec::new();
    let out = match out { Some(o) => o, None => &mut sink };
    let nh = haps.len();
    let rh = is_ref.iter().position(|&x| x).ok_or("no reference haplotype")?;
    let hlens: Vec<i32> = haps.iter().map(|h| h.0.len() as i32).collect();
    let hb: Vec<u8> = haps.iter().flat_map(|h| h.0.iter().copied()).collect();
    let prio: Vec<f64> = (0..nh).map(|h| (if is_ref[h] { 1 } else { 0 } + (1 - haps[h].2.len() as i32)) as f64).collect();
    let rhap = crate::realign::Hap { bases: haps[rh].0, start_wrt_ref: haps[rh].1, cigar: haps[rh].2.clone() };
    let _ = rhap.start_wrt_ref;
    // one sample's likelihoods, realignment and output block (None: not possible in Rust)
    let one = |si: usize| -> Result<Option<(SampleLk, Vec<i32>)>, String> {
        let rs = &reads[si];
        let mut out: Vec<i32> = Vec::new();
        let nr = rs.len();
        let mut ints = Vec::with_capacity(4 * nr);
        let (mut bases, mut quals) = (Vec::new(), Vec::new());
        for w in rs {
            ints.extend_from_slice(&[w.bases.len() as i32, w.mapq as i32, 0, 0]);
            bases.extend_from_slice(&w.bases);
            quals.extend_from_slice(&w.quals);
        }
        let mut lv = vec![0f64; nh * nr];
        let mut qo = vec![0u8; quals.len()];
        crate::lik::likelihoods(&ints, &bases, &quals, &[], &[], &hlens, &hb, &mut lv, &mut qo)?;
        let mut lk: Vec<Vec<f64>> = (0..nh).map(|h| lv[h * nr..(h + 1) * nr].to_vec()).collect();
        // normalizeLikelihoods (searchBestAllele, canBeReference = symmetric)
        if p.mismap != f64::NEG_INFINITY && nh > 1 {
            if !p.symmetric { return Err("asymmetric normalization not ported".into()); }
            for r in 0..nr {
                let mut b = 0;
                for a in 1..nh { if lk[a][r] > lk[b][r] { b = a; } }
                let cap = lk[b][r] + p.mismap;
                for row in lk.iter_mut() { if row[r] < cap { row[r] = cap; } }
            }
        }
        // filterPoorlyModeledEvidence (log10MinTrueLikelihood, capped)
        let mut keep = Vec::with_capacity(nr);
        let mut filt = Vec::new();
        for r in 0..nr {
            let mut m = f64::NEG_INFINITY;
            for row in &lk { if row[r] > m { m = row[r]; } }
            let t = (2.0f64).min((rs[r].bases.len() as f64 * p.err_rate).ceil()) * -4.0;
            if m < t { filt.push(r); } else { keep.push(r); }
        }
        let lk: Vec<Vec<f64>> = lk.iter().map(|row| keep.iter().map(|&r| row[r]).collect()).collect();
        // realignReadsToTheirBestHaplotype (searchBestAllele with the alignment tie-breaking priorities)
        let mut span = Vec::with_capacity(keep.len());
        let mut areads = Vec::with_capacity(keep.len());
        let mut wreads = Vec::with_capacity(keep.len());
        out.push(keep.len() as i32);
        for (k, &r) in keep.iter().enumerate() {
            let (mut b, mut sb) = (0usize, 0usize);
            let (mut bl, mut sl) = (lk[0][k], f64::NEG_INFINITY);
            for a in 1..nh {
                let c = lk[a][k];
                if c > bl { sb = b; b = a; sl = bl; bl = c; } else if c > sl { sb = a; sl = c; }
            }
            if bl - sl < 0.2 {
                let (mut bp, mut sp) = (prio[b], prio[sb]);
                for a in 0..nh {
                    let c = lk[a][k];
                    if a == b || bl - c > 0.2 { continue; }
                    if prio[a] > bp { sb = b; b = a; sp = bp; bp = prio[a]; } else if prio[a] > sp { sb = a; sp = prio[a]; }
                }
            }
            let _ = sb;
            let w = rs[r];
            let rc: Cig = w.cigar.iter().map(|&(op, l)| (OPS[op as usize % 9], l)).collect();
            let hap = crate::realign::Hap { bases: haps[b].0, start_wrt_ref: haps[b].1, cigar: haps[b].2.clone() };
            let (st, cg) = match crate::realign::realign_read(&w.bases, &rc, &hap, rhap.bases, ref_start, &p.sw) {
                Ok(Some((st, c))) => (st, c),
                Ok(None) => (w.start, rc.clone()),
                Err(_) => return Ok(None),
            };
            let end = st + sw::ref_len(&cg) as i64 - 1;
            span.push((st, end));
            wreads.push(w.realigned(st, cg.iter().map(|&(op, l)| (OPS.iter().position(|&o| o == op).unwrap_or(0) as u8, l)).collect()));
            areads.push(crate::annot::ARead { name: w.name.clone(), start: st, end, cig: cg.clone(), rev: w.flag() & 0x10 != 0, mapq: w.mapq,
                                              quals: w.quals.clone() });
            out.push(w.name.len() as i32);
            out.extend(w.name.iter().map(|&c| c as i32));
            out.extend_from_slice(&[st as i32, end as i32, cg.len() as i32]);
            out.extend(cg.iter().map(|&(op, l)| ((l << 4) | OPS.iter().position(|&o| o == op).unwrap_or(0) as u32) as i32));
            for row in &lk { let x = row[k].to_bits(); out.push((x >> 32) as i32); out.push(x as u32 as i32); }
        }
        out.push(filt.len() as i32);
        for &r in &filt { out.push(rs[r].name.len() as i32); out.extend(rs[r].name.iter().map(|&c| c as i32)); }
        let filt = filtered.map(|f| &f[si][..]).unwrap_or(&[]).iter().map(|w| {
            let cg: Cig = w.cigar.iter().map(|&(op, l)| (OPS[op as usize % 9], l)).collect();
            let end = w.start + sw::ref_len(&cg) as i64 - 1;
            crate::annot::ARead { name: w.name.clone(), start: w.start, end, cig: cg, rev: w.flag() & 0x10 != 0, mapq: w.mapq, quals: w.quals.clone() }
        }).collect();
        Ok(Some((SampleLk { span, lk, reads: areads, filt, wreads }, out)))
    };
    // samples in parallel (set_lik_threads; combine's -@), gathered in sample order: the same output and
    // the same first failure as one sample after another
    let nt = LIK_THREADS.load(std::sync::atomic::Ordering::Relaxed).min(reads.len()).max(1);
    let res: Vec<Result<Option<(SampleLk, Vec<i32>)>, String>> = if nt <= 1 {
        let mut v = Vec::with_capacity(reads.len());
        for si in 0..reads.len() {
            let r = one(si);
            let stop = !matches!(r, Ok(Some(_)));
            v.push(r);
            if stop { break; }
        }
        v
    } else {
        let next = std::sync::atomic::AtomicUsize::new(0);
        let slots: Vec<std::sync::Mutex<Option<Result<Option<(SampleLk, Vec<i32>)>, String>>>> =
            (0..reads.len()).map(|_| std::sync::Mutex::new(None)).collect();
        std::thread::scope(|sc| {
            for _ in 0..nt {
                sc.spawn(|| {
                    unsafe { sk_set_ftz() };
                    loop {
                        let si = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if si >= reads.len() { break; }
                        let r = one(si);
                        *slots[si].lock().unwrap() = Some(r);
                    }
                });
            }
        });
        slots.into_iter().map(|m| m.into_inner().unwrap().unwrap_or_else(|| Err("region_lik: a sample was not run".into()))).collect()
    };
    let mut smps = Vec::with_capacity(reads.len());
    for r in res {
        match r? {
            Some((sl, o)) => { smps.push(sl); out.extend_from_slice(&o); }
            None => return Ok(None),
        }
    }
    Ok(Some(smps))
}

/// Threads for region_lik's samples (1: one after another). combine sets it from -@; hc leaves it at 1.
static LIK_THREADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(1);
pub fn set_lik_threads(n: usize) { LIK_THREADS.store(n.max(1), std::sync::atomic::Ordering::Relaxed); }
extern "C" { fn sk_set_ftz(); }

/// gls_ffi, or with region (4c's kept reads with their sample indices, and the settings) the same from
/// Rust's own reads: out then starts with nsamples and region_lik's block ([-3]: not possible in Rust).
pub fn gls_impl(ints: &[i32], bytes: &[u8], out: &mut Vec<i32>,
                region: Option<RegionReads>) -> Result<(), String> {
    let get = |i: usize| ints.get(i).copied().ok_or_else(|| "gls: short ints".to_string());
    let (nh, ref_start, max_mnp, rl) = (get(0)? as usize, get(1)? as i64, get(2)? as i64, get(3)? as usize);
    let win = (get(4)? as i64, get(5)? as i64);
    let (margin, clen, non_ref, ns) = (get(6)? as i64, get(7)? as i64, get(8)? != 0, get(9)? as usize);
    let refb = bytes.get(..rl).ok_or("gls: short bytes")?;
    let (mut i, mut bo) = (10usize, rl);
    let haps = read_haps(ints, bytes, &mut i, &mut bo, nh)?;
    let mut smps = Vec::with_capacity(ns);
    for _ in 0..ns {
        let nr = get(i)? as usize;
        i += 1;
        let mut span = Vec::with_capacity(nr);
        for _ in 0..nr { span.push((get(i)? as i64, get(i + 1)? as i64)); i += 2; }
        let mut lk = vec![vec![0f64; nr]; nh];
        for row in lk.iter_mut() {
            for x in row.iter_mut() {
                let b = bytes.get(bo..bo + 8).ok_or("gls: short bytes")?;
                *x = f64::from_le_bytes(b.try_into().unwrap());
                bo += 8;
            }
        }
        smps.push(SampleLk { span, lk, reads: Vec::new(), filt: Vec::new(), wreads: Vec::new() });
    }
    let dbl = |i: usize| -> Result<f64, String> { Ok(f64::from_bits(((get(i)? as u32 as u64) << 32) | get(i + 1)? as u32 as u64)) };
    let mut call: Option<(CallArgs, Vec<Event>, Vec<bool>)> = None;
    let mut pairs = false;
    if i < ints.len() {
        let ca = CallArgs { contig: get(i)?, all_pls: get(i + 1)? != 0, emit_all_active: get(i + 2)? != 0,
            emit_all_confident: get(i + 3)? != 0, keep_all: get(i + 4)? != 0, max_alt: get(i + 5)? as usize,
            snp_het: dbl(i + 6)?, indel_het: dbl(i + 8)?, het_sd: dbl(i + 10)?, std_conf: dbl(i + 12)? };
        let ng = get(i + 14)? as usize;
        i += 15;
        let mut given = Vec::with_capacity(ng);
        for _ in 0..ng {
            let (rl, al) = (get(i)? as usize, get(i + 1)? as usize);
            i += 2;
            let r = bytes.get(bo..bo + rl).ok_or("gls: short bytes")?.to_vec();
            let a = bytes.get(bo + rl..bo + rl + al).ok_or("gls: short bytes")?.to_vec();
            bo += rl + al;
            given.push(Event { start: 0, refb: r, alt: a });
        }
        let mut is_ref = Vec::with_capacity(nh);
        for _ in 0..nh { is_ref.push(get(i)? != 0); i += 1; }
        pairs = i < ints.len() && get(i)? != 0;   // --count-pairs-once (ScantkPairs.ON)
        call = Some((ca, given, is_ref));
    }
    let annotate = region.is_some();
    let mut low: Option<Vec<SampleLk>> = None;
    let mut rctx: Option<RecCtx> = None;
    let mut db = None;
    if let Some(RegionReads { geno, filt: gfilt, low: glow, p: rp, recs, db: gdb }) = region {
        db = gdb;
        rctx = recs.map(|mut x| { x.contig_len = clen; x });
        let Some((_, _, is_ref)) = &call else { return Err("region mode needs the call section".into()) };
        let mut per: Vec<Vec<&crate::refconf::WRead>> = vec![Vec::new(); ns];
        for (smp, w) in geno {
            per.get_mut(*smp as usize).ok_or("region: sample index")?.push(w);
        }
        let mut pfilt: Vec<Vec<&crate::refconf::WRead>> = vec![Vec::new(); ns];
        for (smp, w) in gfilt {
            pfilt.get_mut(*smp as usize).ok_or("region: sample index")?.push(w);
        }
        out.push(ns as i32);
        let mut pre = Vec::new();
        let tl = std::time::Instant::now();
        let rl = region_lik(&haps, is_ref, &per, Some(&pfilt), rp, ref_start, Some(&mut pre));
        prof_add(3, tl);
        match rl? {
            Some(v) => { smps = v; out.extend_from_slice(&pre); }
            None => { out.clear(); out.push(-3); return Ok(()); }
        }
        // 4f: the lower-MAPQ reads (ScantkLowMq), scored the same way against the same haplotypes
        if let Some(lw) = glow {
            let mut pl: Vec<Vec<&crate::refconf::WRead>> = vec![Vec::new(); ns];
            for (smp, w) in lw {
                pl.get_mut(*smp as usize).ok_or("region: sample index")?.push(w);
            }
            let tl = std::time::Instant::now();
            let rl = region_lik(&haps, is_ref, &pl, None, rp, ref_start, None);
            prof_add(4, tl);
            match rl? {
                Some(v) => low = Some(v),
                None => { out.clear(); out.push(-3); return Ok(()); }
            }
        }
    }
    let mut maps = Vec::with_capacity(nh);
    for (h, st, cig) in &haps {
        match event_map(h, cig, *st, refb, ref_start, max_mnp) { Ok(m) => maps.push(m), Err(_) => { out.clear(); out.push(-1); return Ok(()); } }
    }
    // --i-reads-output (ScantkIReads.record, after the event maps; only with Rust's own reads)
    if annotate && crate::ireads::on() {
        if let Some((_, _, is_ref)) = &call {
            let rd: Vec<Vec<(&[u8], u16, i64, i64)>> = smps.iter()
                .map(|s| s.wreads.iter().zip(&s.span).map(|(w, &(a, b))| (&w.name[..], w.flag(), a, b)).collect()).collect();
            let lk: Vec<&Vec<Vec<f64>>> = smps.iter().map(|s| &s.lk).collect();
            crate::ireads::record(&rd, &lk, &maps, is_ref);
        }
    }
    let ss = match sites(&maps, refb, ref_start, win) { Ok(s) => s, Err(_) => { out.clear(); out.push(-1); return Ok(()); } };
    // canonical haplotype per haplotype (Haplotype.equals: bases and isReference)
    let canon: Vec<usize> = match &call {
        Some((_, _, is_ref)) => (0..nh).map(|h| (0..=h).find(|&k| haps[k].0 == haps[h].0 && is_ref[k] == is_ref[h]).unwrap()).collect(),
        None => (0..nh).collect(),
    };
    let mut pcalls: Vec<PhaseCall> = Vec::new();
    let mut vrecs: Vec<VRec> = Vec::new();   // 4g: per pcall, what its VCF line needs
    let mut called: Vec<usize> = Vec::new();
    let fin = out;
    let mut so: Vec<i32> = Vec::new();
    let out = &mut so;
    for st in &ss {
        out.push(st.loc as i32);
        let end = st.loc + st.refa.len() as i64 - 1;
        let (s0, s1) = ((st.loc - margin).max(1), (end + margin).min(clen));
        let mut all = Vec::with_capacity(smps.len());
        for smp in &smps {
            let (k, pls) = site_pls(st, smp, s0, s1, non_ref);
            out.push(k as i32);
            out.push(pls.len() as i32);
            out.extend_from_slice(&pls);
            all.push(pls);
        }
        if let Some((ca, given, _)) = &call {
            let mut alleles = vec![st.refa.clone()];
            alleles.extend(st.alts.iter().cloned());
            if non_ref { alleles.push(NON_REF.to_vec()); }
            match calculate_genotypes_panel(&alleles, &all, given, st.loc, ca) {
                Err(_) => out.push(-2),
                Ok(None) => out.push(0),
                Ok(Some(c)) => {
                    // HaplotypeCallerGenotypingEngine: calledHaplotypes, makeAnnotatedCall's reverse trimming
                    for &i in &c.alleles {
                        if let Some(m) = st.map.iter().find(|m| m.0 == alleles[i] && m.1 == (i == 0)) {
                            called.extend(m.2.iter().map(|&h| canon[h]));
                        }
                    }
                    let mut cal: Vec<Vec<u8>> = c.alleles.iter().map(|&i| alleles[i].clone()).collect();
                    if cal.len() != alleles.len() {
                        let t = reverse_trim(&cal);
                        for a in cal.iter_mut() { if !hts_symbolic(a) && a != SPAN_DEL { a.truncate(a.len() - t); } }
                    }
                    pcalls.push(PhaseCall { start: st.loc, alleles: cal, gts: c.gts.iter().map(|g| (g.0, g.1)).collect() });
                    let bits = |out: &mut Vec<i32>, x: f64| { let b = x.to_bits(); out.push((b >> 32) as i32); out.push(b as u32 as i32); };
                    out.push(1);
                    out.push(c.alleles.len() as i32);
                    out.extend(c.alleles.iter().map(|&x| x as i32));
                    bits(out, c.log10_err);
                    out.push(c.low_qual as i32);
                    for (g0, g1, gq, pl) in &c.gts {
                        out.extend_from_slice(&[*g0, *g1, *gq, pl.len() as i32]);
                        out.extend_from_slice(pl);
                    }
                    out.push(c.mleac.len() as i32);
                    for (ac, af) in c.mleac.iter().zip(&c.mleaf) { out.push(*ac); bits(out, *af); }
                    // 4e: the annotation engine's INFO and per-sample AD/DP/SB ("" without Rust's own reads)
                    let an = if annotate { annotate_call(st, &alleles, &c, &smps, low.as_deref(), s0, s1, non_ref, pairs, db)? } else { String::new() };
                    out.push(an.len() as i32);
                    out.extend(an.bytes().map(|b| b as i32));
                    vrecs.push(VRec { log10_err: c.log10_err, gts: c.gts.clone(), mleac: c.mleac.clone(), mleaf: c.mleaf.clone(), an });
                }
            }
        }
    }
    if call.is_some() && annotate {
        LAST_CALLS.with(|l| *l.borrow_mut() = pcalls.iter().zip(&vrecs).map(|(p, v)| VCall { start: p.start, alleles: p.alleles.clone(),
            log10_err: v.log10_err, gts: v.gts.clone(), mleac: v.mleac.clone(), mleaf: v.mleaf.clone(), an: v.an.clone() }).collect());
    }
    if call.is_some() {
        // 4d (v) block first: ncalls, per call: start, nalleles, per allele: length, bases; phased, 0|1, PS,
        // group's first call, per sample: GT
        called.sort_unstable();
        called.dedup();
        let mrefs: Vec<&Vec<Event>> = maps.iter().collect();
        let ph = phase_calls(&pcalls, &called, &mrefs);
        let mut head = vec![pcalls.len() as i32];
        for (c, p) in pcalls.iter().zip(&ph) {
            head.push(c.start as i32);
            head.push(c.alleles.len() as i32);
            for a in &c.alleles { head.push(a.len() as i32); head.extend(a.iter().map(|&b| b as i32)); }
            match p {
                None => { head.extend_from_slice(&[0, 0, 0, 0]); for g in &c.gts { head.push(g.0); head.push(g.1); } }
                Some(p) => { head.extend_from_slice(&[1, p.pgt01 as i32, p.ps as i32, p.first as i32]); for g in &p.gts { head.push(g.0); head.push(g.1); } }
            }
        }
        // 4f (ii): the region's records (one sample), before the phase block
        match &rctx {
            Some(x) if smps.len() == 1 => {
                let mut rb = Vec::new();
                region_records(x, &pcalls, win, &smps[0].wreads, low.as_ref().map(|l| &l[0].wreads[..]), &mut rb)?;
                fin.extend_from_slice(&rb);
                // 4g: the region's VCF lines ("\n"-terminated), as length + bytes
                let text = region_lines(x, &rb, &pcalls, &vrecs, &ph, haps.len())?;
                LAST_LINES.with(|l| *l.borrow_mut() = Some(text.clone()));
                fin.push(text.len() as i32);
                fin.extend(text.bytes().map(|b| b as i32));
            }
            _ => fin.push(-1),
        }
        fin.extend_from_slice(&head);
    }
    fin.extend_from_slice(&so);
    Ok(())
}

/// 4g (ii): the upstream-deletion state (GenotypingEngine.upstreamDeletionsLoc), to run a region twice.
thread_local! {
    /// scantk hc's SCANTK_HC_NHAP INFO key on variant records (combine's engines do not add it)
    static NHAP: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}
pub fn set_nhap(on: bool) { NHAP.with(|x| x.set(on)); }
pub fn upstream_save() -> (i32, Vec<(i64, i64)>) { UPSTREAM_DELS.with(|u| u.borrow().clone()) }
pub fn upstream_restore(v: (i32, Vec<(i64, i64)>)) { UPSTREAM_DELS.with(|u| *u.borrow_mut() = v); }
/// 4g (ii): the text gls_impl built for the last region (region mode), taken.
pub fn take_last_lines() -> Option<String> { LAST_LINES.with(|l| l.borrow_mut().take()) }

/// 4g (ii): referenceModelForNoVariation over the region, with ScantkLowMq's additions: its VCF text.
pub fn no_variation_lines(x: &RecCtx) -> Result<String, String> {
    let mut rb = Vec::new();
    region_records(x, &[], (0, 0), &[], None, &mut rb)?;
    region_lines(x, &rb, &[], &[], &[], 0)
}

/// 4g: one call's data for its VCF line (the call block's numbers and annotation string).
struct VRec { log10_err: f64, gts: Vec<(i32, i32, i32, Vec<i32>)>, mleac: Vec<i32>, mleaf: Vec<f64>, an: String }

/// 4g: the region's records as VCF text (htsjdk VCFEncoder; vcf.rs), one line per position of the span:
/// the calls starting there, else its reference record. rb: region_records' block (one sample).
fn region_lines(x: &RecCtx, rb: &[i32], pcalls: &[PhaseCall], vrecs: &[VRec], ph: &[Option<Phased>], nh: usize)
                -> Result<String, String> {
    use crate::vcf::{fmt_double, int_list, line, Gt};
    if vrecs.len() != pcalls.len() { return Err("lines: calls without their data".into()); }
    let mut s = String::new();
    let n = rb[0] as usize;
    let mut o = 1;
    for _ in 0..n {
        let pos = rb[o] as i64;
        if rb[o + 1] == 1 {
            o += 2;
            for (j, pc) in pcalls.iter().enumerate().filter(|(_, c)| c.start == pos) {
                let v = &vrecs[j];
                // the annotation string: "ID=.. DB=0|1#INFO|sample|sample..."
                let (pre, rest) = v.an.split_once('#').ok_or("lines: no annotations")?;
                let mut parts = rest.split('|');
                let info_s = parts.next().unwrap_or("");
                let id = pre.split(' ').next().and_then(|t| t.strip_prefix("ID=")).ok_or("lines: no ID")?;
                let mut info: Vec<(String, String)> = Vec::new();
                if pre.ends_with("DB=1") { info.push(("DB".into(), String::new())); }
                for kv in info_s.split(';').filter(|t| !t.is_empty()) {
                    let (k, val) = kv.split_once('=').ok_or("lines: INFO")?;
                    info.push((k.into(), val.into()));
                }
                if !v.mleac.is_empty() {
                    info.push(("MLEAC".into(), int_list(&v.mleac)));
                    info.push(("MLEAF".into(), v.mleaf.iter().map(|&f| fmt_double(f)).collect::<Vec<_>>().join(",")));
                }
                if pc.alleles.iter().skip(1).any(|a| a != NON_REF) && NHAP.with(|x| x.get()) {
                    info.push(("SCANTK_HC_NHAP".into(), nh.saturating_sub(1).to_string()));
                }
                let mut gts = Vec::with_capacity(v.gts.len());
                for (smp, (g0, g1, gq, pl)) in v.gts.iter().enumerate() {
                    let mut f: Vec<(String, String)> = Vec::new();
                    if *gq >= 0 { f.push(("GQ".into(), crate::vcf::gq_str(*gq))); }
                    if !pl.is_empty() { f.push(("PL".into(), int_list(pl))); }
                    for t in parts.next().unwrap_or("").split(' ') {
                        let (k, val) = match t.split_once('=') { Some(p) => p, None => continue };
                        match k {
                            "AD" | "DP" | "SB" if val != "-" => f.push((k.into(), val.into())),
                            "MM" if x.kc.low_mmq >= 0 => {
                                let (a, d) = val.split_once(';').ok_or("lines: MM")?;
                                f.push((format!("AD_MMQ{}", x.kc.low_mmq), a.into()));
                                f.push((format!("DP_MMQ{}", x.kc.low_mmq), d.into()));
                            }
                            _ => {}
                        }
                    }
                    let gt = match &ph[j] {
                        Some(p) => {
                            let fc = &pcalls[p.first];
                            f.push(("PGT".into(), if p.pgt01 { "0|1".into() } else { "1|0".into() }));
                            f.push(("PID".into(), format!("{}_{}_{}", fc.start, String::from_utf8_lossy(&fc.alleles[0]),
                                String::from_utf8_lossy(&fc.alleles[1]))));
                            f.push(("PS".into(), p.ps.to_string()));
                            (p.gts[smp].0, p.gts[smp].1, true)
                        }
                        None => (*g0, *g1, false),
                    };
                    gts.push(Gt { gt: Some(gt), fields: f });
                }
                let al: Vec<&[u8]> = pc.alleles.iter().map(|a| a.as_slice()).collect();
                s.push_str(&line(x.contig, pos, id, &al, Some(-10.0 * v.log10_err + 0.0), ".", &mut info, &gts));
                s.push('\n');
            }
            continue;
        }
        let r = &rb[o + 2..o + 11];
        o += 11;
        let refb = *x.refb.get((pos - x.pad.0) as usize).ok_or("lines: reference")?;
        let mm = if x.kc.low_mmq >= 0 && r[7] != i32::MIN {
            Some((x.kc.low_mmq, [r[0] + r[7], r[1] + r[8]], r[2] + r[7] + r[8]))
        } else { None };
        crate::vcf::ref_line_into(&mut s, x.contig, pos, refb, [r[0], r[1]], r[2], r[3], [r[4], r[5], r[6]], mm);
        s.push('\n');
    }
    Ok(s)
}

/// 4e: HaplotypeCallerGenotypingEngine.prepareReadAlleleLikelihoodsForAnnotation and the annotation engine
/// for one call: "INFO|sample 1|sample 2...".
fn annotate_call(st: &Site, alleles: &[Vec<u8>], c: &Call, smps: &[SampleLk], low: Option<&[SampleLk]>, s0: i64, s1: i64,
                 non_ref: bool, pairs: bool, db: Option<(&std::cell::RefCell<crate::dbsnp::Dbsnp>, &str)>) -> Result<String, String> {
    let mut evs = Vec::with_capacity(smps.len());
    let in_call: Vec<bool> = (0..alleles.len()).map(|a| c.alleles.contains(&a)).collect();
    // ScantkLowMq.annotateCall: the lower-MAPQ reads' annotation likelihoods (no filtered reads added)
    let lev: Option<Vec<crate::annot::Evidence>> = low.map(|l| l.iter().map(|smp| {
        let (keep, mut lk) = site_lk(st, smp, s0, s1, non_ref);
        if c.alleles.len() != alleles.len() && non_ref { update_non_ref(&mut lk, &in_call); }
        crate::annot::Evidence { reads: keep.iter().map(|&r| &smp.reads[r]).collect(), lk }
    }).collect());
    for smp in smps {
        let (keep, mut lk) = site_lk(st, smp, s0, s1, non_ref);
        if c.alleles.len() != alleles.len() && non_ref { update_non_ref(&mut lk, &in_call); }
        let mut reads: Vec<&crate::annot::ARead> = keep.iter().map(|&r| &smp.reads[r]).collect();
        for f in &smp.filt {
            if f.start <= s1 && s0 <= f.end {
                if std::env::var_os("SCANTK_ANNOT_DEBUG").is_some() {
                    eprintln!("scantk.rustAnnot rust-filtered {} {}-{} {:?}", st.loc, f.start, f.end, f.cig);
                }
                reads.push(f);
                for row in lk.iter_mut() { row.push(0.0); }
            }
        }
        evs.push(crate::annot::Evidence { reads, lk });
    }
    let end = st.loc + st.refa.len() as i64 - 1;
    let (info, per) = crate::annot::annotate(alleles, &c.alleles, st.loc, end, &evs, &c.gts, pairs, lev.as_deref());
    // 4e: ID and DB (annotateRsID/annotateOverlaps) ahead of the INFO annotations
    let id = match db {
        Some((d, contig)) => {
            let al: Vec<&[u8]> = c.alleles.iter().map(|&i| alleles[i].as_slice()).collect();
            d.borrow_mut().rsid(contig, st.loc, &al)?
        }
        None => None,
    };
    let mut s = match &id { Some(x) => format!("ID={} DB=1#", x), None => "ID=. DB=0#".to_string() };
    s.push_str(&info);
    for p in per { s.push('|'); s.push_str(&p); }
    Ok(s)
}

/// FFI: see gls_ffi.
#[no_mangle]
pub extern "C" fn rs_gls(ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int, out: *mut *const i32,
                         len: *mut usize) -> c_int {
    ffi("rs_gls", gls_ffi, ints, nints, bytes, nbytes, out, len)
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

/// Reads nh haplotypes (len, alignmentStartHapwrtRef, ncig, cig...) at ints[*i], bytes[*bo].
fn read_haps<'a>(ints: &[i32], bytes: &'a [u8], i: &mut usize, bo: &mut usize, nh: usize) -> Result<Vec<(&'a [u8], i64, Cig)>, String> {
    let get = |k: usize| ints.get(k).copied().ok_or_else(|| "short ints".to_string());
    let mut v = Vec::with_capacity(nh);
    for _ in 0..nh {
        let (len, st, nc) = (get(*i)? as usize, get(*i + 1)? as i64, get(*i + 2)? as usize);
        let cig: Cig = ints.get(*i + 3..*i + 3 + nc).ok_or("short ints")?.iter()
            .map(|&x| (OPS[(x & 0xf) as usize % 9], (x as u32) >> 4)).collect();
        *i += 3 + nc;
        let hap = bytes.get(*bo..*bo + len).ok_or("short bytes")?;
        *bo += len;
        v.push((hap, st, cig));
    }
    Ok(v)
}

fn push_event(out: &mut Vec<i32>, e: &Event) {
    out.extend_from_slice(&[e.start as i32, e.refb.len() as i32, e.alt.len() as i32]);
    out.extend(e.refb.iter().chain(e.alt.iter()).map(|&b| b as i32));
}

/// 4b check. ints: [nhap, fullRefStart, maxMnp, fullRefLen, regionStart, regionEnd, paddedStart, paddedEnd,
/// ctxStart, ctxLen, snpPad, indelPad, strPad, ngiven, swMatch, swMismatch, swOpen, swExtend, per given event:
/// start, refLen, altLen; per haplotype: isRef, locStart, locEnd, score bits (high, low), then len,
/// alignmentStartHapwrtRef, ncig, cig...]; bytes: full reference, reference window, given events' ref+alt,
/// haplotypes. Output: [nevents, events..., variation (0/1), variantStart, variantEnd, paddedStart, paddedEnd],
/// then with variation the haplotypes after trimTo and addGivenAlleles [n, per haplotype: isRef, alignStart,
/// len, ncig, cig..., bases...] and their variation events [n, events...]; [-1] when GATK would throw.
fn trim(ints: &[i32], bytes: &[u8], out: &mut Vec<i32>) -> Result<(), String> {
    let get = |i: usize| ints.get(i).copied().ok_or_else(|| "trim: short ints".to_string());
    let (nh, ref_start, max_mnp, rl) = (get(0)? as usize, get(1)? as i64, get(2)? as i64, get(3)? as usize);
    let region = (get(4)? as i64, get(5)? as i64);
    let padded = (get(6)? as i64, get(7)? as i64);
    let (ctx_start, cl) = (get(8)? as i64, get(9)? as usize);
    let a = TrimArgs { snp_pad: get(10)? as i64, indel_pad: get(11)? as i64, str_pad: get(12)? as i64 };
    let ng = get(13)? as usize;
    let p = SwParams { w_match: get(14)?, w_mismatch: get(15)?, w_open: get(16)?, w_extend: get(17)? };
    let refb = bytes.get(..rl).ok_or("trim: short bytes")?;
    let ctx = bytes.get(rl..rl + cl).ok_or("trim: short bytes")?;
    let (mut i, mut bo) = (18usize, rl + cl);
    let mut given = Vec::with_capacity(ng);
    for _ in 0..ng {
        let (st, gr, ga) = (get(i)? as i64, get(i + 1)? as usize, get(i + 2)? as usize);
        i += 3;
        let r = bytes.get(bo..bo + gr).ok_or("trim: short bytes")?.to_vec();
        let al = bytes.get(bo + gr..bo + gr + ga).ok_or("trim: short bytes")?.to_vec();
        bo += gr + ga;
        given.push(Event { start: st, refb: r, alt: al });
    }
    let mut haps = Vec::with_capacity(nh);
    for _ in 0..nh {
        let (is_ref, l0, l1) = (get(i)? != 0, get(i + 1)? as i64, get(i + 2)? as i64);
        let bits = ((get(i + 3)? as u32 as u64) << 32) | get(i + 4)? as u32 as u64;
        i += 5;
        let (b, st, cig) = read_haps(ints, bytes, &mut i, &mut bo, 1)?.pop().unwrap();
        haps.push(Hap { bases: b.to_vec(), cig, st, is_ref, loc: (l0, l1), score: f64::from_bits(bits) });
    }
    let mut maps = Vec::with_capacity(nh);
    for h in &haps {
        match event_map(&h.bases, &h.cig, h.st, refb, ref_start, max_mnp) {
            Ok(m) => maps.push(m),
            Err(_) => { out.push(-1); return Ok(()); }
        }
    }
    let ev = variation_events(&maps, &given);
    let r = match trim_spans(&ev, region, padded, ctx, ctx_start, &a) {
        Ok(r) => r,
        Err(_) => { out.push(-1); return Ok(()); }
    };
    out.push(ev.len() as i32);
    for e in &ev { push_event(out, e); }
    let pv = match r {
        None => { out.extend_from_slice(&[0, 0, 0, 0, 0]); return Ok(()); }
        Some((v, pv)) => { out.extend_from_slice(&[1, v.0 as i32, v.1 as i32, pv.0 as i32, pv.1 as i32]); pv }
    };
    let head = out.len();
    let fin = trim_to(&haps, pv).and_then(|mut t| { add_given(&mut t, &given, refb, ref_start, max_mnp, &p)?; Ok(t) });
    let fin = match fin { Ok(f) => f, Err(_) => { out.truncate(head); out.push(-1); return Ok(()); } };
    let mut fmaps = Vec::with_capacity(fin.len());
    for h in &fin {
        match event_map(&h.bases, &h.cig, h.st, refb, ref_start, max_mnp) {
            Ok(m) => fmaps.push(m),
            Err(_) => { out.truncate(head); out.push(-1); return Ok(()); }
        }
    }
    out.push(fin.len() as i32);
    for h in &fin {
        out.extend_from_slice(&[h.is_ref as i32, h.st as i32, h.bases.len() as i32, h.cig.len() as i32]);
        out.extend(h.cig.iter().map(|&(op, l)| ((l << 4) | OPS.iter().position(|&o| o == op).unwrap() as u32) as i32));
        out.extend(h.bases.iter().map(|&b| b as i32));
    }
    let fev = variation_events(&fmaps, &[]);
    out.push(fev.len() as i32);
    for e in &fev { push_event(out, e); }
    Ok(())
}

thread_local! { static OUT: RefCell<Vec<i32>> = const { RefCell::new(Vec::new()) }; }

fn ffi(name: &str, f: fn(&[i32], &[u8], &mut Vec<i32>) -> Result<(), String>, ints: *const i32, nints: c_int,
       bytes: *const u8, nbytes: c_int, out: *mut *const i32, len: *mut usize) -> c_int {
    let ints = if nints <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ints, nints as usize) } };
    let bytes = if nbytes <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(bytes, nbytes as usize) } };
    let r = OUT.with(|o| {
        let mut o = o.borrow_mut();
        o.clear();
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(ints, bytes, &mut o)));
        unsafe { *out = o.as_ptr(); *len = o.len(); }
        r
    });
    match r {
        Ok(Ok(())) => 0,
        Ok(Err(e)) => { eprintln!("scantk {}: {}", name, e); -2 }
        Err(_) => { eprintln!("scantk {}: panic", name); -2 }
    }
}

/// FFI: see events. *out stays valid until this thread's next call. Returns 0, or -2 after printing.
#[no_mangle]
pub extern "C" fn rs_events(ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int, out: *mut *const i32,
                            len: *mut usize) -> c_int {
    ffi("rs_events", events, ints, nints, bytes, nbytes, out, len)
}

/// FFI: see trim.
#[no_mangle]
pub extern "C" fn rs_trim(ints: *const i32, nints: c_int, bytes: *const u8, nbytes: c_int, out: *mut *const i32,
                          len: *mut usize) -> c_int {
    ffi("rs_trim", trim, ints, nints, bytes, nbytes, out, len)
}
