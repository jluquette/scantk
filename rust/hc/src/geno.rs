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

const SPAN_DEL: &[u8] = b"*";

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
