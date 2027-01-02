//! 4g: VCF record text as htsjdk's VCFEncoder writes it (htsjdk 5.0.0), for the records hc writes:
//! reference records (BP_RESOLUTION) and variant records of one or more samples.
//!
//! VCFEncoder: CHROM POS ID REF ALT; QUAL String.format("%.2f") less a trailing ".00" (missing: ".");
//! FILTER; INFO keys in TreeMap (String) order, a flag (Count=0) without "=", doubles through
//! formatVCFDouble; FORMAT: GT first, then the other keys sorted (calcVCFGenotypeKeys: GQ/DP/AD/PL when
//! any sample has them, extended attributes by name); per sample, trailing missing values dropped.

use crate::annot::jfmt;

/// VCFEncoder.formatVCFDouble.
pub fn fmt_double(d: f64) -> String {
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 { jfmt_e3(d) } else { "0.00".into() }
        } else {
            jfmt(d, 3)
        }
    } else {
        jfmt(d, 2) // (NaN lands here, as in Java: "NaN")
    }
}

/// Java String.format("%.3e", x): the shortest round-trip digits rounded half up to 4 significant
/// digits; exponent signed, at least two digits.
fn jfmt_e3(x: f64) -> String {
    if x.is_nan() { return "NaN".into(); }
    if x.is_infinite() { return if x > 0.0 { "Infinity".into() } else { "-Infinity".into() }; }
    let neg = x.is_sign_negative();
    let e = format!("{:e}", x.abs());
    let (mant, exp) = e.split_once('e').unwrap();
    let mut exp: i64 = exp.parse().unwrap();
    let mut d: Vec<u8> = mant.bytes().filter(|&c| c != b'.').map(|c| c - b'0').collect();
    if d.len() > 4 {
        let up = d[4] >= 5;
        d.truncate(4);
        if up {
            let mut k = 4;
            loop {
                if k == 0 { d.insert(0, 1); d.truncate(4); exp += 1; break; }
                k -= 1;
                if d[k] == 9 { d[k] = 0; } else { d[k] += 1; break; }
            }
        }
    }
    while d.len() < 4 { d.push(0); }
    if x == 0.0 { exp = 0; }
    format!("{}{}.{}{}{}e{}{:02}", if neg { "-" } else { "" }, d[0], d[1], d[2], d[3], if exp < 0 { '-' } else { '+' }, exp.abs())
}

/// formatQualValue.
pub fn fmt_qual(q: f64) -> String {
    let s = jfmt(q, 2);
    match s.strip_suffix(".00") { Some(t) => t.to_string(), None => s }
}

fn ints(v: &[i32]) -> String {
    v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
}

/// One genotype's FORMAT values by key (absent: missing).
#[derive(Default, Clone)]
pub struct Gt {
    pub gt: Option<(i32, i32, bool)>, // allele indices (-1 no-call), phased
    pub fields: Vec<(String, String)>,
}

/// A record's line (no newline). alleles: REF first; info: (key, value; "" for a flag), any order.
pub fn line(contig: &str, pos: i64, id: &str, alleles: &[&[u8]], qual: Option<f64>, filter: &str,
            info: &mut Vec<(String, String)>, gts: &[Gt]) -> String {
    let mut s = String::with_capacity(160);
    s.push_str(contig);
    s.push('\t');
    s.push_str(&pos.to_string());
    s.push('\t');
    s.push_str(id);
    s.push('\t');
    s.push_str(&String::from_utf8_lossy(alleles[0]));
    s.push('\t');
    if alleles.len() > 1 {
        for (i, a) in alleles[1..].iter().enumerate() {
            if i > 0 { s.push(','); }
            s.push_str(&String::from_utf8_lossy(a));
        }
    } else {
        s.push('.');
    }
    s.push('\t');
    match qual { Some(q) => s.push_str(&fmt_qual(q)), None => s.push('.') }
    s.push('\t');
    s.push_str(filter);
    s.push('\t');
    if info.is_empty() {
        s.push('.');
    } else {
        info.sort_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()));
        for (i, (k, v)) in info.iter().enumerate() {
            if i > 0 { s.push(';'); }
            s.push_str(k);
            if !v.is_empty() { s.push('='); s.push_str(v); }
        }
    }
    // FORMAT
    let mut keys: Vec<&str> = Vec::new();
    for g in gts {
        for (k, _) in &g.fields {
            if !keys.contains(&k.as_str()) { keys.push(k); }
        }
    }
    keys.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    let any_gt = gts.iter().any(|g| g.gt.is_some());
    if keys.is_empty() && !any_gt {
        return s;
    }
    s.push('\t');
    if any_gt {
        s.push_str("GT");
        for k in &keys { s.push(':'); s.push_str(k); }
    } else {
        s.push_str(&keys.join(":"));
    }
    for g in gts {
        s.push('\t');
        if any_gt {
            let (a, b, ph) = g.gt.unwrap_or((-1, -1, false));
            let al = |x: i32| if x < 0 { ".".to_string() } else { x.to_string() };
            s.push_str(&al(a));
            s.push(if ph { '|' } else { '/' });
            s.push_str(&al(b));
        }
        let mut vals: Vec<&str> = keys.iter().map(|k| g.fields.iter().find(|f| f.0 == *k).map(|f| f.1.as_str()).unwrap_or(".")).collect();
        while let Some(v) = vals.last() {
            if v.bytes().all(|c| c == b'.' || c == b',') { vals.pop(); } else { break; }
        }
        for (i, v) in vals.iter().enumerate() {
            if i > 0 || any_gt { s.push(':'); }
            s.push_str(v);
        }
    }
    s
}

/// A reference record (ReferenceConfidenceModel, hom-ref, <NON_REF>), with AD_MMQn/DP_MMQn when mm is set
/// (through line(); the writers use ref_line_into, which the tests hold to this).
#[cfg(test)]
pub fn ref_line(contig: &str, pos: i64, refb: u8, ad: [i32; 2], dp: i32, gq: i32, pl: [i32; 3],
                mm: Option<(i32, [i32; 2], i32)>) -> String {
    let mut f = vec![("AD".to_string(), ints(&ad)), ("DP".into(), dp.to_string()), ("GQ".into(), gq_str(gq)),
                     ("PL".into(), ints(&pl))];
    if let Some((n, mad, mdp)) = mm {
        f.push((format!("AD_MMQ{}", n), ints(&mad)));
        f.push((format!("DP_MMQ{}", n), mdp.to_string()));
    }
    let g = Gt { gt: Some((0, 0, false)), fields: f };
    line(contig, pos, ".", &[&[refb], b"<NON_REF>"], None, ".", &mut Vec::new(), &[g])
}

/// ref_line's text appended to `out` without building the record: the same bytes as line() writes for
/// it (FORMAT keys in line()'s byte order: GT, AD, AD_MMQn, DP, DP_MMQn, GQ, PL; integers are never
/// trailing missing values), with no allocation per record.
pub fn ref_line_into(out: &mut String, contig: &str, pos: i64, refb: u8, ad: [i32; 2], dp: i32, gq: i32, pl: [i32; 3],
                     mm: Option<(i32, [i32; 2], i32)>) {
    fn int(o: &mut String, x: i64) {
        let mut b = [0u8; 20];
        let (mut i, neg, mut v) = (20, x < 0, x.unsigned_abs());
        loop { i -= 1; b[i] = b'0' + (v % 10) as u8; v /= 10; if v == 0 { break; } }
        if neg { o.push('-'); }
        o.push_str(unsafe { std::str::from_utf8_unchecked(&b[i..]) });
    }
    out.push_str(contig);
    out.push('\t');
    int(out, pos);
    out.push_str("\t.\t");
    if refb.is_ascii() { out.push(refb as char); } else { out.push_str(&String::from_utf8_lossy(&[refb])); }
    out.push_str("\t<NON_REF>\t.\t.\t.\t");
    match mm {
        Some((n, _, _)) => { out.push_str("GT:AD:AD_MMQ"); int(out, n as i64); out.push_str(":DP:DP_MMQ"); int(out, n as i64); out.push_str(":GQ:PL\t0/0:"); }
        None => out.push_str("GT:AD:DP:GQ:PL\t0/0:"),
    }
    int(out, ad[0] as i64); out.push(','); int(out, ad[1] as i64); out.push(':');
    if let Some((_, mad, _)) = mm { int(out, mad[0] as i64); out.push(','); int(out, mad[1] as i64); out.push(':'); }
    int(out, dp as i64); out.push(':');
    if let Some((_, _, mdp)) = mm { int(out, mdp as i64); out.push(':'); }
    int(out, gq.min(99) as i64); out.push(':');
    int(out, pl[0] as i64); out.push(','); int(out, pl[1] as i64); out.push(','); int(out, pl[2] as i64);
}

pub fn int_list(v: &[i32]) -> String { ints(v) }

/// IntGenotypeFieldAccessors' GQ: capped at VCFConstants.MAX_GENOTYPE_QUAL (99) when written.
pub fn gq_str(gq: i32) -> String { gq.min(99).to_string() }

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn doubles() {
        assert_eq!(fmt_double(0.0), "0.00");
        assert_eq!(fmt_double(0.5), "0.500");
        assert_eq!(fmt_double(1.0), "1.00");
        assert_eq!(fmt_double(f64::NAN), "NaN");
        assert_eq!(fmt_double(0.005), "5.000e-03");
        assert_eq!(fmt_qual(0.0), "0");
        assert_eq!(fmt_qual(164.96), "164.96");
    }
    #[test]
    fn ref_lines() {
        for mm in [None, Some((1, [12, 0], 13)), Some((20, [0, 3], 3))] {
            for (pos, refb, ad, dp, gq, pl) in [(1i64, b'N', [0, 0], 0, 0, [0, 0, 0]), (48_501_568, b'A', [31, 2], 35, 120, [0, 45, 1234]),
                                                (7, b'c', [0, 1], 1, 3, [3, 0, 30]), (9_999_999_999, b'T', [-1, 5], -2, -7, [-1, 0, i32::MAX])] {
                let mut o = String::from("x");
                ref_line_into(&mut o, "22", pos, refb, ad, dp, gq, pl, mm);
                assert_eq!(&o[1..], ref_line("22", pos, refb, ad, dp, gq, pl, mm));
            }
        }
    }
}
