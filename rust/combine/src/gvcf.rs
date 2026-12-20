//! GVCF records from scantk hc (one sample, per-base reference blocks), and allele normalization.

use crate::ffi::R;

/// The parts of a GVCF record combine uses. Counts are -1 when missing.
pub struct Rec<'a> {
    pub pos: u32,
    pub refa: &'a str,
    pub alts: Vec<&'a str>,
    pub ad: Vec<i32>,
    pub ad1: Vec<i32>,
    pub dp: i32,
    pub dp1: i32,
}

fn int(s: &str) -> i32 { s.parse::<i32>().unwrap_or(-1) }

pub fn parse(line: &[u8]) -> R<Rec<'_>> {
    let line = std::str::from_utf8(line).map_err(|_| "GVCF: a line is not UTF-8".to_string())?;
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 10 { return Err(format!("GVCF: a record has {} columns, expected 10 (one sample)", f.len())); }
    let pos = f[1].parse::<u32>().map_err(|_| format!("GVCF: bad position {}", f[1]))?;
    let keys: Vec<&str> = f[8].split(':').collect();
    let vals: Vec<&str> = f[9].split(':').collect();
    let get = |k: &str| keys.iter().position(|x| *x == k).and_then(|i| vals.get(i).copied());
    let list = |k: &str| get(k).map(|v| v.split(',').map(int).collect()).unwrap_or_default();
    Ok(Rec {
        pos, refa: f[3], alts: f[4].split(',').collect(),
        ad: list("AD"), ad1: list("AD_MMQ1"),
        dp: get("DP").map(int).unwrap_or(-1), dp1: get("DP_MMQ1").map(int).unwrap_or(-1),
    })
}

/// The sample name: the 10th column of the #CHROM line.
pub fn sample_name(header: &str) -> Option<String> {
    header.lines().rev().find(|l| l.starts_with("#CHROM")).and_then(|l| l.split('\t').nth(9)).map(String::from)
}

/// A site's key: position and minimal alleles (common suffix, then common prefix removed while both
/// alleles keep at least one base). GVCF alleles padded to a longer reference (CTTT>CTT) and
/// minimal ones (CT>C) get the same key.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Key { pub pos: u32, pub refa: String, pub alt: String }

pub fn normalize(pos: u32, refa: &str, alt: &str) -> Key {
    let (r, a) = (refa.as_bytes(), alt.as_bytes());
    let (mut re, mut ae) = (r.len(), a.len());
    while re > 1 && ae > 1 && r[re - 1].eq_ignore_ascii_case(&a[ae - 1]) { re -= 1; ae -= 1; }
    let mut s = 0;
    while re - s > 1 && ae - s > 1 && r[s].eq_ignore_ascii_case(&a[s]) { s += 1; }
    Key { pos: pos + s as u32, refa: refa[s..re].to_ascii_uppercase(), alt: alt[s..ae].to_ascii_uppercase() }
}

/// snv, indel or mnv.
pub fn muttype(k: &Key) -> &'static str {
    match (k.refa.len(), k.alt.len()) { (1, 1) => "snv", (a, b) if a == b => "mnv", _ => "indel" }
}

/// An allele combine catalogs: not the symbolic <NON_REF>, not the spanning deletion *.
pub fn is_real(alt: &str) -> bool { alt != "<NON_REF>" && alt != "*" && !alt.starts_with('<') }

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn norm() {
        assert_eq!(normalize(10, "CTTT", "CTT"), Key { pos: 10, refa: "CT".into(), alt: "C".into() });
        assert_eq!(normalize(10, "CT", "C"), Key { pos: 10, refa: "CT".into(), alt: "C".into() });
        assert_eq!(normalize(10, "ACG", "ATG"), Key { pos: 11, refa: "C".into(), alt: "T".into() });
        assert_eq!(normalize(10, "A", "AT"), Key { pos: 10, refa: "A".into(), alt: "AT".into() });
        assert_eq!(normalize(10, "TCC", "TC"), Key { pos: 10, refa: "TC".into(), alt: "T".into() });
        assert_eq!(muttype(&normalize(1, "AC", "GT")), "mnv");
    }
    #[test]
    fn rec() {
        let r = parse(b"22\t100\t.\tC\tT,<NON_REF>\t50\t.\t.\tGT:AD:AD_MMQ1:DP:DP_MMQ1:GQ:PL\t0/1:5,3,0:6,3,0:8:9:40:1,2,3").unwrap();
        assert_eq!((r.pos, r.ad.clone(), r.ad1.clone(), r.dp, r.dp1), (100, vec![5, 3, 0], vec![6, 3, 0], 8, 9));
        assert_eq!(r.alts, vec!["T", "<NON_REF>"]);
    }
}
