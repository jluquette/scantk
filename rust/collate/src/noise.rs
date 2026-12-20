//! The sharing test's null model and tail probabilities.
//!
//! Null: at a position with no variant, cell i shows at least one non-reference read (MAPQ 60)
//! with probability p_i(context, depth), read from the cell's noise table (scantk pack,
//! stats/noise.tsv.gz). Cells are independent, so the number of cells showing one, K, is
//! Poisson-binomial; the test's p-value is P(K >= k).

use crate::ffi::{bgzf_read_all, member_url, R};

pub const NCTX: usize = 32;
pub const ND: usize = 349;
/// Pseudo-positions with which a (context, depth) rate is shrunk toward the depth's rate over
/// all contexts: bins with few positions borrow strength, well-filled bins keep their own rate.
pub const SHRINK: f64 = 1000.0;
/// Depth bins are pooled with neighbours until they hold this many positions.
pub const MIN_POOL: f64 = 10000.0;

/// The depth bins of scantk pack (pack_bg.c): 0-249 exact, 250-299, then 100 wide, 10000+.
pub fn dbin(d: u32) -> usize {
    if d < 250 { d as usize } else if d < 300 { 250 } else { (251 + (d as usize - 300) / 100).min(ND - 1) }
}

fn dbin_label(s: &str) -> Option<usize> {
    if let Ok(d) = s.parse::<usize>() { return if d < 250 { Some(d) } else { None }; }
    if s == "250-299" { return Some(250); }
    if s == "10000+" { return Some(ND - 1); }
    let (a, _) = s.split_once('-')?;
    let a = a.parse::<usize>().ok()?;
    if a >= 300 && (a - 300) % 100 == 0 { Some(251 + (a - 300) / 100) } else { None }
}

fn base(b: u8) -> Option<usize> { match b { b'A' => Some(0), b'C' => Some(1), b'G' => Some(2), b'T' => Some(3), _ => None } }

/// Trinucleotide to 0..31, collapsed to a C or T middle base (as pack_bg.c); None if not ACGT.
pub fn ctx(a: u8, m: u8, b: u8) -> Option<usize> {
    let (mut x, mut y, mut z) = (base(a)?, base(m)?, base(b)?);
    if y == 0 || y == 2 { let t = 3 - z; z = 3 - x; x = t; y = 3 - y; }
    Some(x * 8 + if y == 3 { 4 } else { 0 } + z)
}

fn ctx_label(s: &str) -> Option<usize> { let b = s.as_bytes(); if b.len() != 3 { return None; } ctx(b[0], b[1], b[2]) }

/// A cell's null rates p(context, depth bin).
pub struct Model { pub p: Vec<f64> }

impl Model {
    pub fn rate(&self, c: usize, depth: u32) -> f64 { self.p[c * ND + dbin(depth)] }

    /// From the cell's CREV.
    pub fn load(crev: &str) -> R<Model> {
        let d = bgzf_read_all(&member_url(crev, "stats/noise.tsv.gz"))
            .map_err(|_| format!("{}: no stats/noise.tsv.gz: make the cell's CREV with a scantk pack that writes background tables", crev))?;
        let t = String::from_utf8(d).map_err(|_| format!("{}: noise table is not UTF-8", crev))?;
        let mut n = vec![0f64; NCTX * ND];
        let mut x = vec![0f64; NCTX * ND];
        for l in t.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() != 5 { return Err(format!("{}: noise table row with {} columns", crev, f.len())); }
            if f[1] != "60" { continue; }
            let bad = || format!("{}: bad noise table row: {}", crev, l);
            let c = ctx_label(f[0]).ok_or_else(bad)?;
            let b = dbin_label(f[2]).ok_or_else(bad)?;
            let k: f64 = f[4].parse().map_err(|_| bad())?;
            n[c * ND + b] += k;
            if f[3] != "0" { x[c * ND + b] += k; }
        }
        Ok(Model::fit(&n, &x))
    }

    /// n: positions per (context, depth bin); x: those with at least one non-reference read.
    pub fn fit(n: &[f64], x: &[f64]) -> Model {
        // depth-bin rates over all contexts, pooling neighbours until MIN_POOL positions
        let mut nd = vec![0f64; ND];
        let mut xd = vec![0f64; ND];
        for c in 0..NCTX { for b in 0..ND { nd[b] += n[c * ND + b]; xd[b] += x[c * ND + b]; } }
        let total: f64 = nd.iter().sum();
        let all = if total > 0.0 { xd.iter().sum::<f64>() / total } else { 0.0 };
        let mut pd = vec![all; ND];
        for b in 0..ND {
            let (mut lo, mut hi) = (b, b);
            let (mut sn, mut sx) = (nd[b], xd[b]);
            while sn < MIN_POOL && (lo > 0 || hi + 1 < ND) {
                if lo > 0 { lo -= 1; sn += nd[lo]; sx += xd[lo]; }
                if sn < MIN_POOL && hi + 1 < ND { hi += 1; sn += nd[hi]; sx += xd[hi]; }
            }
            if sn > 0.0 { pd[b] = sx / sn; }
        }
        let mut p = vec![0f64; NCTX * ND];
        for c in 0..NCTX {
            for b in 0..ND {
                let i = c * ND + b;
                // a floor: never claim a cell cannot show an error read
                p[i] = ((x[i] + SHRINK * pd[b]) / (n[i] + SHRINK)).max(1e-6);
            }
        }
        Model { p }
    }
}

/// P(K >= k) for K Poisson-binomial with success probabilities ps; exact, computed without
/// subtracting from 1 (states 0..k-1 and an absorbing "k or more").
pub fn pb_upper(ps: &[f64], k: usize) -> f64 {
    if k == 0 { return 1.0; }
    if k > ps.len() { return 0.0; }
    let mut v = vec![0f64; k + 1];
    v[0] = 1.0;
    for &p in ps {
        let q = 1.0 - p;
        v[k] += v[k - 1] * p;
        for j in (1..k).rev() { v[j] = v[j] * q + v[j - 1] * p; }
        v[0] *= q;
    }
    v[k].min(1.0)
}

/// P(X >= k) for X ~ Poisson(mu). At least as large as the Poisson-binomial tail with the same
/// mean for k > mu + 1 (Hoeffding 1956), so it screens conservatively.
pub fn poisson_upper(k: u32, mu: f64) -> f64 {
    if k == 0 { return 1.0; }
    if mu <= 0.0 { return 0.0; }
    let lnf = |j: u32| -> f64 { (1..=j).map(|i| (i as f64).ln()).sum() };
    if (k as f64) <= mu {
        let mut s = 0.0;
        let mut t = (-mu).exp();
        for j in 0..k { if j > 0 { t *= mu / j as f64; } s += t; }
        return (1.0 - s).max(0.0);
    }
    let mut t = (-mu + k as f64 * mu.ln() - lnf(k)).exp();
    let mut s = 0.0;
    let mut j = k;
    while t > s * 1e-17 && j < k + 10000 { s += t; j += 1; t *= mu / j as f64; }
    s.min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn brute(ps: &[f64], k: usize) -> f64 {
        let n = ps.len();
        let mut s = 0.0;
        for m in 0u32..(1 << n) {
            if (m.count_ones() as usize) < k { continue; }
            let mut pr = 1.0;
            for (i, &p) in ps.iter().enumerate() { pr *= if m >> i & 1 == 1 { p } else { 1.0 - p }; }
            s += pr;
        }
        s
    }
    #[test]
    fn pb() {
        let ps = [0.1, 0.02, 0.3, 0.05, 0.5, 0.001, 0.2, 0.07];
        for k in 0..=9 { assert!((pb_upper(&ps, k) - brute(&ps, k)).abs() < 1e-14, "k={}", k); }
        let tiny = vec![1e-5; 50];
        let v = pb_upper(&tiny, 10);
        assert!(v > 0.0 && v < 1e-35);
    }
    #[test]
    fn poisson() {
        assert!((poisson_upper(1, 0.5) - (1.0 - (-0.5f64).exp())).abs() < 1e-15);
        assert!((poisson_upper(3, 2.0) - (1.0 - (-2.0f64).exp() * (1.0 + 2.0 + 2.0))).abs() < 1e-14);
        let ps = [0.1, 0.02, 0.3, 0.05, 0.2, 0.07];
        let mu: f64 = ps.iter().sum();
        for k in 2..=6 { assert!(poisson_upper(k as u32, mu) >= pb_upper(&ps, k), "k={}", k); }
    }
    #[test]
    fn contexts() {
        assert_eq!(ctx(b'A', b'C', b'G'), ctx(b'C', b'G', b'T'));
        assert_eq!(ctx(b'A', b'T', b'A'), ctx(b'T', b'A', b'T'));
        assert_eq!(ctx(b'A', b'N', b'A'), None);
        let mut seen = std::collections::HashSet::new();
        for a in b"ACGT" { for m in b"ACGT" { for b in b"ACGT" { seen.insert(ctx(*a, *m, *b).unwrap()); } } }
        assert_eq!(seen.len(), 32);
        assert_eq!((dbin(249), dbin(250), dbin(299), dbin(300), dbin(399), dbin(400), dbin(20000)), (249, 250, 250, 251, 251, 252, ND - 1));
        for d in [0u32, 17, 249, 250, 260, 300, 450, 9999, 10000, 50000] {
            let b = dbin(d);
            let label = if b < 250 { b.to_string() } else if b == 250 { "250-299".into() } else if b == ND - 1 { "10000+".into() }
                        else { format!("{}-{}", 300 + (b - 251) * 100, 399 + (b - 251) * 100) };
            assert_eq!(dbin_label(&label), Some(b));
        }
    }
}
