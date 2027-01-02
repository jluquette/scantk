//! Stage 4e: HaplotypeCaller's standard GVCF annotations (GATK 4.7.0.0) in Rust: FORMAT AD, DP and SB;
//! INFO DP, RAW_MQandDP, BaseQRankSum, MQRankSum, ReadPosRankSum and ExcessHet. Each follows GATK's
//! annotation class (named at each function); docs/notes/rust-hc.md, "4e".
use crate::asm::sw::Cig;

/// One read as the annotation engine sees it: the realigned read (or, for reads filterNonPassingReads
/// removed, the trimmed read) with its strand, mapping quality and base qualities.
pub struct ARead { pub name: Vec<u8>, pub start: i64, pub end: i64, pub cig: Cig, pub rev: bool, pub mapq: u8, pub quals: Vec<u8> }

impl ARead {
    /// htsjdk SAMRecord.getSoftStart: start minus the leading soft clips (hard clips skipped)
    fn soft_start(&self) -> i64 {
        let mut s = self.start;
        for &(op, l) in &self.cig { if op == b'S' { s -= l as i64; } else if op != b'H' { break; } }
        s
    }
    /// htsjdk SAMRecord.getSoftEnd
    fn soft_end(&self) -> i64 {
        let mut e = self.end;
        for &(op, l) in self.cig.iter().rev() { if op == b'S' { e += l as i64; } else if op != b'H' { break; } }
        e
    }
}

const INFORMATIVE: f64 = 0.2;   // AlleleLikelihoods.LOG_10_INFORMATIVE_THRESHOLD
const MQ_UNAVAILABLE: u8 = 255;

/// AlleleLikelihoods.searchBestAllele (canBeReference) with optional tie-breaking priorities: the best
/// allele and whether it is informative (BestAllele.isInformative).
fn best(col: &[f64], prio: Option<&[f64]>) -> (usize, bool) { let (b, inf, _) = best_conf(col, prio); (b, inf) }

/// best, with BestAllele.confidence.
fn best_conf(col: &[f64], prio: Option<&[f64]>) -> (usize, bool, f64) {
    let n = col.len();
    let (mut b, mut sb) = (0usize, 0usize);
    let (bl0, mut sl) = (col[0], f64::NEG_INFINITY);
    let mut bl = bl0;
    for a in 1..n {
        let c = col[a];
        if c > bl { sb = b; b = a; sl = bl; bl = c; } else if c > sl { sb = a; sl = c; }
    }
    if let Some(p) = prio {
        if bl - sl < INFORMATIVE {
            let (mut bp, mut sp) = (p[b], p[sb]);
            for a in 0..n {
                let c = col[a];
                if a == b || bl - c > INFORMATIVE { continue; }
                if p[a] > bp { sb = b; b = a; sp = bp; bp = p[a]; } else if p[a] > sp { sb = a; sp = p[a]; }
            }
        }
    }
    let bl = col[b];
    let sl = if sb != b { col[sb] } else { f64::NEG_INFINITY };
    let conf = if bl == sl { 0.0 } else { bl - sl };
    (b, conf > INFORMATIVE, conf)
}

/// ScantkPairs.count(dedup) for one sample: per allele of the call, the reads of each name counted once
/// (ScantkPairs.keep), and the number of names. fr: (name, allele, informative, confidence) in read order.
fn pair_counts(fr: &[(&[u8], usize, bool, f64)], nal: usize) -> (Vec<i32>, i32) {
    let mut order: Vec<&[u8]> = Vec::new();
    let mut by: std::collections::HashMap<&[u8], Vec<usize>> = std::collections::HashMap::new();
    for (i, f) in fr.iter().enumerate() {
        by.entry(f.0).or_insert_with(|| { order.push(f.0); Vec::new() }).push(i);
    }
    let mut c = vec![0i32; nal];
    for n in &order {
        let (mut best, mut tie): (Option<usize>, bool) = (None, false);
        for &i in &by[n] {
            let f = &fr[i];
            if !f.2 { continue; }
            match best {
                None => best = Some(i),
                Some(b) if f.1 == fr[b].1 => { if f.3 > fr[b].3 { best = Some(i); } }
                Some(b) => {
                    if f.3 > fr[b].3 { best = Some(i); tie = false; } else if f.3 == fr[b].3 { tie = true; }
                }
            }
        }
        if !tie { if let Some(b) = best { c[fr[b].1] += 1; } }
    }
    (c, order.len() as i32)
}

/// ReadUtils.getReadIndexForReferenceCoordinate(alignmentStart, cigar, refCoord): (read index, operator).
fn read_index(start: i64, cig: &Cig, coord: i64) -> Option<(i64, u8)> {
    if coord < start { return None; }
    let (mut lr, mut lf) = (0i64, start);
    for &(op, l) in cig {
        let (fr, ff) = (lr, lf);
        let reads = matches!(op, b'M' | b'I' | b'S' | b'=' | b'X');
        let refs = matches!(op, b'M' | b'D' | b'N' | b'=' | b'X');
        lr += if reads { l as i64 } else { 0 };
        lf += if refs || op == b'S' { l as i64 } else { 0 };
        if ff <= coord && coord < lf { return Some((fr + if reads { coord - ff } else { 0 }, op)); }
    }
    None
}

/// BaseQualityRankSumTest.getReadBaseQuality
fn base_qual(r: &ARead, pos: i64) -> Option<f64> {
    if pos < r.start || r.end < pos { return None; }
    match read_index(r.soft_start(), &r.cig, pos) {
        Some((i, op)) if matches!(op, b'M' | b'I' | b'S' | b'=' | b'X') => r.quals.get(i as usize).map(|&q| q as f64),
        _ => None,
    }
}

/// ReadPosRankSumTest.getReadPosition
fn read_pos(r: &ARead, vs: i64, ve: i64) -> Option<f64> {
    if r.start == ve + 1 && r.cig.iter().map(|c| c.0).find(|&o| o != b'S' && o != b'H') == Some(b'I') { return Some(0.0); }
    let (off, _) = read_index(r.soft_start(), &r.cig, vs)?;
    let lh = match r.cig.first() { Some(&(b'H', l)) => l as i64, _ => 0 };
    let th = match r.cig.last() { Some(&(b'H', l)) => l as i64, _ => 0 };
    let left = lh + off;
    let right = r.quals.len() as i64 - 1 - off + th;
    Some(left.min(right) as f64)
}

// ---- MannWhitneyU (GATK utils), FIRST_DOMINATES ----

/// commons-math3 Erf.erfInv (Giles), FastMath.log/sqrt as libm's.
fn erf_inv(x: f64) -> f64 {
    let mut w = -((1.0 - x) * (1.0 + x)).ln();
    let mut p;
    if w < 6.25 {
        w -= 3.125;
        p = -3.64441206401782E-21;
        for c in [-1.6850591381820166E-19, 1.28584807152564E-18, 1.1157877678025181E-17, -1.333171662854621E-16,
                  2.0972767875968562E-17, 6.637638134358324E-15, -4.054566272975207E-14, -8.151934197605472E-14,
                  2.6335093153082323E-12, -1.2975133253453532E-11, -5.415412054294628E-11, 1.0512122733215323E-9,
                  -4.112633980346984E-9, -2.9070369957882005E-8, 4.2347877827932404E-7, -1.3654692000834679E-6,
                  -1.3882523362786469E-5, 1.8673420803405714E-4, -7.40702534166267E-4, -0.006033670871430149,
                  0.24015818242558962, 1.6536545626831027] { p = c + p * w; }
    } else if w < 16.0 {
        w = w.sqrt() - 3.25;
        p = 2.2137376921775787E-9;
        for c in [9.075656193888539E-8, -2.7517406297064545E-7, 1.8239629214389228E-8, 1.5027403968909828E-6,
                  -4.013867526981546E-6, 2.9234449089955446E-6, 1.2475304481671779E-5, -4.7318229009055734E-5,
                  6.828485145957318E-5, 2.4031110387097894E-5, -3.550375203628475E-4, 9.532893797373805E-4,
                  -0.0016882755560235047, 0.002491442096107851, -0.003751208507569241, 0.005370914553590064,
                  1.0052589676941592, 3.0838856104922208] { p = c + p * w; }
    } else if !w.is_infinite() {
        w = w.sqrt() - 5.0;
        p = -2.7109920616438573E-11;
        for c in [-2.555641816996525E-10, 1.5076572693500548E-9, -3.789465440126737E-9, 7.61570120807834E-9,
                  -1.496002662714924E-8, 2.914795345090108E-8, -6.771199775845234E-8, 2.2900482228026655E-7,
                  -9.9298272942317E-7, 4.526062597223154E-6, -1.968177810553167E-5, 7.599527703001776E-5,
                  -2.1503011930044477E-4, -1.3871931833623122E-4, 1.0103004648645344, 4.849906401408584] { p = c + p * w; }
    } else {
        p = f64::INFINITY;
    }
    p * x
}

/// MannWhitneyU.calculateRank: (value, rank, series) in merged order, 1-based float ranks, ties averaged;
/// and the tie counts.
fn ranks(s1: &[f64], s2: &[f64]) -> (Vec<(f64, f32, u8)>, Vec<i32>) {
    let n = s1.len() + s2.len();
    let (mut i, mut j) = (0, 0);
    let mut v: Vec<(f64, f32, u8)> = Vec::with_capacity(n);
    while v.len() < n {
        let r = (v.len() + 1) as f32;
        if i >= s1.len() { v.push((s2[j], r, 2)); j += 1; }
        else if j >= s2.len() { v.push((s1[i], r, 1)); i += 1; }
        else if s1[i] <= s2[j] { v.push((s1[i], r, 1)); i += 1; }
        else { v.push((s2[j], r, 2)); j += 1; }
    }
    let mut ties = Vec::new();
    let mut i = 0;
    while i < n {
        let mut rank = v[i].1;
        let mut count = 1;
        let mut j = i + 1;
        while j < n && v[j].0 == v[i].0 { rank += v[j].1; count += 1; j += 1; }
        if count > 1 {
            rank /= count as f32;
            for x in v.iter_mut().skip(i).take(count) { x.1 = rank; }
            ties.push(count as i32);
        }
        i += count;
    }
    (v, ties)
}

/// MannWhitneyU.test(series1, series2, FIRST_DOMINATES).getZ()
fn mwu_z(series1: &[f64], series2: &[f64]) -> f64 {
    let (n1, n2) = (series1.len(), series2.len());
    if n1 == 0 || n2 == 0 { return f64::NAN; }
    let (mut s1, mut s2) = (series1.to_vec(), series2.to_vec());
    s1.sort_by(|a, b| a.total_cmp(b));
    s2.sort_by(|a, b| a.total_cmp(b));
    let (rk, ties) = ranks(&s1, &s2);
    let len = rk.len() as i32;
    let mut nties = 0.0f64;
    for &c in &ties { if c != len { nties += (c as f64).powi(3) - c as f64; } }
    let mut r1 = 0f32;
    for x in &rk { if x.2 == 1 { r1 += x.1; } }
    let n1d = n1 as f64;
    let u = r1 as f64 - ((n1d * (n1d + 1.0)) / 2.0);
    if n1 >= 10 || n2 >= 10 {
        let (a, b) = (n1 as i64, n2 as i64);
        let m = (a * b) as f64 / 2.0;
        let corr = if nties == 0.0 { 0.0 } else { -0.5 };
        let sigma = (((a * b) as f64 / 12.0) * ((a + b + 1) as f64 - nties / ((a + b) * (a + b - 1)) as f64)).sqrt();
        (u - m - corr) / sigma
    } else {
        // permutationTest: every arrangement of n1 zeros and n2 ones over the ranks; ranks are multiples of
        // 0.5, so the histogram of round(2U) is counted exactly by subset sums of 2 x rank
        let twice: Vec<i64> = rk.iter().map(|x| (x.1 as f64 * 2.0) as i64).collect();
        let tot: i64 = twice.iter().sum();
        let mut dp = vec![vec![0f64; tot as usize + 1]; n1 + 1];
        dp[0][0] = 1.0;
        for &t in &twice {
            for k in (1..=n1).rev() {
                for s in (t as usize..=tot as usize).rev() { let add = dp[k - 1][s - t as usize]; dp[k][s] += add; }
            }
        }
        let base = (n1 * (n1 + 1)) as i64;   // 2 x n1(n1+1)/2
        let key = (2.0 * u + 0.5).floor() as i64;
        let (mut at, mut below, mut count) = (0f64, 0f64, 0f64);
        for (s, &c) in dp[n1].iter().enumerate() {
            if c == 0.0 { continue; }
            let k = s as i64 - base;
            count += c;
            if k == key { at += c; } else if k < key { below += c; }
        }
        let p = (at / 2.0 + below) / count;
        0.0 + (1.0 * std::f64::consts::SQRT_2) * erf_inv(2.0 * p - 1.0)
    }
}

/// Java String.format("%.Nf", x): the shortest round-trip digits rounded half up (FormattedFloatingDecimal).
pub fn jfmt(x: f64, prec: usize) -> String {
    if x.is_nan() { return "NaN".into(); }
    if x.is_infinite() { return if x > 0.0 { "Infinity".into() } else { "-Infinity".into() }; }
    let neg = x.is_sign_negative();
    let e = format!("{:e}", x.abs());
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i64 = exp.parse().unwrap();
    let mut digits: Vec<u8> = mant.bytes().filter(|&c| c != b'.').map(|c| c - b'0').collect();
    // value = 0.d1 d2 ... x 10^(exp + 1): digits before the point
    let mut point = exp + 1;
    // keep digits up to prec after the point, rounding half up
    let keep = point + prec as i64;
    if keep < 0 {
        digits = vec![0];
        point = 1;
    } else if (keep as usize) < digits.len() {
        let up = digits[keep as usize] >= 5;
        digits.truncate(keep as usize);
        if up {
            let mut k = digits.len();
            loop {
                if k == 0 { digits.insert(0, 1); point += 1; break; }
                k -= 1;
                if digits[k] == 9 { digits[k] = 0; } else { digits[k] += 1; break; }
            }
        }
        if digits.is_empty() { digits = vec![0]; point = 1; }
    }
    let mut s = String::new();
    if neg { s.push('-'); }
    if point <= 0 { s.push('0'); } else {
        for k in 0..point as usize { s.push((b'0' + digits.get(k).copied().unwrap_or(0)) as char); }
    }
    if prec > 0 {
        s.push('.');
        for k in 0..prec as i64 {
            let idx = point + k;
            s.push((b'0' + if idx < 0 { 0 } else { digits.get(idx as usize).copied().unwrap_or(0) }) as char);
        }
    }
    s
}

/// ExcessHet.exactTest
fn excess_het_test(het: i32, refc: i32, hom: i32) -> f64 {
    let (hr, hc) = if refc < hom { (refc, hom) } else { (hom, refc) };
    let rare = 2 * hr + het;
    let n = het + hc + hr;
    let mut probs = vec![0f64; rare as usize + 1];
    let mut mid = (rare as f64 * (2.0 * n as f64 - rare as f64) / (2.0 * n as f64 - 1.0)).floor() as i32;
    if mid % 2 != rare % 2 { mid += 1; }
    probs[mid as usize] = 1.0;
    let mut sum = 1.0;
    let (mut ch, mut cr, mut cc) = (mid, (rare - mid) / 2, 0);
    cc = n - ch - cr + cc;
    while ch >= 2 {
        let pp = probs[ch as usize] * ch as f64 * (ch as f64 - 1.0) / (4.0 * (cr as f64 + 1.0) * (cc as f64 + 1.0));
        if pp < 1.0E-16 { break; }
        probs[ch as usize - 2] = pp;
        sum += pp;
        ch -= 2; cr += 1; cc += 1;
    }
    ch = mid; cr = (rare - mid) / 2; cc = n - ch - cr;
    while ch <= rare - 2 {
        let pp = probs[ch as usize] * 4.0 * cr as f64 * cc as f64 / ((ch as f64 + 2.0) * (ch as f64 + 1.0));
        if pp < 1.0E-16 { break; }
        probs[ch as usize + 2] = pp;
        sum += pp;
        ch += 2; cr -= 1; cc -= 1;
    }
    let right = probs[het as usize] / sum;
    if het == rare { return 0f64.max(1f64.min(right)); }
    let mut tail = 0.0;
    for &x in &probs[het as usize + 1..] { tail += x; }
    0f64.max(1f64.min(right + tail / sum))
}

/// MathUtils.fastRound
fn fast_round(d: f64) -> i64 { if d > 0.0 { (d + 0.5) as i64 } else { (d - 0.5) as i64 } }

/// GenotypeUtils.computeDiploidGenotypeCounts over genotypes (GT allele indices, -1 no-call; GQ, -1 for none;
/// PLs, empty for none), nalt alternates (<NON_REF> included): (two refs, one ref, no refs). round: ExcessHet's
/// rounded contributions; otherwise InbreedingCoeff's.
pub fn genotype_counts(gts: &[(i32, i32, i32, Vec<i32>)], nalt: usize, round: bool) -> (f64, f64, f64) {
    let (mut two, mut one, mut none) = (0f64, 0f64, 0f64);
    for (g0, g1, gq, pl) in gts {
        if pl.is_empty() {
            // without likelihoods only a called hom-ref genotype with GQ counts (isCalledAndDiploidWithLikelihoodsOrWithGQ)
            if !(*g0 == 0 && *g1 == 0 && *gq >= 0) { continue; }
            if round { two += 1.0; }
            else if *gq == 0 { two += 1.0 / 3.0; one += 1.0 / 3.0; none += 1.0 / 3.0; }
            else { let p = 1.0 - 10f64.powf(*gq as f64 / -10.0); two += p; one += 1.0 - p; }
            continue;
        }
        // normalizeFromLog10ToLinearSpace(PL / -10)
        let gl: Vec<f64> = pl.iter().map(|&x| x as f64 / -10.0).collect();
        let mi = { let mut m = 0; for i in 1..gl.len() { if gl[i] > gl[m] { m = i; } } m };
        let mx = gl[mi];
        let mut s = 1.0;
        for (i, &x) in gl.iter().enumerate() { if i != mi && x != f64::NEG_INFINITY { s += 10f64.powf(x - mx); } }
        let lsum = mx + if s != 1.0 { s.log10() } else { 0.0 };
        let norm: Vec<f64> = gl.iter().map(|&x| 10f64.powf(x - lsum)).collect();
        let bi: Vec<f64> = if nalt > 1 {
            let mut m = 0;
            for i in 1..norm.len() { if norm[i] > norm[m] { m = i; } }
            let (a, b) = { let mut k = 0; let mut r = (0, 0); 'o: for bb in 0..=nalt { for aa in 0..=bb { if k == m { r = (aa, bb); break 'o; } k += 1; } } r };
            if a != 0 && b != 0 { none += 1.0; continue; }
            let (mut ml, mut hi, mut vi) = (norm[1], 1usize, 2usize);
            for k in 1..=nalt {
                let h = k * (k + 1) / 2;
                if norm[h] > ml { ml = norm[h]; hi = h; vi = k * (k + 1) / 2 + k; }
            }
            let v = [norm[0], norm[hi], norm[vi]];
            let sum = v[0] + v[1] + v[2];
            v.iter().map(|&x| x / sum).collect()
        } else { norm };
        if round {
            two += fast_round(bi[0]) as f64;
            if bi[0] != bi[1] { one += fast_round(bi[1]) as f64; }
            if bi[2] != bi[1] { none += fast_round(bi[2]) as f64; }
        } else {
            two += bi[0];
            one += bi[1];
            none += bi[2];
        }
    }
    (two, one, none)
}

/// ExcessHet.annotate over the call's genotypes (as genotype_counts'), nalt alternates (<NON_REF> included).
pub fn excess_het(gts: &[(i32, i32, i32, Vec<i32>)], nalt: usize) -> Option<String> {
    let called = gts.iter().filter(|g| g.0 >= 0).count();
    if gts.is_empty() || called < 1 { return None; }
    let (two, one, none) = genotype_counts(gts, nalt, true);
    let p = excess_het_test(one as i32, two as i32, none as i32);
    let eh = if p < 10e-60 { -10.0 * 1.0E-16f64.log10() } else { -10.0 * p.log10() + 0.0 };
    Some(jfmt(eh, 4))
}

/// InbreedingCoeff.annotate (at least 10 samples with data), genotypes as genotype_counts'.
pub fn inbreeding_coeff(gts: &[(i32, i32, i32, Vec<i32>)], nalt: usize) -> Option<String> {
    if gts.len() < 10 { return None; }
    let n = gts.iter().filter(|g| !g.3.is_empty() || (g.0 >= 0 && g.2 >= 0)).count();
    if n < 10 { return None; }
    let (r, h, v) = genotype_counts(gts, nalt, false);
    let p = (2.0 * r + h) / (2.0 * (r + h + v));
    let q = 1.0 - p;
    let f = 1.0 - (h / (2.0 * p * q * n as f64));
    Some(jfmt(f, 4))
}

thread_local! {
    /// combine's VCF-mode engine: uncalled genotypes' strand table too (" SBU=..."; FisherStrand and
    /// StrandOddsRatio count every sample's reads when no genotype carries SB)
    static SB_UNCALLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

pub fn set_sb_uncalled(on: bool) { SB_UNCALLED.with(|x| x.set(on)); }

/// One sample's evidence at a site: reads (kept, then filterNonPassingReads' overlapping reads) and the
/// likelihoods [allele][read] over the likelihood alleles (0 for the added reads).
pub struct Evidence<'a> { pub reads: Vec<&'a ARead>, pub lk: Vec<Vec<f64>> }

/// The annotation engine for one call. la: the likelihood alleles (reference first, <NON_REF> last if
/// present); call: the call's alleles (indices into la); start/end: the call's (untrimmed) span; gts: the
/// call's genotypes; pairs: --count-pairs-once (ScantkPairs); low: the lower-MAPQ reads' evidence
/// (ScantkLowMq). Returns the INFO string (keys sorted, "k=v;...") and per sample "AD=.. DP=.. SB=.." (and
/// " MM=AD_MMQn;DP_MMQn" with low).
pub fn annotate(la: &[Vec<u8>], call: &[usize], start: i64, end: i64, ev: &[Evidence], gts: &[(i32, i32, i32, Vec<i32>)],
                pairs: bool, low: Option<&[Evidence]>) -> (String, Vec<String>) {
    let na = la.len();
    let prio: Vec<f64> = (0..na).map(|a| if a == 0 { 1.0 } else { 0.0 }).collect();
    let in_call = |a: usize| call.contains(&a);
    let mut info: Vec<(String, String)> = Vec::new();
    let mut per = Vec::with_capacity(ev.len());
    let (mut depth, mut sq, mut nmq) = (0i64, 0i64, 0i64);
    let (mut bq_ref, mut bq_alt, mut mq_ref, mut mq_alt, mut rp_ref, mut rp_alt) = (vec![], vec![], vec![], vec![], vec![], vec![]);
    for (s, e) in ev.iter().enumerate() {
        let nr = e.reads.len();
        depth += nr as i64;
        let (g0, _, _, _) = &gts[s];
        let col = |r: usize, idx: &[usize]| -> Vec<f64> { idx.iter().map(|&a| e.lk[a][r]).collect() };
        let all: Vec<usize> = (0..na).collect();
        let mut ad = vec![0i32; call.len()];
        let mut dp = 0i32;
        let mut sb = [0i32; 4];
        let cprio: Vec<f64> = call.iter().map(|&a| if a == 0 { 1.0 } else { 0.0 }).collect();
        let mut fr: Vec<(&[u8], usize, bool, f64)> = Vec::new();
        for r in 0..nr {
            let rd = e.reads[r];
            if rd.mapq != MQ_UNAVAILABLE { sq += rd.mapq as i64 * rd.mapq as i64; nmq += 1; }
            // AD, DP: likelihoods marginalized to the call's alleles
            let (cb, cinf, cconf) = best_conf(&col(r, call), Some(&cprio));
            if cinf { ad[cb] += 1; dp += 1; }
            if pairs { fr.push((&rd.name, cb, cinf, cconf)); }
            // SB and the rank sums: over every likelihood allele
            let (b, inf) = best(&col(r, &all), Some(&prio));
            if !inf { continue; }
            let matches_ref = la[b] == la[0];
            let alt = b != 0 && in_call(b);
            if matches_ref || alt { sb[if matches_ref { 0 } else { 2 } + if rd.rev { 1 } else { 0 }] += 1; }
            if rd.mapq == 0 || rd.mapq == MQ_UNAVAILABLE { continue; }
            let (rl, al) = (b == 0, b != 0 && in_call(b));
            if let Some(q) = base_qual(rd, start) { if rl { bq_ref.push(q) } else if al { bq_alt.push(q) } }
            if rl { mq_ref.push(rd.mapq as f64) } else if al { mq_alt.push(rd.mapq as f64) }
            if rd.soft_start() <= end + 1 && rd.soft_end() >= start {
                if let Some(p) = read_pos(rd, start, end) { if rl { rp_ref.push(p) } else if al { rp_alt.push(p) } }
            }
        }
        let join = |v: &[i32]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
        let called = *g0 >= 0;
        let mut dp = if nr == 0 { 0 } else { dp };
        if called && pairs {
            // ScantkPairs.annotateCall: every-read counts less once-per-name counts
            let (b, names) = pair_counts(&fr, call.len());
            // (AD less (every-read count - once count); ad is the every-read count, so that is b)
            ad = b;
            dp = 0.max(dp - (nr as i32 - names));
        }
        let mut line = if called { format!("AD={} DP={} SB={}", join(&ad), dp, join(&sb)) }
            else if SB_UNCALLED.with(|x| x.get()) { format!("AD=- DP=- SB=- SBU={}", join(&sb)) }
            else { "AD=- DP=- SB=-".to_string() };
        if let Some(low) = low {
            // ScantkLowMq.annotateCall: every genotype; an uncalled one has no AD/DP (zeros, sum)
            let (ad0, dp0) = if called { (ad.clone(), dp) } else { (vec![0; call.len()], 0) };
            let le = &low[s];
            let mut lfr: Vec<(&[u8], usize, bool, f64)> = Vec::new();
            let mut c = vec![0i32; call.len()];
            for r in 0..le.reads.len() {
                let col: Vec<f64> = call.iter().map(|&a| le.lk[a][r]).collect();
                let (cb, inf, conf) = best_conf(&col, Some(&cprio));
                if pairs { lfr.push((&le.reads[r].name, cb, inf, conf)); } else if inf { c[cb] += 1; }
            }
            if pairs {
                // once per pair across both read sets (ScantkPairs.high is empty for an uncalled genotype)
                let hi: &[(&[u8], usize, bool, f64)] = if called { &fr } else { &[] };
                let (bh, _) = pair_counts(hi, call.len());
                let mut un = hi.to_vec();
                un.extend_from_slice(&lfr);
                let (bu, _) = pair_counts(&un, call.len());
                for i in 0..c.len() { c[i] = bu[i] - bh[i]; }
            }
            let mm: Vec<i32> = ad0.iter().zip(&c).map(|(a, b)| a + b).collect();
            line.push_str(&format!(" MM={};{}", join(&mm), dp0 + c.iter().sum::<i32>()));
        }
        per.push(line);
    }
    if depth > 0 {
        info.push(("DP".into(), depth.to_string()));
        info.push(("RAW_MQandDP".into(), format!("{},{}", sq, nmq)));
    }
    for (k, a, r) in [("BaseQRankSum", &bq_alt, &bq_ref), ("MQRankSum", &mq_alt, &mq_ref), ("ReadPosRankSum", &rp_alt, &rp_ref)] {
        if a.is_empty() && r.is_empty() { continue; }
        let z = mwu_z(a, r);
        if !z.is_nan() { info.push((k.into(), jfmt(z, 3))); }
    }
    if call.len() > 1 {
        if let Some(eh) = excess_het(gts, call.len() - 1) { info.push(("ExcessHet".into(), eh)); }
    }
    info.sort();
    (info.iter().map(|(k, v)| format!("{}={}", k, v)).collect::<Vec<_>>().join(";"), per)
}
