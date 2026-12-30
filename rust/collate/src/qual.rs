//! Joint SNV QUAL without assembly (ireads-experiments.md section 39): GenotypeGVCFs' QUAL from the run
//! samples' scantk hc GVCF genotype likelihoods (PL), and a port of GATK 4.7.0.0's AlleleFrequencyCalculator.
//!
//! Per sample, a target allele the sample's GVCF record does not name takes the record's <NON_REF> likelihoods,
//! as GenotypeGVCFs' merger does; a sample with no usable record is flat (uninformative). Diploid only.
//! The calculator: Dirichlet prior from --heterozygosity 0.001 and --heterozygosity-stdev 0.01 (reference
//! pseudocount 0.001 / 0.01^2 = 10, each SNV alt 0.001 * 10); allele frequencies by EM from a flat start
//! (Dirichlet mean of prior + effective allele counts, until the counts move < 0.1); then per sample the
//! genotype posteriors. QUAL of alt allele a = -10 log10 P(no sample carries a), the posterior mass of genotypes
//! without a, multiplied over samples. HaplotypeCaller and GenotypeGVCFs keep an alt allele at QUAL >= 30.

/// HaplotypeCaller's and GenotypeGVCFs' default --standard-min-confidence-threshold-for-calling.
pub const MIN_QUAL: f64 = 30.0;

/// One sample's GVCF record at a position, as the QUAL needs it: the record's SNV alleles at this
/// position (alt base, the record's allele index), its <NON_REF> index, and its PL.
#[derive(Clone, Debug)]
pub struct PlRec { pub snv: Vec<(u8, usize)>, pub nonref: Option<usize>, pub pl: Vec<i32> }

fn gt_index(a: usize, b: usize) -> usize { let (j, k) = if a <= b { (a, b) } else { (b, a) }; k * (k + 1) / 2 + j }

/// Diploid genotypes in VCF order (j <= k).
fn genotypes(n: usize) -> Vec<(usize, usize)> { (0..n).flat_map(|k| (0..=k).map(move |j| (j, k))).collect() }

/// log10 genotype likelihoods over [ref, alts...] for one sample; None = uninformative.
pub fn sample_gl(r: Option<&PlRec>, alts: &[u8]) -> Option<Vec<f64>> {
    let r = r?;
    let mut idx = vec![0usize];
    for a in alts {
        match r.snv.iter().find(|(b, _)| b == a).map(|&(_, i)| i).or(r.nonref) { Some(i) => idx.push(i), None => return None }
    }
    let mut gl = Vec::new();
    for (j, k) in genotypes(alts.len() + 1) {
        let v = *r.pl.get(gt_index(idx[j], idx[k]))?;
        if v < 0 { return None; }
        gl.push(-(v as f64) / 10.0);
    }
    Some(gl)
}

fn log10sumexp(x: impl Iterator<Item = f64> + Clone) -> f64 {
    let m = x.clone().fold(f64::NEG_INFINITY, f64::max);
    if m == f64::NEG_INFINITY { return m; }
    m + x.map(|v| 10f64.powf(v - m)).sum::<f64>().log10()
}

/// Per-alt-allele QUAL from the samples' log10 genotype likelihoods (each over the same n alleles, ref first).
pub fn allele_quals(gls: &[Vec<f64>], n: usize) -> Vec<f64> {
    let gts = genotypes(n);
    let cnt = |gi: usize, a: usize| (gts[gi].0 == a) as u32 as f64 + (gts[gi].1 == a) as u32 as f64;
    let ref_pc = 0.001 / (0.01f64 * 0.01);
    let prior: Vec<f64> = (0..n).map(|a| if a == 0 { ref_pc } else { 0.001 * ref_pc }).collect();
    let multinom: Vec<f64> = gts.iter().map(|&(j, k)| if j != k { 2f64.log10() } else { 0.0 }).collect();
    let post = |gl: &[f64], laf: &[f64]| -> Vec<f64> {
        let v: Vec<f64> = (0..gts.len()).map(|gi| gl[gi] + multinom[gi] + laf[gts[gi].0] + laf[gts[gi].1]).collect();
        let t = log10sumexp(v.iter().copied());
        v.iter().map(|x| x - t).collect()
    };
    let mut laf = vec![-(n as f64).log10(); n];
    let mut counts = vec![0.0; n];
    loop {
        let mut new = vec![0.0; n];
        for gl in gls {
            let p = post(gl, &laf);
            for gi in 0..gts.len() { let w = 10f64.powf(p[gi]); for a in 0..n { new[a] += w * cnt(gi, a); } }
        }
        let diff = new.iter().zip(&counts).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        counts = new;
        let tot: f64 = prior.iter().zip(&counts).map(|(p, c)| p + c).sum();
        laf = prior.iter().zip(&counts).map(|(p, c)| ((p + c) / tot).log10()).collect();
        if diff <= 0.1 { break; }
    }
    let mut out = vec![0.0; n - 1];
    for gl in gls {
        let p = post(gl, &laf);
        for a in 1..n {
            out[a - 1] += log10sumexp((0..gts.len()).filter(|&gi| gts[gi].0 != a && gts[gi].1 != a).map(|gi| p[gi]));
        }
    }
    out.iter().map(|x| -10.0 * x).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    // expected values from snvqual_v1/afcalc.py (validated against GATK 4.7.0.0 GenotypeGVCFs)
    #[test]
    fn biallelic() {
        let gls: Vec<Vec<f64>> = vec![vec![0.0, -12.0, -180.0], vec![-6.3, 0.0, -28.8], vec![0.0, -3.0, -45.0]];
        let q = allele_quals(&gls, 2);
        assert!((q[0] - 54.2938).abs() < 0.001, "{:?}", q);
        let gls: Vec<Vec<f64>> = vec![vec![0.0, -1.2, -18.0, -2.0, -20.0, -30.0], vec![-6.3, 0.0, -28.8, -1.0, -30.0, -40.0],
                                      vec![0.0, -3.0, -45.0, -0.5, -30.0, -50.0]];
        let q = allele_quals(&gls, 3);
        assert!((q[0] - 26.7599).abs() < 0.001 && (q[1] - 0.01329).abs() < 0.0001, "{:?}", q);
    }
    #[test]
    fn nonref_mapping() {
        // a reference block (no alt named): the target alt takes the <NON_REF> PLs
        let r = PlRec { snv: vec![], nonref: Some(1), pl: vec![0, 30, 450] };
        assert_eq!(sample_gl(Some(&r), b"T").unwrap(), vec![0.0, -3.0, -45.0]);
        // a call naming T at index 1 with <NON_REF> at 2; G maps to <NON_REF>
        let r = PlRec { snv: vec![(b'T', 1)], nonref: Some(2), pl: vec![60, 0, 300, 90, 310, 400] };
        assert_eq!(sample_gl(Some(&r), b"GT").unwrap(), vec![-6.0, -9.0, -40.0, 0.0, -31.0, -30.0]);
    }
}
