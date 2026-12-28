//! Joint reassembly in collate region (C4): `scantk combine` (ScantkCombine, GATK's
//! HaplotypeCaller engine) over the region, with every sample's GVCF and reads.
//!
//! Modes (--reassembly): all = every sample, the bulk included, takes part in reassembly and PairHMM
//! everywhere in the region (no IAP pruning): the maximum baseline, as SCAN2's joint HaplotypeCaller,
//! to work backward from. maxc and default = combine's presets (with --max-haplotypes 32
//! --skip-identical-haplotypes), as profiled on 2026-12-18. h2 = default, the bulk never screened
//! (always assembles and is rescored at every union allele its GVCF lacks), and cells confidently
//! reference over a reassembly region (--screen-ref-gq 20) not scored by PairHMM: their genotypes are
//! flagged SCR and keep the region job's other counts. e1-e3 = default, the bulk never screened,
//! rescoring with assembly from the rescored sample's reads and the other samples rescored in the
//! region (e1), plus the top 1 (e2) or 2 (e3) finders by GVCF AD for each lacking allele. Its per-sample AD (MAPQ 60) and AD_MMQ1 (MAPQ >= 1) replace the region job's
//! other counts at the alleles it reports; alleles only it finds join the catalog.
//!
//! combine reads GVCFs as plain files, so each sample's GVCF records for the region (padded) are
//! written to a temporary bgzipped, tabix-indexed slice; its reads come from the CREV directly.

use std::collections::HashMap;
use std::process::Command;

use crate::block::NA;
use crate::ffi::{indexed_url, tbx_index_vcf, BgzfWriter, Tbx, R};
use crate::gvcf::{self, Key};
use crate::region::par_map;

/// What combine is run with.
pub struct Cfg { pub java_options: String, pub pad: u32, pub dbsnp: String, pub mode: String,
                 /// DIR/NAME.events.tsv per sample (indel events, for combine's assembly screen)
                 pub events_dir: Option<String>,
                 /// samples never screened (h2: the bulks)
                 pub always: Vec<String> }

pub const MODES: [&str; 10] = ["all", "maxc", "default", "h2", "e1", "e2", "e3", "s0", "s1", "s2"];

/// combine's settings for a mode.
fn mode_args(cfg: &Cfg) -> R<Vec<String>> {
    let cap = ["--max-haplotypes", "32", "--skip-identical-haplotypes"];
    let mut a: Vec<&str> = match cfg.mode.as_str() {
        "all" => EVERYONE.to_vec(),
        "maxc" => [&["--gatk-accuracy", "max"][..], &cap[..]].concat(),
        "default" => cap.to_vec(),
        "h2" => [&cap[..], &["--screen-ref-gq", "20"][..]].concat(),
        "e1" => [&cap[..], &["--rescore-assembly", "pooled"][..]].concat(),
        "e2" => [&cap[..], &["--rescore-assembly", "pooled", "--rescore-finders", "1"][..]].concat(),
        "e3" => [&cap[..], &["--rescore-assembly", "pooled", "--rescore-finders", "2"][..]].concat(),
        // one shared assembly per rescoring region (bulks + K finders), the 1-read locus filter
        "s0" | "s1" | "s2" => [&cap[..], &["--rescore-assembly", "shared", "--min-cell-alt-reads", "2", "--rescore-finders"][..],
                               &[&cfg.mode[1..]][..]].concat(),
        x => return Err(format!("--reassembly: all, maxc, default, h2, e1, e2, e3, s0, s1, s2 or none, not {}", x)),
    };
    let mut out: Vec<String> = a.drain(..).map(String::from).collect();
    if ["h2", "e1", "e2", "e3", "s0", "s1", "s2"].contains(&cfg.mode.as_str()) { for s in &cfg.always { out.extend(["--always-sample".into(), s.clone()]); } }
    // EXPERIMENT (ireads-experiments.md section 29): SCANTK_COLLATE_BULK_SUB=1 has combine report the bulk's
    // counts at indel-interval loci it emits no record for (locus metrics bulk_*_after; read by the bulk SNV rule)
    if std::env::var("SCANTK_COLLATE_BULK_SUB").map(|v| v == "1").unwrap_or(false) { out.push("--bulk-subthreshold-counts".into()); }
    // SCANTK_COLLATE_PAIR_ONCE=1 (off by default): combine counts overlapping mates of a pair once
    if std::env::var("SCANTK_COLLATE_PAIR_ONCE").map(|v| v == "1").unwrap_or(false) { out.push("--count-pairs-once".into()); }
    Ok(out)
}

/// A sample as combine sees it: name, CREV path, its reads (a path or crev: URL), GVCF members (hc/*.g.vcf.gz).
pub struct Input<'a> { pub name: &'a str, pub crev: &'a str, pub reads: &'a str, pub gvcfs: &'a [String] }

/// Per allele, per sample (Input order): dp, dp1, ref, alt, ref1, alt1, gt (1 0/0, 2 het, 3 hom
/// alt for the allele; NA otherwise), gtx (gvcf::gt_ext's codes, which also cover genotypes with
/// another alt allele). NA where combine gives no value.
pub type Counts = HashMap<Key, Vec<Option<[u32; 8]>>>;

pub struct Out { pub counts: Counts, pub records: usize, pub seconds: f64, pub command: String, pub log: String, pub metrics: String,
                 /// From combine's locus metrics: (bulk, allele) -> the bulk's MAPQ 60 [ref, alt, dp] after
                 /// rescoring, where combine scored the bulk at the allele (emitted or not).
                 pub bulk_after: HashMap<(String, Key), [u32; 3]> }

/// The settings that let every sample take part (see ScantkCombine's options): the max preset
/// (--max-haplotypes 128, --skip-identical-haplotypes false, no screen, no read gate, --min-finder-pl
/// 0), with joint reassembly over the whole region instead of the preset's "lacking".
pub const EVERYONE: [&str; 8] = ["--gatk-accuracy", "max", "--reassembly-scope", "all", "--no-screen", "--no-read-gate",
                                 "--min-finder-pl", "0"];
pub const HC_ARGS: &str = "--dont-use-soft-clipped-bases --min-base-quality-score 10";

fn scantk() -> R<String> {
    // build/scantk-collate -> ROOT/bin/scantk
    let exe = std::env::current_exe().map_err(|e| format!("cannot find scantk-collate's own path: {}", e))?;
    let root = exe.parent().and_then(|p| p.parent()).ok_or("cannot find scantk's root from scantk-collate's path")?;
    let s = root.join("bin").join("scantk");
    if !s.exists() { return Err(format!("{}: not found (scantk combine runs through it)", s.display())); }
    Ok(s.to_string_lossy().into_owned())
}

/// Writes DIR/NAME.g.vcf.gz (+ .tbi): the sample's GVCF records in chrom:beg-end.
fn slice(inp: &Input, chrom: &str, beg: u32, end: u32, dir: &str) -> R<String> {
    let out = format!("{}/{}.g.vcf.gz", dir, inp.name);
    let mut w = BgzfWriter::create(&out)?;
    let mut header = false;
    for g in inp.gvcfs {
        let mut t = Tbx::open(&indexed_url(inp.crev, g))?;
        if !header {
            let mut h = t.header()?;
            if !h.ends_with('\n') { h.push('\n'); }
            w.write(h.as_bytes())?;
            header = true;
        }
        if t.query(&format!("{}:{}-{}", chrom, beg, end))? {
            while let Some(l) = t.next()? { w.write(l)?; w.write(b"\n")?; }
        }
    }
    w.finish()?;
    tbx_index_vcf(&out)?;
    Ok(out)
}

fn num(x: &str) -> u32 { x.parse().unwrap_or(NA) }

/// The genotype's code for allele `i` (1-based): 1 hom ref, 2 one copy, 3 two copies; NA for a
/// no-call or another alt allele.
fn gt_code(gt: &str, i: usize) -> u32 {
    let a: Vec<&str> = gt.split(|c| c == '/' || c == '|').collect();
    if a.len() != 2 || a.iter().any(|x| *x == ".") { return NA; }
    let n = a.iter().filter(|x| x.parse::<usize>().ok() == Some(i)).count();
    let r = a.iter().filter(|x| **x == "0").count();
    match (n, r) { (0, 2) => 1, (1, 1) => 2, (2, 0) => 3, _ => NA }
}

pub fn run(cfg: &Cfg, reference: &str, chrom: &str, start: u32, end: u32, clen: u32, inputs: &[Input], dir: &str, threads: usize) -> R<Out> {
    let t0 = std::time::Instant::now();
    let (pb, pe) = (start.saturating_sub(cfg.pad).max(1), end.saturating_add(cfg.pad).min(clen));
    let slices: Vec<String> = par_map(inputs.len(), threads, |i| slice(&inputs[i], chrom, pb, pe, dir)).into_iter().collect::<R<_>>()?;
    let vcf = format!("{}/combine.vcf", dir);
    let log = format!("{}/combine.log", dir);
    let metrics = format!("{}/locus_metrics.tsv", dir);
    let mut args: Vec<String> = vec!["combine".into(), "--java-options".into(), cfg.java_options.clone()];
    for (inp, s) in inputs.iter().zip(&slices) {
        args.extend(["--gvcf".into(), s.clone(), "--cell-reads".into(), inp.reads.to_string()]);
        if let Some(d) = &cfg.events_dir {
            let e = format!("{}/{}.events.tsv", d, inp.name);
            if !std::path::Path::new(&e).exists() { return Err(format!("{}: not found (--indel-events-dir)", e)); }
            args.extend(["--indel-events".into(), e]);
        }
    }
    args.extend(["--mmq", "60", "--low-mmq", "1"].iter().map(|x| x.to_string()));
    args.extend(mode_args(cfg)?);
    args.extend(["--locus-metrics".into(), metrics.clone()]);
    // debugging: SCANTK_COMBINE_EXTRA, whitespace-separated, appended to combine's arguments
    if let Ok(x) = std::env::var("SCANTK_COMBINE_EXTRA") { args.extend(x.split_whitespace().map(String::from)); }
    args.extend(["--hc-args".into(), HC_ARGS.into(), "--dbsnp".into(), cfg.dbsnp.clone(), "-L".into(), format!("{}:{}-{}", chrom, start, end),
                 "-R".into(), reference.into(), "-O".into(), vcf.clone()]);
    let exe = scantk()?;
    let command = std::iter::once(exe.clone()).chain(args.iter().map(|a| if a.contains(' ') { format!("'{}'", a) } else { a.clone() }))
        .collect::<Vec<_>>().join(" ");
    let lf = std::fs::File::create(&log).map_err(|e| format!("{}: {}", log, e))?;
    let mut cmd = Command::new(&exe);
    cmd.args(&args);
    // The s presets prune assembly-graph branches (ScantkBranchPrune: scatter, lonepair, lowvaf), the bulks exempt.
    // A SCANTK_PRUNE already in the environment wins (SCANTK_PRUNE=0 turns it off).
    if cfg.mode.starts_with('s') && std::env::var_os("SCANTK_PRUNE").is_none() {
        cmd.env("SCANTK_PRUNE", "1");
        if std::env::var_os("SCANTK_PRUNE_EXEMPT").is_none() && !cfg.always.is_empty() {
            cmd.env("SCANTK_PRUNE_EXEMPT", cfg.always.join(","));
        }
    }
    let st = cmd.stdout(lf.try_clone().map_err(|e| e.to_string())?).stderr(lf)
        .status().map_err(|e| format!("cannot run {}: {}", exe, e))?;
    if !st.success() {
        let l = std::fs::read_to_string(&log).unwrap_or_default();
        let tail: Vec<&str> = l.lines().rev().take(15).collect::<Vec<_>>().into_iter().rev().collect();
        return Err(format!("scantk combine failed ({}) on {}:{}-{}; the end of its log:\n{}", st, chrom, start, end, tail.join("\n")));
    }

    let text = std::fs::read_to_string(&vcf).map_err(|e| format!("{}: {}", vcf, e))?;
    let mut col_of: Vec<Option<usize>> = vec![None; inputs.len()];
    let mut counts: Counts = HashMap::new();
    let mut records = 0usize;
    for l in text.lines() {
        if l.starts_with("##") { continue; }
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            for (k, inp) in inputs.iter().enumerate() { col_of[k] = f.iter().position(|x| *x == inp.name); }
            if let Some(k) = col_of.iter().position(|c| c.is_none()) { return Err(format!("{}: no column for sample {}", vcf, inputs[k].name)); }
            continue;
        }
        if f.len() < 10 { continue; }
        let pos: u32 = f[1].parse().map_err(|_| format!("{}: bad position {}", vcf, f[1]))?;
        if pos < start || pos > end { continue; }
        records += 1;
        let fmt: Vec<&str> = f[8].split(':').collect();
        let idx = |k: &str| fmt.iter().position(|x| *x == k);
        let (iad, iad1, idp, idp1, igt, iscr) = (idx("AD"), idx("AD_MMQ1"), idx("DP"), idx("DP_MMQ1"), idx("GT"), idx("SCR"));
        for (ai, alt) in f[4].split(',').enumerate() {
            if !gvcf::is_real(alt) { continue; }
            let key = gvcf::normalize(pos, f[3], alt);
            let mut v: Vec<Option<[u32; 8]>> = vec![None; inputs.len()];
            for (k, c) in col_of.iter().enumerate() {
                let g: Vec<&str> = f[c.unwrap()].split(':').collect();
                let get = |i: Option<usize>| i.and_then(|i| g.get(i).copied()).unwrap_or(".");
                let ad: Vec<&str> = get(iad).split(',').collect();
                let ad1: Vec<&str> = get(iad1).split(',').collect();
                let (r, a) = (ad.first().map_or(NA, |x| num(x)), ad.get(ai + 1).map_or(NA, |x| num(x)));
                if r == NA || a == NA || get(iscr) == "1" { continue; }   // SCR: not scored; other counts stay
                let (r1, a1) = (ad1.first().map_or(NA, |x| num(x)), ad1.get(ai + 1).map_or(NA, |x| num(x)));
                v[k] = Some([num(get(idp)), num(get(idp1)), r, a, r1, a1, gt_code(get(igt), ai + 1), gvcf::gt_ext(get(igt), ai + 1)]);
            }
            counts.insert(key, v);
        }
    }
    let mut bulk_after = HashMap::new();
    if let Ok(m) = std::fs::read_to_string(&metrics) {
        let mut col: HashMap<&str, usize> = HashMap::new();
        for l in m.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if col.is_empty() { for (i, x) in f.iter().enumerate() { col.insert(x, i); } continue; }
            let g = |k: &str| col.get(k).and_then(|&i| f.get(i).copied()).unwrap_or(".");
            let (r, a, d) = (num(g("bulk_ref_after")), num(g("bulk_alt_after")), num(g("bulk_dp_after")));
            let Ok(pos) = g("pos").parse::<u32>() else { continue };
            if r == NA || a == NA || g("bulk") == "." { continue; }
            bulk_after.insert((g("bulk").to_string(), gvcf::normalize(pos, g("ref"), g("alt"))), [r, a, d]);
        }
    }
    Ok(Out { counts, records, seconds: t0.elapsed().as_secs_f64(), command, log, metrics, bulk_after })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gt() {
        assert_eq!(gt_code("0/0", 1), 1);
        assert_eq!(gt_code("0|1", 1), 2);
        assert_eq!(gt_code("1/1", 1), 3);
        assert_eq!(gt_code("0/2", 1), NA);
        assert_eq!(gt_code("1/2", 2), NA);
        assert_eq!(gt_code("./.", 1), NA);
        assert_eq!(gt_code("2/2", 2), 3);
    }
}
