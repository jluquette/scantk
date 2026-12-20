//! `scantk refine`: step 3 for one cell and chromosome. Read-free: takes the chromosome's collate
//! files (CHROM.json from collate gather), builds the site table and CIGAR tables scantk hc-score
//! reads (the same columns as scantk hc-sites and count-cigars), and runs hc-score on them: AB model
//! fit, AB estimates, mutation-model p-values, excess CIGAR scores and SCAN2's static filters.
//!
//! Rows, as hc-sites: every phased germline site (training sites and other phased sites), and every
//! catalog allele with at least one alt read in the cell (MNVs left out, as hc-sites does).
//! Columns, from the collate files:
//!   dbsnp, phased.gt          gathered/sites.tsv.gz
//!   scref, scalt              the cell's block (ref, alt; MAPQ 60); a row whose counts are NA is left out
//!   sc.gt                     "NA" (the matrix holds counts, not genotypes; hc-score passes it through)
//!   sc.allele / bulk.allele   1 when the counts are the sample's GVCF's own or joint reassembly's, 2 otherwise (pileup)
//!   bulk.gt                   0/1 or 1/1 where the bulk genotypes the allele (gathered bulk_gt), else
//!                             0/0 when the bulk is covered, ./. when not
//!   bref, balt, balt.lowmq    the bulks' blocks summed (ref, alt, alt1)
//!   bulk.indel.near           largest bulk alt count of any catalog indel within --indel-window bases
//!   training.site             phased 0|1 or 1|0 (haploid chromosomes not handled yet)
//! CIGAR tables: the cell's and the bulks' cig_* columns at the rows' positions.

use std::process::Command;

use crate::block::{Block, NA};
use crate::ffi::{bgzf_read_all, member_url, BgzfWriter, R};
use crate::json::parse;
use crate::view;

const USAGE: &str = "Usage: scantk refine -j CHROM.json -c CELL -o OUT.tsv.gz --fit-out FIT.tsv [--amp PTA|MDA] [-@ N]\n\
       [--indel-window 10] [--keep-tables DIR] [--annot-out FILE] [--depth-out FILE] [-- HC-SCORE OPTIONS]\n\
\n\
Step 3 for one cell and chromosome, without reads: the site table from the chromosome's collate files\n\
(CHROM.json from scantk collate gather), then scantk hc-score (AB fit, mutation models, CIGAR scores,\n\
static filters). Options after -- go to hc-score.";

fn col<'a>(b: &'a Block, name: &str) -> R<&'a Vec<u32>> {
    b.columns.iter().find(|(n, _)| n == name).map(|(_, v)| v).ok_or_else(|| format!("block {} has no column {}", b.sample, name))
}
fn s(x: u32) -> String { if x == NA { "NA".into() } else { x.to_string() } }

pub fn run(args: &[String]) -> R<()> {
    let (mut json, mut cell, mut out, mut fit, mut amp, mut threads, mut window, mut keep) =
        (String::new(), String::new(), String::new(), String::new(), "PTA".to_string(), "1".to_string(), 10u32, None::<String>);
    let mut extra: Vec<String> = vec![];
    let (mut annot_out, mut depth_out) = (None::<String>, None::<String>);
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "--" { extra = args[i + 1..].to_vec(); break; }
        let mut val = || -> R<String> { i += 1; args.get(i).cloned().ok_or_else(|| format!("{} needs a value", a)) };
        match a {
            "-j" | "--json" => json = val()?,
            "-c" | "--cell" => cell = val()?,
            "-o" | "--output" => out = val()?,
            "--fit-out" => fit = val()?,
            "--amp" => amp = val()?,
            "-@" | "--threads" => threads = val()?,
            "--indel-window" => window = val()?.parse().map_err(|_| "--indel-window: not a number")?,
            "--keep-tables" => keep = Some(val()?),
            "--annot-out" => annot_out = Some(val()?),
            "--depth-out" => depth_out = Some(val()?),
            "-h" | "--help" => { println!("{}", USAGE); return Ok(()); }
            x => return Err(format!("unknown argument {}\n{}", x, USAGE)),
        }
        i += 1;
    }
    if json.is_empty() || cell.is_empty() || out.is_empty() || fit.is_empty() { return Err(format!("-j, -c, -o and --fit-out are required\n{}", USAGE)); }
    let t0 = std::time::Instant::now();
    let doc = parse(&std::fs::read_to_string(&json).map_err(|e| format!("{}: {}", json, e))?).map_err(|e| format!("{}: {}", json, e))?;
    if doc.get("format").and_then(|x| x.str()) != Some("scantk-collate-chromosome") { return Err(format!("{}: not a collate gather file", json)); }
    let chrom = doc.get("chrom").and_then(|x| x.str()).unwrap_or("").to_string();
    let samples: Vec<(String, String)> = doc.get("samples").and_then(|x| x.arr()).unwrap_or(&[]).iter()
        .map(|s| (s.get("name").and_then(|x| x.str()).unwrap_or("").to_string(), s.get("role").and_then(|x| x.str()).unwrap_or("").to_string())).collect();
    if !samples.iter().any(|(n, r)| *n == cell && r == "cell") { return Err(format!("{}: no cell named {}", json, cell)); }
    let bulks: Vec<&String> = samples.iter().filter(|x| x.1 == "bulk").map(|x| &x.0).collect();

    let tmp = keep.clone().unwrap_or_else(|| format!("{}.tmp.d", out));
    let _ = if keep.is_none() { std::fs::remove_dir_all(&tmp) } else { Ok(()) };
    std::fs::create_dir_all(&tmp).map_err(|e| format!("{}: {}", tmp, e))?;
    let res = (|| -> R<(usize, usize)> {
        let mut tab = BgzfWriter::create(&format!("{}/sites.tsv.gz", tmp))?;
        tab.write(b"#chr\tpos\tdbsnp\trefnt\taltnt\tmuttype\tsc.gt\tscref\tscalt\tsc.allele\tbulk.gt\tbref\tbalt\tbalt.lowmq\tbulk.allele\tbulk.indel.near\tphased.gt\ttraining.site\n")?;
        let mut cc = String::from("#chr\tpos\tM.cigars\tID.cigars\tHS.cigars\tother.cigars\tdp.cigars\n");
        let mut bc = cc.clone();
        let (mut nrows, mut ntrain) = (0usize, 0usize);
        let mut annot = annot_out.as_ref().map(|p| BgzfWriter::create(p)).transpose()?;
        if let Some(a) = annot.as_mut() { a.write(b"#chr\tpos\trefnt\taltnt\ttalt\tunique.cells\n")?; }
        let mut depth: std::collections::BTreeMap<(u32, u32), u64> = Default::default();
        for reg in doc.get("regions").and_then(|x| x.arr()).unwrap_or(&[]) {
            let path = reg.get("file").and_then(|x| x.str()).ok_or_else(|| format!("{}: region without a file", json))?;
            let r = view::open(path)?;
            if reg.get("site_keys_sha256").and_then(|x| x.str()) != Some(r.sha.as_str()) {
                return Err(format!("{}: its site block is not the one {} was gathered from", path, json));
            }
            let g = String::from_utf8(bgzf_read_all(&member_url(path, "gathered/sites.tsv.gz"))?).map_err(|_| format!("{}: gathered table is not UTF-8", path))?;
            let hv = |k: &str| g.lines().take_while(|l| l.starts_with("##")).find_map(|l| l.strip_prefix(k)).map(String::from);
            if hv("##n_sites=").as_deref() != Some(&r.n.to_string()) || hv("##site_keys_sha256=").as_deref() != Some(&r.sha) {
                return Err(format!("{}: gathered/sites.tsv.gz was written for another site block", path));
            }
            let grows: Vec<Vec<&str>> = g.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
            if depth_out.is_some() {
                let d = String::from_utf8(bgzf_read_all(&member_url(path, &format!("depth/{}.tsv.gz", cell)))?)
                    .map_err(|_| format!("{}: depth table is not UTF-8", path))?;
                for l in d.lines().filter(|l| !l.starts_with('#')) {
                    let v: Vec<u64> = l.split('\t').map(|x| x.parse().unwrap_or(0)).collect();
                    if v.len() == 3 { *depth.entry((v[0] as u32, v[1] as u32)).or_insert(0) += v[2]; }
                }
            }
            let c = r.block(&cell)?;
            let bl: Vec<Block> = bulks.iter().map(|b| r.block(b)).collect::<R<_>>()?;
            let get = |b: &Block, k: &str| col(b, k).cloned();
            let (cref, calt, csrc) = (get(&c, "ref")?, get(&c, "alt")?, get(&c, "src")?);
            let ccig: Vec<Vec<u32>> = ["cig_m", "cig_id", "cig_hs", "cig_other", "cig_dp"].iter().map(|k| get(&c, k)).collect::<R<_>>()?;
            let n = r.n as usize;
            let sum = |k: &str| -> R<Vec<u32>> {
                let mut v = vec![NA; n];
                for b in &bl { for (x, y) in v.iter_mut().zip(col(b, k)?) { if *y != NA { *x = if *x == NA { *y } else { *x + *y }; } } }
                Ok(v)
            };
            let (bref, balt, balt1, bsrc) = (sum("ref")?, sum("alt")?, sum("alt1")?, bl.first().map(|b| get(b, "src")).transpose()?.unwrap_or(vec![0; n]));
            // the bulk's genotype from joint reassembly (src 4; one bulk), where the region job has it
            let bgt4: Option<Vec<u32>> = if bl.len() == 1 { col(&bl[0], "gt").ok().cloned() } else { None };
            let bcig: Vec<Vec<u32>> = ["cig_m", "cig_id", "cig_hs", "cig_other", "cig_dp"].iter().map(|k| sum(k)).collect::<R<_>>()?;
            let site: Vec<Vec<&str>> = r.sites.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
            // catalog indels with their bulk alt counts, for bulk.indel.near
            let indels: Vec<(u32, u32)> = site.iter().enumerate().filter(|(_, f)| f[4] == "indel")
                .map(|(j, f)| (f[1].parse().unwrap_or(0), if balt[j] == NA { 0 } else { balt[j] })).collect();
            for j in 0..n {
                let f = &site[j];
                let (mt, gr) = (f[4], &grows[j]);
                if mt == "mnv" { continue; }
                let phased = gr[4] != "NA";
                if !phased && (calt[j] == NA || calt[j] == 0) { continue; }
                if cref[j] == NA || calt[j] == NA { continue; }
                let pos: u32 = f[1].parse().unwrap_or(0);
                let near = if mt == "indel" {
                    indels.iter().filter(|(p, _)| p.abs_diff(pos) <= window).map(|x| x.1).max().unwrap_or(0)
                } else { 0 };
                let joint = if bsrc[j] == 4 { bgt4.as_ref().map(|v| v[j]).unwrap_or(NA) } else { NA };
                let bgt = match joint {
                    // as SCAN2: the joint call's genotype
                    1 => "0/0", 2 => "0/1", 3 => "1/1",
                    _ => match gr[3] { "het" => "0/1", "homalt" => "1/1", _ => if bref[j] == NA { "./." } else { "0/0" } },
                };
                let training = gr[4] == "0|1" || gr[4] == "1|0";
                if training { ntrain += 1; }
                let allele = |src: u32| if src == 1 || src == 4 { 1 } else { 2 };
                tab.write(format!("{}\t{}\t{}\t{}\t{}\t{}\tNA\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    f[0], pos, gr[0], f[2], f[3], mt, cref[j], calt[j], allele(csrc[j]), bgt,
                    if bref[j] == NA { 0 } else { bref[j] }, if balt[j] == NA { 0 } else { balt[j] }, s(balt1[j]),
                    allele(bsrc[j]), near, gr[4], if training { "TRUE" } else { "FALSE" }).as_bytes())?;
                let cg = |v: &Vec<Vec<u32>>| v.iter().map(|x| s(x[j])).collect::<Vec<_>>().join("\t");
                cc.push_str(&format!("{}\t{}\t{}\n", f[0], pos, cg(&ccig)));
                bc.push_str(&format!("{}\t{}\t{}\n", f[0], pos, cg(&bcig)));
                if let Some(a) = annot.as_mut() {
                    // r-scan2's talt and unique.cells count the bulk too
                    let b = if balt[j] == NA { 0 } else { balt[j] } as u64;
                    let (ca, at): (u64, u64) = (f[7].parse().unwrap_or(0), f[8].parse().unwrap_or(0));
                    a.write(format!("{}\t{}\t{}\t{}\t{}\t{}\n", f[0], pos, f[2], f[3], at + b, ca + (b > 0) as u64).as_bytes())?;
                }
                nrows += 1;
            }
        }
        tab.finish()?;
        if let Some(a) = annot { a.finish()?; }
        if let Some(p) = &depth_out {
            let mut w = BgzfWriter::create(p)?;
            w.write(format!("##chrom={}\n##clamp=500\n#cell_dp\tbulk_dp\tpositions\n", chrom).as_bytes())?;
            for ((c, b), n) in &depth { w.write(format!("{}\t{}\t{}\n", c, b, n).as_bytes())?; }
            w.finish()?;
        }
        std::fs::write(format!("{}/cell.cigars.tsv", tmp), cc).map_err(|e| e.to_string())?;
        std::fs::write(format!("{}/bulk.cigars.tsv", tmp), bc).map_err(|e| e.to_string())?;
        let exe = std::fs::canonicalize(std::env::current_exe().map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        let scantk = exe.parent().and_then(|p| p.parent()).ok_or("cannot find scantk")?.join("bin/scantk");
        let st = Command::new(scantk).args(["hc-score", "-s", &format!("{}/sites.tsv.gz", tmp), "-r", &chrom,
            "--cell-cigars", &format!("{}/cell.cigars.tsv", tmp), "--bulk-cigars", &format!("{}/bulk.cigars.tsv", tmp),
            "-o", &out, "--fit-out", &fit, "--amp", &amp, "-@", &threads]).args(&extra).status().map_err(|e| format!("hc-score: {}", e))?;
        if !st.success() { return Err("hc-score failed".into()); }
        Ok((nrows, ntrain))
    })();
    if keep.is_none() { let _ = std::fs::remove_dir_all(&tmp); }
    let (nrows, ntrain) = res?;
    eprintln!("scantk refine {} {}: {} rows ({} training sites), {:.1} s", cell, chrom, nrows, ntrain, t0.elapsed().as_secs_f64());
    Ok(())
}
