//! `collate gather`: one chromosome's region files, after all its region jobs.
//!
//! Reads only the site blocks and the bulks' blocks (never a cell's block), and:
//!   1. classifies germline sites: the bulk's genotype (bulk/CHROM.genotyped.vcf.gz in each bulk's
//!      CREV) where it calls the allele; otherwise sharing across cells: at least --min-cells cells
//!      covered, at least --cell-frac of them with alt reads, and alt reads in the bulk(s);
//!   2. phases (libexec/scantk-phase: the phasing filters and Eagle), optionally adding the
//!      cell-shared germline sites (--phase-cell-germline);
//!   3. adds dbSNP IDs (--dbsnp);
//!   4. appends gathered/sites.tsv.gz to each region file, row-aligned with its site block (its
//!      header carries the block's row count and checksum), replacing an earlier one;
//!   5. writes OUT (JSON): the chromosome's region files in order, with their checksums, for refine.

use std::collections::HashMap;
use std::process::Command;

use crate::ffi::{indexed_url, zip_read, BgzfWriter, Tbx, R};
use crate::gvcf::{normalize, Key};
use crate::json::J;
use crate::view;

pub const GATHERED_HEADER: &str = "#dbsnp\tgermline\tgermline_src\tbulk_gt\tphased_gt\tpanel_all\n";

struct Opts {
    out: String, regions: Vec<String>, dbsnp: Option<String>, eagle_ref: Option<String>, gmap: Option<String>,
    phase_cells: bool, min_cells: u32, cell_frac: f64, command: String,
}

const USAGE: &str = "Usage: scantk collate gather -o CHROM.json [--eagle-ref 'PANEL_{chrom}.bcf' --genetic-map MAP.txt.gz]\n\
       [--dbsnp DBSNP.vcf.gz] [--phase-cell-germline] [--min-cells 5] [--cell-frac 0.6] REGION.collate ...\n\
\n\
One chromosome's region files (all of them, any order): germline classification, phasing (needs\n\
bcftools, tabix, bgzip and eagle on PATH; skipped without --eagle-ref), dbSNP IDs. Appends\n\
gathered/sites.tsv.gz to each region file and writes CHROM.json for refine.\n\
  --phase-cell-germline  also phase the germline het sites found by sharing across cells\n\
  --min-cells N          cells covered for a germline call from the cells [5]\n\
  --cell-frac F          fraction of covered cells with alt reads for it [0.6]";

/// The bulk's genotype classes per allele from a genotyped VCF line: (key, 1 het / 2 hom-alt).
fn gt_classes(line: &str) -> Vec<(Key, u8)> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 10 || !f[8].starts_with("GT") { return vec![]; }
    let Ok(pos) = f[1].parse::<u32>() else { return vec![] };
    let gt = f[9].split(':').next().unwrap_or(".");
    let alts: Vec<&str> = f[4].split(',').collect();
    let mut n = vec![0u8; alts.len() + 1];
    for a in gt.split(|c| c == '/' || c == '|') { if let Ok(i) = a.parse::<usize>() { if i < n.len() { n[i] += 1; } } }
    alts.iter().enumerate().filter(|(i, a)| n[i + 1] > 0 && **a != "*" && **a != "<NON_REF>")
        .map(|(i, a)| (normalize(pos, f[3], a), n[i + 1].min(2))).collect()
}

fn col<'a>(b: &'a crate::block::Block, name: &str) -> R<&'a Vec<u32>> {
    b.columns.iter().find(|(n, _)| n == name).map(|(_, v)| v).ok_or_else(|| format!("block {} has no column {}", b.sample, name))
}

pub fn run(args: &[String], command: String) -> R<()> {
    let mut o = Opts { out: String::new(), regions: vec![], dbsnp: None, eagle_ref: None, gmap: None, phase_cells: false,
                       min_cells: 5, cell_frac: 0.6, command };
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        let mut val = || -> R<String> { i += 1; args.get(i).cloned().ok_or_else(|| format!("{} needs a value", a)) };
        match a {
            "-o" | "--output" => o.out = val()?,
            "--dbsnp" => o.dbsnp = Some(val()?),
            "--eagle-ref" => o.eagle_ref = Some(val()?),
            "--genetic-map" => o.gmap = Some(val()?),
            "--phase-cell-germline" => o.phase_cells = true,
            "--min-cells" => o.min_cells = val()?.parse().map_err(|_| "--min-cells: not a number")?,
            "--cell-frac" => o.cell_frac = val()?.parse().map_err(|_| "--cell-frac: not a number")?,
            "-h" | "--help" => { println!("{}", USAGE); return Ok(()); }
            x if x.starts_with('-') => return Err(format!("unknown option {}\n{}", x, USAGE)),
            x => o.regions.push(x.to_string()),
        }
        i += 1;
    }
    if o.out.is_empty() || o.regions.is_empty() { return Err(format!("-o and region files are required\n{}", USAGE)); }
    if o.eagle_ref.is_some() != o.gmap.is_some() { return Err("--eagle-ref and --genetic-map go together".into()); }
    let t0 = std::time::Instant::now();

    // The region files: one chromosome, the same samples, disjoint regions; sorted by start.
    let mut regs: Vec<(u64, u64, view::Region)> = Vec::new();
    for p in &o.regions {
        let r = view::open(p)?;
        let g = r.manifest.get("region").ok_or_else(|| format!("{}: manifest has no region", p))?;
        let (s, e) = (g.get("start").and_then(|x| x.u64()).unwrap_or(0), g.get("end").and_then(|x| x.u64()).unwrap_or(0));
        regs.push((s, e, r));
    }
    regs.sort_by_key(|x| x.0);
    let chrom = |r: &view::Region| r.manifest.get("region").and_then(|g| g.get("chrom")).and_then(|x| x.str()).unwrap_or("").to_string();
    let c0 = chrom(&regs[0].2);
    let samples = |r: &view::Region| -> Vec<(String, String, String)> {
        r.manifest.get("samples").and_then(|x| x.arr()).unwrap_or(&[]).iter().map(|s| {
            let g = |k: &str| s.get(k).and_then(|x| x.str()).unwrap_or("").to_string();
            (g("name"), g("role"), g("crev"))
        }).collect()
    };
    let s0 = samples(&regs[0].2);
    for w in regs.windows(2) {
        if w[1].0 <= w[0].1 { return Err(format!("{} and {} overlap", w[0].2.path, w[1].2.path)); }
    }
    for (_, _, r) in &regs {
        if chrom(r) != c0 { return Err(format!("{} is on {}, {} on {}: gather one chromosome at a time", r.path, chrom(r), regs[0].2.path, c0)); }
        let s = samples(r);
        if s.iter().map(|x| (&x.0, &x.1)).ne(s0.iter().map(|x| (&x.0, &x.1))) {
            return Err(format!("{} and {} hold different samples", r.path, regs[0].2.path));
        }
    }
    let bulks: Vec<&(String, String, String)> = s0.iter().filter(|x| x.1 == "bulk").collect();
    if bulks.is_empty() { return Err("the region files have no bulk: germline classification needs one".into()); }

    // 1. The bulks' genotypes.
    let mut bulk_gt: HashMap<Key, u8> = HashMap::new();
    for b in &bulks {
        let member = format!("bulk/{}.genotyped.vcf.gz", c0);
        let mut t = Tbx::open(&indexed_url(&b.2, &member))
            .map_err(|_| format!("{}: no {} (scantk hcpileup --is-bulk writes it)", b.2, member))?;
        if t.query(&c0)? {
            while let Some(line) = t.next()? {
                let line = std::str::from_utf8(line).map_err(|_| format!("{}: {} is not UTF-8", b.2, member))?;
                for (k, c) in gt_classes(line) { let e = bulk_gt.entry(k).or_insert(0); *e = (*e).max(c); }
            }
        }
    }

    // Site rows per region, and the classification.
    struct Row { key: Key, germ: &'static str, src: &'static str, bgt: u8 }
    let mut rows: Vec<Vec<Row>> = Vec::new();
    let (mut n_bulk, mut n_cells) = (0usize, 0usize);
    let mut extra = String::new();
    for (_, _, r) in &regs {
        let mut balt: Vec<u32> = vec![];
        for b in &bulks {
            let blk = r.block(&b.0)?;
            let a = col(&blk, "alt")?;
            if balt.is_empty() { balt = vec![0; a.len()]; }
            for (x, y) in balt.iter_mut().zip(a) { if *y != crate::block::NA { *x += *y; } }
        }
        let mut v = Vec::new();
        for (j, l) in r.sites.lines().filter(|l| !l.starts_with('#')).enumerate() {
            let f: Vec<&str> = l.split('\t').collect();
            let key = Key { pos: f[1].parse().unwrap_or(0), refa: f[2].into(), alt: f[3].into() };
            let (cov, calt): (u32, u32) = (f[6].parse().unwrap_or(0), f[7].parse().unwrap_or(0));
            let bgt = bulk_gt.get(&key).copied().unwrap_or(0);
            let (germ, src) = if bgt == 2 { n_bulk += 1; ("homalt", "bulk") }
                else if bgt == 1 { n_bulk += 1; ("het", "bulk") }
                else if cov >= o.min_cells && (calt as f64) >= o.cell_frac * cov as f64 && balt.get(j).copied().unwrap_or(0) > 0 && f[4] != "mnv" {
                    n_cells += 1;
                    extra.push_str(&format!("{}\t{}\t{}\t{}\n", c0, key.pos, key.refa, key.alt));
                    ("het", "cells")
                } else { ("no", ".") };
            v.push(Row { key, germ, src, bgt });
        }
        rows.push(v);
    }

    // 2. Phasing.
    let mut phased: HashMap<Key, String> = HashMap::new();
    let mut phase_info = J::Null;
    if let (Some(eref), Some(gmap)) = (&o.eagle_ref, &o.gmap) {
        if bulks.len() > 1 { eprintln!("scantk collate gather: phasing uses the first bulk's genotypes ({})", bulks[0].0); }
        let tmp = format!("{}.tmp.d", o.out);
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).map_err(|e| format!("{}: {}", tmp, e))?;
        let res = (|| -> R<()> {
            let member = format!("bulk/{}.genotyped.vcf.gz", c0);
            std::fs::write(format!("{}/g.vcf.gz", tmp), zip_read(&bulks[0].2, &member)?).map_err(|e| e.to_string())?;
            std::fs::write(format!("{}/g.vcf.gz.tbi", tmp), zip_read(&bulks[0].2, &format!("{}.tbi", member))?).map_err(|e| e.to_string())?;
            let mut cmd = Command::new(phase_script()?);
            cmd.args(["--genotyped", &format!("{}/g.vcf.gz", tmp), "--chrom", &c0, "--eagle-ref", eref, "--genetic-map", gmap,
                      "--out", &format!("{}/phased.tsv.gz", tmp)]);
            if o.phase_cells {
                std::fs::write(format!("{}/extra.tsv", tmp), &extra).map_err(|e| e.to_string())?;
                cmd.args(["--extra", &format!("{}/extra.tsv", tmp)]);
            }
            let st = cmd.status().map_err(|e| format!("scantk-phase: {}", e))?;
            if !st.success() { return Err("scantk-phase failed".into()); }
            let t = String::from_utf8(crate::ffi::bgzf_read_all(&format!("{}/phased.tsv.gz", tmp))?).map_err(|_| "phased table is not UTF-8")?;
            for l in t.lines().filter(|l| !l.starts_with('#')) {
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() < 5 { continue; }
                if let Ok(p) = f[1].parse::<u32>() { phased.insert(normalize(p, f[2], f[3]), f[4].to_string()); }
            }
            Ok(())
        })();
        let _ = std::fs::remove_dir_all(&tmp);
        res?;
        phase_info = J::obj(vec![("eagle_ref", J::s(eref)), ("genetic_map", J::s(gmap)), ("bulk", J::s(&bulks[0].0)),
                                 ("cell_germline_added", J::Bool(o.phase_cells)), ("phased_sites", J::n(phased.len() as u64))]);
    }

    // 3. dbSNP.
    let mut ids: HashMap<Key, String> = HashMap::new();
    if let Some(db) = &o.dbsnp {
        let want: std::collections::HashSet<&Key> = rows.iter().flatten().map(|r| &r.key).collect();
        let mut t = Tbx::open(db)?;
        for (s, e, _) in &regs {
            if !t.query(&format!("{}:{}-{}", c0, s, e))? { continue; }
            while let Some(line) = t.next()? {
                let line = std::str::from_utf8(line).map_err(|_| format!("{}: not UTF-8", db))?;
                let f: Vec<&str> = line.splitn(6, '\t').collect();
                if f.len() < 5 { continue; }
                let Ok(p) = f[1].parse::<u32>() else { continue };
                for a in f[4].split(',') {
                    let k = normalize(p, f[3], a);
                    if want.contains(&k) { ids.entry(k).or_insert_with(|| f[2].to_string()); }
                }
            }
        }
    }

    // 4. The gathered tables.
    let mut files = Vec::new();
    let mut n_phased = 0usize;
    for ((_, _, r), v) in regs.iter().zip(&rows) {
        let tmpf = format!("{}.gathered.tsv.gz", r.path);
        let mut w = BgzfWriter::create(&tmpf)?;
        w.write(format!("##n_sites={}\n##site_keys_sha256={}\n", r.n, r.sha).as_bytes())?;
        w.write(GATHERED_HEADER.as_bytes())?;
        for row in v {
            let ph = phased.get(&row.key);
            if ph.is_some() { n_phased += 1; }
            let bgt = match row.bgt { 2 => "homalt", 1 => "het", _ => "." };
            w.write(format!("{}\t{}\t{}\t{}\t{}\t.\n", ids.get(&row.key).map(|s| s.as_str()).unwrap_or("."), row.germ, row.src, bgt,
                            ph.map(|s| s.as_str()).unwrap_or("NA")).as_bytes())?;
        }
        w.finish()?;
        let st = Command::new(scantk_cmd()?).args(["crev", "add", &r.path, &format!("gathered/sites.tsv.gz={}", tmpf)]).status()
            .map_err(|e| format!("scantk crev add: {}", e))?;
        let _ = std::fs::remove_file(&tmpf);
        if !st.success() { return Err(format!("{}: could not add gathered/sites.tsv.gz", r.path)); }
        view::check(&view::open(&r.path)?)?;
        let size = std::fs::metadata(&r.path).map_err(|e| e.to_string())?.len();
        let reg = r.manifest.get("region").cloned().unwrap_or(J::Null);
        files.push(J::obj(vec![("file", J::s(&std::fs::canonicalize(&r.path).map(|p| p.display().to_string()).unwrap_or(r.path.clone()))),
                               ("region", reg), ("n_sites", J::n(r.n)), ("site_keys_sha256", J::s(&r.sha)), ("size", J::n(size))]));
    }

    // 5. CHROM.json.
    let doc = J::obj(vec![
        ("format", J::s("scantk-collate-chromosome")), ("format_version", J::n(1)),
        ("made_by", J::s(&format!("scantk collate {}", env!("CARGO_PKG_VERSION")))), ("command", J::s(&o.command)),
        ("chrom", J::s(&c0)),
        ("samples", J::Arr(s0.iter().map(|s| J::obj(vec![("name", J::s(&s.0)), ("role", J::s(&s.1)), ("crev", J::s(&s.2))])).collect())),
        ("regions", J::Arr(files)),
        ("germline", J::obj(vec![("from_bulk", J::n(n_bulk as u64)), ("from_cells", J::n(n_cells as u64)),
                                 ("min_cells", J::n(o.min_cells as u64)), ("cell_frac", J::Num(o.cell_frac))])),
        ("phasing", phase_info), ("phased_sites_in_catalog", J::n(n_phased as u64)),
        ("dbsnp", o.dbsnp.as_ref().map(|d| J::obj(vec![("file", J::s(d)), ("ids", J::n(ids.len() as u64))])).unwrap_or(J::Null)),
    ]).write();
    std::fs::write(format!("{}.part", o.out), doc).map_err(|e| format!("{}: {}", o.out, e))?;
    std::fs::rename(format!("{}.part", o.out), &o.out).map_err(|e| format!("{}: {}", o.out, e))?;
    eprintln!("scantk collate gather {}: {} region files, germline {} from the bulk + {} from cells, {} phased, {} dbSNP IDs, {:.1} s",
              c0, regs.len(), n_bulk, n_cells, n_phased, ids.len(), t0.elapsed().as_secs_f64());
    Ok(())
}

/// scantk's own directory: build/scantk-collate sits in ROOT/build.
fn root() -> R<std::path::PathBuf> {
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let exe = std::fs::canonicalize(exe).map_err(|e| e.to_string())?;
    exe.parent().and_then(|p| p.parent()).map(|p| p.to_path_buf()).ok_or_else(|| "cannot find scantk's directory".into())
}
fn phase_script() -> R<String> { Ok(root()?.join("libexec/scantk-phase").display().to_string()) }
fn scantk_cmd() -> R<String> { Ok(root()?.join("bin/scantk").display().to_string()) }
