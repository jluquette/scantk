//! `collate view`: a region file as text, and its row-alignment check.

use crate::block::{Block, NA};
use crate::ffi::{bgzf_read_all, member_url, zip_list, zip_read, R};
use crate::json::{parse, J};
use crate::region::keys_sha;

pub struct Region { pub path: String, pub manifest: J, pub sites: String, pub n: u64, pub sha: String }

/// Opens a region file and checks its site block against the manifest's row count and checksum.
pub fn open(path: &str) -> R<Region> {
    let m = String::from_utf8(zip_read(path, "manifest.json")?).map_err(|_| format!("{}: manifest is not UTF-8", path))?;
    let manifest = parse(&m).map_err(|e| format!("{}: manifest: {}", path, e))?;
    if manifest.get("format").and_then(|x| x.str()) != Some("scantk-collate-region") {
        return Err(format!("{}: not a collate region file", path));
    }
    let sites = String::from_utf8(bgzf_read_all(&member_url(path, "sites.tsv.gz"))?).map_err(|_| format!("{}: site block is not UTF-8", path))?;
    let mut rows = Vec::new();
    for l in sites.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.splitn(5, '\t').collect();
        if f.len() < 4 { return Err(format!("{}: short site row", path)); }
        rows.push((f[0], f[1].parse::<u32>().map_err(|_| format!("{}: bad site position {}", path, f[1]))?, f[2], f[3]));
    }
    let n = rows.len() as u64;
    let sha = keys_sha(rows.into_iter());
    let mn = manifest.get("n_sites").and_then(|x| x.u64());
    let msha = manifest.get("site_keys_sha256").and_then(|x| x.str());
    if mn != Some(n) || msha != Some(sha.as_str()) {
        let mn = mn.map(|x| x.to_string()).unwrap_or_else(|| "no".into());
        return Err(format!("{}: the site block ({} rows) does not match the manifest ({} rows, or another checksum); the file was altered", path, n, mn));
    }
    Ok(Region { path: path.into(), manifest, sites, n, sha })
}

impl Region {
    pub fn block(&self, name: &str) -> R<Block> {
        let b = Block::read(&member_url(&self.path, &format!("samples/{}.bin", name)), Some((self.n, &self.sha)))?;
        if b.sample != name { return Err(format!("{}: samples/{}.bin holds sample {}", self.path, name, b.sample)); }
        Ok(b)
    }
    pub fn sample_names(&self) -> Vec<String> {
        self.manifest.get("samples").and_then(|x| x.arr()).unwrap_or(&[]).iter()
            .filter_map(|s| s.get("name").and_then(|x| x.str()).map(String::from)).collect()
    }
}

/// Every row-aligned member: sample blocks and gathered tables. Returns a one-line summary.
pub fn check(r: &Region) -> R<String> {
    let members = zip_list(&r.path)?;
    let names = r.sample_names();
    for s in &names {
        if !members.iter().any(|m| *m == format!("samples/{}.bin", s)) { return Err(format!("{}: sample {} is in the manifest but has no block", r.path, s)); }
    }
    let mut nb = 0;
    for m in &members {
        if let Some(s) = m.strip_prefix("samples/").and_then(|x| x.strip_suffix(".bin")) {
            if !names.iter().any(|x| x == s) { return Err(format!("{}: block {} is not in the manifest", r.path, m)); }
            r.block(s)?;
            nb += 1;
        } else if m.starts_with("gathered/") && m.ends_with(".tsv.gz") {
            let t = String::from_utf8(bgzf_read_all(&member_url(&r.path, m))?).map_err(|_| format!("{}: {} is not UTF-8", r.path, m))?;
            let hv = |k: &str| t.lines().take_while(|l| l.starts_with("##")).find_map(|l| l.strip_prefix(k)).map(String::from);
            let rows = t.lines().filter(|l| !l.starts_with('#')).count() as u64;
            if hv("##n_sites=").as_deref() != Some(&r.n.to_string()) || hv("##site_keys_sha256=").as_deref() != Some(&r.sha) || rows != r.n {
                return Err(format!("{}: {} was written for another site block; refusing to use it", r.path, m));
            }
            nb += 1;
        }
    }
    Ok(format!("{}: OK, {} sites, {} row-aligned members match the site block", r.path, r.n, nb))
}

pub fn run(args: &[String]) -> R<()> {
    let usage = "Usage: scantk collate view [--manifest | --sites | --check | --sample NAME [--sample NAME ...]] REGION.collate\n\
                 Prints a region file's manifest, its site block (the default) or sample blocks as text (NA: not\n\
                 measured), or checks that every sample block and gathered table matches the site block.";
    let (mut mode, mut samples, mut file) = ("sites", Vec::new(), None);
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--manifest" => mode = "manifest", "--sites" => mode = "sites", "--check" => mode = "check",
            "--sample" => { i += 1; samples.push(args.get(i).ok_or(usage)?.clone()); mode = "sample"; }
            "-h" | "--help" => { println!("{}", usage); return Ok(()); }
            a if a.starts_with('-') => return Err(format!("unknown option {}\n{}", a, usage)),
            a => { if file.is_some() { return Err(usage.into()); } file = Some(a.to_string()); }
        }
        i += 1;
    }
    let file = file.ok_or(usage)?;
    let r = open(&file)?;
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    use std::io::Write;
    let w = |o: &mut std::io::BufWriter<_>, s: &str| o.write_all(s.as_bytes()).map_err(|e| e.to_string());
    match mode {
        "manifest" => w(&mut out, &r.manifest.write())?,
        "sites" => w(&mut out, &r.sites)?,
        "check" => w(&mut out, &(check(&r)? + "\n"))?,
        _ => {
            let blocks: Vec<Block> = samples.iter().map(|s| r.block(s)).collect::<R<_>>()?;
            let mut h = String::from("#chr\tpos\trefnt\taltnt");
            for b in &blocks {
                for (c, _) in &b.columns { h.push('\t'); if blocks.len() > 1 { h.push_str(&b.sample); h.push('.'); } h.push_str(c); }
            }
            h.push('\n');
            w(&mut out, &h)?;
            for (j, l) in r.sites.lines().filter(|l| !l.starts_with('#')).enumerate() {
                let mut s: String = l.splitn(5, '\t').take(4).collect::<Vec<_>>().join("\t");
                for b in &blocks {
                    for (_, v) in &b.columns { s.push('\t'); if v[j] == NA { s.push_str("NA") } else { s.push_str(&v[j].to_string()) } }
                }
                s.push('\n');
                w(&mut out, &s)?;
            }
        }
    }
    out.flush().map_err(|e| e.to_string())
}
