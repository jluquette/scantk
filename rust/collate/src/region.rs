//! `collate region`: one region job. Reads the region from every sample's CREV (its GVCFs, and
//! for cells pack's evidence and noise tables), builds the region's site catalog and writes the
//! region file.
//!
//! Catalog: the non-reference alleles any sample's GVCF calls (C1), and the sharing test's gains
//! (C2): positions where more cells show non-reference reads than their noise allows, with the
//! alleles the cells' evidence tables name there. Each sample's counts come from its GVCF, else
//! pack's evidence table, else stay NA (src 0) for the targeted counts of C3. CIGAR counts (C3)
//! come from the targeted pass; joint reassembly (C4, reassembly.rs) runs scantk combine over the
//! region with every sample and its counts replace the others where it reports an allele; the
//! panel (C6) comes later.
//!
//! The sharing test (noise.rs): at each position, k = cells with at least one non-reference
//! read (MAPQ 60, any allele); under the null each cell shows one with its own rate for the
//! position's context and depth. Pass 1 sums, per position, k and the cells' rates (mu); a
//! Poisson tail, which is conservative, screens; pass 2 gets each cell's rate at the screened
//! positions for the exact Poisson-binomial tail, share_p.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::block::{Block, NA};
use crate::ffi::{self, depth_read, indexed_url, member_url, zip_list, zip_read, BgzfWriter, Fasta, Tbx, ZipWriter, R, TARGETED_COLS};
use crate::gvcf::{self, is_real, normalize, Key};
use crate::qual::{self, PlRec};
use crate::json::J;
use crate::noise::{self, Model};
use crate::reassembly;
use crate::sha256::{self, Sha256};

pub const SITES_HEADER: &str = "#chr\tpos\trefnt\taltnt\tmuttype\tsource\tcells_cov\tcells_alt\talt_total\tshare_p\tpanel\tsnv_qual\n";
pub const NEARMISS_HEADER: &str = "#chr\tpos\trefnt\taltnt\tstage\trule\tvalue\tthreshold\tcells_alt\talt_total\tbulk_alt\n";

/// src values in sample blocks.
pub const SRC_NONE: u32 = 0;
pub const SRC_GVCF: u32 = 1;
pub const SRC_EVIDENCE: u32 = 2;
pub const SRC_TARGETED: u32 = 3;
pub const SRC_REASSEMBLY: u32 = 4;
/// EXPERIMENT (SCANTK_COLLATE_BULK_SNV=rea): the bulk's counts from combine's locus metrics, where
/// combine rescored the bulk at an SNV but emitted no record.
pub const SRC_REASSEMBLY_METRICS: u32 = 5;

pub struct Region { pub chrom: String, pub start: u32, pub end: u32 }

impl Region {
    pub fn parse(s: &str) -> R<Region> {
        let s = s.replace(',', "");
        match s.rsplit_once(':') {
            Some((c, r)) if r.chars().all(|x| x.is_ascii_digit() || x == '-') && !r.is_empty() => {
                let (a, b) = r.split_once('-').ok_or_else(|| format!("region {}: expected CHROM:START-END", s))?;
                let (a, b) = (a.parse::<u32>().map_err(|_| format!("region {}: bad start", s))?, b.parse::<u32>().map_err(|_| format!("region {}: bad end", s))?);
                if a < 1 || b < a { return Err(format!("region {}: need 1 <= START <= END", s)); }
                Ok(Region { chrom: c.into(), start: a, end: b })
            }
            _ => Ok(Region { chrom: s, start: 1, end: u32::MAX }),
        }
    }
    pub fn query(&self) -> String { format!("{}:{}-{}", self.chrom, self.start, self.end) }
    fn has(&self, pos: u32) -> bool { pos >= self.start && pos <= self.end }
}

pub struct Opts {
    pub region: String, pub out: String, pub reference: String,
    /// --bulk: the run's bulk (a sample name); --sample/--samples-file: every sample, roles from their CREVs
    pub bulk: String, pub samples: Vec<Spec>,
    pub threads: usize, pub command: String,
    pub alpha_screen: f64, pub alpha_gain: f64, pub alpha_near: f64,
    pub calibrate: Option<(u32, String)>,
    /// C4: joint reassembly (scantk combine) with every sample; its java options
    pub reassembly: String, pub combine_java: String, pub dbsnp: Option<String>, pub events_dir: Option<String>,
    /// the 1-read locus filter: a site no cell supports with this many alt reads (MAPQ 60, final
    /// counts) is dropped unless the bulk's GVCF names the allele; 0 keeps every site
    pub min_cell_alt_reads: u32,
}

/// A sample on the command line: its CREV (GVCFs, evidence, noise table, depth tracks) and, optionally,
/// where its reads come from instead of the CREV's reads.cram: a CRAM or BAM path (index next to it),
/// or a crev: member URL (crev:FILE.crev!/MEMBER, index MEMBER.crai or MEMBER.bai in the same CREV),
/// e.g. the donor's own CRAMs, or the I reads an earlier run kept for a panel sample.
#[derive(Clone)]
pub struct Spec { pub crev: String, pub reads: Option<String> }

impl Spec {
    /// "CREV" or "CREV,READS" (--sample); a path with ',' goes in --samples-file.
    pub fn parse_arg(a: &str) -> R<Spec> {
        let f: Vec<&str> = a.split(',').collect();
        match f.as_slice() {
            [c] if !c.is_empty() => Ok(Spec { crev: c.to_string(), reads: None }),
            [c, r] if !c.is_empty() && !r.is_empty() => Ok(Spec { crev: c.to_string(), reads: Some(r.to_string()) }),
            _ => Err(format!("--sample {}: expected CREV or CREV,READS (paths with ',' go in --samples-file, CREV<TAB>READS)", a)),
        }
    }
    /// "CREV" or "CREV<TAB>READS" (a line of --samples-file).
    pub fn parse(line: &str) -> R<Spec> {
        let f: Vec<&str> = line.split('\t').map(str::trim).filter(|x| !x.is_empty()).collect();
        match f.len() {
            1 => Ok(Spec { crev: f[0].into(), reads: None }),
            2 => Ok(Spec { crev: f[0].into(), reads: Some(f[1].into()) }),
            _ => Err(format!("expected CREV or CREV<TAB>READS, not {:?}", line)),
        }
    }
}

struct Sample { path: String, role: &'static str, name: String, donor: String, kind: &'static str, gvcfs: Vec<String>, evidence: Option<String>, size: u64, manifest_sha: String,
                /// the sample's reads: for htslib (with ##idx##) and for scantk combine; the --cells-file/--bulks-file
                /// override, if any (None: the CREV's reads.cram, or reads/CONTIG.cram in a format 3 CREV)
                reads_hts: String, reads_url: String, reads_override: Option<String>,
                /// format 3 CREV: the reads are one CRAM per contig (reads/CONTIG.cram) and the evidence table
                /// one table per contig (evidence/CONTIG.tsv.gz); with reads_pc, reads_hts and reads_url are unused
                reads_pc: bool, ev_pc: bool,
                /// the scheme of the CREV the reads come from (K, W0, W, I; "file" for a CRAM or BAM path)
                reads_scheme: String,
                /// contigs with a depth track (depth/CHROM.u16.gz, made by crev make and pack); None: no tracks
                depth: Option<HashSet<String>> }

#[derive(Clone, Copy)]
struct Counts { dp: u32, dp1: u32, refc: u32, alt: u32, ref1: u32, alt1: u32, gt: u32 }

fn na(x: i32) -> u32 { if x < 0 { NA } else { x as u32 } }

impl Sample {
    /// The sample's reads for one contig: (htslib URL with its index, URL for scantk combine).
    fn reads_for(&self, chrom: &str) -> (String, String) {
        if !self.reads_pc { return (self.reads_hts.clone(), self.reads_url.clone()); }
        let m = format!("reads/{}.cram", chrom);
        (format!("crev:{p}!/{m}##idx##crev:{p}!/{m}.crai", p = self.path, m = m), member_url(&self.path, &m))
    }
    /// The evidence table member for one contig (None: the sample has no evidence table).
    fn evidence_for(&self, chrom: &str) -> Option<String> {
        self.evidence.as_ref().map(|e| if self.ev_pc { format!("evidence/{}.tsv.gz", chrom) } else { e.clone() })
    }
}

/// The reads of a sample: (htslib URL with its index, URL for scantk combine).
fn reads_urls(crev: &str, reads: Option<&str>) -> R<(String, String)> {
    match reads {
        None => Ok((format!("crev:{p}!/reads.cram##idx##crev:{p}!/reads.cram.crai", p = crev), member_url(crev, "reads.cram"))),
        Some(r) if r.starts_with("crev:") => {
            let (file, member) = r[5..].split_once("!/").ok_or_else(|| format!("{}: a crev: reads URL needs !/MEMBER", r))?;
            let idx = if member.ends_with(".cram") { format!("{}.crai", member) } else if member.ends_with(".bam") { format!("{}.bai", member) }
                      else { return Err(format!("{}: reads member must end in .cram or .bam", r)); };
            let members = zip_list(file)?;
            for m in [member, idx.as_str()] { if !members.iter().any(|x| x == m) { return Err(format!("{}: no member {}", file, m)); } }
            Ok((format!("{}##idx##crev:{}!/{}", r, file, idx), r.to_string()))
        }
        Some(r) => {
            if !(r.ends_with(".cram") || r.ends_with(".bam")) { return Err(format!("{}: reads must be a .cram or .bam file", r)); }
            std::fs::metadata(r).map_err(|e| format!("{}: {}", r, e))?;
            let idx = [format!("{}.crai", r), format!("{}.bai", r), format!("{}.csi", r),
                       format!("{}.crai", r.trim_end_matches(".cram")), format!("{}.bai", r.trim_end_matches(".bam"))];
            let i = idx.iter().find(|x| std::path::Path::new(x).exists()).ok_or_else(|| format!("{}: no index (.crai, .bai or .csi) next to it", r))?;
            Ok((format!("{}##idx##{}", r, i), r.to_string()))
        }
    }
}

fn open_sample(spec: &Spec, role: &'static str, pk: &Peek) -> R<Sample> {
    let path = spec.crev.as_str();
    let (reads_hts, reads_url) = reads_urls(path, spec.reads.as_deref())?;
    let members = zip_list(path)?;
    let have: HashSet<&str> = members.iter().map(|s| s.as_str()).collect();
    let mut gvcfs: Vec<String> = members.iter()
        .filter(|m| m.starts_with("hc/") && m.ends_with(".vcf.gz") && have.contains(format!("{}.tbi", m).as_str()))
        .cloned().collect();
    gvcfs.sort();
    if gvcfs.is_empty() { return Err(format!("{}: no indexed GVCF under hc/ (made by scantk pack)", path)); }
    // a bulk's evidence table (a bulk CREV from scantk pack has one) is not used: the bulk is counted from its GVCF
    // and reads as before bulks were packed (crev make CREVs had none), so packing the bulk changes no output
    // format 3 (scantk hcpileup): reads/CONTIG.cram and evidence/CONTIG.tsv.gz, one per contig
    let per_contig = spec.reads.is_none() && !have.contains("reads.cram") && members.iter().any(|m| m.starts_with("reads/") && m.ends_with(".cram"));
    let ev_pc = members.iter().any(|m| m.starts_with("evidence/") && m.ends_with(".tsv.gz"));
    if spec.reads.is_none() && !per_contig && !have.contains("reads.cram") { return Err(format!("{}: no reads.cram or reads/CONTIG.cram", path)); }
    let evidence = if role == "bulk" { None }
                   else if have.contains("evidence.tsv.gz") && have.contains("evidence.tsv.gz.tbi") { Some("evidence.tsv.gz".to_string()) }
                   else if ev_pc { Some("evidence/".to_string()) } else { None };
    let ev_pc = evidence.as_deref() == Some("evidence/");
    if role == "cell" && evidence.is_none() { return Err(format!("{}: no evidence table: a cell's CREV must come from scantk hcpileup or pack", path)); }
    let mut name: Option<String> = None;
    for g in &gvcfs {
        let mut t = Tbx::open(&indexed_url(path, g))?;
        let n = gvcf::sample_name(&t.header()?).ok_or_else(|| format!("{}: {} has no sample column", path, g))?;
        match &name { Some(x) if *x != n => return Err(format!("{}: GVCFs name two samples ({} and {})", path, x, n)), _ => name = Some(n) }
    }
    let name = name.unwrap();
    if name != pk.name { return Err(format!("{}: meta/sample.json names sample {}, its GVCFs {}", path, pk.name, name)); }
    if name.is_empty() || name.contains('/') || name.starts_with('.') || name.contains(char::is_whitespace) {
        return Err(format!("{}: sample name {:?} cannot name a member file", path, name));
    }
    let size = std::fs::metadata(path).map_err(|e| format!("{}: {}", path, e))?.len();
    let manifest_sha = sha256::hex(&zip_read(path, "manifest.json")?);
    let tracks: HashSet<String> = members.iter()
        .filter_map(|m| m.strip_prefix("depth/").and_then(|c| c.strip_suffix(".u16.gz")))
        .filter(|c| have.contains(format!("depth/{}.u16.gz.gzi", c).as_str())).map(|c| c.to_string()).collect();
    let depth = if tracks.is_empty() { None } else { Some(tracks) };
    let reads_scheme = match spec.reads.as_deref() {
        None => crev_scheme(path)?,
        Some(r) if r.starts_with("crev:") => crev_scheme(r[5..].split_once("!/").map(|x| x.0).unwrap_or(&r[5..]))?,
        Some(_) => "file".to_string(),
    };
    Ok(Sample { path: path.into(), role, name, donor: pk.donor.clone().unwrap_or_default(), kind: if pk.is_bulk { "bulk" } else { "cell" }, gvcfs, evidence, size, manifest_sha, depth, reads_hts, reads_url, reads_override: spec.reads.clone(),
                reads_pc: per_contig, ev_pc, reads_scheme })
}

/// A CREV's base-quality scheme, from its manifest ("scheme"; CREVs from before the field are K).
fn crev_scheme(path: &str) -> R<String> {
    let m = String::from_utf8_lossy(&zip_read(path, "manifest.json")?).into_owned();
    let Some(i) = m.find("\"scheme\"") else { return Ok("K".into()) };
    let rest = &m[i + 8..];
    let v = rest.split('"').nth(1).ok_or_else(|| format!("{}: cannot read the manifest's scheme", path))?;
    Ok(v.to_string())
}

/// What a CREV says about its sample, read before the roles are given: meta/sample.json (sample, donor; scantk
/// pack, scantk crev set), whether it is a bulk (bulk/ members: scantk pack --is-bulk), and the bulks it was
/// packed against (scantk pack -b; the manifest's background.bulk_samples).
struct Peek { name: String, donor: Option<String>, is_bulk: bool, packed_against: Vec<String> }

fn peek(spec: &Spec) -> R<Peek> {
    let path = spec.crev.as_str();
    let members = zip_list(path)?;
    if !members.iter().any(|m| m == "meta/sample.json") {
        return Err(format!("{}: no meta/sample.json (sample and donor): pack it with this scantk pack", path));
    }
    let meta = crate::json::parse(&String::from_utf8_lossy(&zip_read(path, "meta/sample.json")?)).map_err(|e| format!("{}: meta/sample.json: {}", path, e))?;
    let name = meta.get("sample").and_then(|x| x.str()).ok_or_else(|| format!("{}: meta/sample.json has no sample", path))?.to_string();
    let donor = meta.get("donor").and_then(|x| x.str()).map(|x| x.to_string());
    let man = crate::json::parse(&String::from_utf8_lossy(&zip_read(path, "manifest.json")?)).map_err(|e| format!("{}: manifest.json: {}", path, e))?;
    // the pileup pass's manifest object: "pileup" (scantk hcpileup), "pack" in CREVs made before 2027-01-02
    let pile = man.get("pileup").or_else(|| man.get("pack"));
    let packed_against = pile.and_then(|p| p.get("background")).and_then(|b| b.get("bulk_samples")).and_then(|a| a.arr())
        .map(|a| a.iter().filter_map(|x| x.str().map(|y| y.to_string())).collect()).unwrap_or_default();
    Ok(Peek { name, donor, is_bulk: members.iter().any(|m| m.starts_with("bulk/")), packed_against })
}

/// Roles from the CREVs (see --bulk, --sample): the bulk named by --bulk; its donor's other samples are cells (a second
/// bulk of the donor too, for now: it lends read support like a cell); every other donor's samples are panel samples.
/// Errors for what cannot be right, warnings (stderr) for what is likely a donor-ID mistake. Returns the specs in
/// collate's order (the bulk, the cells by name, the panel samples by name) with their roles and donors, and warnings.
fn assign_roles(o: &Opts) -> R<(Vec<(Spec, &'static str, Peek)>, Vec<String>)> {
    if o.samples.is_empty() { return Err("no samples given (--sample CREV[,READS] or --samples-file)".into()); }
    let peeks: Vec<Peek> = par_map(o.samples.len(), o.threads, |i| peek(&o.samples[i])).into_iter().collect::<R<_>>()?;
    let mut seen: HashMap<&str, &str> = HashMap::new();
    for (sp, p) in o.samples.iter().zip(&peeks) {
        if let Some(prev) = seen.insert(&p.name, &sp.crev) { return Err(format!("two samples are named {} ({} and {})", p.name, prev, sp.crev)); }
    }
    let bi = peeks.iter().position(|p| p.name == o.bulk)
        .ok_or_else(|| format!("--bulk {}: no --sample CREV records that sample (samples: {})", o.bulk,
                               peeks.iter().map(|p| p.name.as_str()).collect::<Vec<_>>().join(", ")))?;
    if !peeks[bi].is_bulk { return Err(format!("--bulk {}: {} has no bulk/ members: pack the bulk with scantk pack --is-bulk", o.bulk, o.samples[bi].crev)); }
    let run_donor = peeks[bi].donor.clone()
        .ok_or_else(|| format!("--bulk {}: {} records no donor: scantk crev set {} donor=ID", o.bulk, o.samples[bi].crev, o.samples[bi].crev))?;
    let mut warn = vec![];
    let mut out: Vec<(Spec, &'static str, Peek)> = vec![];
    for (sp, p) in o.samples.iter().zip(peeks) {
        let Some(d) = p.donor.clone() else {
            return Err(format!("{} ({}) records no donor: scantk crev set {} donor=ID", p.name, sp.crev, sp.crev));
        };
        let role = if p.name == o.bulk { "bulk" } else if d == run_donor { "cell" } else { "panel" };
        if role == "cell" && !p.is_bulk {
            // a run cell must have been packed against the run's bulk (scantk pack -b), the check that it is the same individual
            if p.packed_against.is_empty() {
                return Err(format!("{} ({}): donor {} (the run's), but packed without -b: pack the run's cells with scantk pack -b BULK.crev", p.name, sp.crev, d));
            }
            if !p.packed_against.iter().any(|b| *b == o.bulk) {
                return Err(format!("{} ({}): donor {} (the run's), but packed against bulk {}, not the run's bulk {}: is its donor right? \
                                    (scantk crev set {} donor=ID)", p.name, sp.crev, d, p.packed_against.join(","), o.bulk, sp.crev));
            }
        }
        if role == "cell" && p.is_bulk {
            warn.push(format!("{}: a second bulk of donor {} (the run's bulk is {}): treated as a cell for now", p.name, d, o.bulk));
        }
        if role == "panel" && p.packed_against.iter().any(|b| *b == o.bulk) {
            warn.push(format!("{} ({}): donor {}, but packed against the run's bulk {} (donor {}): if it is the run's donor's cell, \
                               scantk crev set {} donor={}", p.name, sp.crev, d, o.bulk, run_donor, sp.crev, run_donor));
        }
        out.push((sp.clone(), role, p));
    }
    // one donor ID tied to two bulks (cells packed against differently named bulks, or two bulk CREVs): two individuals
    // under one ID (e.g. two studies' "P1"), or a donor with two bulks
    let mut by_donor: BTreeMap<String, std::collections::BTreeSet<String>> = BTreeMap::new();
    for (_, _, p) in &out {
        let e = by_donor.entry(p.donor.clone().unwrap()).or_default();
        if p.is_bulk { e.insert(p.name.clone()); }
        for b in &p.packed_against { e.insert(b.clone()); }
    }
    for (d, bs) in &by_donor {
        if bs.len() > 1 {
            warn.push(format!("donor {}: its samples are tied to {} bulks ({}): two individuals with the same donor ID (give \
                               IDs a study prefix, scantk crev set), or one donor with several bulks",
                              d, bs.len(), bs.iter().cloned().collect::<Vec<_>>().join(", ")));
        }
    }
    let rank = |r: &str| match r { "bulk" => 0, "cell" => 1, _ => 2 };
    out.sort_by(|a, b| rank(a.1).cmp(&rank(b.1)).then_with(|| a.2.name.cmp(&b.2.name)));
    Ok((out, warn))
}

/// How far past a region collate reads a sample's reads and depth: combine's reads reach the assembly
/// padding (100), rescoring padding (100) and indel-window margin (--indel-padding 50 + --window-padding 25
/// + the longest REF + 1) beyond the region; 2,000 leaves room. scantk pack keeps 10,000 (READ_PAD).
const READ_REACH: u32 = 2000;

/// The stretch of `chrom` a CREV holds reads and depth for (the manifest's pileup.read_span, pack.read_span before 2027-01-02); None:
/// every read of the input (CREVs from crev make, or from pack before read spans). (1, 0): none.
fn read_span(crev: &str, chrom: &str) -> R<Option<(u32, u32)>> {
    let man = crate::json::parse(&String::from_utf8_lossy(&zip_read(crev, "manifest.json")?)).map_err(|e| format!("{}: manifest.json: {}", crev, e))?;
    let Some(spans) = man.get("pileup").or_else(|| man.get("pack")).and_then(|p| p.get("read_span")) else { return Ok(None) };
    let Some(v) = spans.get(chrom).and_then(|x| x.str()) else { return Ok(Some((1, 0))) };
    let (a, b) = v.split_once('-').ok_or_else(|| format!("{}: manifest read_span {}: {:?}", crev, chrom, v))?;
    Ok(Some((a.parse().map_err(|_| format!("{}: manifest read_span {}: {:?}", crev, chrom, v))?,
             b.parse().map_err(|_| format!("{}: manifest read_span {}: {:?}", crev, chrom, v))?)))
}

/// The CREVs holding the sample's reads (when they come from a CREV) and its depth tracks keep them for the
/// region and READ_REACH around it (clamped to the chromosome).
fn reach_kept(s: &Sample, reg: &Region, clen: u32) -> R<()> {
    let (lo, hi) = (reg.start.saturating_sub(READ_REACH).max(1), reg.end.saturating_add(READ_REACH).min(clen));
    let reads_crev = match s.reads_override.as_deref() {
        None => Some(s.path.as_str()),
        Some(r) if r.starts_with("crev:") => Some(r[5..].split_once("!/").map(|x| x.0).unwrap_or(&r[5..])),
        Some(_) => None,
    };
    let mut check: Vec<(&str, &str)> = Vec::new();
    if let Some(c) = reads_crev { check.push((c, "reads")); }
    if s.depth.is_some() && reads_crev != Some(s.path.as_str()) { check.push((&s.path, "depth tracks")); }
    for (crev, what) in check {
        if let Some((a, b)) = read_span(crev, &reg.chrom)? {
            if lo < a || hi > b {
                return Err(format!("{} ({}): its {} cover only {}:{}-{} (scantk pack keeps reads within 10 kb of the GVCFs' \
                                    coverage), but the region {}:{}-{} needs {}:{}-{}. Give regions further inside what every \
                                    sample covers.", s.name, crev, what, reg.chrom, a, b, reg.chrom, reg.start, reg.end, reg.chrom, lo, hi));
            }
        }
    }
    Ok(())
}

/// The sample's GVCFs have a record at the region's first and last positions (BP_RESOLUTION GVCFs have one
/// at every position, so a GVCF made for part of the chromosome, by scantk hc -L, may not).
fn covers(s: &Sample, reg: &Region) -> R<()> {
    for pos in [reg.start, reg.end] {
        let mut found = false;
        for g in &s.gvcfs {
            let mut t = Tbx::open(&indexed_url(&s.path, g))?;
            if !t.query(&format!("{}:{}-{}", reg.chrom, pos, pos))? { continue; }
            while let Some(l) = t.next()? {
                let mut f = l.split(|&b| b == b'\t');
                f.next();
                if f.next().and_then(|x| std::str::from_utf8(x).ok()).and_then(|x| x.parse::<u32>().ok()) == Some(pos) { found = true; break; }
            }
            if found { break; }
        }
        if !found {
            return Err(format!("{} ({}): its GVCF has no record at {}:{}, so it does not cover the region {}:{}-{}. It was \
                                made for part of {} (scantk hc -L; scantk pack warned and recorded its \
                                coverage). Give regions inside what every sample covers.",
                               s.name, s.path, reg.chrom, pos, reg.chrom, reg.start, reg.end, reg.chrom));
        }
    }
    Ok(())
}

/// The reference around the region: base(pos) for pos in [beg, beg + len).
struct Seq { beg: u32, s: Vec<u8> }
impl Seq {
    fn at(&self, pos: u32) -> u8 {
        if pos < self.beg { return b'N'; }
        *self.s.get((pos - self.beg) as usize).unwrap_or(&b'N')
    }
    fn ctx(&self, pos: u32) -> Option<usize> { noise::ctx(self.at(pos.wrapping_sub(1)), self.at(pos), self.at(pos + 1)) }
}

/// A GVCF line's position, DP and non-reference read count (AD of every allele but the
/// reference, <NON_REF> included), read without parsing the rest. None for DP or AD missing.
struct Quick { pos: u32, dp: u32, nonref: u32 }

fn quick(line: &[u8], fmt_cache: &mut (Vec<u8>, usize, usize)) -> Option<Quick> {
    let mut cols = line.split(|&c| c == b'\t');
    let _ = cols.next()?;
    let pos = std::str::from_utf8(cols.next()?).ok()?.parse::<u32>().ok()?;
    let _ = cols.next()?; let _ = cols.next()?;
    let _ = cols.next()?;
    let _ = cols.next()?; let _ = cols.next()?; let _ = cols.next()?;
    let fmt = cols.next()?;
    let smp = cols.next()?;
    if fmt != fmt_cache.0.as_slice() {
        let keys: Vec<&[u8]> = fmt.split(|&c| c == b':').collect();
        let ad = keys.iter().position(|k| *k == b"AD").unwrap_or(usize::MAX);
        let dp = keys.iter().position(|k| *k == b"DP").unwrap_or(usize::MAX);
        *fmt_cache = (fmt.to_vec(), ad, dp);
    }
    let vals: Vec<&[u8]> = smp.split(|&c| c == b':').collect();
    let dp = std::str::from_utf8(vals.get(fmt_cache.2)?).ok()?.parse::<u32>().ok()?;
    let mut nonref = 0u32;
    for (i, v) in vals.get(fmt_cache.1)?.split(|&c| c == b',').enumerate() {
        if i > 0 { nonref += std::str::from_utf8(v).ok().and_then(|x| x.parse::<u32>().ok()).unwrap_or(0); }
    }
    Some(Quick { pos, dp, nonref })
}

/// The screen's sums over cells, per position of the region: cells with a non-reference read,
/// and the sum of the cells' null rates.
struct Screen { start: u32, k: Vec<u16>, mu: Vec<f64> }

const CHUNK: usize = 1 << 16;

/// Pass 1: the alleles a sample's GVCF calls in the region, with their counts, and its evidence
/// rows; for a cell, its part of the screen's sums.
/// The depth profile (for burdens, as r-scan2's digest_depth_profile): a bulk's pass 1 records its
/// depth at every position of the region (bulks summed); a cell's pass 1 then tallies (cell depth,
/// bulk depth), each clamped to DP_CLAMP, over the region's positions. The depth is the CREV's depth
/// track (SCAN2's samtools depth rules; a contig without a track has depth 0) when every sample has
/// tracks (`tracks`), else GVCF DP (a position without a record has DP 0).
pub const DP_CLAMP: u32 = 500;
pub enum DepthMode<'a> { Record(&'a Mutex<Vec<u16>>), Tally(&'a [u16]), Off }
pub type DepthHist = HashMap<(u16, u16), u64>;

/// `q` is the region plus the position after it: an indel's test takes the larger of the tests at
/// its anchor and the next position, so a region's last site needs the next region's first position.
fn pass1(s: &Sample, reg: &Region, q: &Region, seq: &Seq, model: Option<&Model>, screen: &Mutex<Screen>, dm: DepthMode, tracks: bool)
         -> R<(HashMap<Key, Counts>, HashMap<Key, (u32, u32)>, Vec<(u32, u32)>, Option<DepthHist>)> {
    let rlen = (reg.end - reg.start + 1) as usize;
    let mut rec: Vec<u16> = if matches!(dm, DepthMode::Record(_)) { vec![0; rlen] } else { vec![] };
    let mut hist: DepthHist = HashMap::new();
    let mut seen_b = vec![0u64; DP_CLAMP as usize + 1];
    let clamp = |d: u32| d.min(DP_CLAMP) as u16;
    let track: Option<Vec<u16>> = if tracks && !matches!(dm, DepthMode::Off) {
        Some(match &s.depth {
            Some(c) if c.contains(&reg.chrom) => depth_read(&member_url(&s.path, &format!("depth/{}.u16.gz", reg.chrom)), reg.start, reg.end)?,
            _ => vec![0; rlen],
        })
    } else { None };
    if let Some(t) = &track {
        match dm {
            DepthMode::Record(_) => for (x, y) in rec.iter_mut().zip(t) { *x = clamp(*y as u32); },
            DepthMode::Tally(b) => for (c, bd) in t.iter().zip(b) { *hist.entry((clamp(*c as u32), *bd)).or_insert(0) += 1; },
            DepthMode::Off => {}
        }
    }
    let mut named = HashMap::new();
    let mut spans = Vec::new();   // every called allele's span, also of those outside the region
    let mut fc = (Vec::new(), 0, 0);
    let (qs, qe) = (q.start, q.end);
    let (mut lk, mut lmu) = (vec![0u16; CHUNK], vec![0f64; CHUNK]);
    let mut lbase: Option<usize> = None;
    let flush = |b: usize, lk: &mut Vec<u16>, lmu: &mut Vec<f64>| {
        let mut g = screen.lock().unwrap();
        let n = g.k.len();
        for i in 0..CHUNK.min(n - b) { g.k[b + i] += lk[i]; g.mu[b + i] += lmu[i]; lk[i] = 0; lmu[i] = 0.0; }
    };
    for g in &s.gvcfs {
        let mut t = Tbx::open(&indexed_url(&s.path, g))?;
        if !t.query(&q.query())? { continue; }
        while let Some(line) = t.next()? {
            if track.is_none() && !matches!(dm, DepthMode::Off) {
                if let Some(x) = quick(line, &mut fc) {
                    if reg.has(x.pos) {
                        let off = (x.pos - reg.start) as usize;
                        match dm {
                            DepthMode::Record(_) => rec[off] = clamp(x.dp),
                            DepthMode::Tally(b) => {
                                let bd = b[off];
                                *hist.entry((clamp(x.dp), bd)).or_insert(0) += 1;
                                seen_b[bd as usize] += 1;
                            }
                            DepthMode::Off => {}
                        }
                    }
                }
            }
            if let Some(m) = model {
                if let Some(q) = quick(line, &mut fc) {
                    let (qstart, q_has) = (qs, |p: u32| p >= qs && p <= qe);
                    if q_has(q.pos) && q.dp > 0 {
                        if let Some(c) = seq.ctx(q.pos) {
                            let off = (q.pos - qstart) as usize;
                            let b = off / CHUNK * CHUNK;
                            if lbase != Some(b) { if let Some(ob) = lbase { flush(ob, &mut lk, &mut lmu); } lbase = Some(b); }
                            lmu[off - b] += m.rate(c, q.dp);
                            if q.nonref > 0 { lk[off - b] += 1; }
                        }
                    }
                }
            }
            if !has_real_alt(line) { continue; }
            let r = gvcf::parse(line).map_err(|e| format!("{} {}: {}", s.path, g, e))?;
            for (i, a) in r.alts.iter().enumerate() {
                if !is_real(a) { continue; }
                let k = normalize(r.pos, r.refa, a);
                spans.push((k.pos, k.pos + k.refa.len() as u32));
                if !reg.has(k.pos) { continue; }
                let at = |v: &Vec<i32>, j: usize| v.get(j).copied().unwrap_or(-1);
                named.entry(k).or_insert(Counts {
                    dp: na(r.dp), dp1: na(r.dp1), refc: na(at(&r.ad, 0)), alt: na(at(&r.ad, i + 1)),
                    ref1: na(at(&r.ad1, 0)), alt1: na(at(&r.ad1, i + 1)), gt: gvcf::gt_ext(r.gt, i + 1),
                });
            }
        }
    }
    if let Some(b) = lbase { flush(b, &mut lk, &mut lmu); }
    let hist = match dm {
        DepthMode::Record(m) => {
            let mut g = m.lock().unwrap();
            for (x, y) in g.iter_mut().zip(&rec) { *x = (*x as u32 + *y as u32).min(DP_CLAMP) as u16; }
            None
        }
        DepthMode::Tally(_) if track.is_some() => Some(hist),
        DepthMode::Tally(b) => {
            // positions without a record in the cell: cell DP 0
            let mut tot = vec![0u64; DP_CLAMP as usize + 1];
            for d in b { tot[*d as usize] += 1; }
            for (bd, n) in tot.iter().enumerate() {
                let miss = n - seen_b[bd].min(*n);
                if miss > 0 { *hist.entry((0, bd as u16)).or_insert(0) += miss; }
            }
            Some(hist)
        }
        DepthMode::Off => None,
    };
    let mut evid = HashMap::new();
    if let Some(e) = &s.evidence_for(&reg.chrom) {
        // from the position before the region: a gain at the region's first position may be an
        // indel anchored there (it belongs to the region before, but explains the gain here)
        let mut t = Tbx::open(&indexed_url(&s.path, e))?;
        let from = Region { chrom: reg.chrom.clone(), start: reg.start.saturating_sub(1).max(1), end: reg.end };
        if t.query(&from.query())? {
            while let Some(line) = t.next()? {
                let line = std::str::from_utf8(line).map_err(|_| format!("{}: evidence is not UTF-8", s.path))?;
                let f: Vec<&str> = line.split('\t').collect();
                if f.len() < 7 { return Err(format!("{}: evidence row with {} columns, expected 7", s.path, f.len())); }
                let pos = f[1].parse::<u32>().map_err(|_| format!("{}: evidence: bad position {}", s.path, f[1]))?;
                let k = normalize(pos, f[2], f[3]);
                if !from.has(k.pos) { continue; }
                let (r, a) = (f[5].parse::<u32>().unwrap_or(NA), f[6].parse::<u32>().unwrap_or(NA));
                evid.entry(k).or_insert((r, a));
            }
        }
    }
    Ok((named, evid, spans, hist))
}

/// A record with an allele other than <NON_REF> (a call, not a reference block).
fn has_real_alt(line: &[u8]) -> bool {
    let alt = line.split(|&c| c == b'\t').nth(4).unwrap_or(b"");
    alt.split(|&c| c == b',').any(|a| a != b"<NON_REF>" && a != b"*")
}

/// What a sample's GVCF says at a position: for alleles it does not name, and for the test.
/// gt: the genotype code (gvcf::gt_ext) for an allele the record does not name, as GenotypeGVCFs
/// would give it from this one sample: a call record's GT (1 if reference, 4 if it has an alt); a
/// reference block's 0/0 only when GQ > 0 (GenotypeGVCFs no-calls GQ 0 blocks), else NA.
struct PosInfo { dp: u32, dp1: u32, refc: u32, ref1: u32, nonref: u32, nonref1: u32, anyalt: u32, rate: f64, gt: u32 }

/// Pass 2: the sample's GVCF records at the given positions, and (for the joint SNV QUAL) the
/// records' genotype likelihoods at those positions: a record at the position, or a longer record
/// naming an SNV there (HaplotypeCaller writes an SNV next to an indel as e.g. CA>AA).
fn pass2(s: &Sample, q: &Region, positions: &HashSet<u32>, seq: &Seq, model: Option<&Model>) -> R<(HashMap<u32, PosInfo>, HashMap<u32, PlRec>)> {
    let mut info = HashMap::new();
    let mut pls: HashMap<u32, PlRec> = HashMap::new();
    for g in &s.gvcfs {
        let mut t = Tbx::open(&indexed_url(&s.path, g))?;
        if !t.query(&q.query())? { continue; }
        while let Some(line) = t.next()? {
            let mut fs = line.split(|&c| c == b'\t');
            let p = fs.nth(1).and_then(|x| std::str::from_utf8(x).ok()).and_then(|x| x.parse::<u32>().ok());
            let Some(p) = p else { return Err(format!("{} {}: bad record", s.path, g)) };
            let long_ref = fs.nth(1).map(|x| x.len() > 1).unwrap_or(false);
            if !positions.contains(&p) && !long_ref { continue; }
            let r = gvcf::parse(line).map_err(|e| format!("{} {}: {}", s.path, g, e))?;
            let nonref = r.alts.iter().position(|a| *a == "<NON_REF>").map(|i| i + 1);
            if positions.contains(&p) && !pls.contains_key(&p) {
                pls.insert(p, PlRec { snv: vec![], nonref, pl: r.pl.clone() });
            }
            for (i, a) in r.alts.iter().enumerate() {
                if !is_real(a) { continue; }
                let k = normalize(p, r.refa, a);
                if gvcf::muttype(&k) != "snv" || !positions.contains(&k.pos) { continue; }
                let e = pls.entry(k.pos).or_insert_with(|| PlRec { snv: vec![], nonref, pl: r.pl.clone() });
                if e.pl == r.pl && !e.snv.iter().any(|(b, _)| *b == k.alt.as_bytes()[0]) { e.snv.push((k.alt.as_bytes()[0], i + 1)); }
            }
            if !positions.contains(&p) || info.contains_key(&p) { continue; }
            let nr = r.alts.iter().position(|a| *a == "<NON_REF>").map(|i| i + 1);
            let at = |v: &Vec<i32>, j: Option<usize>| j.and_then(|j| v.get(j).copied()).unwrap_or(-1);
            let anyalt: u32 = r.ad.iter().skip(1).map(|&x| if x > 0 { x as u32 } else { 0 }).sum();
            let rate = match (model, seq.ctx(p)) {
                (Some(m), Some(c)) if r.dp > 0 && !r.ad.is_empty() => m.rate(c, r.dp as u32),
                _ => f64::NAN,
            };
            info.insert(p, PosInfo {
                dp: na(r.dp), dp1: na(r.dp1), refc: na(at(&r.ad, Some(0))), ref1: na(at(&r.ad1, Some(0))),
                nonref: na(at(&r.ad, nr)), nonref1: na(at(&r.ad1, nr)), anyalt, rate,
                gt: if r.alts.iter().any(|a| is_real(a)) { gvcf::gt_ext(r.gt, 0) } else if r.gq > 0 { gvcf::gt_ext(r.gt, 0) } else { NA },
            });
        }
    }
    Ok((info, pls))
}

/// Runs f(i) for i in 0..n on up to `threads` threads; results in order.
pub fn par_map<T: Send, F: Fn(usize) -> T + Sync>(n: usize, threads: usize, f: F) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<T>>> = Mutex::new((0..n).map(|_| None).collect());
    std::thread::scope(|sc| {
        for _ in 0..threads.max(1).min(n.max(1)) {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= n { break; }
                let r = f(i);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

/// SHA-256 of the site keys: chr, pos, refnt and altnt of every row, tab-separated, one row per line.
pub fn keys_sha<'a>(rows: impl Iterator<Item = (&'a str, u32, &'a str, &'a str)>) -> String {
    let mut h = Sha256::new();
    for (c, p, r, a) in rows { h.update(format!("{}\t{}\t{}\t{}\n", c, p, r, a).as_bytes()); }
    h.hex()
}

/// The test at one position: (cells tested, cells with a non-reference read, their reads, share_p).
struct Test { n: u32, k: u32, reads: u64, p: f64 }

fn fmt_p(p: f64) -> String { if p.is_nan() { "NA".into() } else { format!("{:.4e}", p) } }

pub fn run(o: &Opts) -> R<()> {
    let t0 = std::time::Instant::now();
    let mut reg = Region::parse(&o.region)?;
    let fa = Fasta::open(&o.reference)?;
    let clen = fa.len(&reg.chrom)? as u32;
    if reg.end == u32::MAX { reg.end = clen; }
    if reg.start > clen { return Err(format!("region {}: starts after the end of {} ({} bp)", o.region, reg.chrom, clen)); }
    reg.end = reg.end.min(clen);
    let sb = reg.start.saturating_sub(1).max(1);
    let seq = Seq { beg: sb, s: fa.fetch(&reg.chrom, sb as u64, (reg.end + 1).min(clen) as u64)? };
    drop(fa);

    let (specs, warnings) = assign_roles(o)?;
    for w in &warnings { eprintln!("scantk collate: WARNING: {}", w); }
    let samples: Vec<Sample> = par_map(specs.len(), o.threads, |i| open_sample(&specs[i].0, specs[i].1, &specs[i].2)).into_iter().collect::<R<_>>()?;
    // panel samples (other donors'): only counted at the run's catalog sites: they add no catalog allele, are not in the
    // sharing test, the cells' counts or the 1-read filter, never assemble in combine, and are not in the SNV QUAL gate
    let panel: Vec<String> = samples.iter().filter(|s| s.role == "panel").map(|s| s.name.clone()).collect();
    // the run's own samples (bulk, cells) are read losslessly: their CRAM or BAM, or a K CREV. Panel samples (other
    // donors') are read from their CREV's I reads (scheme I, made by scantk hcpileup: the reads the hc found
    // informative, binned base qualities); a panel CREV with other reads is refused unless its reads are given
    // explicitly (--sample CREV,READS), which is then on purpose (docs/notes/ireads-plan.md, stage D)
    for s in samples.iter() {
        let src = s.reads_override.as_deref().unwrap_or(&s.path);
        if s.role == "panel" {
            if s.reads_override.is_none() && s.reads_scheme != "I" {
                return Err(format!("{}: panel sample {} (donor {}) has {} reads, not the I reads a panel sample is read from: \
                    make its CREV with scantk hcpileup, or give its reads with --sample CREV,READS", src, s.name, s.donor,
                    if s.reads_scheme == "K" { "lossless (K)".to_string() } else { format!("scheme-{}", s.reads_scheme) }));
            }
        } else if s.reads_scheme == "I" {
            return Err(format!("{}: the reads of {} {} (donor {}, the run's) are its I reads (scantk hcpileup keeps only the \
                reads the hc found informative), which only panel samples (other donors') may use: give its CRAM or BAM, \
                --sample CREV,READS", src, s.role, s.name, s.donor));
        } else if s.reads_scheme != "file" && s.reads_scheme != "K" {
            return Err(format!("{}: the reads of {} {} (donor {}, the run's) are in a {} CREV (binned base qualities), which only \
                panel samples (other donors') may use: give its CRAM or BAM, --sample CREV,READS", src, s.role, s.name, s.donor, s.reads_scheme));
        }
    }
    // every sample's GVCF must cover the region (a GVCF made for part of a chromosome may not)
    for r in par_map(samples.len(), o.threads, |i| covers(&samples[i], &reg)) { r?; }
    // and its reads and depth reach far enough around it (scantk pack keeps them near the coverage only)
    for r in par_map(samples.len(), o.threads, |i| reach_kept(&samples[i], &reg, clen)) { r?; }
    let models: Vec<Option<Model>> = par_map(samples.len(), o.threads, |i| -> R<Option<Model>> {
        if samples[i].role == "cell" { Model::load(&samples[i].path).map(Some) } else { Ok(None) }
    }).into_iter().collect::<R<_>>()?;
    let ncells = samples.iter().filter(|s| s.role == "cell").count();

    // Pass 1: calls, evidence, and the screen's sums.
    let q = Region { chrom: reg.chrom.clone(), start: reg.start, end: (reg.end + 1).min(clen) };
    let rlen = (q.end - q.start + 1) as usize;
    let screen = Mutex::new(Screen { start: reg.start, k: vec![0; rlen], mu: vec![0.0; rlen] });
    // bulks first: their depths at every position, for the cells' depth profiles
    let tracks = samples.iter().all(|s| s.depth.is_some());
    let bulk_dp = Mutex::new(vec![0u16; (reg.end - reg.start + 1) as usize]);
    let bi: Vec<usize> = (0..samples.len()).filter(|&i| samples[i].role == "bulk").collect();
    let ci: Vec<usize> = (0..samples.len()).filter(|&i| samples[i].role != "bulk").collect();
    let pb: Vec<_> = par_map(bi.len(), o.threads, |j| pass1(&samples[bi[j]], &reg, &q, &seq, models[bi[j]].as_ref(), &screen,
        DepthMode::Record(&bulk_dp), tracks)).into_iter().collect::<R<Vec<_>>>()?;
    let bulk_dp = bulk_dp.into_inner().unwrap();
    let has_bulk = !bi.is_empty();
    let pc: Vec<_> = par_map(ci.len(), o.threads, |j| pass1(&samples[ci[j]], &reg, &q, &seq, models[ci[j]].as_ref(), &screen,
        if has_bulk { DepthMode::Tally(&bulk_dp) } else { DepthMode::Off }, tracks)).into_iter().collect::<R<Vec<_>>>()?;
    let mut slots: Vec<Option<_>> = (0..samples.len()).map(|_| None).collect();
    for (j, x) in pb.into_iter().enumerate() { slots[bi[j]] = Some(x); }
    for (j, x) in pc.into_iter().enumerate() { slots[ci[j]] = Some(x); }
    let mut p1 = Vec::with_capacity(samples.len());
    let mut depth: Vec<Option<DepthHist>> = Vec::with_capacity(samples.len());
    for x in slots { let (a, b, c, d) = x.unwrap(); p1.push((a, b, c)); depth.push(d); }
    let screen = screen.into_inner().unwrap();

    let mut catalog: BTreeMap<Key, [bool; 4]> = BTreeMap::new();   // source: cell GVCF, bulk GVCF, shared, reassembly
    for (s, (named, _, _)) in samples.iter().zip(&p1) {
        if s.role == "panel" { continue; }
        for k in named.keys() { catalog.entry(k.clone()).or_insert([false; 4])[if s.role == "cell" { 0 } else { 1 }] = true; }
    }
    // the bulks' variant sites, +-10 bp: left out of the calibration sample (as of the noise table)
    let mut near_bulk: HashSet<u32> = HashSet::new();
    for (s, (named, _, _)) in samples.iter().zip(&p1) {
        if s.role != "bulk" { continue; }
        for k in named.keys() { for p in k.pos.saturating_sub(10)..=k.pos + k.refa.len() as u32 + 10 { near_bulk.insert(p); } }
    }
    // the screen
    let mut screened: Vec<u32> = Vec::new();
    for i in 0..rlen {
        let k = screen.k[i] as u32;
        if k >= 2 && noise::poisson_upper(k, screen.mu[i]) <= o.alpha_screen { screened.push(screen.start + i as u32); }
    }
    let calib: Vec<u32> = match &o.calibrate {
        Some((stride, _)) => (reg.start..=reg.end).filter(|p| p % stride == 0 && !near_bulk.contains(p) && seq.ctx(*p).is_some()).collect(),
        None => vec![],
    };
    let mut tested: HashSet<u32> = HashSet::new();
    for k in catalog.keys() { tested.insert(k.pos); if gvcf::muttype(k) == "indel" { tested.insert(k.pos + 1); } }
    tested.extend(screened.iter().copied());
    tested.extend(calib.iter().copied());
    let mut positions = tested.clone();
    for &p in &screened { if p > 1 { positions.insert(p - 1); } }

    // Pass 2: each sample at those positions.
    let (p2, pls): (Vec<HashMap<u32, PosInfo>>, Vec<HashMap<u32, PlRec>>) =
        par_map(samples.len(), o.threads, |i| pass2(&samples[i], &q, &positions, &seq, models[i].as_ref()))
        .into_iter().collect::<R<Vec<_>>>()?.into_iter().unzip();
    let mut tests: HashMap<u32, Test> = HashMap::new();
    for &pos in &tested {
        let mut ps = Vec::with_capacity(ncells);
        let (mut k, mut reads) = (0u32, 0u64);
        for (s, info) in samples.iter().zip(&p2) {
            if s.role != "cell" { continue; }
            if let Some(pi) = info.get(&pos) {
                if pi.rate.is_nan() { continue; }
                ps.push(pi.rate);
                if pi.anyalt > 0 { k += 1; reads += pi.anyalt as u64; }
            }
        }
        let p = if ps.is_empty() { f64::NAN } else { noise::pb_upper(&ps, k as usize) };
        tests.insert(pos, Test { n: ps.len() as u32, k, reads, p });
    }
    let bulk_alt = |pos: u32| -> String {
        let v: Vec<u32> = samples.iter().zip(&p2).filter(|(s, _)| s.role == "bulk").filter_map(|(_, i)| i.get(&pos).map(|x| x.anyalt)).collect();
        if v.is_empty() { "NA".into() } else { v.iter().sum::<u32>().to_string() }
    };

    // Gains and near misses, at screened positions the GVCF calls do not already explain: a
    // called site's position and reference span (an indel's anchor and its deleted bases), +1.
    let mut covered: HashSet<u32> = HashSet::new();
    for (s, (_, _, spans)) in samples.iter().zip(&p1) {
        if s.role == "panel" { continue; }
        for &(a, b) in spans { for p in a..=b { covered.insert(p); } }
    }
    let mut nearmiss: Vec<String> = Vec::new();
    let (mut n_gain_pos, mut n_gain_sites, mut n_noallele) = (0usize, 0usize, 0usize);
    for &pos in &screened {
        let t = &tests[&pos];
        if t.p.is_nan() || covered.contains(&pos) { continue; }
        let mine = reg.has(pos);   // pos may be the position after the region: only its indels count here
        if t.p <= o.alpha_gain {
            if mine { n_gain_pos += 1; }
            let mut found = false;
            for (s, (_, evid, _)) in samples.iter().zip(&p1) {
                if s.role != "cell" { continue; }
                for k in evid.keys().filter(|k| k.pos == pos || (k.pos + 1 == pos && gvcf::muttype(k) == "indel")) {
                    found = true;
                    if !reg.has(k.pos) { continue; }
                    let e = catalog.entry(k.clone()).or_insert([false; 4]);
                    if !e[0] && !e[1] && !e[2] { n_gain_sites += 1; }
                    e[2] = true;
                }
            }
            if !found && mine {
                n_noallele += 1;
                nearmiss.push(format!("{}\t{}\t{}\t.\tallele\tno_evidence_allele\t{}\t{}\t{}\t{}\t{}\n", reg.chrom, pos,
                    seq.at(pos) as char, fmt_p(t.p), fmt_p(o.alpha_gain), t.k, t.reads, bulk_alt(pos)));
            }
        } else if t.p <= o.alpha_near && mine {
            nearmiss.push(format!("{}\t{}\t{}\t.\tshare\tshare_p\t{}\t{}\t{}\t{}\t{}\n", reg.chrom, pos,
                seq.at(pos) as char, fmt_p(t.p), fmt_p(o.alpha_gain), t.k, t.reads, bulk_alt(pos)));
        }
    }
    // C4: joint reassembly with every sample (scantk combine); alleles only it finds join the catalog
    let rdir = format!("{}.reassembly.d", o.out);
    let mut superseded = 0usize;
    let rea = if o.reassembly != "none" {
        let _ = std::fs::remove_dir_all(&rdir);
        std::fs::create_dir_all(&rdir).map_err(|e| format!("{}: {}", rdir, e))?;
        let rurls: Vec<String> = samples.iter().map(|s| s.reads_for(&reg.chrom).1).collect();
        let inputs: Vec<reassembly::Input> = samples.iter().zip(&rurls).map(|(s, r)| reassembly::Input { name: &s.name, crev: &s.path, reads: r, gvcfs: &s.gvcfs }).collect();
        let always: Vec<String> = samples.iter().filter(|s| s.role == "bulk").map(|s| s.name.clone()).collect();
        // the sharing test's indel gains (no GVCF names them): scored by combine like GVCF alleles, so the
        // bulk and the cells are counted against the same haplotypes (a pileup allele can be HaplotypeCaller's
        // allele placed elsewhere in a repeat; ireads-experiments.md section 33)
        let extra: Vec<(u32, String, String)> = catalog.iter()
            .filter(|(k, src)| src[2] && !src[0] && !src[1] && gvcf::muttype(k) == "indel")
            .map(|(k, _)| (k.pos, k.refa.clone(), k.alt.clone())).collect();
        let r = reassembly::run(&reassembly::Cfg { java_options: o.combine_java.clone(), pad: 1000,
            dbsnp: o.dbsnp.clone().ok_or("--reassembly needs --dbsnp (scantk combine's rescoring)")?,
            mode: o.reassembly.clone(), events_dir: o.events_dir.clone(), panel: panel.clone(), always, extra, min_alt: o.min_cell_alt_reads }, &o.reference, &reg.chrom,
                                reg.start, reg.end, clen, &inputs, &rdir, o.threads);
        if r.is_err() {
            // keep combine's logs (the exception is above the tail quoted in the error) before removing the work dir
            for (src, dst) in [("combine.log", "combine.log"), ("round1/combine.log", "round1.combine.log")] {
                let _ = std::fs::copy(format!("{}/{}", rdir, src), format!("{}.failed.{}", o.out, dst));
            }
            let _ = std::fs::remove_dir_all(&rdir);
        }
        let r = r?;
        // inside combine's indel intervals its calls supersede: alleles it does not emit there (GVCF or
        // sharing-test) leave the catalog, so no event is counted twice in two representations
        let before = catalog.len();
        catalog.retain(|k, _| !r.inside(k.pos) || r.counts.contains_key(k));
        superseded = before - catalog.len();
        for k in r.counts.keys() { if reg.has(k.pos) { catalog.entry(k.clone()).or_insert([false; 4])[3] = true; } }
        Some(r)
    } else { None };
    // C5: the joint SNV QUAL (qual.rs; ireads-experiments.md section 39). Outside combine's indel intervals,
    // an SNV allele stays only at QUAL >= 30 over the run samples (bulk and run cells, not panel samples),
    // as classic SCAN2's joint HaplotypeCaller (QUAL from the samples' GVCF genotype likelihoods, as
    // GenotypeGVCFs: no assembly). Inside the intervals combine's own QUAL >= 30 already applies.
    let mut quals: HashMap<Key, f64> = HashMap::new();
    let run_idx: Vec<usize> = (0..samples.len()).filter(|&i| samples[i].role != "panel").collect();
    let mut by_pos: BTreeMap<u32, Vec<Key>> = BTreeMap::new();
    for k in catalog.keys() {
        if gvcf::muttype(k) == "snv" && !rea.as_ref().map(|r| r.inside(k.pos)).unwrap_or(false) { by_pos.entry(k.pos).or_default().push(k.clone()); }
    }
    for (pos, ks) in &by_pos {
        let alts: Vec<u8> = ks.iter().map(|k| k.alt.as_bytes()[0]).collect();
        let gls: Vec<Vec<f64>> = run_idx.iter().filter_map(|&i| qual::sample_gl(pls[i].get(pos), &alts)).collect();
        let qv = if gls.is_empty() { vec![0.0; alts.len()] } else { qual::allele_quals(&gls, alts.len() + 1) };
        for (k, v) in ks.iter().zip(qv) { quals.insert(k.clone(), v); }
    }
    let snv_scored = quals.len();
    catalog.retain(|k, _| quals.get(k).map(|&v| v >= qual::MIN_QUAL).unwrap_or(true));
    let snv_dropped = snv_scored - quals.values().filter(|&&v| v >= qual::MIN_QUAL).count();
    let keys: Vec<Key> = catalog.keys().cloned().collect();
    let n0 = keys.len();
    let sha0 = keys_sha(keys.iter().map(|k| (reg.chrom.as_str(), k.pos, k.refa.as_str(), k.alt.as_str())));
    let share_p = |k: &Key| -> f64 {
        let a = tests.get(&k.pos).map(|t| t.p).unwrap_or(f64::NAN);
        if gvcf::muttype(k) != "indel" { return a; }
        let b = tests.get(&(k.pos + 1)).map(|t| t.p).unwrap_or(f64::NAN);
        if a.is_nan() { b } else if b.is_nan() { a } else { a.min(b) }
    };

    let tmp = format!("{}.tmp.d", o.out);
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).map_err(|e| format!("{}: {}", tmp, e))?;
    let (n, sha) = (n0, sha0.clone());
    let res = (|| -> R<(usize, String, usize)> {
        let agg = Mutex::new((vec![0u32; n], vec![0u32; n], vec![0u64; n], vec![0u32; n]));
        let all_targeted = std::env::var("SCANTK_COLLATE_ALL_TARGETED").map(|v| v == "1").unwrap_or(false);
        // Bulk SNV counts where the bulk's GVCF names no call (ireads-experiments.md section 28): default
        // rea = no <NON_REF> floor at SNVs + combine's rescored bulk counts; bq10 = the floor dropped only;
        // off = before 2026-12-27 (the floor at every allele).
        let bulk_snv = std::env::var("SCANTK_COLLATE_BULK_SNV").unwrap_or_else(|_| "rea".into());
        if !["off", "bq10", "rea"].contains(&bulk_snv.as_str()) { return Err(format!("SCANTK_COLLATE_BULK_SNV: off, bq10 or rea, not {}", bulk_snv)); }
        let bulk_snv = if bulk_snv == "off" { "" } else { bulk_snv.as_str() };
        // SCANTK_COLLATE_PAIR_ONCE=1 (off by default): one count per read pair in the targeted pass
        // (targeted.c, counts and CIGAR counts) and in combine (--count-pairs-once). The cells' and bulks'
        // GVCF and evidence counts are one per pair only if their scantk hc and pack ran with --count-pairs-once.
        par_map(samples.len(), o.threads, |i| -> R<()> {
            let s = &samples[i];
            let (named, evid, _) = &p1[i];
            let info = &p2[i];
            // C3: the targeted pass over the sample's reads at every catalog site
            let tsites: Vec<(u32, &str, &str)> = keys.iter().map(|k| (k.pos, k.refa.as_str(), k.alt.as_str())).collect();
            let tg = ffi::targeted(&s.reads_for(&reg.chrom).0, &o.reference, &reg.chrom, &tsites).map_err(|e| format!("{}: {}", s.name, e))?;
            let nt = TARGETED_COLS.len();
            let mut c: Vec<Vec<u32>> = vec![Vec::with_capacity(n); 15];
            for (j, k) in keys.iter().enumerate() {
                let t = &tg[j * nt..(j + 1) * nt];
                let mut v = if let Some(x) = named.get(k) {
                    [x.dp, x.dp1, x.refc, x.alt, x.ref1, x.alt1, SRC_GVCF]
                } else if let Some(pi) = info.get(&k.pos) {
                    if let Some(&(r, a)) = evid.get(k) {
                        [pi.dp, pi.dp1, r, a, NA, NA, SRC_EVIDENCE]
                    } else if pi.nonref == 0 {
                        [pi.dp, pi.dp1, pi.refc, 0, pi.ref1, if pi.nonref1 == 0 { 0 } else { NA }, SRC_GVCF]
                    } else {
                        [pi.dp, pi.dp1, pi.refc, NA, pi.ref1, NA, SRC_NONE]
                    }
                } else { [NA, NA, NA, NA, NA, NA, SRC_NONE] };
                if all_targeted && t[3] != NA {
                    // tests only (SCANTK_COLLATE_ALL_TARGETED=1): every count from the targeted pass
                    v = [t[0], t[1], t[2], t[3], t[4], t[5], SRC_TARGETED];
                } else if v[6] == SRC_NONE && t[3] != NA {
                    v = [t[0], t[1], t[2], t[3], t[4], t[5], SRC_TARGETED];
                } else if v[6] == SRC_EVIDENCE {
                    // the evidence table has MAPQ 60 counts only; MAPQ >= 1 from the same pileup rules
                    v[4] = t[4]; v[5] = t[5];
                } else if v[6] == SRC_GVCF && v[5] == NA && t[5] != NA {
                    // a reference block with <NON_REF> reads at MAPQ >= 1 only: those from the pileup
                    v[5] = t[5];
                }
                // EXPERIMENT (ireads-experiments.md section 28): SCANTK_COLLATE_BULK_SNV=bq10 drops the
                // <NON_REF> floor below at the bulk's SNV alleles (the targeted pass's base quality >= 10
                // counts stand); =rea also takes combine's rescored bulk counts where it emitted no record.
                let is_snv = gvcf::muttype(k) == "snv";
                if s.role == "bulk" && !all_targeted && !named.contains_key(k) && !(bulk_snv != "" && is_snv) {
                    // The bulk's alt counts at an allele its GVCF does not name are at least its
                    // <NON_REF> reads there: the pileup misses reads that HaplotypeCaller would realign
                    // to the allele (an insertion shown as mismatches at read starts). Conservative:
                    // with max bulk alt 0 this only removes candidates.
                    if let Some(pi) = info.get(&k.pos) {
                        let up = |x: u32, nr: u32| if nr == NA || nr == 0 { x } else if x == NA { nr } else { x.max(nr) };
                        v[3] = up(v[3], pi.nonref);
                        v[5] = up(v[5], pi.nonref1);
                    }
                }
                let mut gt = NA;
                // gtx: every sample's genotype for the allele. Where the joint reassembly scored the
                // sample, its call (gtx_src 4); else (or where it no-calls: gtx_src 3) what GenotypeGVCFs
                // would pass through from the sample's own GVCF: the call record naming the allele
                // (gtx_src 1) or the record at the position (gtx_src 2; see PosInfo.gt).
                let own = if let Some(x) = named.get(k) { (x.gt, 1) } else if let Some(pi) = info.get(&k.pos) { (pi.gt, 2) } else { (NA, NA) };
                let (mut gtx, mut gtx_src) = own;
                if let Some(x) = rea.as_ref().and_then(|r| r.counts.get(k)).and_then(|v| v[i]) {
                    // C4: the joint reassembly's counts (MAPQ >= 1 ones kept from above if it has none)
                    v = [x[0], x[1], x[2], x[3], if x[4] == NA { v[4] } else { x[4] }, if x[5] == NA { v[5] } else { x[5] }, SRC_REASSEMBLY];
                    gt = x[6];
                    if x[7] != NA { gtx = x[7]; gtx_src = 4; } else { gtx_src = 3; }
                }
                if bulk_snv == "rea" && s.role == "bulk" && is_snv && v[6] != SRC_REASSEMBLY {
                    if let Some(b) = rea.as_ref().and_then(|r| r.bulk_after.get(&(s.name.clone(), k.clone()))) {
                        v[0] = b[2]; v[2] = b[0]; v[3] = b[1]; v[6] = SRC_REASSEMBLY_METRICS;
                    }
                }
                c[12].push(gt);
                c[13].push(gtx);
                c[14].push(gtx_src);
                for (col, x) in c.iter_mut().zip(v) { col.push(x); }
                for (q, x) in t[6..].iter().enumerate() { c[7 + q].push(*x); }
            }
            if s.role == "cell" {
                let mut g = agg.lock().unwrap();
                for j in 0..n {
                    if c[0][j] != NA && c[0][j] > 0 { g.0[j] += 1; }
                    if c[3][j] != NA && c[3][j] > 0 { g.1[j] += 1; g.2[j] += c[3][j] as u64; g.3[j] = g.3[j].max(c[3][j]); }
                }
            }
            let names = ["dp", "dp1", "ref", "alt", "ref1", "alt1", "src", "cig_m", "cig_id", "cig_hs", "cig_other", "cig_dp", "gt", "gtx", "gtx_src"];
            let b = Block { sample: s.name.clone(), role: s.role.into(), n_sites: n as u64, sites_sha256: sha.clone(),
                            columns: names.iter().map(|x| x.to_string()).zip(c).collect() };
            b.write(&format!("{}/{}.bin", tmp, s.name))
        }).into_iter().collect::<R<Vec<()>>>()?;
        let (cov, calt, atot, maxalt) = agg.into_inner().unwrap();
        // The 1-read locus filter: drop sites with at most min-1 alt reads in every cell, unless the
        // bulk's GVCF names the allele. Blocks are rewritten with the kept rows only.
        let keep: Vec<bool> = catalog.values().zip(&maxalt).map(|(src, &m)| o.min_cell_alt_reads == 0 || m >= o.min_cell_alt_reads || src[1]).collect();
        let dropped = keep.iter().filter(|&&k| !k).count();
        let n = n - dropped;
        let sha = if dropped == 0 { sha } else {
            keys_sha(keys.iter().zip(&keep).filter(|(_, &k)| k).map(|(k, _)| (reg.chrom.as_str(), k.pos, k.refa.as_str(), k.alt.as_str())))
        };
        if dropped > 0 {
            par_map(samples.len(), o.threads, |i| -> R<()> {
                let p = format!("{}/{}.bin", tmp, samples[i].name);
                let mut b = Block::read(&p, None)?;
                for (_, col) in b.columns.iter_mut() {
                    let mut it = keep.iter();
                    col.retain(|_| *it.next().unwrap());
                }
                b.n_sites = n as u64;
                b.sites_sha256 = sha.clone();
                b.write(&p)
            }).into_iter().collect::<R<Vec<()>>>()?;
        }

        let mut sites = BgzfWriter::create(&format!("{}/sites.tsv.gz", tmp))?;
        sites.write(SITES_HEADER.as_bytes())?;
        for (j, (k, src)) in catalog.iter().enumerate() {
            if !keep[j] { continue; }
            let s: Vec<&str> = ["gvcf", "bulk", "shared", "reassembly"].iter().zip(src).filter(|(_, &b)| b).map(|(x, _)| *x).collect();
            let sq = quals.get(k).map(|v| format!("{:.2}", v)).unwrap_or_else(|| ".".into());
            sites.write(format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t.\t{}\n", reg.chrom, k.pos, k.refa, k.alt, gvcf::muttype(k),
                                s.join(","), cov[j], calt[j], atot[j], fmt_p(share_p(k)), sq).as_bytes())?;
        }
        sites.finish()?;
        for (smp, h) in samples.iter().zip(&depth) {
            let Some(h) = h else { continue };
            let mut w = BgzfWriter::create(&format!("{}/{}.depth.tsv.gz", tmp, smp.name))?;
            w.write(format!("##clamp={}\n##bulk={}\n#cell_dp\tbulk_dp\tpositions\n", DP_CLAMP,
                samples.iter().filter(|x| x.role == "bulk").map(|x| x.name.as_str()).collect::<Vec<_>>().join(",")).as_bytes())?;
            let mut v: Vec<_> = h.iter().collect();
            v.sort();
            for ((c, b), n) in v { w.write(format!("{}\t{}\t{}\n", c, b, n).as_bytes())?; }
            w.finish()?;
        }
        let mut nm = BgzfWriter::create(&format!("{}/nearmiss.tsv.gz", tmp))?;
        nm.write(NEARMISS_HEADER.as_bytes())?;
        for l in &nearmiss { nm.write(l.as_bytes())?; }
        nm.finish()?;

        let manifest = J::obj(vec![
            ("format", J::s("scantk-collate-region")), ("format_version", J::n(1)),
            ("made_by", J::s(&format!("scantk collate {}", env!("CARGO_PKG_VERSION")))),
            ("command", J::s(&o.command)),
            ("region", J::obj(vec![("chrom", J::s(&reg.chrom)), ("start", J::n(reg.start as u64)), ("end", J::n(reg.end as u64))])),
            ("n_sites", J::n(n as u64)), ("site_keys_sha256", J::s(&sha)),
            ("samples", J::Arr(samples.iter().map(|s| J::obj(vec![
                ("name", J::s(&s.name)), ("role", J::s(s.role)), ("donor", J::s(&s.donor)), ("kind", J::s(s.kind)), ("member", J::s(&format!("samples/{}.bin", s.name))),
                ("crev", J::s(&s.path)), ("crev_size", J::n(s.size)), ("crev_manifest_sha256", J::s(&s.manifest_sha)),
                ("reads", J::s(s.reads_override.as_deref().unwrap_or(if s.reads_pc { "crev reads/CONTIG.cram" } else { "crev reads.cram" }))),
                ("gvcfs", J::Arr(s.gvcfs.iter().map(|g| J::s(g)).collect())),
            ])).collect())),
            ("stages", J::obj(vec![
                ("catalog", J::s("gvcf union + sharing test")),
                ("snv_qual", J::obj(vec![
                    ("rule", J::s("outside combine's indel intervals an SNV allele stays only at joint QUAL >= 30 over the run samples (bulk, run cells; not panel samples), from their GVCF genotype likelihoods as GenotypeGVCFs (a sample without the allele: its <NON_REF> likelihoods), GATK 4.7.0.0's AlleleFrequencyCalculator (heterozygosity 0.001, sd 0.01); column snv_qual")),
                    ("scored", J::n(snv_scored as u64)), ("dropped", J::n(snv_dropped as u64))])),
                ("min_cell_alt_reads", J::obj(vec![("min", J::n(o.min_cell_alt_reads as u64)),
                    ("rule", J::s("sites where no cell has this many alt reads (MAPQ 60, final counts) are dropped unless the bulk's GVCF names the allele")),
                    ("catalog_sites", J::n(n0 as u64)), ("dropped", J::n(dropped as u64))])),
                ("sharing_test", J::obj(vec![
                    ("statistic", J::s("cells with >= 1 non-reference read (MAPQ 60, any allele); null: each cell's noise table, by context and depth")),
                    ("p_value", J::s("exact Poisson-binomial upper tail")),
                    ("alpha_screen", J::Num(o.alpha_screen)), ("alpha_gain", J::Num(o.alpha_gain)), ("alpha_near", J::Num(o.alpha_near)),
                    ("shrink_positions", J::Num(noise::SHRINK)), ("min_pool_positions", J::Num(noise::MIN_POOL)),
                    ("screened_positions", J::n(screened.len() as u64)), ("gained_positions", J::n(n_gain_pos as u64)),
                    ("gained_sites", J::n(n_gain_sites as u64)), ("positions_without_allele", J::n(n_noallele as u64)),
                ])),
                ("targeted_counts", J::s("src 3: the sample's reads where its GVCF and evidence leave the allele's count NA (scantk pack's pileup rules); evidence rows get MAPQ >= 1 counts from it")),
                ("cigars", J::s("cig_*: scantk count-cigars' rules at every catalog site, every sample")), ("reassembly", match &rea {
                    Some(r) => J::obj(vec![
                        ("what", J::s("src 4, gt: scantk combine (GATK HaplotypeCaller engine) over the region; AD at MAPQ 60, AD_MMQ1 at MAPQ >= 1; gt 1 0/0, 2 het, 3 hom alt")), ("mode", J::s(&o.reassembly)),
                        ("command", J::s(&r.command)), ("records", J::n(r.records as u64)), ("seconds", J::Num(r.seconds)),
                        ("log", J::s("reassembly/combine.log")),
                        ("indel_intervals", J::n(r.intervals.len() as u64)),
                        ("superseded", J::s(&format!("{} catalog alleles inside the indel intervals that combine did not emit, removed", superseded))),
                        ("forced", match &r.round1 {
                            Some((n, k, c, t)) => J::obj(vec![("what", J::s("the sharing test's indel gains, forced; round 1 (around them only) keeps those with >= min_cell_alt_reads MAPQ 60 alt reads in some cell, round 2 (the output) forces the survivors")),
                                ("alleles", J::n(*n as u64)), ("survivors", J::n(*k as u64)), ("round1_command", J::s(c)), ("round1_seconds", J::Num(*t))]),
                            None => J::Null }),
                        ("locus_metrics", J::s("reassembly/locus_metrics.tsv: one row per union allele, what activity, assembly and PairHMM scoring used and got"))]),
                    None => J::Null }), ("panel", J::Null),
                ("nearmiss", J::obj(vec![("rows", J::n(nearmiss.len() as u64))])),
                ("bulk_nonref", J::s("bulk alt and alt1 at indel alleles the bulk's GVCF does not name (every allele with SCANTK_COLLATE_BULK_SNV=off): at least its <NON_REF> reads there; SNVs: the targeted counts, or combine's rescored bulk counts (src 5) where it scored the bulk and emitted no record")),
                ("genotypes", J::s("gtx (every sample, every allele; PROTOTYPE 2026-12-26): 1 0/0, 2 0/1, 3 1/1, 4 another alt allele only, 5 this and another alt, NA no call. gtx_src: 4 the joint reassembly's call; else what GenotypeGVCFs would pass through from the sample's own GVCF: 1 its call record naming the allele, 2 the record at the position (a reference block counts only with GQ > 0), 3 = reassembly scored the sample but no-called, then as 1/2")),
                ("depth_profile", J::s(if tracks { "depth/CELL.tsv.gz: positions by (cell depth, bulk depth), from the CREVs' depth tracks (samtools depth -a --min-MQ 60 --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY), clamped at 500; bulks summed" }
                    else { "depth/CELL.tsv.gz: positions by (cell DP, bulk DP), GVCF DP (a CREV has no depth tracks), clamped at 500; bulks summed" })),
            ])),
        ]).write();

        let part = format!("{}.part", o.out);
        let mut z = ZipWriter::create(&part)?;
        z.add_bytes("manifest.json", manifest.as_bytes())?;
        z.add_file("sites.tsv.gz", &format!("{}/sites.tsv.gz", tmp))?;
        for s in &samples { z.add_file(&format!("samples/{}.bin", s.name), &format!("{}/{}.bin", tmp, s.name))?; }
        z.add_file("nearmiss.tsv.gz", &format!("{}/nearmiss.tsv.gz", tmp))?;
        if let Some(r) = &rea {
            z.add_file("reassembly/combine.log", &r.log)?;
            if std::path::Path::new(&r.metrics).exists() { z.add_file("reassembly/locus_metrics.tsv", &r.metrics)?; }
        }
        for (smp, h) in samples.iter().zip(&depth) {
            if h.is_some() { z.add_file(&format!("depth/{}.tsv.gz", smp.name), &format!("{}/{}.depth.tsv.gz", tmp, smp.name))?; }
        }
        z.finish()?;
        std::fs::rename(&part, &o.out).map_err(|e| format!("{}: {}", o.out, e))?;
        Ok((n, sha, dropped))
    })();
    let _ = std::fs::remove_dir_all(&tmp);
    // experiments: SCANTK_COLLATE_KEEP_METRICS=1 keeps only combine's locus metrics, as OUT.locus_metrics.tsv
    if std::env::var_os("SCANTK_COLLATE_KEEP_METRICS").is_some() {
        let _ = std::fs::copy(format!("{}/locus_metrics.tsv", rdir), format!("{}.locus_metrics.tsv", o.out));
    }
    if std::env::var_os("SCANTK_COLLATE_KEEP").is_none() { let _ = std::fs::remove_dir_all(&rdir); }   // debugging: keep combine's files
    if res.is_err() { let _ = std::fs::remove_file(format!("{}.part", o.out)); }
    let (n, _, dropped) = res?;
    if let Some((_, path)) = &o.calibrate {
        let mut w = std::fs::File::create(path).map_err(|e| format!("{}: {}", path, e))?;
        use std::io::Write;
        let mut s = String::from("#pos\tcells_tested\tcells_alt\talt_reads\tshare_p\n");
        for p in &calib { let t = &tests[p]; s.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", p, t.n, t.k, t.reads, fmt_p(t.p))); }
        w.write_all(s.as_bytes()).map_err(|e| format!("{}: {}", path, e))?;
    }
    eprintln!("scantk collate region {}: {} samples, {} sites ({} dropped by --min-cell-alt-reads; {} gained by sharing at {} positions; {} screened), {} near-miss rows, {}{:.1} s",
              reg.query(), samples.len(), n, dropped, n_gain_sites, n_gain_pos, screened.len(), nearmiss.len(),
              rea.as_ref().map(|r| format!("reassembly {} records in {:.1} s, ", r.records, r.seconds)).unwrap_or_default(), t0.elapsed().as_secs_f64());
    Ok(())
}
