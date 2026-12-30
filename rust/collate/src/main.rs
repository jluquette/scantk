//! scantk collate: the region jobs of the three-step model, and the viewer of their output.

mod block;
mod ffi;
mod gather;
mod gvcf;
mod json;
mod noise;
mod qual;
mod refine;
mod reassembly;
mod region;
mod sha256;
mod view;

const USAGE: &str = "Usage: scantk collate region -T REF.fa -r REGION -o OUT.collate [-b BULK.crev ...] [options] CELL.crev ...\n\
       scantk collate gather -o CHROM.json [--eagle-ref PANEL --genetic-map MAP] [--dbsnp DB] REGION.collate ...\n\
       scantk collate view [--manifest | --sites | --check | --sample NAME ...] REGION.collate\n\
\n\
region: one region job of collate. Reads REGION (CHROM or CHROM:START-END; sites are assigned by\n\
their position, so disjoint regions never share a site) from each sample's CREV and writes the\n\
region file OUT.collate: the site catalog, one row-aligned count block per sample, the near-miss\n\
record. The catalog holds the alleles any GVCF calls and the sites the sharing test gains: where\n\
more cells show non-reference reads than their noise tables (scantk pack) allow.\n\
  -T, --reference FILE   reference FASTA (with .fai)\n\
  -b, --bulk FILE        a bulk's CREV (scantk pack --is-bulk); repeatable\n\
  --cells-file FILE      cell CREVs, one per line (with or instead of CELL.crev arguments); a line may\n\
                         be CREV<TAB>READS: the cell's reads come from READS instead of the CREV's\n\
                         reads.cram (a .cram or .bam path with its index next to it, or a crev: URL\n\
                         crev:FILE.crev!/MEMBER.cram with MEMBER.cram.crai in that CREV); GVCFs,\n\
                         evidence, noise table and depth tracks still come from the CREV. The run's\n\
                         bulks and cells must be read losslessly (their CRAM/BAM, or a K CREV): a W or\n\
                         W0 CREV's reads (scantk pack's default) are refused unless --panel-sample\n\
  --bulks-file FILE      bulk CREVs, the same way (with or instead of -b)\n\
  -@, --threads N        samples read in parallel (default 1)\n\
  --alpha-gain P         sharing p-value at or below which a position's alleles join the catalog [1e-6]\n\
  --alpha-near P         ... at or below which a position not gained is kept as a near miss [1e-4]\n\
  --alpha-screen P       the conservative Poisson screen before the exact test [1e-3]\n\
  --calibrate N:FILE     also test every Nth position (away from bulk sites) and write the p-values\n\
  --reassembly MODE      joint reassembly (scantk combine) over the region; its counts replace the\n\
                         others: all = every sample in reassembly and PairHMM everywhere (no pruning);\n\
                         maxc, default = combine's presets with --max-haplotypes 32 and skip-identical;\n\
                         h2 = default, bulks never screened, confidently reference cells not scored;\n\
                         e1, e2, e3 = default, bulks never screened, rescoring assembles the rescored\n\
                         samples' reads plus 0, 1 or 2 top finders per lacking allele;\n\
                         s0, s1, s2 = default, bulks never screened, one shared assembly per\n\
                         rescoring region from the bulks plus 0, 1 or 2 top finders per lacking\n\
                         allele, every lacking sample scored against it; alleles with no cell\n\
                         at 2+ alt reads dropped unless a bulk's GVCF holds them; assembly-graph\n\
                         branch pruning, bulks exempt (SCANTK_PRUNE=0 turns it off);\n\
                         none = no reassembly [s1]\n\
  --min-cell-alt-reads N  drop sites where no cell has N alt reads (MAPQ 60, final counts) unless the\n\
                         bulk's GVCF names the allele; 0 keeps every site [2]\n\
  --indel-events-dir D   D/NAME.events.tsv per sample: indel events for combine's assembly screen\n\
  --panel-sample NAME    a cross-sample panel cell (another donor's; repeatable): counted, never admitted to\n\
                         joint reassembly for carrying an allele there\n\
  --combine-java-options S  java options for scantk combine [-Xmx4g]\n\
  --dbsnp FILE           dbSNP VCF for scantk combine (needed with --reassembly all)\n\
view: prints a region file as text, or checks it (see scantk collate view --help).";

fn region_main(args: &[String]) -> ffi::R<()> {
    let mut o = region::Opts { region: String::new(), out: String::new(), reference: String::new(), bulks: vec![], cells: vec![], threads: 1,
                               alpha_screen: 1e-3, alpha_gain: 1e-6, alpha_near: 1e-4, calibrate: None, reassembly: "s1".into(), min_cell_alt_reads: 2, events_dir: None, panel: vec![], combine_java: "-Xmx4g".into(), dbsnp: None,
                               command: std::iter::once("scantk collate region".to_string()).chain(args.iter().cloned()).collect::<Vec<_>>().join(" ") };
    let mut i = 0;
    let val = |i: &mut usize| -> ffi::R<String> { *i += 1; args.get(*i).cloned().ok_or_else(|| format!("{} needs a value", args[*i - 1])) };
    while i < args.len() {
        match args[i].as_str() {
            "-r" | "--region" => o.region = val(&mut i)?,
            "-o" | "--output" => o.out = val(&mut i)?,
            "-b" | "--bulk" => o.bulks.push(region::Spec { crev: val(&mut i)?, reads: None }),
            "-T" | "--reference" => o.reference = val(&mut i)?,
            "--alpha-gain" => o.alpha_gain = val(&mut i)?.parse().map_err(|_| "--alpha-gain: not a number")?,
            "--alpha-near" => o.alpha_near = val(&mut i)?.parse().map_err(|_| "--alpha-near: not a number")?,
            "--alpha-screen" => o.alpha_screen = val(&mut i)?.parse().map_err(|_| "--alpha-screen: not a number")?,
            "--min-cell-alt-reads" => o.min_cell_alt_reads = val(&mut i)?.parse().map_err(|_| "--min-cell-alt-reads: not a number")?,
            "--calibrate" => {
                let v = val(&mut i)?;
                let (a, b) = v.split_once(':').ok_or("--calibrate: expected N:FILE")?;
                o.calibrate = Some((a.parse().map_err(|_| "--calibrate: N is not a number")?, b.to_string()));
            }
            "--reassembly" => {
                let m = val(&mut i)?;
                if m != "none" && !reassembly::MODES.contains(&m.as_str()) { return Err(format!("--reassembly: all, maxc, default, h2, e1, e2, e3, s0, s1, s2 or none, not {}", m)); }
                o.reassembly = m;
            }
            "--indel-events-dir" => o.events_dir = Some(val(&mut i)?),
            "--panel-sample" => o.panel.push(val(&mut i)?),
            "--combine-java-options" => o.combine_java = val(&mut i)?,
            "--dbsnp" => o.dbsnp = Some(val(&mut i)?),
            "-@" | "--threads" => o.threads = val(&mut i)?.parse().map_err(|_| "--threads: not a number")?,
            "--cells-file" | "--bulks-file" => {
                let f = val(&mut i)?;
                let t = std::fs::read_to_string(&f).map_err(|e| format!("{}: {}", f, e))?;
                let v = t.lines().filter(|l| !l.trim().is_empty() && !l.trim_start().starts_with('#'))
                    .map(|l| region::Spec::parse(l).map_err(|e| format!("{}: {}", f, e))).collect::<ffi::R<Vec<_>>>()?;
                if args[i - 1] == "--cells-file" { o.cells.extend(v) } else { o.bulks.extend(v) }
            }
            "-h" | "--help" => { println!("{}", USAGE); return Ok(()); }
            a if a.starts_with('-') => return Err(format!("unknown option {}\n{}", a, USAGE)),
            a => o.cells.push(region::Spec { crev: a.into(), reads: None }),
        }
        i += 1;
    }
    if o.region.is_empty() || o.out.is_empty() || o.reference.is_empty() { return Err(format!("-T, -r and -o are required\n{}", USAGE)); }
    if !(o.alpha_gain <= o.alpha_near && o.alpha_near <= o.alpha_screen) { return Err("need --alpha-gain <= --alpha-near <= --alpha-screen".into()); }
    region::run(&o)
}

extern "C" { fn signal(sig: i32, handler: usize) -> usize; }

fn main() {
    // Default SIGPIPE, as for C tools: `scantk collate view ... | head` ends quietly.
    unsafe { signal(13, 0) };
    let args: Vec<String> = std::env::args().skip(1).collect();
    ffi::init();
    let r = match args.first().map(String::as_str) {
        Some("region") => region_main(&args[1..]),
        Some("view") => view::run(&args[1..]),
        Some("refine") => refine::run(&args[1..]),
        Some("gather") => gather::run(&args[1..], std::iter::once("scantk collate gather".to_string()).chain(args[1..].iter().cloned()).collect::<Vec<_>>().join(" ")),
        Some("-h") | Some("--help") | None => { println!("{}", USAGE); Ok(()) }
        Some(c) => Err(format!("unknown command {}\n{}", c, USAGE)),
    };
    if let Err(e) = r { eprintln!("scantk collate: {}", e); std::process::exit(1); }
}
