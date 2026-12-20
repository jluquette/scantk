//! scantk collate: the region jobs of the three-step model, and the viewer of their output.

mod block;
mod ffi;
mod gvcf;
mod json;
mod region;
mod sha256;
mod view;

const USAGE: &str = "Usage: scantk collate region -r REGION -o OUT.collate [-b BULK.crev ...] [-@ THREADS] [--cells-file LIST] CELL.crev ...\n\
       scantk collate view [--manifest | --sites | --check | --sample NAME ...] REGION.collate\n\
\n\
region: one region job of collate. Reads REGION (CHROM or CHROM:START-END; sites are assigned by\n\
their position, so disjoint regions never share a site) from each sample's CREV and writes the\n\
region file OUT.collate: the site catalog, one row-aligned count block per sample, the near-miss record.\n\
  -b, --bulk FILE      a bulk's CREV (from scantk bulk); repeatable\n\
  --cells-file FILE    cell CREVs, one path per line (with or instead of CELL.crev arguments)\n\
  -@, --threads N      samples read in parallel (default 1)\n\
view: prints a region file as text, or checks it (see scantk collate view --help).";

fn region_main(args: &[String]) -> ffi::R<()> {
    let mut o = region::Opts { region: String::new(), out: String::new(), bulks: vec![], cells: vec![], threads: 1,
                               command: std::iter::once("scantk collate region".to_string()).chain(args.iter().cloned()).collect::<Vec<_>>().join(" ") };
    let mut i = 0;
    let val = |i: &mut usize| -> ffi::R<String> { *i += 1; args.get(*i).cloned().ok_or_else(|| format!("{} needs a value", args[*i - 1])) };
    while i < args.len() {
        match args[i].as_str() {
            "-r" | "--region" => o.region = val(&mut i)?,
            "-o" | "--output" => o.out = val(&mut i)?,
            "-b" | "--bulk" => o.bulks.push(val(&mut i)?),
            "-@" | "--threads" => o.threads = val(&mut i)?.parse().map_err(|_| "--threads: not a number")?,
            "--cells-file" => {
                let f = val(&mut i)?;
                let t = std::fs::read_to_string(&f).map_err(|e| format!("{}: {}", f, e))?;
                o.cells.extend(t.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')).map(String::from));
            }
            "-h" | "--help" => { println!("{}", USAGE); return Ok(()); }
            a if a.starts_with('-') => return Err(format!("unknown option {}\n{}", a, USAGE)),
            a => o.cells.push(a.into()),
        }
        i += 1;
    }
    if o.region.is_empty() || o.out.is_empty() { return Err(format!("-r and -o are required\n{}", USAGE)); }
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
        Some("-h") | Some("--help") | None => { println!("{}", USAGE); Ok(()) }
        Some(c) => Err(format!("unknown command {}\n{}", c, USAGE)),
    };
    if let Err(e) = r { eprintln!("scantk collate: {}", e); std::process::exit(1); }
}
