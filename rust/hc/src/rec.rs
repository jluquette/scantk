//! 4g (iii): the settings and tables the JVM hands to Rust (rs_configure, rs_set_consts, rs_set_rc_consts,
//! rs_set_region_args, rs_set_flow, rs_set_samples, rs_lik_init, rs_asm_init), recorded once each when
//! SCANTK_CONSTS_DUMP=FILE is set, so that the Rust-only hc can replay them and each table can be checked
//! against Rust's own computation. Format per entry: name length (u32 LE), name, part count (u32 LE), per
//! part its length (u64 LE) and bytes.
use std::collections::HashMap;
use std::io::Write;
use std::sync::Mutex;

static SEEN: Mutex<Vec<String>> = Mutex::new(Vec::new());

pub fn i32s(v: &[i32]) -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() }
pub fn f64s(v: &[f64]) -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() }

/// Appends one entry (the first call per name only).
pub fn record(name: &str, parts: &[&[u8]]) {
    let Some(p) = std::env::var_os("SCANTK_CONSTS_DUMP") else { return };
    let mut seen = SEEN.lock().unwrap();
    if seen.iter().any(|x| x == name) { return; }
    seen.push(name.to_string());
    let mut b = Vec::new();
    b.extend_from_slice(&(name.len() as u32).to_le_bytes());
    b.extend_from_slice(name.as_bytes());
    b.extend_from_slice(&(parts.len() as u32).to_le_bytes());
    for x in parts {
        b.extend_from_slice(&(x.len() as u64).to_le_bytes());
        b.extend_from_slice(x);
    }
    match std::fs::OpenOptions::new().create(true).append(true).open(&p) {
        Ok(mut f) => { let _ = f.write_all(&b); }
        Err(e) => eprintln!("SCANTK_CONSTS_DUMP: {}", e),
    }
}

/// A recorded file: name -> parts.
pub struct Recorded(pub HashMap<String, Vec<Vec<u8>>>);

impl Recorded {
    pub fn load(path: &str) -> Result<Recorded, String> {
        let b = std::fs::read(path).map_err(|e| format!("{}: {}", path, e))?;
        let mut m = HashMap::new();
        let mut o = 0usize;
        let take = |n: usize, o: &mut usize| -> Result<&[u8], String> {
            let x = b.get(*o..*o + n).ok_or_else(|| format!("{}: truncated", path))?;
            *o += n;
            Ok(x)
        };
        while o < b.len() {
            let nl = u32::from_le_bytes(take(4, &mut o)?.try_into().unwrap()) as usize;
            let name = String::from_utf8_lossy(take(nl, &mut o)?).into_owned();
            let np = u32::from_le_bytes(take(4, &mut o)?.try_into().unwrap()) as usize;
            let mut parts = Vec::with_capacity(np);
            for _ in 0..np {
                let l = u64::from_le_bytes(take(8, &mut o)?.try_into().unwrap()) as usize;
                parts.push(take(l, &mut o)?.to_vec());
            }
            m.insert(name, parts);
        }
        Ok(Recorded(m))
    }
    pub fn part(&self, name: &str, i: usize) -> Result<&[u8], String> {
        self.0.get(name).and_then(|p| p.get(i)).map(|v| v.as_slice()).ok_or_else(|| format!("recorded settings: no {}[{}]", name, i))
    }
    pub fn ints(&self, name: &str, i: usize) -> Result<Vec<i32>, String> {
        Ok(self.part(name, i)?.chunks(4).map(|c| i32::from_le_bytes(c.try_into().unwrap())).collect())
    }
    pub fn doubles(&self, name: &str, i: usize) -> Result<Vec<f64>, String> {
        Ok(self.part(name, i)?.chunks(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
    }
}
