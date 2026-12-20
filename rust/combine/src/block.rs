//! Sample blocks (samples/NAME.bin in a region file): one sample's counts, row-aligned with the
//! region's site block.
//!
//! Layout, all BGZF-compressed: the 8 bytes "SKCMXB1\n"; a little-endian u32 L; L bytes of JSON
//! header ({"sample", "role", "n_sites", "sites_sha256", "columns": [{"name", "type"}]}); then each
//! column in header order, n_sites little-endian integers of its type (u8, u16 or u32: the smallest
//! that holds the column). A type's largest value means NA (not measured); real values saturate one
//! below it. In memory, NA is u32::MAX.

use crate::ffi::{bgzf_read_all, BgzfWriter, R};
use crate::json::{parse, J};

pub const MAGIC: &[u8; 8] = b"SKCMXB1\n";
pub const NA: u32 = u32::MAX;

pub struct Block {
    pub sample: String,
    pub role: String,
    pub n_sites: u64,
    pub sites_sha256: String,
    pub columns: Vec<(String, Vec<u32>)>,
}

fn width(ty: &str) -> R<usize> {
    match ty { "u8" => Ok(1), "u16" => Ok(2), "u32" => Ok(4), _ => Err(format!("unknown column type {}", ty)) }
}

impl Block {
    pub fn write(&self, path: &str) -> R<()> {
        let mut cols = Vec::new();
        let mut types = Vec::new();
        for (name, v) in &self.columns {
            if v.len() as u64 != self.n_sites { return Err(format!("column {} has {} rows, not {}", name, v.len(), self.n_sites)); }
            let top = v.iter().filter(|&&x| x != NA).max().copied().unwrap_or(0);
            let ty = if top < 0xff { "u8" } else if top < 0xffff { "u16" } else { "u32" };
            types.push(ty);
            cols.push(J::obj(vec![("name", J::s(name)), ("type", J::s(ty))]));
        }
        let hdr = J::obj(vec![
            ("sample", J::s(&self.sample)), ("role", J::s(&self.role)), ("n_sites", J::n(self.n_sites)),
            ("sites_sha256", J::s(&self.sites_sha256)), ("columns", J::Arr(cols)),
        ]).write();
        let mut w = BgzfWriter::create(path)?;
        w.write(MAGIC)?;
        w.write(&(hdr.len() as u32).to_le_bytes())?;
        w.write(hdr.as_bytes())?;
        for ((_, v), ty) in self.columns.iter().zip(types) {
            let mut buf = Vec::with_capacity(v.len() * 4);
            for &x in v {
                match ty {
                    "u8" => buf.push(if x == NA { 0xff } else { x.min(0xfe) as u8 }),
                    "u16" => buf.extend_from_slice(&(if x == NA { 0xffff } else { x.min(0xfffe) as u16 }).to_le_bytes()),
                    _ => buf.extend_from_slice(&(if x == NA { u32::MAX } else { x.min(u32::MAX - 1) }).to_le_bytes()),
                }
            }
            w.write(&buf)?;
        }
        w.finish()
    }

    /// Reads a block (a path or crev: URL). Checks its row count and site-block checksum against
    /// `expect` (n_sites, sha256) when given: a block written for another site block is refused.
    pub fn read(path: &str, expect: Option<(u64, &str)>) -> R<Block> {
        let d = bgzf_read_all(path)?;
        if d.len() < 12 || &d[..8] != MAGIC { return Err(format!("{}: not a sample block", path)); }
        let l = u32::from_le_bytes([d[8], d[9], d[10], d[11]]) as usize;
        let h = std::str::from_utf8(d.get(12..12 + l).ok_or_else(|| format!("{}: truncated header", path))?)
            .map_err(|_| format!("{}: bad header", path))?;
        let h = parse(h).map_err(|e| format!("{}: {}", path, e))?;
        let gs = |k: &str| h.get(k).and_then(|x| x.str()).map(String::from).ok_or_else(|| format!("{}: header lacks {}", path, k));
        let n = h.get("n_sites").and_then(|x| x.u64()).ok_or_else(|| format!("{}: header lacks n_sites", path))?;
        let sha = gs("sites_sha256")?;
        if let Some((en, esha)) = expect {
            if n != en || sha != esha {
                return Err(format!("{}: written for another site block ({} rows, sha256 {}; this region file's site block has {} rows, sha256 {}); refusing to use it", path, n, &sha[..12.min(sha.len())], en, &esha[..12.min(esha.len())]));
            }
        }
        let mut off = 12 + l;
        let mut columns = Vec::new();
        for c in h.get("columns").and_then(|x| x.arr()).ok_or_else(|| format!("{}: header lacks columns", path))? {
            let name = c.get("name").and_then(|x| x.str()).ok_or_else(|| format!("{}: column without a name", path))?;
            let ty = c.get("type").and_then(|x| x.str()).ok_or_else(|| format!("{}: column without a type", path))?;
            let w = width(ty)?;
            let bytes = d.get(off..off + w * n as usize).ok_or_else(|| format!("{}: truncated in column {}", path, name))?;
            off += w * n as usize;
            let v = match w {
                1 => bytes.iter().map(|&x| if x == 0xff { NA } else { x as u32 }).collect(),
                2 => bytes.chunks(2).map(|c| { let x = u16::from_le_bytes([c[0], c[1]]); if x == 0xffff { NA } else { x as u32 } }).collect(),
                _ => bytes.chunks(4).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect(),
            };
            columns.push((name.to_string(), v));
        }
        if off != d.len() { return Err(format!("{}: {} bytes after the last column", path, d.len() - off)); }
        Ok(Block { sample: gs("sample")?, role: gs("role")?, n_sites: n, sites_sha256: sha, columns })
    }
}
