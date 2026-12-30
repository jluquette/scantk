//! The C side (c/collate/shim.c): htslib and scantk's CREV code. Each wrapper owns its handle.

use std::ffi::{c_char, c_int, c_long, c_void, CStr, CString};

extern "C" {
    fn sk_init();
    fn sk_tbx_open(path: *const c_char) -> *mut c_void;
    fn sk_tbx_query(t: *mut c_void, region: *const c_char) -> c_int;
    fn sk_tbx_next(t: *mut c_void, line: *mut *const c_char, len: *mut usize) -> c_int;
    fn sk_tbx_header(t: *mut c_void) -> *mut c_char;
    fn sk_tbx_close(t: *mut c_void);
    fn sk_bgzf_open(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn sk_bgzf_write(fp: *mut c_void, data: *const c_void, n: usize) -> c_int;
    fn sk_bgzf_read(fp: *mut c_void, data: *mut c_void, n: usize) -> c_long;
    fn sk_bgzf_close(fp: *mut c_void) -> c_int;
    fn sk_depth_read(url: *const c_char, beg1: c_long, n: usize, out: *mut u16) -> c_int;
    fn sk_tbx_index_vcf(path: *const c_char) -> c_int;
    fn sk_zip_list(path: *const c_char) -> *mut c_char;
    fn sk_zip_read(path: *const c_char, member: *const c_char, len: *mut usize) -> *mut c_void;
    fn sk_zip_create(path: *const c_char) -> *mut c_void;
    fn sk_zip_add_file(z: *mut c_void, name: *const c_char, src: *const c_char) -> c_int;
    fn sk_zip_add_bytes(z: *mut c_void, name: *const c_char, data: *const c_void, len: usize) -> c_int;
    fn sk_zip_append(path: *const c_char) -> *mut c_void;
    fn sk_zip_remove_prefix(z: *mut c_void, prefix: *const c_char) -> usize;
    fn sk_zip_close(z: *mut c_void) -> c_int;
    fn sk_zip_abort(z: *mut c_void);
    fn sk_free(p: *mut c_void);
    fn sk_fai_load(path: *const c_char) -> *mut c_void;
    fn sk_fai_destroy(fai: *mut c_void);
    fn sk_fai_len(fai: *mut c_void, chrom: *const c_char) -> c_long;
    fn sk_fai_fetch(fai: *mut c_void, chrom: *const c_char, beg0: c_long, end0: c_long, len: *mut c_long) -> *mut c_char;
    fn sk_targeted(reads: *const c_char, refpath: *const c_char, chrom: *const c_char, n: usize, pos: *const u32,
                   refa: *const *const c_char, alta: *const *const c_char, out: *mut u32, err: *mut c_char, errlen: usize) -> c_int;
}

pub type R<T> = Result<T, String>;

fn cs(s: &str) -> R<CString> { CString::new(s).map_err(|_| format!("{}: contains a NUL byte", s)) }
fn os_err() -> String { std::io::Error::last_os_error().to_string() }

/// Registers the crev: URL scheme with htslib. Call once, before any other call.
pub fn init() { unsafe { sk_init() } }

/// The URL of a member of a CREV or region file, readable by htslib.
pub fn member_url(path: &str, member: &str) -> String { format!("crev:{}!/{}", path, member) }

/// The same, with its tabix index MEMBER.tbi named (htslib does not find it by itself).
pub fn indexed_url(path: &str, member: &str) -> String {
    format!("crev:{p}!/{m}##idx##crev:{p}!/{m}.tbi", p = path, m = member)
}

/// A tabix-indexed text file (a path, or a crev: URL whose index is MEMBER.tbi).
pub struct Tbx(*mut c_void);
unsafe impl Send for Tbx {}

impl Tbx {
    pub fn open(path: &str) -> R<Tbx> {
        let p = unsafe { sk_tbx_open(cs(path)?.as_ptr()) };
        if p.is_null() { Err(format!("{}: cannot open it with its tabix index", path)) } else { Ok(Tbx(p)) }
    }
    /// False if the index does not know the region's chromosome (no lines then).
    pub fn query(&mut self, region: &str) -> R<bool> { Ok(unsafe { sk_tbx_query(self.0, cs(region)?.as_ptr()) } == 0) }
    pub fn next(&mut self) -> R<Option<&[u8]>> {
        let mut line: *const c_char = std::ptr::null();
        let mut len = 0usize;
        match unsafe { sk_tbx_next(self.0, &mut line, &mut len) } {
            1 => Ok(Some(unsafe { std::slice::from_raw_parts(line as *const u8, len) })),
            0 => Ok(None),
            _ => Err("read error in a tabix query".into()),
        }
    }
    pub fn header(&mut self) -> R<String> {
        let p = unsafe { sk_tbx_header(self.0) };
        if p.is_null() { return Err("cannot read the header".into()); }
        let s = unsafe { CStr::from_ptr(p) }.to_string_lossy().into_owned();
        unsafe { sk_free(p as *mut c_void) };
        Ok(s)
    }
}
impl Drop for Tbx { fn drop(&mut self) { unsafe { sk_tbx_close(self.0) } } }

/// A BGZF file being written; writes are buffered.
pub struct BgzfWriter { fp: *mut c_void, buf: Vec<u8>, path: String }
unsafe impl Send for BgzfWriter {}

impl BgzfWriter {
    pub fn create(path: &str) -> R<BgzfWriter> {
        let fp = unsafe { sk_bgzf_open(cs(path)?.as_ptr(), c"w".as_ptr()) };
        if fp.is_null() { Err(format!("{}: {}", path, os_err())) } else { Ok(BgzfWriter { fp, buf: Vec::with_capacity(1 << 16), path: path.into() }) }
    }
    pub fn write(&mut self, data: &[u8]) -> R<()> {
        self.buf.extend_from_slice(data);
        if self.buf.len() >= 1 << 16 { self.flush()?; }
        Ok(())
    }
    fn flush(&mut self) -> R<()> {
        if !self.buf.is_empty() {
            if unsafe { sk_bgzf_write(self.fp, self.buf.as_ptr() as *const c_void, self.buf.len()) } != 0 {
                return Err(format!("{}: write failed", self.path));
            }
            self.buf.clear();
        }
        Ok(())
    }
    pub fn finish(mut self) -> R<()> {
        self.flush()?;
        let fp = std::mem::replace(&mut self.fp, std::ptr::null_mut());
        if unsafe { sk_bgzf_close(fp) } != 0 { Err(format!("{}: close failed", self.path)) } else { Ok(()) }
    }
}
impl Drop for BgzfWriter { fn drop(&mut self) { if !self.fp.is_null() { unsafe { sk_bgzf_close(self.fp) }; } } }

/// Writes PATH.tbi for a bgzipped VCF.
pub fn tbx_index_vcf(path: &str) -> R<()> {
    if unsafe { sk_tbx_index_vcf(cs(path)?.as_ptr()) } != 0 { Err(format!("{}: cannot build its tabix index", path)) } else { Ok(()) }
}

/// A depth track (scantk's depth/CHROM.u16.gz with its .gzi): positions start..=end (1-based).
pub fn depth_read(url: &str, start: u32, end: u32) -> R<Vec<u16>> {
    let n = (end - start + 1) as usize;
    let mut v = vec![0u16; n];
    if unsafe { sk_depth_read(cs(url)?.as_ptr(), start as c_long, n, v.as_mut_ptr()) } != 0 {
        return Err(format!("{}: cannot read positions {}-{} of the depth track", url, start, end));
    }
    Ok(v)
}

/// The whole decompressed contents of a BGZF file or crev: member.
pub fn bgzf_read_all(path: &str) -> R<Vec<u8>> {
    let fp = unsafe { sk_bgzf_open(cs(path)?.as_ptr(), c"r".as_ptr()) };
    if fp.is_null() { return Err(format!("{}: cannot open it", path)); }
    let mut out = Vec::new();
    let mut chunk = vec![0u8; 1 << 20];
    loop {
        let k = unsafe { sk_bgzf_read(fp, chunk.as_mut_ptr() as *mut c_void, chunk.len()) };
        if k < 0 { unsafe { sk_bgzf_close(fp) }; return Err(format!("{}: read error", path)); }
        if k == 0 { break; }
        out.extend_from_slice(&chunk[..k as usize]);
    }
    unsafe { sk_bgzf_close(fp) };
    Ok(out)
}

/// The member names of a zip (CREV or region file).
pub fn zip_list(path: &str) -> R<Vec<String>> {
    let p = unsafe { sk_zip_list(cs(path)?.as_ptr()) };
    if p.is_null() { return Err(format!("{}: not a readable CREV/zip file ({})", path, os_err())); }
    let s = unsafe { CStr::from_ptr(p) }.to_string_lossy().into_owned();
    unsafe { sk_free(p as *mut c_void) };
    Ok(s.lines().map(String::from).collect())
}

/// A member's stored bytes.
pub fn zip_read(path: &str, member: &str) -> R<Vec<u8>> {
    let mut len = 0usize;
    let p = unsafe { sk_zip_read(cs(path)?.as_ptr(), cs(member)?.as_ptr(), &mut len) };
    if p.is_null() { return Err(format!("{}: cannot read member {} ({})", path, member, os_err())); }
    let v = unsafe { std::slice::from_raw_parts(p as *const u8, len) }.to_vec();
    unsafe { sk_free(p) };
    Ok(v)
}

/// A new zip (members stored, as in a CREV); dropped without finish(), it is abandoned.
pub struct ZipWriter { z: *mut c_void, path: String }

impl ZipWriter {
    pub fn create(path: &str) -> R<ZipWriter> {
        let z = unsafe { sk_zip_create(cs(path)?.as_ptr()) };
        if z.is_null() { Err(format!("{}: {}", path, os_err())) } else { Ok(ZipWriter { z, path: path.into() }) }
    }
    /// Opens an existing CREV to add or replace members, taking its lock (PATH.lock) until finish()
    /// or drop; dropped without finish(), the file is cut back to its old end.
    pub fn append(path: &str) -> R<ZipWriter> {
        let z = unsafe { sk_zip_append(cs(path)?.as_ptr()) };
        if z.is_null() {
            let e = std::io::Error::last_os_error();
            return Err(if e.raw_os_error() == Some(16) {
                format!("{}: another process is writing it ({}.lock exists; if none is, see scantk crev recover)", path, path)
            } else { format!("{}: {}", path, e) });
        }
        Ok(ZipWriter { z, path: path.into() })
    }
    /// Drops the members whose names start with prefix; the number dropped.
    pub fn remove_prefix(&mut self, prefix: &str) -> R<usize> { Ok(unsafe { sk_zip_remove_prefix(self.z, cs(prefix)?.as_ptr()) }) }
    pub fn add_bytes(&mut self, name: &str, data: &[u8]) -> R<()> {
        if unsafe { sk_zip_add_bytes(self.z, cs(name)?.as_ptr(), data.as_ptr() as *const c_void, data.len()) } != 0 {
            return Err(format!("{}: cannot add {} ({})", self.path, name, os_err()));
        }
        Ok(())
    }
    pub fn add_file(&mut self, name: &str, src: &str) -> R<()> {
        if unsafe { sk_zip_add_file(self.z, cs(name)?.as_ptr(), cs(src)?.as_ptr()) } != 0 {
            return Err(format!("{}: cannot add {} ({})", self.path, name, os_err()));
        }
        Ok(())
    }
    pub fn finish(mut self) -> R<()> {
        let z = std::mem::replace(&mut self.z, std::ptr::null_mut());
        if unsafe { sk_zip_close(z) } != 0 { Err(format!("{}: cannot finish it ({})", self.path, os_err())) } else { Ok(()) }
    }
}
impl Drop for ZipWriter { fn drop(&mut self) { if !self.z.is_null() { unsafe { sk_zip_abort(self.z) } } } }

/// A reference FASTA with its .fai index.
pub struct Fasta(*mut c_void);

impl Fasta {
    pub fn open(path: &str) -> R<Fasta> {
        let p = unsafe { sk_fai_load(cs(path)?.as_ptr()) };
        if p.is_null() { Err(format!("{}: cannot load it with its .fai index", path)) } else { Ok(Fasta(p)) }
    }
    pub fn len(&self, chrom: &str) -> R<u64> {
        let l = unsafe { sk_fai_len(self.0, cs(chrom)?.as_ptr()) };
        if l < 0 { Err(format!("the reference has no sequence {}", chrom)) } else { Ok(l as u64) }
    }
    /// Bases [beg, end], 1-based inclusive, upper case.
    pub fn fetch(&self, chrom: &str, beg: u64, end: u64) -> R<Vec<u8>> {
        let mut len: c_long = 0;
        let p = unsafe { sk_fai_fetch(self.0, cs(chrom)?.as_ptr(), beg as c_long - 1, end as c_long - 1, &mut len) };
        if p.is_null() || len < 0 { return Err(format!("cannot read {}:{}-{} from the reference", chrom, beg, end)); }
        let v = unsafe { std::slice::from_raw_parts(p as *const u8, len as usize) }.to_ascii_uppercase();
        unsafe { sk_free(p as *mut c_void) };
        Ok(v)
    }
}
impl Drop for Fasta { fn drop(&mut self) { unsafe { sk_fai_destroy(self.0) } } }

/// Values per site from `targeted`, in this order.
pub const TARGETED_COLS: [&str; 11] = ["dp", "dp1", "ref", "alt", "ref1", "alt1", "cig_m", "cig_id", "cig_hs", "cig_other", "cig_dp"];

/// collate's targeted pass (c/collate/targeted.c) over a sample's reads at the given sites, sorted by
/// position: TARGETED_COLS values per site, u32::MAX for NA. reads: an htslib URL with its index (##idx##).
pub fn targeted(reads: &str, reference: &str, chrom: &str, sites: &[(u32, &str, &str)]) -> R<Vec<u32>> {
    let pos: Vec<u32> = sites.iter().map(|x| x.0).collect();
    let refs: Vec<CString> = sites.iter().map(|x| cs(x.1)).collect::<R<_>>()?;
    let alts: Vec<CString> = sites.iter().map(|x| cs(x.2)).collect::<R<_>>()?;
    let rp: Vec<*const c_char> = refs.iter().map(|c| c.as_ptr()).collect();
    let ap: Vec<*const c_char> = alts.iter().map(|c| c.as_ptr()).collect();
    let mut out = vec![0u32; sites.len() * TARGETED_COLS.len()];
    let mut err = vec![0 as c_char; 1024];
    let r = unsafe {
        sk_targeted(cs(&reads)?.as_ptr(), cs(reference)?.as_ptr(), cs(chrom)?.as_ptr(), sites.len(), pos.as_ptr(),
                    rp.as_ptr(), ap.as_ptr(), out.as_mut_ptr(), err.as_mut_ptr(), err.len())
    };
    if r != 0 {
        let m = unsafe { CStr::from_ptr(err.as_ptr()) }.to_string_lossy().into_owned();
        return Err(format!("{}: {}", reads, m));
    }
    Ok(out)
}
