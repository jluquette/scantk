//! A view of one BAM-encoded record (the bytes htslib writes and htsjdk's BAMRecordCodec reads,
//! starting with block_size), and GATK HaplotypeCaller's standard read filters on it.

pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_QCFAIL: u16 = 0x200;
pub const FLAG_DUP: u16 = 0x400;

// CIGAR operators, BAM codes
pub const M: u8 = 0;
pub const I: u8 = 1;
pub const D: u8 = 2;
pub const N: u8 = 3;
pub const S: u8 = 4;
pub const H: u8 = 5;
pub const P: u8 = 6;
pub const EQ: u8 = 7;
pub const X: u8 = 8;

#[derive(Clone, Copy)]
pub struct Rec<'a> {
    pub b: &'a [u8],
}

#[inline]
fn i32_at(b: &[u8], o: usize) -> i32 { i32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]]) }
#[inline]
fn u16_at(b: &[u8], o: usize) -> u16 { u16::from_le_bytes([b[o], b[o + 1]]) }
#[inline]
fn u32_at(b: &[u8], o: usize) -> u32 { u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]]) }

impl<'a> Rec<'a> {
    /// The record at the start of `b` and its total length (block_size + 4).
    pub fn at(b: &'a [u8]) -> (Rec<'a>, usize) {
        let n = i32_at(b, 0) as usize + 4;
        (Rec { b: &b[..n] }, n)
    }
    pub fn tid(&self) -> i32 { i32_at(self.b, 4) }
    /// 0-based leftmost position (-1 if none)
    pub fn pos(&self) -> i32 { i32_at(self.b, 8) }
    #[inline]
    fn l_qname(&self) -> usize { self.b[12] as usize }
    pub fn mapq(&self) -> u8 { self.b[13] }
    #[inline]
    fn n_cigar(&self) -> usize { u16_at(self.b, 16) as usize }
    pub fn flag(&self) -> u16 { u16_at(self.b, 18) }
    pub fn mtid(&self) -> i32 { i32_at(self.b, 24) }
    /// mate's 1-based start (0 if none)
    pub fn mstart(&self) -> i64 { i32_at(self.b, 28) as i64 + 1 }
    pub fn isize(&self) -> i32 { i32_at(self.b, 32) }
    #[inline]
    pub fn l_seq(&self) -> usize { i32_at(self.b, 20) as usize }
    /// The read name without its NUL.
    pub fn name(&self) -> &'a [u8] { &self.b[36..36 + self.l_qname() - 1] }
    #[inline]
    fn cigar_off(&self) -> usize { 36 + self.l_qname() }
    /// CIGAR elements as (op, length).
    pub fn cigar(&self) -> impl Iterator<Item = (u8, u32)> + 'a {
        let o = self.cigar_off();
        let b = self.b;
        (0..self.n_cigar()).map(move |i| {
            let v = u32_at(b, o + 4 * i);
            ((v & 0xf) as u8, v >> 4)
        })
    }
    #[inline]
    pub fn seq_off(&self) -> usize { self.cigar_off() + 4 * self.n_cigar() }
    #[inline]
    fn qual_off(&self) -> usize { self.seq_off() + (self.l_seq() + 1) / 2 }
    #[inline]
    pub fn qual(&self) -> &'a [u8] { &self.b[self.qual_off()..self.qual_off() + self.l_seq()] }
    /// The base at read offset i, as htsjdk decodes it ("=ACMGRSVTWYHKDBN").
    #[inline]
    pub fn base(&self, i: usize) -> u8 {
        let b = self.b[self.seq_off() + i / 2];
        let code = if i % 2 == 0 { b >> 4 } else { b & 0xf };
        b"=ACMGRSVTWYHKDBN"[code as usize]
    }
    #[inline]
    pub fn aux_off(&self) -> usize { self.qual_off() + self.l_seq() }
    /// A tag's type and value bytes (for Z/H: up to and without the NUL).
    pub fn aux(&self, tag: &[u8; 2]) -> Option<(u8, &'a [u8])> {
        let b = self.b;
        let mut o = self.aux_off();
        while o + 3 <= b.len() {
            let (t, ty) = ([b[o], b[o + 1]], b[o + 2]);
            let v = o + 3;
            let len = match ty {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                b'Z' | b'H' => b[v..].iter().position(|&c| c == 0)? + 1,
                b'B' => {
                    let sub = b[v];
                    let cnt = u32_at(b, v + 1) as usize;
                    let w = match sub { b'c' | b'C' => 1, b's' | b'S' => 2, _ => 4 };
                    5 + cnt * w
                }
                _ => return None,
            };
            if &t == tag {
                let val = if ty == b'Z' || ty == b'H' { &b[v..v + len - 1] } else { &b[v..v + len] };
                return Some((ty, val));
            }
            o = v + len;
        }
        None
    }
    /// 1-based start (GATK's getStart / SAMRecord.getAlignmentStart; 0 if none).
    pub fn start(&self) -> i64 { self.pos() as i64 + 1 }
}

/// htsjdk's Cigar.isValid(null, -1) == null (no validation errors).
fn cigar_is_valid(c: &[(u8, u32)]) -> bool {
    if c.is_empty() { return true; }
    let real = |op: u8| matches!(op, M | EQ | X | I | D | N);
    let indel = |op: u8| op == I || op == D;
    let mut seen_real = false;
    let n = c.len();
    for i in 0..n {
        let (op, len) = c[i];
        if len == 0 { return false; }
        if op == H {
            if i != 0 && i != n - 1 { return false; }
        } else if op == S {
            if i == 0 || i == n - 1 {
            } else if i == 1 {
                if !(n == 3 && c[2].0 == H) && c[0].0 != H { return false; }
            } else if i == n - 2 {
                if c[n - 1].0 != H { return false; }
            } else {
                return false;
            }
        } else if real(op) {
            seen_real = true;
            if indel(op) {
                for &(next, _) in &c[i + 1..] {
                    if (real(next) && !indel(next)) || next == P { break; }
                    if indel(next) && next == op { return false; }
                }
            }
        } else if op == P {
            if i == 0 {
            } else if i == n - 1 {
                return false;
            } else if !real(c[i - 1].0) || !real(c[i + 1].0) {
                return false;
            }
        }
    }
    seen_real
}

/// GATK's CigarUtils.isGood.
fn cigar_is_good(c: &[(u8, u32)]) -> bool {
    if !cigar_is_valid(c) { return false; }
    let mut prev_indel = false;
    for &(op, _) in c {
        let ind = op == I || op == D;
        if prev_indel && ind { return false; }
        prev_indel = ind;
    }
    for left in [true, false] {
        let mut it: Box<dyn Iterator<Item = &(u8, u32)>> = if left { Box::new(c.iter()) } else { Box::new(c.iter().rev()) };
        while let Some(&(op, _)) = it.next() {
            if op == D { return false; }
            if op != S && op != H { break; }
        }
    }
    true
}

/// HaplotypeCallerEngine.makeStandardHCReadFilters() other than the MAPQ threshold (and with GATK's
/// WellformedReadFilter): MAPQ available, mapped, not secondary, not duplicate, passes vendor QC,
/// non-zero reference length, good CIGAR, well formed. `contig_len[tid]` from the header.
pub fn hc_standard_filters(r: &Rec, contig_len: &[i64]) -> bool {
    let f = r.flag();
    if r.mapq() == 255 { return false; }
    // GATK's isUnmapped: flag, no contig, or no start
    if f & FLAG_UNMAPPED != 0 || r.tid() < 0 || r.start() == 0 { return false; }
    if f & (FLAG_SECONDARY | FLAG_DUP | FLAG_QCFAIL) != 0 { return false; }
    let c: Vec<(u8, u32)> = r.cigar().collect();
    if !c.iter().any(|&(op, l)| matches!(op, M | D | N | EQ | X) && l > 0) { return false; }
    if !cigar_is_good(&c) { return false; }
    // WellformedReadFilter: start > 0 (above), end >= start - 1 (always, mapped), agrees with header,
    // has read group, bases and quals agree, read length = CIGAR read length, sequence stored, no N.
    let tid = r.tid() as usize;
    if tid >= contig_len.len() || r.start() > contig_len[tid] { return false; }
    match r.aux(b"RG") { Some((b'Z', _)) => {}, _ => return false }
    let ls = r.l_seq();
    let nq = if ls > 0 && r.qual()[0] == 0xff { 0 } else { ls };
    if ls != nq { return false; }
    let cig_read: usize = c.iter().filter(|&&(op, _)| matches!(op, M | I | S | EQ | X)).map(|&(_, l)| l as usize).sum();
    if ls != cig_read { return false; }
    if ls == 0 { return false; }
    if c.iter().any(|&(op, _)| op == N) { return false; }
    true
}

/// Java's String.hashCode of an ASCII name.
pub fn java_hash(name: &[u8]) -> i32 {
    let mut h: i32 = 0;
    for &c in name { h = h.wrapping_mul(31).wrapping_add(c as i32); }
    h
}
