//! Growable buffers indexed by absolute position whose consumed prefix can be dropped (lean mode keeps
//! only the reads some consumer may still need; docs/notes/rust-hc.md, "store compaction").
use std::ops::{Index, IndexMut, RangeFrom};

/// A list indexed by absolute position (base + offset in v).
pub struct Seq<T> { v: Vec<T>, base: usize }

impl<T: Copy> Seq<T> {
    pub fn new() -> Seq<T> { Seq { v: Vec::new(), base: 0 } }
    pub fn len(&self) -> usize { self.base + self.v.len() }
    pub fn push(&mut self, x: T) { self.v.push(x); }
    pub fn extend_from_slice(&mut self, x: &[T]) { self.v.extend_from_slice(x); }
    pub fn last(&self) -> Option<&T> { self.v.last() }
    pub fn clear(&mut self) { self.v.clear(); self.base = 0; }
    /// The entries from absolute position `from` on.
    pub fn tail(&self, from: usize) -> &[T] { &self.v[from - self.base..] }
    /// Drop the entries before absolute position n.
    pub fn drop_before(&mut self, n: usize) {
        let d = n.saturating_sub(self.base).min(self.v.len());
        if d > 0 { self.v.drain(..d); self.base += d; }
    }
    pub fn bytes(&self) -> usize { self.v.capacity() * std::mem::size_of::<T>() }
}

impl<T> Index<usize> for Seq<T> {
    type Output = T;
    fn index(&self, i: usize) -> &T { &self.v[i - self.base] }
}

impl<T> IndexMut<usize> for Seq<T> {
    fn index_mut(&mut self, i: usize) -> &mut T { &mut self.v[i - self.base] }
}

/// BAM records, concatenated, addressed by absolute byte offset.
pub struct Store { buf: Vec<u8>, base: usize }

impl Store {
    pub fn new() -> Store { Store { buf: Vec::new(), base: 0 } }
    pub fn len(&self) -> usize { self.base + self.buf.len() }
    pub fn extend_from_slice(&mut self, x: &[u8]) { self.buf.extend_from_slice(x); }
    pub fn clear(&mut self) { self.buf.clear(); self.base = 0; }
    pub fn base(&self) -> usize { self.base }
    pub fn held(&self) -> usize { self.buf.len() }
    pub fn capacity(&self) -> usize { self.buf.capacity() }
    pub fn drop_before(&mut self, off: usize) {
        let d = off.saturating_sub(self.base).min(self.buf.len());
        if d > 0 { self.buf.drain(..d); self.base += d; }
    }
}

impl Index<RangeFrom<usize>> for Store {
    type Output = [u8];
    fn index(&self, r: RangeFrom<usize>) -> &[u8] { &self.buf[r.start - self.base..] }
}
