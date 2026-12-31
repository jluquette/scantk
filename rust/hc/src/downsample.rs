//! GATK's PositionalDownsampler in non-random mode (ReservoirDownsampler with the read-name hash):
//! at each alignment start, at most `target` reads, in GATK's order.
use crate::store::Seq;

pub struct Positional {
    target: usize,
    cur: Option<(i32, i64)>,   // (tid, start) of the group being filled
    seen: usize,
    reservoir: Vec<u32>,       // indices of kept reads, in reservoir slot order
    pub out: Seq<u32>,         // finalized, in GATK's emission order
}

impl Positional {
    pub fn new(target: usize) -> Positional {
        Positional { target, cur: None, seen: 0, reservoir: Vec::with_capacity(target), out: Seq::new() }
    }

    fn finalize(&mut self) {
        self.out.extend_from_slice(&self.reservoir);
        self.reservoir.clear();
        self.seen = 0;
        self.cur = None;
    }

    /// The next read that passed the branch's filters: its index, position and Java name hash.
    pub fn submit(&mut self, idx: u32, tid: i32, start: i64, hash: i32) -> Result<(), String> {
        if let Some(c) = self.cur {
            if c != (tid, start) {
                if (tid, start) < c { return Err(format!("reads not coordinate sorted at {}:{}", tid, start)); }
                self.finalize();
            }
        }
        self.cur = Some((tid, start));
        self.seen += 1;
        if self.seen <= self.target {
            self.reservoir.push(idx);
        } else {
            // Math.abs(hash) % totalReadsSeen, Java semantics (abs(MIN_VALUE) stays negative: GATK would throw)
            let a = hash.wrapping_abs();
            if a < 0 { return Err("read name hash is Integer.MIN_VALUE (GATK fails here too)".into()); }
            let slot = (a as i64 % self.seen as i64) as usize;
            if slot < self.target { self.reservoir[slot] = idx; }
        }
        Ok(())
    }

    pub fn end(&mut self) { self.finalize(); }

    pub fn target(&self) -> usize { self.target }

    /// Store compaction: the smallest read index not yet finalized into `out`.
    pub fn pending_min(&self) -> usize { self.reservoir.iter().map(|&i| i as usize).min().unwrap_or(usize::MAX) }
    pub fn out_mut(&mut self) -> &mut crate::store::Seq<u32> { &mut self.out }
}
