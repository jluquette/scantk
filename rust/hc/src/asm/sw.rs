//! Smith-Waterman as GATK runs it in assembly (SmithWatermanJavaAligner's algorithm, which GKL's AVX
//! aligner reproduces, behind the same exact-match shortcut), and CigarUtils.calculateCigar with
//! AlignmentUtils.trimCigarByBases / leftAlignIndels and CigarBuilder.
pub type Cig = Vec<(u8, u32)>;

#[derive(Clone, Copy, Debug)]
pub struct SwParams { pub w_match: i32, pub w_mismatch: i32, pub w_open: i32, pub w_extend: i32 }

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Overhang { SoftClip, Indel, LeadingIndel, Ignore }

pub struct Alignment { pub cigar: Cig, pub offset: i32 }

pub fn consumes_ref(op: u8) -> bool { matches!(op, b'M' | b'D' | b'N' | b'=' | b'X') }
pub fn consumes_read(op: u8) -> bool { matches!(op, b'M' | b'I' | b'S' | b'=' | b'X') }
fn is_clip(op: u8) -> bool { op == b'S' || op == b'H' }
fn is_indel(op: u8) -> bool { op == b'I' || op == b'D' }
fn is_alignment(op: u8) -> bool { matches!(op, b'M' | b'=' | b'X') }
pub fn ref_len(c: &Cig) -> u32 { c.iter().filter(|e| consumes_ref(e.0)).map(|e| e.1).sum() }
pub fn read_len(c: &Cig) -> u32 { c.iter().filter(|e| consumes_read(e.0)).map(|e| e.1).sum() }

/// Utils.lastIndexOf
fn last_index_of(r: &[u8], q: &[u8]) -> i32 {
    if q.len() > r.len() { return -1; }
    let mut i = r.len() - q.len();
    loop {
        if &r[i..i + q.len()] == q { return i as i32; }
        if i == 0 { return -1; }
        i -= 1;
    }
}

/// SmithWatermanAligner.align (SWNativeAlignerWrapper / SmithWatermanJavaAligner)
pub fn align(r: &[u8], a: &[u8], p: &SwParams, oh: Overhang) -> Alignment {
    let t0 = std::time::Instant::now();
    let x = align_(r, a, p, oh);
    super::add_time(8, t0);
    super::TIMES[9].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    super::TIMES[10].fetch_add((r.len() * a.len()) as u64, std::sync::atomic::Ordering::Relaxed);
    x
}

extern "C" {
    fn sk_gkl_sw_avx512(m: i32, mm: i32, o: i32, e: i32, s1: *const u8, s2: *const u8, l1: i16, l2: i16, strategy: i8,
                        cigar: *mut u8, cigar_len: i32, count: *mut u32, offset: *mut i32) -> i32;
    fn sk_gkl_sw_avx2(m: i32, mm: i32, o: i32, e: i32, s1: *const u8, s2: *const u8, l1: i16, l2: i16, strategy: i8,
                      cigar: *mut u8, cigar_len: i32, count: *mut u32, offset: *mut i32) -> i32;
}

/// The kernel GATK's SmithWatermanAligner.FASTEST_AVAILABLE picks: GKL's AVX-512 kernel, else its AVX2 kernel
/// (2, 1); 0 (the scalar port of SmithWatermanJavaAligner below) without AVX2 or with SCANTK_ASM_SW=scalar.
fn kernel() -> u8 {
    static K: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *K.get_or_init(|| {
        if std::env::var("SCANTK_ASM_SW").map(|v| v == "scalar").unwrap_or(false) { return 0; }
        #[cfg(target_arch = "x86_64")]
        {
            if is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512dq") && is_x86_feature_detected!("avx512bw")
                && is_x86_feature_detected!("avx512vl") { return 2; }
            if is_x86_feature_detected!("avx2") { return 1; }
        }
        0
    })
}

/// IntelSmithWaterman.align: the GKL kernel's cigar text (decoded as TextCigarCodec does) and offset.
fn align_gkl(k: u8, r: &[u8], a: &[u8], p: &SwParams, oh: Overhang) -> Alignment {
    let strategy: i8 = match oh { Overhang::SoftClip => 9, Overhang::Indel => 10, Overhang::LeadingIndel => 11, Overhang::Ignore => 12 };
    let mut cig = vec![0u8; 2 * r.len().max(a.len())];
    let (mut count, mut offset) = (0u32, 0i32);
    let f = if k == 2 { sk_gkl_sw_avx512 } else { sk_gkl_sw_avx2 };
    let rc = unsafe {
        f(p.w_match, p.w_mismatch, p.w_open, p.w_extend, r.as_ptr(), a.as_ptr(), r.len() as i16, a.len() as i16, strategy,
          cig.as_mut_ptr(), cig.len() as i32, &mut count, &mut offset)
    };
    assert!(rc == 0, "Smith-Waterman: memory allocation failed");
    let mut out: Cig = Vec::new();
    let mut n: u32 = 0;
    for &c in cig.iter().take_while(|&&c| c != 0) {
        if c.is_ascii_digit() { n = n * 10 + (c - b'0') as u32; } else if c > b' ' { out.push((c, n)); n = 0; }
    }
    Alignment { cigar: out, offset }
}

/// align without the assembly timers (read realignment uses the same aligner).
pub fn align_raw(r: &[u8], a: &[u8], p: &SwParams, oh: Overhang) -> Alignment { align_(r, a, p, oh) }

fn align_(r: &[u8], a: &[u8], p: &SwParams, oh: Overhang) -> Alignment {
    assert!(!r.is_empty() && !a.is_empty(), "Non-null, non-empty sequences are required for the Smith-Waterman calculation");
    if oh == Overhang::SoftClip || oh == Overhang::Ignore {
        let m = last_index_of(r, a);
        if m != -1 { return Alignment { cigar: vec![(b'M', a.len() as u32)], offset: m }; }
    }
    // GKL takes sequences up to 32767 bases (GATK would stop there; the scalar port carries on)
    let k = kernel();
    if k != 0 && r.len() < 32768 && a.len() < 32768 { return align_gkl(k, r, a, p, oh); }
    let n = r.len() + 1;
    let m = a.len() + 1;
    let mut sw = vec![0i32; n * m];
    let mut bt = vec![0i32; n * m];
    // calculateMatrix
    let low = i32::MIN / 2;
    let cutoff = -100_000_000i32;
    let mut best_gap_v = vec![low; m + 1];
    let mut gap_size_v = vec![0i32; m + 1];
    let mut best_gap_h = vec![low; n + 1];
    let mut gap_size_h = vec![0i32; n + 1];
    if oh == Overhang::Indel || oh == Overhang::LeadingIndel {
        sw[1] = p.w_open;
        let mut c = p.w_open;
        for i in 2..m { c = c.wrapping_add(p.w_extend); sw[i] = c; }
        sw[m] = p.w_open;
        c = p.w_open;
        for i in 2..n { c = c.wrapping_add(p.w_extend); sw[i * m] = c; }
    }
    for i in 1..n {
        let ab = r[i - 1];
        for j in 1..m {
            let bb = a[j - 1];
            let step_diag = sw[(i - 1) * m + j - 1].wrapping_add(if ab == bb { p.w_match } else { p.w_mismatch });
            let mut prev_gap = sw[(i - 1) * m + j].wrapping_add(p.w_open);
            best_gap_v[j] = best_gap_v[j].wrapping_add(p.w_extend);
            if prev_gap > best_gap_v[j] { best_gap_v[j] = prev_gap; gap_size_v[j] = 1; } else { gap_size_v[j] += 1; }
            let step_down = best_gap_v[j];
            let kd = gap_size_v[j];
            prev_gap = sw[i * m + j - 1].wrapping_add(p.w_open);
            best_gap_h[i] = best_gap_h[i].wrapping_add(p.w_extend);
            if prev_gap > best_gap_h[i] { best_gap_h[i] = prev_gap; gap_size_h[i] = 1; } else { gap_size_h[i] += 1; }
            let step_right = best_gap_h[i];
            let ki = gap_size_h[i];
            if step_diag >= step_down && step_diag >= step_right {
                sw[i * m + j] = cutoff.max(step_diag);
                bt[i * m + j] = 0;
            } else if step_right >= step_down {
                sw[i * m + j] = cutoff.max(step_right);
                bt[i * m + j] = -ki;
            } else {
                sw[i * m + j] = cutoff.max(step_down);
                bt[i * m + j] = kd;
            }
        }
    }
    // calculateCigar
    let ref_length = n - 1;
    let alt_length = m - 1;
    let (mut p1, mut p2): (i64, i64);
    let mut maxscore = i32::MIN;
    let mut seg: i64 = 0;
    if oh == Overhang::Indel {
        p1 = ref_length as i64;
        p2 = alt_length as i64;
    } else {
        p1 = 0;
        p2 = alt_length as i64;
        for i in 1..n {
            let s = sw[i * m + alt_length];
            if s >= maxscore { p1 = i as i64; maxscore = s; }
        }
        if oh != Overhang::LeadingIndel {
            for j in 1..m {
                let s = sw[ref_length * m + j];
                if s > maxscore || (s == maxscore && (ref_length as i64 - j as i64).abs() < (p1 - p2).abs()) {
                    p1 = ref_length as i64;
                    p2 = j as i64;
                    maxscore = s;
                    seg = alt_length as i64 - j as i64;
                }
            }
        }
    }
    let mut lce: Vec<(u8, i64)> = Vec::with_capacity(5);
    if seg > 0 && oh == Overhang::SoftClip {
        lce.push((b'S', seg));
        seg = 0;
    }
    let mut state = b'M';
    loop {
        let btr = bt[p1 as usize * m + p2 as usize];
        let (ns, step) = if btr > 0 { (b'D', btr as i64) } else if btr < 0 { (b'I', -(btr as i64)) } else { (b'M', 1) };
        match ns { b'M' => { p1 -= 1; p2 -= 1; } b'I' => { p2 -= step; } _ => { p1 -= step; } }
        if ns == state { seg += step; } else {
            if seg > 0 { lce.push((state, seg)); }
            seg = step;
            state = ns;
        }
        if !(p1 > 0 && p2 > 0) { break; }
    }
    let offset;
    match oh {
        Overhang::SoftClip => {
            lce.push((state, seg));
            if p2 > 0 { lce.push((b'S', p2)); }
            offset = p1;
        }
        Overhang::Ignore => {
            lce.push((state, seg + p2));
            offset = p1 - p2;
        }
        _ => {
            lce.push((state, seg));
            if p1 > 0 { lce.push((b'D', p1)); } else if p2 > 0 { lce.push((b'I', p2)); }
            offset = 0;
        }
    }
    lce.reverse();
    Alignment { cigar: lce.into_iter().map(|(o, l)| (o, l as u32)).collect(), offset: offset as i32 }
}

/// AlignmentUtils.removeTrailingDeletions
pub fn remove_trailing_deletions(c: &Cig) -> Cig {
    if c.last().map(|e| e.0) != Some(b'D') { return c.clone(); }
    c[..c.len() - 1].to_vec()
}

/// CigarBuilder (removeDeletionsAtEnds = true; keep(): false), with the deletion bases it removed.
pub struct Builder { el: Cig, last: Option<u8>, section: u8, lead: u32, trail: u32, rm: bool }

impl Builder {
    pub fn new() -> Builder { Builder { el: Vec::new(), last: None, section: 0, lead: 0, trail: 0, rm: true } }
    pub fn keep() -> Builder { Builder { rm: false, ..Builder::new() } }
    pub fn add(&mut self, op: u8, len: u32) -> Result<(), String> {
        if len == 0 { return Ok(()); }
        if self.rm && op == b'D' {
            match self.last {
                None => { self.lead += len; return Ok(()); }
                Some(l) if is_clip(l) => { self.lead += len; return Ok(()); }
                Some(b'I') if self.el.len() == 1 || is_clip(self.el[self.el.len() - 2].0) => { self.lead += len; return Ok(()); }
                _ => {}
            }
        }
        // advanceSectionAndValidateCigarOrder (0 left hard, 1 left soft, 2 middle, 3 right soft, 4 right hard)
        if op == b'H' {
            if self.section == 1 || self.section == 2 || self.section == 3 { self.section = 4; }
        } else if op == b'S' {
            if self.section == 4 { return Err("cigar has already reached its right hard clip".into()); }
            if self.section == 0 { self.section = 1; } else if self.section == 2 { self.section = 3; }
        } else {
            if self.section == 3 || self.section == 4 { return Err("cigar has already reached right clip".into()); }
            if self.section <= 1 { self.section = 2; }
        }
        let n = self.el.len();
        if Some(op) == self.last {
            self.el[n - 1].1 += len;
        } else if self.last.is_none() {
            self.el.push((op, len));
            self.last = Some(op);
        } else if is_clip(op) {
            let l = self.last.unwrap();
            if self.rm && !consumes_read(l) && !is_clip(l) {
                self.trail += self.el[n - 1].1;
                self.el[n - 1] = (op, len);
                self.last = Some(op);
            } else if self.rm && self.last_two_del_ins() {
                self.trail += self.el[n - 2].1;
                self.el[n - 2] = self.el[n - 1];
                self.el[n - 1] = (op, len);
            } else {
                self.el.push((op, len));
                self.last = Some(op);
            }
        } else if op == b'D' && self.last == Some(b'I') {
            if n > 1 && self.el[n - 2].0 == b'D' { self.el[n - 2].1 += len; } else { self.el.insert(n - 1, (op, len)); }
        } else {
            self.el.push((op, len));
            self.last = Some(op);
        }
        Ok(())
    }
    fn last_two_del_ins(&self) -> bool {
        self.last == Some(b'I') && self.el.len() > 1 && self.el[self.el.len() - 2].0 == b'D'
    }
    /// makeAndRecordDeletionsRemovedResult: (cigar, leading, trailing)
    pub fn make(mut self) -> Result<(Cig, u32, u32), String> {
        if self.section == 1 && self.el[0].0 == b'S' { return Err("cigar is completely soft-clipped".into()); }
        let mut in_make = 0;
        if self.rm && self.last == Some(b'D') {
            in_make = self.el.pop().unwrap().1;
        } else if self.rm && self.last_two_del_ins() {
            let n = self.el.len();
            in_make = self.el.remove(n - 2).1;
        }
        if self.el.is_empty() { return Err("No cigar elements left after removing leading and trailing deletions.".into()); }
        Ok((self.el, self.lead, self.trail + in_make))
    }
}

/// AlignmentUtils.trimCigarByBases(cigar, start, end)
pub fn trim_cigar_by_bases(c: &Cig, start: i64, end: i64) -> Result<(Cig, u32, u32), String> { trim_cigar(c, start, end, false) }

/// AlignmentUtils.trimCigarByReference(cigar, start, end)
pub fn trim_cigar_by_reference(c: &Cig, start: i64, end: i64) -> Result<(Cig, u32, u32), String> { trim_cigar(c, start, end, true) }

/// AlignmentUtils.trimCigar
fn trim_cigar(c: &Cig, start: i64, end: i64, by_ref: bool) -> Result<(Cig, u32, u32), String> {
    if start < 0 { return Err("start position can't be negative".into()); }
    if end < start { return Err(format!("end {} is before start {}", end, start)); }
    let mut b = Builder::new();
    let mut es: i64;
    let mut ee: i64 = 0;
    for &(op, len) in c {
        es = ee;
        let on = if by_ref { consumes_ref(op) } else { consumes_read(op) };
        ee = es + if on { len as i64 } else { 0 };
        if ee < start || (ee == start && es < start) { continue; }
        else if es > end && ee > end + 1 { break; }
        let ov = if ee == es { len as i64 } else { (end + 1).min(ee) - start.max(es) };
        b.add(op, ov as u32)?;
    }
    if !(ee > end) { return Err(format!("cigar elements don't reach end position (inclusive) {}", end)); }
    b.make()
}

struct Range { from: i64, to: i64 }
impl Range {
    fn size(&self) -> i64 { self.to - self.from }
}

/// AlignmentUtils.normalizeAlleles(trim = true) on [ref, read]
fn normalize_alleles(seqs: [&[u8]; 2], b: &mut [Range; 2], max_shift: i64) -> Result<(i64, i64), String> {
    for x in b.iter() { if max_shift > x.from { return Err("maxShift goes past the start of a sequence".into()); } }
    let (mut ss, mut es) = (0i64, 0i64);
    let mut min = b[0].size().min(b[1].size());
    let last_same = |b: &[Range; 2]| seqs[0][(b[0].to - 1) as usize] == seqs[1][(b[1].to - 1) as usize];
    let first_same = |b: &[Range; 2]| seqs[0][b[0].from as usize] == seqs[1][b[1].from as usize];
    let next_left_same = |b: &[Range; 2]| seqs[0][(b[0].from - 1) as usize] == seqs[1][(b[1].from - 1) as usize];
    while min > 0 && last_same(b) {
        for x in b.iter_mut() { x.to -= 1; }
        min -= 1;
        es += 1;
    }
    while min > 0 && first_same(b) {
        for x in b.iter_mut() { x.from += 1; }
        min -= 1;
        ss -= 1;
    }
    while ss < max_shift && next_left_same(b) && last_same(b) {
        for x in b.iter_mut() { x.from -= 1; x.to -= 1; }
        ss += 1;
        es += 1;
    }
    Ok((ss, es))
}

/// AlignmentUtils.leftAlignIndels(cigar, ref, read, readStart): (cigar, leading, trailing deletions removed)
pub fn left_align_indels(c: &Cig, refb: &[u8], read: &[u8], read_start: i64) -> Result<(Cig, u32, u32), String> {
    if !c.iter().any(|e| is_indel(e.0)) { return Ok((c.clone(), 0, 0)); }
    let last_indel = c.iter().rposition(|e| is_indel(e.0)).unwrap();
    let necessary: i64 = read_start + c[..=last_indel].iter().map(|e| if consumes_ref(e.0) { e.1 as i64 } else { 0 }).sum::<i64>();
    if necessary > refb.len() as i64 { return Err("read goes past end of reference".into()); }
    let mut out: Vec<(u8, u32)> = Vec::new();   // right to left
    let rl = ref_len(c) as i64;
    let mut b = [Range { from: read_start + rl, to: read_start + rl }, Range { from: read.len() as i64, to: read.len() as i64 }];
    let lref = |op: u8, l: u32| if consumes_ref(op) { l as i64 } else { 0 };
    let lread = |op: u8, l: u32| if consumes_read(op) { l as i64 } else { 0 };
    for n in (0..c.len()).rev() {
        let (op, len) = c[n];
        if is_indel(op) {
            b[0].from -= lref(op, len);
            b[1].from -= lread(op, len);
        } else if b[0].size() == 0 && b[1].size() == 0 {
            out.push((op, len));
            b[0].from -= lref(op, len); b[0].to -= lref(op, len);
            b[1].from -= lread(op, len); b[1].to -= lread(op, len);
        } else {
            let max_shift = if is_alignment(op) { len as i64 } else { 0 };
            let (sl, sr) = normalize_alleles([refb, read], &mut b, max_shift)?;
            out.push((b'M', sr as u32));
            let emit = n == 0 || sl < max_shift || !is_alignment(op);
            let new_match_left = if sl < 0 { -sl } else { 0 };
            let remaining = if sl < 0 { len as i64 } else { len as i64 - sl };
            if emit {
                out.push((b'D', b[0].size() as u32));
                out.push((b'I', b[1].size() as u32));
                b[0].to -= b[0].size();
                b[1].to -= b[1].size();
                let s0 = new_match_left + if consumes_ref(op) { remaining } else { 0 };
                let s1 = new_match_left + if consumes_read(op) { remaining } else { 0 };
                b[0].from -= s0; b[0].to -= s0;
                b[1].from -= s1; b[1].to -= s1;
            }
            out.push((b'M', new_match_left as u32));
            out.push((op, remaining as u32));
        }
    }
    out.push((b'D', b[0].size() as u32));
    out.push((b'I', b[1].size() as u32));
    if b[1].from != 0 { return Err("Given cigar does not account for all bases of the read".into()); }
    let mut bl = Builder::new();
    for &(op, l) in out.iter().rev() { bl.add(op, l)?; }
    bl.make()
}

/// CigarUtils.calculateCigar(refSeq, altSeq, aligner, params, strategy); None: an SW failure
pub fn calculate_cigar(refb: &[u8], alt: &[u8], p: &SwParams, oh: Overhang) -> Result<Option<Cig>, String> {
    if alt.is_empty() { return Ok(Some(vec![(b'D', refb.len() as u32)])); }
    if refb == alt { return Ok(Some(vec![(b'M', refb.len() as u32)])); }
    const PAD: &[u8] = b"NNNNNNNNNN";
    let mut pr = PAD.to_vec(); pr.extend_from_slice(refb); pr.extend_from_slice(PAD);
    let mut pa = PAD.to_vec(); pa.extend_from_slice(alt); pa.extend_from_slice(PAD);
    let a = align(&pr, &pa, p, oh);
    // isSWFailure
    if a.offset > 0 || a.cigar.iter().any(|e| e.0 == b'S') { return Ok(None); }
    let base_start = PAD.len() as i64;
    let base_end = pa.len() as i64 - PAD.len() as i64 - 1;
    let (mut ns, lead, trail) = trim_cigar_by_bases(&a.cigar, base_start, base_end)?;
    if trail > 0 { ns.push((b'D', trail)); }
    let (la, llead, ltrail) = left_align_indels(&ns, refb, alt, lead as i64)?;
    let tl = lead + llead;
    if tl == 0 && ltrail == 0 { return Ok(Some(la)); }
    let mut r = Vec::new();
    if tl > 0 { r.push((b'D', tl)); }
    r.extend(la);
    if ltrail > 0 { r.push((b'D', ltrail)); }
    Ok(Some(r))
}

pub fn cigar_string(c: &Cig) -> String {
    c.iter().map(|&(o, l)| format!("{}{}", l, o as char)).collect()
}
