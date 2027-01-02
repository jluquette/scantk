//! Stage 3, piece A: read likelihoods for an active region's genotyping reads against its haplotypes, as
//! GATK 4.7.0.0's PairHMMLikelihoodCalculationEngine.computeReadLikelihoods(LikelihoodMatrix) computes them
//! for one sample: modifyReadQualities (the PCR indel error model over each read's tandem repeats, then
//! capMinimumReadQualities), StandardPairHMMInputScoreImputator's constant gap continuation penalty, and
//! VectorLoglessPairHMM's GKL kernels (third_party/gkl, through c/gkl_pairhmm's entry points, called the way IntelPairHmm.cc calls them).
//! Normalization and the poorly-modeled-read filter stay in Java for now.

use std::cell::RefCell;
use std::os::raw::c_int;
use std::sync::OnceLock;

#[repr(C)]
struct TestCase {
    rslen: c_int,
    haplen: c_int,
    q: *const u8,
    i: *const u8,
    d: *const u8,
    c: *const u8,
    hap: *const u8,
    rs: *const u8,
}

extern "C" {
    fn sk_gkl_ph_init() -> c_int;
    fn sk_gkl_ph_compute(tcs: *mut TestCase, n: c_int, out: *mut f64);
}

pub struct LikParams {
    pcr_cache: Option<Vec<u8>>, // PairHMMLikelihoodCalculationEngine.pcrIndelErrorModelCache (None: PCR model NONE)
    base_qual_threshold: i8,    // BASE_QUALITY_SCORE_THRESHOLD
    gcp: u8,                    // constant gap continuation penalty
    cap_to_mapq: bool,          // !disableCapReadQualitiesToMapQ
}

static PARAMS: OnceLock<LikParams> = OnceLock::new();
static KERNEL: OnceLock<c_int> = OnceLock::new();
const MIN_USABLE_Q_SCORE: i8 = 6;
const DEFAULT_INDEL_QUAL: u8 = 45;
const MAX_STR_UNIT_LENGTH: usize = 8;
const MAX_REPEAT_LENGTH: usize = 20;

/// ints = [base quality threshold, gcp, cap to MAPQ (0/1), PCR model on (0/1)]; cache: MAX_REPEAT_LENGTH + 1
/// adjusted qualities. Returns the kernel (2 AVX-512, 1 AVX) or -1 (no usable kernel / bad arguments).
#[no_mangle]
pub extern "C" fn rs_lik_init(ints: *const i32, cache: *const u8, ncache: c_int) -> c_int {
    let ints = unsafe { std::slice::from_raw_parts(ints, 4) };
    let cache = unsafe { std::slice::from_raw_parts(cache, ncache as usize) };
    crate::rec::record("lik", &[&crate::rec::i32s(ints), cache]);
    if ints[3] != 0 && cache.len() != MAX_REPEAT_LENGTH + 1 { return -1; }
    let _ = PARAMS.set(LikParams {
        pcr_cache: if ints[3] != 0 { Some(cache.to_vec()) } else { None },
        base_qual_threshold: ints[0] as i8,
        gcp: ints[1] as u8,
        cap_to_mapq: ints[2] != 0,
    });
    let k = *KERNEL.get_or_init(|| unsafe { sk_gkl_ph_init() });
    if k <= 0 { -1 } else { k }
}

/// ScantkStr's runs: for unit length L, back[L][j] / fwd[L][j] = consecutive j (backward / forward) with
/// b[j] == b[j + L].
struct Runs { back: Vec<Vec<u32>>, fwd: Vec<Vec<u32>> }

impl Runs {
    fn new() -> Runs { Runs { back: vec![Vec::new(); MAX_STR_UNIT_LENGTH + 1], fwd: vec![Vec::new(); MAX_STR_UNIT_LENGTH + 1] } }
    fn set(&mut self, x: &[u8]) {
        let n = x.len();
        for l in 1..=MAX_STR_UNIT_LENGTH {
            let bk = &mut self.back[l];
            bk.clear();
            bk.resize(n, 0);
            for j in 0..n {
                bk[j] = if j + l < n && x[j] == x[j + l] { (if j > 0 { bk[j - 1] } else { 0 }) + 1 } else { 0 };
            }
            let fw = &mut self.fwd[l];
            fw.clear();
            fw.resize(n, 0);
            for j in (0..n).rev() {
                fw[j] = if j + l < n && x[j] == x[j + l] { (if j + 1 < n { fw[j + 1] } else { 0 }) + 1 } else { 0 };
            }
        }
    }

    /// ReadLikelihoodCalculationEngine.findTandemRepeatUnits(b, offset).getRight() (ScantkStr.find's maxRL).
    fn max_rl(&self, b: &[u8], offset: usize) -> usize {
        let mut max_bw = 0usize;
        let (mut bw_start, mut bw_len) = (offset, 1usize);
        for s in 1..=MAX_STR_UNIT_LENGTH {
            if (offset + 1) < s { break; }
            let j = offset as i64 - s as i64;
            max_bw = 1 + if j >= 0 { self.back[s][j as usize] as usize / s } else { 0 };
            if max_bw > 1 {
                bw_start = offset + 1 - s;
                bw_len = s;
                break;
            }
        }
        let mut max_rl = max_bw;
        if offset + 1 < b.len() {
            let fw_start = offset + 1;
            let mut fw_len = 1usize;
            let mut max_fw = 0usize;
            for s in 1..=MAX_STR_UNIT_LENGTH {
                if offset + s + 1 > b.len() { break; }
                max_fw = 1 + self.fwd[s][offset + 1] as usize / s;
                if max_fw > 1 {
                    fw_len = s;
                    break;
                }
            }
            if fw_len == bw_len && b[fw_start..fw_start + fw_len] == b[bw_start..bw_start + fw_len] {
                max_rl = max_bw + max_fw;
            } else {
                max_rl = max_fw + self.back[fw_len][offset] as usize / fw_len;
            }
        }
        max_rl.min(MAX_REPEAT_LENGTH)
    }
}

struct Scratch { runs: Runs, ins: Vec<u8>, del: Vec<u8>, gcp: Vec<u8>, tcs: Vec<TestCase> }

thread_local! {
    static SCRATCH: RefCell<Scratch> = RefCell::new(Scratch { runs: Runs::new(), ins: Vec::new(), del: Vec::new(), gcp: Vec::new(), tcs: Vec::new() });
}

/// One sample's likelihoods. Reads: ints = 4 per read (length, MAPQ, has BI, has BD); bases and quals
/// concatenated; bi and bd concatenated for the reads that have them. Haplotypes: lengths and bases
/// concatenated. out: nh x nr, haplotype-major (out[h * nr + r], LikelihoodMatrix.set(h, r)); quals_out:
/// the modified base qualities (HMM_BASE_QUALITIES_TAG), concatenated like quals.
pub fn likelihoods(ints: &[i32], bases: &[u8], quals: &[u8], bi: &[u8], bd: &[u8], hlens: &[i32], haps: &[u8],
                   out: &mut [f64], quals_out: &mut [u8]) -> Result<(), String> {
    let p = PARAMS.get().ok_or("rs_lik: not initialized")?;
    let nr = ints.len() / 4;
    let nh = hlens.len();
    {
        use std::sync::atomic::Ordering::Relaxed;
        STATS[0].fetch_add(1, Relaxed);
        STATS[1].fetch_add((nr * nh) as u64, Relaxed);
        let hs: u64 = hlens.iter().map(|&x| x as u64).sum();
        STATS[2].fetch_add(bases.len() as u64 * hs, Relaxed);
    }
    let mut hoff = Vec::with_capacity(nh);
    let mut o = 0usize;
    for &l in hlens { hoff.push(o); o += l as usize; }
    if o != haps.len() { return Err("rs_lik: haplotype bases".into()); }
    SCRATCH.with(|s| {
        let s = &mut *s.borrow_mut();
        // modified qualities: all reads first (GKL gets every testcase at once; its arrays must stay put)
        let total: usize = ints.chunks(4).map(|r| r[0] as usize).sum();
        if total != bases.len() || total != quals.len() || quals_out.len() != total { return Err("rs_lik: read arrays".into()); }
        s.ins.clear(); s.ins.resize(total, DEFAULT_INDEL_QUAL);
        s.del.clear(); s.del.resize(total, DEFAULT_INDEL_QUAL);
        s.gcp.clear(); s.gcp.resize(total, p.gcp);
        let (mut off, mut bio, mut bdo) = (0usize, 0usize, 0usize);
        for r in ints.chunks(4) {
            let n = r[0] as usize;
            let mapq = r[1];
            let b = &bases[off..off + n];
            if r[2] != 0 {
                if bio + n > bi.len() { return Err("rs_lik: BI".into()); }
                s.ins[off..off + n].copy_from_slice(&bi[bio..bio + n]);
                bio += n;
            }
            if r[3] != 0 {
                if bdo + n > bd.len() { return Err("rs_lik: BD".into()); }
                s.del[off..off + n].copy_from_slice(&bd[bdo..bdo + n]);
                bdo += n;
            }
            let ins = &mut s.ins[off..off + n];
            let del = &mut s.del[off..off + n];
            if let Some(cache) = &p.pcr_cache {
                s.runs.set(b);
                for i in 1..n {
                    let q = cache[s.runs.max_rl(b, i - 1)];
                    ins[i - 1] = ins[i - 1].min(q);
                    del[i - 1] = del[i - 1].min(q);
                }
            }
            let q = &mut quals_out[off..off + n];
            q.copy_from_slice(&quals[off..off + n]);
            for i in 0..n {
                if p.cap_to_mapq {
                    q[i] = (q[i] as i32).min(mapq) as u8;
                }
                if (q[i] as i8) < p.base_qual_threshold { q[i] = MIN_USABLE_Q_SCORE as u8; }
                if (ins[i] as i8) < MIN_USABLE_Q_SCORE { ins[i] = MIN_USABLE_Q_SCORE as u8; }
                if (del[i] as i8) < MIN_USABLE_Q_SCORE { del[i] = MIN_USABLE_Q_SCORE as u8; }
            }
            off += n;
        }
        // testcases read-major, as GKL's JavaData builds them
        s.tcs.clear();
        let mut off = 0usize;
        for r in ints.chunks(4) {
            let n = r[0] as usize;
            for h in 0..nh {
                s.tcs.push(TestCase {
                    rslen: n as c_int, haplen: hlens[h], q: quals_out[off..].as_ptr(), i: s.ins[off..].as_ptr(),
                    d: s.del[off..].as_ptr(), c: s.gcp[off..].as_ptr(), hap: haps[hoff[h]..].as_ptr(), rs: bases[off..].as_ptr(),
                });
            }
            off += n;
        }
        let mut res = vec![0f64; s.tcs.len()];
        if !s.tcs.is_empty() {
            unsafe { sk_gkl_ph_compute(s.tcs.as_mut_ptr(), s.tcs.len() as c_int, res.as_mut_ptr()); }
        }
        for r in 0..nr {
            for h in 0..nh { out[h * nr + r] = res[r * nh + h]; }
        }
        Ok(())
    })
}

/// FFI for likelihoods (see there); nints = 4 x reads. Returns 0, or -2 after printing the error.
#[no_mangle]
pub extern "C" fn rs_lik(ints: *const i32, nints: c_int, bases: *const u8, quals: *const u8, nb: c_int, bi: *const u8,
                         nbi: c_int, bd: *const u8, nbd: c_int, hlens: *const i32, nh: c_int, haps: *const u8, nhb: c_int,
                         out: *mut f64, quals_out: *mut u8) -> c_int {
    let sl = |p: *const u8, n: c_int| if n <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(p, n as usize) } };
    let ints = if nints <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(ints, nints as usize) } };
    let hl = if nh <= 0 { &[][..] } else { unsafe { std::slice::from_raw_parts(hlens, nh as usize) } };
    let nr = ints.len() / 4;
    let out = if nr * hl.len() == 0 { &mut [][..] } else { unsafe { std::slice::from_raw_parts_mut(out, nr * hl.len()) } };
    let qo = if nb <= 0 { &mut [][..] } else { unsafe { std::slice::from_raw_parts_mut(quals_out, nb as usize) } };
    let t0 = std::time::Instant::now();
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        likelihoods(ints, sl(bases, nb), sl(quals, nb), sl(bi, nbi), sl(bd, nbd), hl, sl(haps, nhb), out, qo)
    }));
    crate::asm::TIMES[13].fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    match r {
        Ok(Ok(())) => 0,
        Ok(Err(e)) => { eprintln!("scantk rs_lik: {}", e); -2 }
        Err(_) => { eprintln!("scantk rs_lik: panic"); -2 }
    }
}

/// Calls, read-haplotype pairs and matrix cells through likelihoods() (SCANTK_RS_TIMES).
pub static STATS: [std::sync::atomic::AtomicU64; 3] = [const { std::sync::atomic::AtomicU64::new(0) }; 3];
pub fn stats_string() -> String {
    use std::sync::atomic::Ordering::Relaxed;
    format!("SCANTK_RS_LIK calls {} pairs {} cells {}", STATS[0].load(Relaxed), STATS[1].load(Relaxed), STATS[2].load(Relaxed))
}
