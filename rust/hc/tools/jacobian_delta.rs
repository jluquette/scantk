use std::io::{Read, Write};
fn main() {
    let mut b = Vec::new();
    std::fs::File::open("java.bin").unwrap().read_to_end(&mut b).unwrap();
    let j: Vec<u64> = b.chunks(8).map(|c| u64::from_be_bytes(c.try_into().unwrap())).collect();
    let mut out = vec![0u8; 80001];
    let (mut mx, mut mn) = (0i64, 0i64);
    for k in 0..=80000usize {
        let r = (1.0 + 10f64.powf(-(k as f64) * 0.0001)).log10().to_bits() as i64;
        let d = j[k] as i64 - r;
        mx = mx.max(d); mn = mn.min(d);
        if k > 79990 || d.abs() > 1 { if d.abs() > 1 { println!("k={} d={} java={:e}", k, d, f64::from_bits(j[k])); } }
        out[k] = d as i8 as u8;
    }
    println!("delta range {}..{}", mn, mx);
    std::fs::File::create("jacobian_delta.bin").unwrap().write_all(&out).unwrap();
}
