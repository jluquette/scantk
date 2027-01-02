# Generators for data files in rust/hc/src

- `jacobian_delta.bin`: GATK's JacobianLogTable (MathUtils; 80,001 entries of
  `Math.log10(1.0 + Math.pow(10.0, -k * 0.0001))`) as computed by HotSpot's math intrinsics (JDK 17,
  x86_64), stored as signed ulp deltas (one i8 per entry) from Rust's `(1.0 + 10f64.powf(..)).log10()`.
  Rust's libm differs from the intrinsics in 22,906 entries (up to 26 ulp), so the table is fixed up to be
  bit-identical. Regenerate: `javac JacobianDump.java && java JacobianDump` (writes java.bin), then
  `rustc --edition 2021 -O jacobian_delta.rs && ./jacobian_delta` (writes jacobian_delta.bin).
