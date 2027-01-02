// Links the C side (build/libscantkhcrs.a, from the Makefile), htslib, libdeflate and the JVM (libjvm).
fn main() {
    let clib = std::env::var("SCANTK_C_LIB_DIR").expect("SCANTK_C_LIB_DIR: run through the Makefile");
    let hts = std::env::var("HTSLIB_PREFIX").expect("HTSLIB_PREFIX: run through the Makefile");
    let java = std::env::var("JAVA_HOME").expect("JAVA_HOME: run through the Makefile");
    println!("cargo:rustc-link-search=native={}", clib);
    println!("cargo:rustc-link-lib=static=scantkhcrs");
    println!("cargo:rustc-link-search=native={}/lib", hts);
    println!("cargo:rustc-link-lib=dylib=hts");
    println!("cargo:rustc-link-lib=dylib=deflate");
    println!("cargo:rustc-link-lib=dylib=z");         // pack (hcpileup): zip CRC-32   // sk_bgzf_compress (htslib's own libdeflate)
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}/lib", hts);
    println!("cargo:rustc-link-search=native={}/lib/server", java);
    println!("cargo:rustc-link-lib=dylib=jvm");
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}/lib/server", java);
    println!("cargo:rerun-if-changed={}/libscantkhcrs.a", clib);
    println!("cargo:rerun-if-env-changed=SCANTK_C_LIB_DIR");
    println!("cargo:rerun-if-env-changed=HTSLIB_PREFIX");
    println!("cargo:rerun-if-env-changed=JAVA_HOME");
}
