// Links the C side (build/libscantkcollate.a, from the Makefile) and htslib.
fn main() {
    let clib = std::env::var("SCANTK_C_LIB_DIR").expect("SCANTK_C_LIB_DIR: run through the Makefile (make build/scantk-collate)");
    let hts = std::env::var("HTSLIB_PREFIX").expect("HTSLIB_PREFIX: run through the Makefile");
    println!("cargo:rustc-link-search=native={}", clib);
    println!("cargo:rustc-link-lib=static=scantkcollate");
    println!("cargo:rustc-link-search=native={}/lib", hts);
    println!("cargo:rustc-link-lib=dylib=hts");
    println!("cargo:rustc-link-lib=dylib=z");
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}/lib", hts);
    // hc-score's core (in libscantkcollate.a, for scantk refine) needs libscantk, libRmath and
    // BLAS/LAPACK: the Makefile passes them (archives by path, then -l flags), after the C library
    println!("cargo:rustc-link-arg=-L{}/lib", hts);
    if let Ok(extra) = std::env::var("SCANTK_LINK_ARGS") {
        for a in extra.split_whitespace() { println!("cargo:rustc-link-arg={}", a); }
    }
    println!("cargo:rerun-if-env-changed=SCANTK_LINK_ARGS");
    println!("cargo:rerun-if-changed={}/libscantkcollate.a", clib);
    println!("cargo:rerun-if-env-changed=SCANTK_C_LIB_DIR");
    println!("cargo:rerun-if-env-changed=HTSLIB_PREFIX");
}
