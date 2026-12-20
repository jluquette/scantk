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
    println!("cargo:rerun-if-changed={}/libscantkcollate.a", clib);
    println!("cargo:rerun-if-env-changed=SCANTK_C_LIB_DIR");
    println!("cargo:rerun-if-env-changed=HTSLIB_PREFIX");
}
