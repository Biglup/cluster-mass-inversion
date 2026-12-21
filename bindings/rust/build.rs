// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

use std::env;
use std::path::{Path, PathBuf};
use std::process::Command;

/** Stop the build if a native tool fails. */
fn run(command: &mut Command) {
    let status = command
        .status()
        .unwrap_or_else(|e| panic!("{command:?}: {e}"));
    assert!(status.success(), "{command:?} failed with {status}");
}

/** Compile the numerical core with separate floating-point operations. */
fn main() {
    let target = env::var("CARGO_CFG_TARGET_OS").unwrap();
    assert!(
        matches!(target.as_str(), "linux" | "macos"),
        "Unsupported OS: {target}"
    );

    let root = if Path::new("vendor/VERSION").is_file() {
        Path::new("vendor")
    } else {
        Path::new("../..")
    };
    let lib = root.join("lib");
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let cc = env::var_os("CC").unwrap_or_else(|| "cc".into());
    let ar = env::var_os("AR").unwrap_or_else(|| "ar".into());
    println!("cargo::rerun-if-env-changed=CC");
    println!("cargo::rerun-if-env-changed=AR");
    println!("cargo::rerun-if-changed={}", lib.display());

    let mut archive = Command::new(ar);
    archive.arg("crs").arg(out.join("libcmi.a"));
    for name in [
        "prepare",
        "model",
        "cosmology",
        "sample",
        "nfw",
        "covariance",
        "fit",
        "posterior",
        "scatter",
    ] {
        let object = out.join(format!("{name}.o"));
        run(Command::new(&cc)
            .args(["-std=c11", "-O2", "-fPIC", "-ffp-contract=off", "-I"])
            .arg(lib.join("include"))
            .arg("-c")
            .arg(lib.join(format!("src/{name}.c")))
            .arg("-o")
            .arg(&object));
        archive.arg(object);
    }
    run(&mut archive);
    println!("cargo::rustc-link-search=native={}", out.display());
    println!("cargo::rustc-link-lib=static=cmi");
    println!("cargo::rustc-link-lib=m");
}
