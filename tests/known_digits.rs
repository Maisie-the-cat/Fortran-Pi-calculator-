// SPDX-License-Identifier: GPL-3.0-only
//! Known-digit and serial-vs-parallel tests. The fixture was generated
//! independently with mpmath at 10,050-digit precision.

use pi_parallel::compute_pi;
use std::path::PathBuf;
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

fn fixture() -> String {
    std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/pi_digits_10000.txt"
    ))
    .expect("fixture readable")
    .trim()
    .to_string()
}

/// Unique temporary directory removed on drop, including on panic.
struct TempDir(PathBuf);
impl TempDir {
    fn new() -> Self {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("pi-parallel-test-{}-{nanos}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}
impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn known_digits_100_1000_10000() {
    let fixture = fixture();
    for digits in [100u64, 1_000, 10_000] {
        let result = compute_pi(digits, 1).unwrap();
        assert_eq!(result.text().len(), (digits + 2) as usize);
        assert_eq!(&fixture[..result.text().len()], result.text());
    }
}

#[test]
fn serial_equals_parallel_above_threshold() {
    // 100,000 digits is above the serial threshold, so the parallel run
    // genuinely exercises the rayon task paths.
    let serial = compute_pi(100_000, 1).unwrap();
    let parallel = compute_pi(100_000, 4).unwrap();
    let odd_threads = compute_pi(100_000, 3).unwrap();
    assert_eq!(serial.effective_threads(), 1);
    assert_eq!(parallel.effective_threads(), 4);
    assert_eq!(serial.text(), parallel.text());
    assert_eq!(serial.text(), odd_threads.text());
    let fixture = fixture();
    assert_eq!(&serial.text()[..fixture.len()], fixture);
}

#[test]
fn cli_rejects_bad_input() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    for args in [
        vec!["0"],
        vec!["abc"],
        vec!["100", "200"],
        vec!["2000000000"], // above the digit ceiling: refused, not run
        vec!["--threads", "0"],
        vec!["--threads", "4294967297"],
        vec!["--threads=0"],
        vec!["--threads"],
        vec!["--bogus"],
        vec!["--bogus", "--help"], // help does not mask earlier errors
        vec!["--output", ""],
        vec!["--output="],
        vec!["--force", "--force"],
        vec!["--overwrite"], // no effect without --output
    ] {
        let output = Command::new(bin).args(&args).output().unwrap();
        assert!(!output.status.success(), "args {args:?} should fail");
        assert_eq!(output.status.code(), Some(2), "args {args:?} usage exit");
    }
}

#[test]
fn cli_help_and_version() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    for flag in ["--help", "-h"] {
        let output = Command::new(bin).arg(flag).output().unwrap();
        assert!(output.status.success());
        assert!(String::from_utf8_lossy(&output.stdout).contains("Usage:"));
    }
    let output = Command::new(bin).arg("--version").output().unwrap();
    assert!(output.status.success());
    assert!(String::from_utf8_lossy(&output.stdout).starts_with("pi_parallel "));
}

#[test]
fn cli_output_atomic_and_no_overwrite() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    let dir = TempDir::new();
    let out = dir.0.join("pi.txt");

    let status = Command::new(bin)
        .args(["1000", "--quiet", "--output"])
        .arg(&out)
        .status()
        .unwrap();
    assert!(status.success());
    let written = std::fs::read_to_string(&out).unwrap();
    assert!(written.ends_with('\n'));
    assert_eq!(written.trim().len(), 1002);

    // Second run without --overwrite must refuse and leave the file intact.
    let status = Command::new(bin)
        .args(["1000", "--quiet", "--output"])
        .arg(&out)
        .status()
        .unwrap();
    assert!(!status.success());
    assert_eq!(std::fs::read_to_string(&out).unwrap(), written);

    // With --overwrite (and --output= form) it succeeds; no partial
    // files are left behind.
    let status = Command::new(bin)
        .args(["100", "--quiet", "--overwrite"])
        .arg(format!("--output={}", out.display()))
        .status()
        .unwrap();
    assert!(status.success());
    let leftovers: Vec<_> = std::fs::read_dir(&dir.0)
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains("partial"))
        .collect();
    assert!(leftovers.is_empty());
}

#[test]
fn cli_output_preflight_fails_before_computing() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    // Nonexistent directory: must fail fast with a runtime error, not
    // after computing. (If it computed first this would still fail, so
    // also check the message names the preparation stage.)
    let output = Command::new(bin)
        .args([
            "1000000",
            "--quiet",
            "--output",
            "/nonexistent-dir-pi-test/pi.txt",
        ])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert_eq!(output.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&output.stderr).contains("preparing"));
}
