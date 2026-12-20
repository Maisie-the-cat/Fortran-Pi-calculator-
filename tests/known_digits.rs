// SPDX-License-Identifier: GPL-3.0-only
//! Known-digit and serial-vs-parallel tests. The fixture was generated
//! independently with mpmath at 10,050-digit precision.

use pi_parallel::compute_pi_in_pool;
use std::process::Command;

fn fixture() -> String {
    std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/pi_digits_10000.txt"
    ))
    .expect("fixture readable")
    .trim()
    .to_string()
}

#[test]
fn known_digits_100_1000_10000() {
    let fixture = fixture();
    for digits in [100u64, 1_000, 10_000] {
        let result = compute_pi_in_pool(digits, 1);
        assert_eq!(result.text.len(), (digits + 2) as usize);
        assert_eq!(&fixture[..result.text.len()], result.text);
    }
}

#[test]
fn serial_equals_parallel_above_threshold() {
    // 100,000 digits is above the serial threshold, so the parallel run
    // genuinely exercises the rayon task paths.
    let serial = compute_pi_in_pool(100_000, 1);
    let parallel = compute_pi_in_pool(100_000, 4);
    let odd_threads = compute_pi_in_pool(100_000, 3);
    assert_eq!(serial.text, parallel.text);
    assert_eq!(serial.text, odd_threads.text);
    let fixture = fixture();
    assert_eq!(&serial.text[..fixture.len()], fixture);
}

#[test]
fn cli_rejects_bad_input() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    for args in [
        vec!["0"],
        vec!["abc"],
        vec!["100", "200"],
        vec!["--threads", "0"],
        vec!["--threads", "4294967297"],
        vec!["--threads"],
        vec!["--bogus"],
        vec!["--output", ""],
        vec!["--force", "--force"],
    ] {
        let status = Command::new(bin)
            .args(&args)
            .output()
            .expect("binary runs")
            .status;
        assert!(!status.success(), "args {args:?} should fail");
    }
}

#[test]
fn cli_output_atomic_and_no_overwrite() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    let dir = std::env::temp_dir().join(format!("pi-parallel-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("pi.txt");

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

    // With --overwrite it succeeds; no partial files are left behind.
    let status = Command::new(bin)
        .args(["100", "--quiet", "--overwrite", "--output"])
        .arg(&out)
        .status()
        .unwrap();
    assert!(status.success());
    let leftovers: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains("partial"))
        .collect();
    assert!(leftovers.is_empty());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn cli_ram_cap_refuses_huge_run() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    // Far beyond any plausible available memory; refused before computing.
    let output = Command::new(bin)
        .args(["100000000000", "--quiet"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("refusing"));
}
