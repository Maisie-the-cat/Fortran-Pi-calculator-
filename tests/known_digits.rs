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
        // create_dir (not create_dir_all): a collision with a stale
        // directory must not silently reuse and then delete it.
        for attempt in 0..100 {
            let dir = std::env::temp_dir().join(format!(
                "pi-parallel-test-{}-{nanos}-{attempt}",
                std::process::id()
            ));
            match std::fs::create_dir(&dir) {
                Ok(()) => return Self(dir),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => panic!("creating temp dir: {e}"),
            }
        }
        panic!("could not create a unique temp dir")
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
    assert_eq!(
        parallel.effective_threads(),
        4.min(pi_parallel::default_threads())
    );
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
    let dir = TempDir::new();
    let missing = dir.0.join("no-such-subdir/pi.txt");
    let output = Command::new(bin)
        .args(["1000000", "--quiet", "--output"])
        .arg(&missing)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert_eq!(output.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&output.stderr).contains("preparing"));
}

#[test]
fn cli_digits_one_and_separator() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    let output = Command::new(bin)
        .args(["--quiet", "--", "1"])
        .output()
        .unwrap();
    assert!(output.status.success());
    assert_eq!(String::from_utf8_lossy(&output.stdout), "3.1\n");
    // --help combined with other arguments is a usage error now.
    for args in [
        vec!["--force", "--help"],
        vec!["--output", "--force"],
        vec!["100", "--version"],
    ] {
        let output = Command::new(bin).args(&args).output().unwrap();
        assert_eq!(output.status.code(), Some(2), "args {args:?}");
    }
    // Control characters in echoed arguments are escaped.
    let output = Command::new(bin).arg("--bogus\u{1b}[31m").output().unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains('\u{1b}'), "raw escape leaked: {stderr}");
}

#[test]
fn cli_output_directory_and_dangling_symlink_refused_at_preflight() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    let dir = TempDir::new();
    // Directory target with --overwrite: refused in preparation.
    let output = Command::new(bin)
        .args(["100000", "--quiet", "--overwrite", "--output"])
        .arg(&dir.0)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&output.stderr).contains("preparing"));
    // Dangling symlink without --overwrite: counts as existing.
    #[cfg(unix)]
    {
        let link = dir.0.join("dangling.txt");
        std::os::unix::fs::symlink(dir.0.join("no-such-target"), &link).unwrap();
        let output = Command::new(bin)
            .args(["100000", "--quiet", "--output"])
            .arg(&link)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&output.stderr).contains("preparing"));
    }
}

#[test]
fn cli_overwrite_preserves_permissions_without_special_bits() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    let dir = TempDir::new();
    let out = dir.0.join("pi.txt");
    std::fs::write(&out, "old\n").unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&out, std::fs::Permissions::from_mode(0o4600)).unwrap();
    }
    let status = Command::new(bin)
        .args(["100", "--quiet", "--overwrite", "--output"])
        .arg(&out)
        .status()
        .unwrap();
    assert!(status.success());
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = std::fs::metadata(&out).unwrap().permissions().mode();
        assert_eq!(mode & 0o777, 0o600, "0600 preserved, got {mode:o}");
        assert_eq!(mode & 0o7000, 0, "special bits stripped, got {mode:o}");
    }
}

#[test]
fn cli_long_filename_and_non_utf8_path() {
    let bin = env!("CARGO_BIN_EXE_pi_parallel");
    let dir = TempDir::new();
    // 250-byte filename: legal, and the short temp name must not refuse it.
    let out = dir.0.join("a".repeat(250));
    let status = Command::new(bin)
        .args(["100", "--quiet", "--output"])
        .arg(&out)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(out.exists());
    // Non-UTF-8 output path works via --output with OsString value.
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStringExt;
        let name = std::ffi::OsString::from_vec(vec![b'p', b'i', 0xff, b'.', b't', b'x', b't']);
        let out2 = dir.0.join(&name);
        let status = Command::new(bin)
            .args(["100", "--quiet", "--output"])
            .arg(&out2)
            .status()
            .unwrap();
        assert!(status.success());
        assert!(out2.exists());
    }
}
