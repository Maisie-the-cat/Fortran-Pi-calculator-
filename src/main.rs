// SPDX-License-Identifier: GPL-3.0-only
//! Command-line interface for the parallel Chudnovsky pi calculator.

use pi_parallel::{available_memory, compute_pi_in_pool, default_threads, estimated_bytes};
use std::fs::OpenOptions;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

const USAGE: &str = "\
Usage: pi_parallel [DIGITS] [--output FILE] [--threads N] [--force] [--overwrite] [--quiet]

Compute pi to DIGITS decimal places (default 10000) with the Chudnovsky
algorithm and parallel binary splitting.

  --output FILE   write digits to FILE (atomically) instead of stdout;
                  refuses to replace an existing file without --overwrite
  --threads N     worker threads, 1-1024 (default: available parallelism)
  --force         run even if the RAM-cap estimate refuses the size
  --overwrite     allow --output to replace an existing file
  --quiet         suppress phase timings on stderr
  --help          show this text";

#[derive(Debug)]
struct Args {
    digits: u64,
    output: Option<PathBuf>,
    threads: usize,
    force: bool,
    overwrite: bool,
    quiet: bool,
}

fn parse_args<I: Iterator<Item = String>>(args: I) -> Result<Args, String> {
    let mut parsed = Args {
        digits: 10_000,
        output: None,
        threads: default_threads(),
        force: false,
        overwrite: false,
        quiet: false,
    };
    let mut seen_digits = false;
    let mut seen_threads = false;
    let mut iter = args.peekable();
    while let Some(arg) = iter.next() {
        match arg.as_str() {
            "--help" | "-h" => return Err(USAGE.to_string()),
            "--force" => set_flag(&mut parsed.force, "--force")?,
            "--overwrite" => set_flag(&mut parsed.overwrite, "--overwrite")?,
            "--quiet" => set_flag(&mut parsed.quiet, "--quiet")?,
            "--output" => {
                if parsed.output.is_some() {
                    return Err("--output given more than once".into());
                }
                let value = iter.next().ok_or("--output needs a file argument")?;
                if value.is_empty() {
                    return Err("--output file must not be empty".into());
                }
                parsed.output = Some(PathBuf::from(value));
            }
            "--threads" => {
                if seen_threads {
                    return Err("--threads given more than once".into());
                }
                seen_threads = true;
                let value = iter.next().ok_or("--threads needs a number")?;
                let n = parse_uint(&value, "--threads")?;
                if !(1..=1024).contains(&n) {
                    return Err(format!("--threads must be 1-1024, got {n}"));
                }
                parsed.threads = n as usize;
            }
            _ if arg.starts_with('-') => return Err(format!("unknown option: {arg}")),
            _ => {
                if seen_digits {
                    return Err("digit count given more than once".into());
                }
                seen_digits = true;
                let n = parse_uint(&arg, "digit count")?;
                if n == 0 {
                    return Err("digit count must be at least 1".into());
                }
                parsed.digits = n;
            }
        }
    }
    Ok(parsed)
}

fn set_flag(flag: &mut bool, name: &str) -> Result<(), String> {
    if *flag {
        return Err(format!("{name} given more than once"));
    }
    *flag = true;
    Ok(())
}

/// Strict unsigned-integer parse: digits only, no sign, no whitespace.
fn parse_uint(text: &str, what: &str) -> Result<u64, String> {
    if text.is_empty() || !text.bytes().all(|b| b.is_ascii_digit()) {
        return Err(format!("{what} must be a whole number, got '{text}'"));
    }
    text.parse::<u64>()
        .map_err(|_| format!("{what} is too large: '{text}'"))
}

/// Write `text` to `path` atomically: a temporary file in the same
/// directory is written, synced, then moved into place. Without
/// `overwrite`, a hard link is used so an existing file (including one
/// created during the computation) is never replaced.
fn write_atomic(path: &Path, text: &str, overwrite: bool) -> io::Result<()> {
    let dir = path.parent().filter(|p| !p.as_os_str().is_empty());
    let dir = dir.unwrap_or_else(|| Path::new("."));
    let file_name = path
        .file_name()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "output has no file name"))?
        .to_string_lossy();
    let mut temp = None;
    for attempt in 0..100 {
        let candidate = dir.join(format!(
            ".{file_name}.partial.{}.{attempt}",
            std::process::id()
        ));
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&candidate)
        {
            Ok(file) => {
                temp = Some((candidate, file));
                break;
            }
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    let (temp_path, mut file) = temp.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::AlreadyExists,
            "could not create a temporary output file",
        )
    })?;
    let result = (|| -> io::Result<()> {
        file.write_all(text.as_bytes())?;
        file.write_all(b"\n")?;
        file.sync_all()?;
        drop(file);
        if overwrite {
            std::fs::rename(&temp_path, path)?;
        } else {
            // link(2) fails if the target exists: no rename race.
            std::fs::hard_link(&temp_path, path)?;
            std::fs::remove_file(&temp_path)?;
        }
        // Sync the directory so the name itself is durable.
        if let Ok(dir_file) = std::fs::File::open(dir) {
            let _ = dir_file.sync_all();
        }
        Ok(())
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&temp_path);
    }
    result
}

fn run(args: Args) -> Result<(), String> {
    if let Some(path) = &args.output {
        if path.exists() && !args.overwrite {
            return Err(format!(
                "{} already exists (use --overwrite to replace it)",
                path.display()
            ));
        }
    }
    if !args.force {
        match available_memory() {
            Some(avail) => {
                let estimate = estimated_bytes(args.digits, args.threads);
                if estimate > avail * 2 / 5 {
                    return Err(format!(
                        "refusing {} digits: estimated {} MiB exceeds 40% of available \
                         memory ({} MiB); use --force to run anyway",
                        args.digits,
                        estimate / (1024 * 1024),
                        avail / (1024 * 1024)
                    ));
                }
            }
            None => {
                if !args.quiet {
                    eprintln!("warning: /proc/meminfo unavailable, RAM cap not applied");
                }
            }
        }
    }

    let total = Instant::now();
    let result = compute_pi_in_pool(args.digits, args.threads);
    match &args.output {
        Some(path) => write_atomic(path, &result.text, args.overwrite)
            .map_err(|e| format!("writing {}: {e}", path.display()))?,
        None => {
            let stdout = io::stdout();
            let mut lock = stdout.lock();
            lock.write_all(result.text.as_bytes())
                .and_then(|()| lock.write_all(b"\n"))
                .and_then(|()| lock.flush())
                .map_err(|e| format!("writing stdout: {e}"))?;
        }
    }
    if !args.quiet {
        let t = result.timings;
        eprintln!(
            "digits={} threads={} splitting={:.3}s finalisation={:.3}s \
             conversion={:.3}s total={:.3}s",
            args.digits,
            args.threads,
            t.splitting.as_secs_f64(),
            t.finalisation.as_secs_f64(),
            t.conversion.as_secs_f64(),
            total.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    match parse_args(args.into_iter()).and_then(run) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}
