// SPDX-License-Identifier: GPL-3.0-only
//! Command-line interface for the parallel Chudnovsky pi calculator.

use pi_parallel::{
    available_memory, compute_pi, default_threads, ram_cap_decision, RamCap, MAX_DIGITS,
    MAX_THREADS,
};
use std::ffi::OsString;
use std::fs::{File, OpenOptions};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

const USAGE: &str = "\
Usage: pi_parallel [DIGITS] [--output FILE] [--threads N] [--force] [--overwrite] [--quiet]

Compute pi to DIGITS decimal places (default 10000, maximum 1000000000)
with the Chudnovsky algorithm and parallel binary splitting.

  --output FILE   write digits to FILE (atomically) instead of stdout;
                  refuses to replace an existing file without --overwrite.
                  Also accepted as --output=FILE.
  --threads N     worker threads, 1-1024 (default: available parallelism).
                  Also accepted as --threads=N. Small runs use fewer.
  --force         run even if the RAM-cap estimate refuses the size
                  (does not bypass the digit ceiling)
  --overwrite     allow --output to replace an existing file
  --quiet         suppress phase timings on stderr
  --version       show version (must be used alone)
  --help          show this text (must be used alone)
  --              stop option parsing; following argument is DIGITS";

#[derive(Debug)]
struct Args {
    digits: u64,
    output: Option<PathBuf>,
    threads: usize,
    force: bool,
    overwrite: bool,
    quiet: bool,
}

enum Parsed {
    Run(Box<Args>),
    Help,
    Version,
}

/// Usage error (exit code 2) versus runtime error (exit code 1).
struct Failure {
    message: String,
    usage: bool,
}

fn usage_err(message: impl Into<String>) -> Failure {
    Failure {
        message: message.into(),
        usage: true,
    }
}

fn runtime_err(message: impl Into<String>) -> Failure {
    Failure {
        message: message.into(),
        usage: false,
    }
}

/// Escape control characters in user-supplied text before echoing it
/// to a terminal or log, so ANSI escapes/newlines cannot spoof output.
fn sanitise(text: &str) -> String {
    text.chars()
        .flat_map(|c| {
            if c.is_control() {
                format!("\\u{{{:04x}}}", c as u32)
                    .chars()
                    .collect::<Vec<_>>()
            } else {
                vec![c]
            }
        })
        .collect()
}

fn parse_args<I: Iterator<Item = OsString>>(args: I) -> Result<Parsed, Failure> {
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
    let mut want_help = false;
    let mut want_version = false;
    let mut options_done = false;
    let mut iter = args.peekable();
    while let Some(arg) = iter.next() {
        // Non-UTF-8 arguments are only valid as an --output value, which
        // is consumed separately below; anything else is a clean error,
        // not a panic.
        if options_done {
            let text = arg
                .to_str()
                .ok_or_else(|| usage_err("digit count is not valid UTF-8"))?;
            if seen_digits {
                return Err(usage_err("digit count given more than once"));
            }
            seen_digits = true;
            let n = parse_uint(text, "digit count")?;
            if n == 0 || n > MAX_DIGITS {
                return Err(usage_err(format!(
                    "digit count must be 1-{MAX_DIGITS}, got {n}"
                )));
            }
            parsed.digits = n;
            continue;
        }
        let Some(text) = arg.to_str() else {
            return Err(usage_err(format!(
                "argument is not valid UTF-8: {}",
                sanitise(&Path::new(&arg).display().to_string())
            )));
        };
        match text {
            "--" => options_done = true,
            "--help" | "-h" => {
                if want_help {
                    return Err(usage_err("--help given more than once"));
                }
                want_help = true;
            }
            "--version" | "-V" => {
                if want_version {
                    return Err(usage_err("--version given more than once"));
                }
                want_version = true;
            }
            "--force" => set_flag(&mut parsed.force, "--force")?,
            "--overwrite" => set_flag(&mut parsed.overwrite, "--overwrite")?,
            "--quiet" => set_flag(&mut parsed.quiet, "--quiet")?,
            "--output" => {
                if parsed.output.is_some() {
                    return Err(usage_err("--output given more than once"));
                }
                let value = iter
                    .next()
                    .ok_or_else(|| usage_err("--output needs a file argument"))?;
                if value.is_empty() {
                    return Err(usage_err("--output file must not be empty"));
                }
                if value.to_str().is_some_and(|v| v.starts_with("--")) {
                    return Err(usage_err(
                        "--output value looks like an option; use --output=FILE for such names",
                    ));
                }
                parsed.output = Some(PathBuf::from(value));
            }
            "--threads" => {
                let value = iter
                    .next()
                    .ok_or_else(|| usage_err("--threads needs a number"))?;
                let value = value
                    .to_str()
                    .ok_or_else(|| usage_err("--threads value is not valid UTF-8"))?;
                set_threads(&mut parsed, &mut seen_threads, value)?;
            }
            _ if text.starts_with("--output=") => {
                if parsed.output.is_some() {
                    return Err(usage_err("--output given more than once"));
                }
                let value = &text["--output=".len()..];
                if value.is_empty() {
                    return Err(usage_err("--output file must not be empty"));
                }
                parsed.output = Some(PathBuf::from(value));
            }
            _ if text.starts_with("--threads=") => {
                set_threads(&mut parsed, &mut seen_threads, &text["--threads=".len()..])?;
            }
            _ if text.starts_with('-') => {
                return Err(usage_err(format!("unknown option: {}", sanitise(text))));
            }
            _ => {
                if seen_digits {
                    return Err(usage_err("digit count given more than once"));
                }
                seen_digits = true;
                let n = parse_uint(text, "digit count")?;
                if n == 0 || n > MAX_DIGITS {
                    return Err(usage_err(format!(
                        "digit count must be 1-{MAX_DIGITS}, got {n}"
                    )));
                }
                parsed.digits = n;
            }
        }
    }
    if parsed.overwrite && parsed.output.is_none() {
        return Err(usage_err("--overwrite has no effect without --output"));
    }
    if want_help || want_version {
        let combined = seen_digits
            || seen_threads
            || parsed.output.is_some()
            || parsed.force
            || parsed.overwrite
            || parsed.quiet
            || (want_help && want_version);
        if combined {
            return Err(usage_err("--help/--version must be used alone"));
        }
        return Ok(if want_help {
            Parsed::Help
        } else {
            Parsed::Version
        });
    }
    Ok(Parsed::Run(Box::new(parsed)))
}

fn set_threads(parsed: &mut Args, seen: &mut bool, value: &str) -> Result<(), Failure> {
    if *seen {
        return Err(usage_err("--threads given more than once"));
    }
    *seen = true;
    let n = parse_uint(value, "--threads")?;
    if n == 0 || n > MAX_THREADS as u64 {
        return Err(usage_err(format!(
            "--threads must be 1-{MAX_THREADS}, got {n}"
        )));
    }
    parsed.threads = n as usize;
    Ok(())
}

fn set_flag(flag: &mut bool, name: &str) -> Result<(), Failure> {
    if *flag {
        return Err(usage_err(format!("{name} given more than once")));
    }
    *flag = true;
    Ok(())
}

/// Strict unsigned-integer parse: digits only, no sign, no whitespace.
fn parse_uint(text: &str, what: &str) -> Result<u64, Failure> {
    if text.is_empty() || !text.bytes().all(|b| b.is_ascii_digit()) {
        return Err(usage_err(format!(
            "{what} must be a whole number, got '{}'",
            sanitise(text)
        )));
    }
    text.parse::<u64>()
        .map_err(|_| usage_err(format!("{what} is too large: '{}'", sanitise(text))))
}

/// An atomic output file prepared *before* computing, so unwritable
/// directories, overlong names and similar failures surface immediately
/// instead of after a long run. Dropping without committing removes the
/// temporary file.
struct AtomicOutput {
    target: PathBuf,
    dir: PathBuf,
    temp_path: PathBuf,
    file: Option<File>,
    overwrite: bool,
    committed: bool,
}

impl AtomicOutput {
    fn prepare(path: &Path, overwrite: bool) -> io::Result<Self> {
        // symlink_metadata does not follow links: a dangling symlink
        // counts as existing (it would otherwise fail only at commit),
        // and a directory target is refused now, not after computing.
        match std::fs::symlink_metadata(path) {
            Ok(meta) => {
                if meta.is_dir() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("{} is a directory", path.display()),
                    ));
                }
                if !overwrite {
                    return Err(io::Error::new(
                        io::ErrorKind::AlreadyExists,
                        format!(
                            "{} already exists (use --overwrite to replace it)",
                            path.display()
                        ),
                    ));
                }
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => return Err(e),
        }
        let dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."))
            .to_path_buf();
        if path.file_name().is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "output has no file name",
            ));
        }
        // Short fixed temp name (not derived from the target name), so
        // a legal 255-byte target filename is not falsely refused by
        // the temp name exceeding the limit.
        let mut temp = None;
        for attempt in 0..100 {
            let candidate = dir.join(format!(".pi-partial.{}.{attempt}", std::process::id()));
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
        let (temp_path, file) = temp.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::AlreadyExists,
                "could not create a temporary output file",
            )
        })?;
        // Preserve the existing file's permission bits when overwriting
        // a regular file, so a 0600 result does not become
        // world-readable. Failure is an error, not silent. Setuid,
        // setgid and sticky bits are never carried over. Ownership,
        // ACLs, xattrs and hard-link identity are not preserved; a
        // symlink is replaced itself rather than followed.
        if overwrite {
            if let Ok(meta) = std::fs::symlink_metadata(path) {
                if meta.is_file() {
                    let mut perms = meta.permissions();
                    #[cfg(unix)]
                    {
                        use std::os::unix::fs::PermissionsExt;
                        perms = std::fs::Permissions::from_mode(perms.mode() & 0o777);
                    }
                    if let Err(e) = file.set_permissions(perms) {
                        let _ = std::fs::remove_file(&temp_path);
                        return Err(io::Error::new(
                            e.kind(),
                            format!("could not preserve permissions of {}: {e}", path.display()),
                        ));
                    }
                }
            }
        }
        Ok(Self {
            target: path.to_path_buf(),
            dir,
            temp_path,
            file: Some(file),
            overwrite,
            committed: false,
        })
    }

    fn commit(mut self, text: &str) -> io::Result<()> {
        let mut file = self.file.take().expect("file present until commit");
        file.write_all(text.as_bytes())?;
        file.write_all(b"\n")?;
        file.sync_all()?;
        drop(file);
        if self.overwrite {
            std::fs::rename(&self.temp_path, &self.target)?;
        } else {
            // link(2) fails if the target exists: no rename race.
            match std::fs::hard_link(&self.temp_path, &self.target) {
                Ok(()) => {
                    // The result is in place; a failure to remove the
                    // temporary name is not a failure of the write.
                    let _ = std::fs::remove_file(&self.temp_path);
                }
                Err(e) if hard_link_unsupported(&e) => {
                    // Filesystems without hard links (FAT, some network
                    // mounts): fall back to rename after re-checking that
                    // the target still does not exist.
                    if std::fs::symlink_metadata(&self.target).is_ok() {
                        return Err(io::Error::new(
                            io::ErrorKind::AlreadyExists,
                            format!("{} already exists", self.target.display()),
                        ));
                    }
                    std::fs::rename(&self.temp_path, &self.target)?;
                }
                Err(e) => return Err(e),
            }
        }
        self.committed = true;
        // Sync the directory so the name itself is durable. Some
        // filesystems cannot sync directories; that alone is not an
        // error, anything else is reported (the file is in place, but
        // durability is unconfirmed).
        match File::open(&self.dir).and_then(|d| d.sync_all()) {
            Ok(()) => Ok(()),
            Err(e)
                if matches!(
                    e.kind(),
                    io::ErrorKind::Unsupported | io::ErrorKind::InvalidInput
                ) =>
            {
                Ok(())
            }
            Err(e) => Err(io::Error::new(
                e.kind(),
                format!(
                    "{} written, but syncing its directory failed: {e}",
                    self.target.display()
                ),
            )),
        }
    }
}

impl Drop for AtomicOutput {
    fn drop(&mut self) {
        if !self.committed {
            let _ = std::fs::remove_file(&self.temp_path);
        }
    }
}

fn hard_link_unsupported(e: &io::Error) -> bool {
    // EPERM, EXDEV, ENOSYS, EOPNOTSUPP on Linux.
    matches!(e.raw_os_error(), Some(1 | 18 | 38 | 95)) || e.kind() == io::ErrorKind::Unsupported
}

fn run(args: Args) -> Result<(), Failure> {
    // Total includes preflight, RAM-cap check, pool construction and
    // output writing; the phase figures cover computation only, so
    // they need not sum to the total.
    let total = Instant::now();
    // Preflight the output before computing anything.
    let output = match &args.output {
        Some(path) => Some(
            AtomicOutput::prepare(path, args.overwrite)
                .map_err(|e| runtime_err(format!("preparing {}: {e}", path.display())))?,
        ),
        None => None,
    };
    if !args.force {
        match ram_cap_decision(args.digits, args.threads, available_memory()) {
            RamCap::Allow => {}
            RamCap::Refuse {
                estimate,
                available,
            } => {
                return Err(runtime_err(format!(
                    "refusing {} digits: estimated {} MiB exceeds 40% of available \
                     memory ({} MiB); use --force to run anyway",
                    args.digits,
                    estimate / (1024 * 1024),
                    available / (1024 * 1024)
                )));
            }
            RamCap::Unavailable => {
                // Safety-relevant: not suppressed by --quiet.
                eprintln!("warning: available memory unknown, RAM cap not applied");
            }
        }
    }

    let result = compute_pi(args.digits, args.threads).map_err(|e| runtime_err(e.to_string()))?;
    match output {
        Some(out) => {
            let target = out.target.clone();
            out.commit(result.text())
                .map_err(|e| runtime_err(format!("writing {}: {e}", target.display())))?;
        }
        None => {
            let stdout = io::stdout();
            let mut lock = stdout.lock();
            lock.write_all(result.text().as_bytes())
                .and_then(|()| lock.write_all(b"\n"))
                .and_then(|()| lock.flush())
                .map_err(|e| runtime_err(format!("writing stdout: {e}")))?;
        }
    }
    if !args.quiet {
        let t = result.timings();
        eprintln!(
            "digits={} threads={} (effective {}) splitting={:.3}s finalisation={:.3}s \
             conversion={:.3}s total={:.3}s",
            args.digits,
            args.threads,
            result.effective_threads(),
            t.splitting().as_secs_f64(),
            t.finalisation().as_secs_f64(),
            t.conversion().as_secs_f64(),
            total.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

fn main() -> ExitCode {
    let parsed = parse_args(std::env::args_os().skip(1));
    match parsed {
        Ok(Parsed::Help) => {
            println!("{USAGE}");
            ExitCode::SUCCESS
        }
        Ok(Parsed::Version) => {
            println!("pi_parallel {}", env!("CARGO_PKG_VERSION"));
            ExitCode::SUCCESS
        }
        Ok(Parsed::Run(args)) => match run(*args) {
            Ok(()) => ExitCode::SUCCESS,
            Err(f) => {
                eprintln!("error: {}", f.message);
                ExitCode::from(if f.usage { 2 } else { 1 })
            }
        },
        Err(f) => {
            eprintln!("error: {}\n\n{USAGE}", f.message);
            ExitCode::from(2)
        }
    }
}
