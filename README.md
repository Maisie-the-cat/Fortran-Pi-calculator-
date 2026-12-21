# Parallel Pi Calculator (Rust)

Computes pi to a requested number of decimal places using the Chudnovsky
algorithm with parallel binary splitting, written in Rust.

This repository previously held a Fortran implementation; it was replaced
by this Rust version in December 2026. The repository name is historical.

## How it works

- **Algorithm:** Chudnovsky series (about 14.18 digits per term) combined
  with the classic P/Q/T binary-splitting recurrence, 50 guard digits
  computed and truncated.
- **Parallelism:** independent subtrees of the splitting tree run on a
  [rayon](https://docs.rs/rayon) thread pool; merge multiplications
  also run in parallel when operands exceed 256 Kibit (at any depth,
  not only near the root). Each task owns its bignums outright;
  parallel merge products only read the same operands concurrently,
  which GMP permits — nothing is shared mutably.
- **Bignums:** [rug](https://docs.rs/rug), a safe Rust interface to GMP,
  using the system GMP library. GMP was chosen over a pure-Rust bignum so
  the large multiplications, square root, division and decimal conversion
  stay at the performance level of the previous Fortran version, which
  also used GMP. Only rug's integer feature is enabled; MPFR/MPC are not
  required.

## Build

Requires Rust 1.85 or later (the locked `rug` requires it; CI tests
that MSRV) and the GMP development library:

```bash
sudo apt-get install libgmp-dev   # Debian/Ubuntu
cargo build --locked --release
```

On macOS, `brew install gmp` provides GMP. A macOS 14 CI job is
included, but GitHub cancelled it immediately with no runner
assigned on repeated attempts in December 2026, so macOS remains
unverified until a runner is assigned and the job passes. Windows
is likewise untested (system GMP there is not straightforward).
The passing CI jobs run on Ubuntu 24.04 x86-64 and ARM64.

## Usage

```bash
./target/release/pi_parallel [DIGITS] [--output FILE] [--threads N]
                             [--force] [--overwrite] [--quiet]
```

- `DIGITS` — decimal places to compute (default 10000, maximum
  1,000,000,000; larger requests are refused cleanly, and `--force`
  does not bypass the ceiling).
- `--output FILE` (or `--output=FILE`) — write to a file instead of
  stdout. The temporary file is created before computing, so unwritable
  paths fail immediately; the write is atomic (sync, then link/rename
  into place) and refuses to replace an existing file unless
  `--overwrite` is given. Directory targets and dangling symlinks
  are refused during preparation, before computing. Overwriting
  preserves the old file's permission bits (never setuid/setgid/
  sticky; failure to preserve is an error) but not ownership, ACLs,
  xattrs or hard-link identity, and a symlink is replaced itself
  rather than followed.
- `--threads N` (or `--threads=N`) — worker threads, 1–1024 (default:
  available parallelism, capped at 1024). `--threads 1` is fully
  serial; runs under 50,000 digits are always serial, and larger runs
  cap effective threads at roughly one per 25,000 digits and at the
  machine's actual parallelism, so `--threads 1024` on a 4-core
  machine uses 4. The timings line reports the effective count.
- `--force` — run even if the RAM-cap estimate refuses the size. By
  default a run whose estimated peak memory exceeds 40% of available
  memory is refused. Available memory is the smaller of host
  `MemAvailable` (`/proc/meminfo`) and the tightest cgroup limit on
  the process's own cgroup path and its ancestors (v2 or v1), so a
  nested container limit is honoured. The estimate is 4 MiB fixed +
  512 KiB per effective thread + digits ×
  (14 + 2·ceil(log₂(effective threads))) bytes — about 24 MiB at
  1,000,000 digits on 4 threads, against about 19 MiB measured peak
  RSS.
- `--quiet` — suppress phase timings on stderr.
- `--help` / `--version` — must be used alone. `--` stops option
  parsing; the following argument is the digit count.

Examples:

```bash
./target/release/pi_parallel 1000
./target/release/pi_parallel 1000000 --threads 4 --output pi-1m.txt
```

## Measured performance

On the development VM (shared vCPUs, release build), 1,000,000 digits:

| Threads | Splitting | Finalisation | Conversion | Total |
|--------:|----------:|-------------:|-----------:|------:|
| 1 | 0.43 s | 0.13 s | 0.11 s | 0.67 s |
| 4 | 0.32 s | 0.13 s | 0.11 s | 0.56 s |

(Phase figures are rounded and cover computation only; totals also
include preflight, pool construction and output writing, so phases
need not sum to the total. Peak RSS about 19 MiB.)

Serial and parallel output are byte-identical. Finalisation (square
root and division) and decimal conversion are single GMP calls and remain
serial, which bounds the parallel speedup at large digit counts.

## Verification

`cargo test --locked --release` runs:

- known digits at 100 / 1,000 / 10,000 places against a fixture generated
  independently with mpmath;
- serial vs parallel (4 and 3 threads) full-output equality at 100,000
  digits, above the serial threshold so the parallel paths genuinely run;
- CLI rejection cases (including the digit ceiling), help/version,
  atomic output / no-overwrite behaviour, output preflight failure
  (missing directory, directory target, dangling symlink),
  permission preservation without special bits, long and non-UTF-8
  output paths, digits=1, and unit tests of the RAM-cap decision,
  cgroup parsing/nested limits, effective-thread capping and
  invalid-input errors. The RAM-cap test is deterministic: it checks
  the decision function directly rather than requesting a huge run.

CI additionally runs `cargo fmt --check` (cargo fmt takes no
`--locked` flag; every other cargo step uses it) and
`cargo clippy --locked --release --all-targets -- -D warnings`, a
100,000-digit smoke test checked against the fixture prefix, ARM64
a Rust 1.85 MSRV job (clippy and tests), and
`cargo audit` against the locked dependencies. Dependabot watches
Cargo and GitHub Actions weekly.

## Limits

- Verified to 1,000,000 digits; larger runs are unverified.
- Guard-digit truncation is standard practice, not a formal proof.
- The RAM cap is an estimate, not a guarantee; `--force` runs can still
  exhaust memory, and GMP aborts on allocation failure.
- Linux (x86-64 and ARM64) is CI-tested; macOS and Windows are not
  (see Build above for the cancelled macOS job).
  Where available memory cannot be determined the RAM cap is not
  applied and a warning is printed even with `--quiet`.

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
