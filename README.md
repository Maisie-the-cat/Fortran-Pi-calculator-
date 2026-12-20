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
  [rayon](https://docs.rs/rayon) thread pool; the four large merge
  multiplications near the root also run in parallel. Each task owns its
  bignums outright — nothing is shared between threads.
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

On macOS, `brew install gmp` provides GMP; that platform is not
CI-tested. CI runs on Ubuntu 24.04 x86-64 and ARM64.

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
  `--overwrite` is given. Overwriting preserves the old file's
  permissions but not ownership, ACLs, xattrs or hard-link identity,
  and a symlink is replaced itself rather than followed.
- `--threads N` (or `--threads=N`) — worker threads, 1–1024 (default:
  available parallelism, capped at 1024). `--threads 1` is fully
  serial; runs under 50,000 digits are always serial, and larger runs
  cap effective threads at roughly one per 25,000 digits. The timings
  line reports the effective count.
- `--force` — run even if the RAM-cap estimate refuses the size. By
  default a run whose estimated peak memory exceeds 40% of available
  memory is refused. Available memory is the smaller of host
  `MemAvailable` (`/proc/meminfo`) and any cgroup limit. The estimate
  is 8 MiB fixed + 2 MiB per effective thread + digits ×
  (20 + 4·log₂(effective threads)) bytes; measured peak RSS at
  1,000,000 digits was about 19 MiB against a 44 MiB estimate.
- `--quiet` — suppress phase timings on stderr.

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
| 4 | 0.34 s | 0.13 s | 0.11 s | 0.59 s |

(Phase figures are rounded; totals include output writing.)

Serial and parallel output are byte-identical. Finalisation (square
root and division) and decimal conversion are single GMP calls and remain
serial, which bounds the parallel speedup at large digit counts.

## Verification

`cargo test --release` runs:

- known digits at 100 / 1,000 / 10,000 places against a fixture generated
  independently with mpmath;
- serial vs parallel (4 and 3 threads) full-output equality at 100,000
  digits, above the serial threshold so the parallel paths genuinely run;
- CLI rejection cases (including the digit ceiling), help/version,
  atomic output / no-overwrite behaviour, output preflight failure,
  and unit tests of the RAM-cap decision, effective-thread capping and
  invalid-input errors. The RAM-cap test is deterministic: it checks
  the decision function directly rather than requesting a huge run.

CI additionally runs `cargo fmt --check` and
`cargo clippy --locked -- -D warnings`, a 100,000-digit smoke test
checked against the fixture prefix, an ARM64 job, and a Rust 1.85
MSRV job. Dependabot watches Cargo and GitHub Actions weekly.

## Limits

- Verified to 1,000,000 digits; larger runs are unverified.
- Guard-digit truncation is standard practice, not a formal proof.
- The RAM cap is an estimate, not a guarantee; `--force` runs can still
  exhaust memory, and GMP aborts on allocation failure.
- Linux (x86-64 and ARM64) is the tested platform. Elsewhere the RAM
  cap may be unavailable, in which case a warning is printed even
  with `--quiet`.

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
