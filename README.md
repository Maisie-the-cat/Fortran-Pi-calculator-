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

Requires a Rust toolchain and the GMP development library:

```bash
sudo apt-get install libgmp-dev   # Debian/Ubuntu
cargo build --release
```

## Usage

```bash
./target/release/pi_parallel [DIGITS] [--output FILE] [--threads N]
                             [--force] [--overwrite] [--quiet]
```

- `DIGITS` — decimal places to compute (default 10000).
- `--output FILE` — write to a file instead of stdout. The write is
  atomic (temporary file, sync, then link/rename into place) and refuses
  to replace an existing file unless `--overwrite` is given.
- `--threads N` — worker threads, 1–1024 (default: available
  parallelism). `--threads 1` is fully serial.
- `--force` — run even if the RAM-cap estimate refuses the size. By
  default a run whose estimated peak memory exceeds 40% of available
  memory (`/proc/meminfo`) is refused.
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
| 1 | 0.44 s | 0.13 s | 0.11 s | 0.68 s |
| 4 | 0.30 s | 0.14 s | 0.11 s | 0.54 s |

Serial and parallel output are byte-identical. Finalisation (square
root and division) and decimal conversion are single GMP calls and remain
serial, which bounds the parallel speedup at large digit counts.

## Verification

`cargo test --release` runs:

- known digits at 100 / 1,000 / 10,000 places against a fixture generated
  independently with mpmath;
- serial vs parallel (4 and 3 threads) full-output equality at 100,000
  digits, above the serial threshold so the parallel paths genuinely run;
- CLI rejection cases, atomic output / no-overwrite behaviour, and the
  RAM-cap refusal.

CI additionally runs `cargo fmt --check` and
`cargo clippy -- -D warnings`, plus a 100,000-digit smoke test checked
against the fixture prefix.

## Limits

- Verified to 1,000,000 digits; larger runs are unverified.
- Guard-digit truncation is standard practice, not a formal proof.
- The RAM cap is an estimate, not a guarantee; `--force` runs can still
  exhaust memory, and GMP aborts on allocation failure.
- Linux is the tested platform (the RAM cap reads `/proc/meminfo` and
  warns if it is unavailable).

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
