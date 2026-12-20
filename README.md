# Parallel Pi Calculator

A Fortran program that computes π (pi) to a requested number of
decimal places using the **Chudnovsky algorithm** with **binary
splitting**, arbitrary-precision arithmetic from **GMP**, and
**OpenMP tasks** for parallelism.

## Usage

```sh
make
./pi_parallel                 # 10,000 decimal places (default)
./pi_parallel 100000          # 100,000 decimal places
./pi_parallel 1000000 --output pi.txt --threads 8
OMP_NUM_THREADS=4 ./pi_parallel 50000
```

Digits are written to stdout (or `--output FILE`) as `3.1415...`;
phase timings (binary splitting, square root + final division,
decimal conversion, output) go to stderr. `--quiet` suppresses them.
`--output` writes to a temporary file beside the target and renames
it into place only on success, so a failed run never destroys an
existing result. Below 50,000 digits the calculation runs serially,
where task overhead exceeds the gain.

| Option | Meaning |
|--------|---------|
| `digits` | Decimal places to compute (default 10,000) |
| `--output FILE`, `-o FILE` | Write digits to FILE instead of stdout |
| `--threads N` | OpenMP thread count (default: `OMP_NUM_THREADS` or core count) |
| `--force` | Override the RAM-aware digit cap |
| `--overwrite` | Replace an existing `--output` file (refused otherwise) |
| `--quiet` | Suppress timings |
| `--help`, `-h` | Usage text |

## RAM-aware cap

The program reads `MemAvailable` from `/proc/meminfo` and refuses
digit counts estimated to need more than 40% of available memory,
at a conservative estimate of 40+ bytes per digit (scaled up
for very large requests and with thread count, since concurrent
subtrees and merge workspace grow peak memory) covering the
P/Q/T tree, merge temporaries, the square root, the final division
and decimal conversion. `--force` overrides the cap. On systems
without `/proc/meminfo` a warning is printed and no cap is applied.

Note that "as many digits as fit in RAM" is not the default: free
memory is not the same as safely available memory, and a run that
starts swapping or is OOM-killed produces nothing. Ask for the
digit count you want; the cap is a guard rail, not a target.

## Algorithm

The Chudnovsky series converges at about **14.181647462 digits per
term**. Binary splitting evaluates the series as a divide-and-conquer
tree of (P, Q, T) triples:

- leaf `a = 0`: `P = Q = 1`, `T = 13591409`
- leaf `a > 0`: `P = (6a-5)(2a-1)(6a-1)`,
  `Q = a³ · 640320³/24`, `T = (-1)^a · P · (13591409 + 545140134a)`
- merge: `P = P₁P₂`, `Q = Q₁Q₂`, `T = Q₂T₁ + P₁T₂`

Then `π = 426880·√10005·Q/T`, evaluated in integers with 50 guard
digits that are truncated away. That makes a last-digit error
practically impossible (it would need a run of about 50 9s/0s in π
at the truncation point) and is verified against known digits, but
it is standard practice rather than a proof at arbitrary sizes.

OpenMP tasks are spawned only above a grain size scaled to the
problem and thread count, the split point is weighted (right terms
have larger operands), the four independent merge multiplications
near the root (top two levels only) run as tasks, and tasks are spawned only
down to a depth based on the thread count, so small runs do not
pay task-scheduling overhead and large runs do not create far more
tasks than threads. Individual GMP multiplications are
single-threaded, so the largest merges near the root of the tree are
a serial bottleneck: expect sub-linear speedup, especially at
moderate digit counts where decimal conversion also matters.

## Building

Dependencies: gfortran with OpenMP, and GMP (`libgmp-dev` on
Debian/Ubuntu).

```sh
sudo apt-get install gfortran libgmp-dev
make            # or: gfortran -O2 -fopenmp -o pi_parallel pi_parallel.f90 -lgmp
make test       # known-digit tests, serial and parallel
```

The GMP interface declares `mpz_t` as a `bind(c)` type mirroring
GMP's `__mpz_struct` layout (two `int`s and a pointer). GMP provides
no Fortran binding, so this is ABI-dependent; it is correct for the
usual Linux builds where `mp_size_t` is `int` and C `unsigned long`
is 64-bit (LP64); it is not portable to LLP64/Windows, where
`unsigned long` is 32-bit.

## Verification

`make test` checks 100, 1,000 and 10,000 decimal places against a
fixture generated independently with mpmath, at 1 and 4 threads,
checks serial and parallel output are byte-identical, and checks
`--output` and invalid-input handling. CI builds with
`-Wall -Wextra -Werror`, runs the tests, and smoke-tests a
100,000-digit run.

Measured on the development VM (4 vCPUs, gfortran 13.3, GMP 6.3):

| Digits | Threads | Total | Binary splitting | Peak RSS |
|--------|---------|-------|------------------|----------|
| 100,000 | 1 | 0.034 s | 0.020 s | ~11 MiB |
| 100,000 | 4 | 0.033 s | 0.018 s | ~12 MiB |
| 1,000,000 | 1 | 0.669 s | 0.434 s | ~14 MiB |
| 1,000,000 | 4 | 0.555 s | 0.295 s | ~18 MiB |

Serial and parallel output were byte-identical at both sizes, and
the 100,000-digit output matched mpmath independently. Parallel
speedup is modest, as expected: the largest GMP merges, the square
root/division and decimal conversion are serial. Runs beyond
1,000,000 digits have not been verified here; the RAM cap estimate
(40+ bytes/digit) is deliberately far above the measured peak
(~18 bytes/digit at 1,000,000 digits including runtime overhead,
though bytes/digit may grow mildly at much larger sizes as tree
depth and conversion workspace increase, which the scaled estimate
allows for), so the cap is a conservative guard rail rather than a
tight bound. A `--force` run that exhausts memory will abort in
GMP/Fortran allocation rather than fail cleanly.

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
