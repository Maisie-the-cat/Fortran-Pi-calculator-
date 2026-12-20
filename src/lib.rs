// SPDX-License-Identifier: GPL-3.0-only
//! Parallel Chudnovsky pi calculation via binary splitting.
//!
//! The series terms are combined with the classic P/Q/T binary-splitting
//! recurrence. Independent subtrees run in parallel on a rayon thread pool;
//! each task owns its [`Integer`] values outright, so no bignum is ever
//! shared mutably between threads (parallel merge products only read the
//! same operands concurrently, which GMP permits).

use rug::{ops::PowAssign, Integer};
use std::fmt;
use std::time::{Duration, Instant};

/// Guard digits computed beyond the requested count and then truncated.
/// Fifty guard digits make a last-digit error from the accumulated floor
/// operations practically impossible at any feasible size, though this is
/// standard practice rather than a formal proof (no Ziv loop).
pub const GUARD_DIGITS: u64 = 50;

/// Hard ceiling on requested digits. Beyond this the exponent and length
/// arithmetic would need wider types and the memory required (tens of
/// gigabytes) is beyond what this calculator targets; requests above the
/// ceiling fail cleanly instead of overflowing. `--force` in the CLI does
/// not bypass this ceiling.
pub const MAX_DIGITS: u64 = 1_000_000_000;

/// Maximum worker threads accepted.
pub const MAX_THREADS: usize = 1024;

/// Below this many digits the computation is forced serial: task overhead
/// exceeds any parallel gain (measured crossover is well above 10,000
/// digits and below 100,000 on the development VM).
pub const SERIAL_THRESHOLD_DIGITS: u64 = 50_000;

/// Decimal digits contributed by each Chudnovsky term.
const DIGITS_PER_TERM: f64 = 14.181_647_462_725_477;

/// Ranges of at most this many terms are evaluated sequentially, merging
/// pairwise so operand sizes stay balanced within the range.
const LEAF_TERMS: u64 = 32;

/// Merge products are parallelised only when operands exceed this many
/// significant bits, so small merges do not pay task overhead and large
/// merges below the top levels still benefit.
const PARALLEL_MERGE_MIN_BITS: u32 = 262_144;

/// Errors returned instead of panicking on invalid input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PiError {
    /// Digit count was zero or above [`MAX_DIGITS`].
    InvalidDigits(u64),
    /// Thread count was zero or above [`MAX_THREADS`].
    InvalidThreads(usize),
    /// The rayon thread pool could not be built.
    ThreadPool(String),
    /// Internal consistency check failed (should not happen).
    Internal(String),
}

impl fmt::Display for PiError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PiError::InvalidDigits(n) => {
                write!(f, "digit count must be 1-{MAX_DIGITS}, got {n}")
            }
            PiError::InvalidThreads(n) => {
                write!(f, "thread count must be 1-{MAX_THREADS}, got {n}")
            }
            PiError::ThreadPool(e) => write!(f, "failed to build thread pool: {e}"),
            PiError::Internal(e) => write!(f, "internal error: {e}"),
        }
    }
}

impl std::error::Error for PiError {}

/// Phase timings for one computation.
#[derive(Debug, Clone, Copy, Default)]
pub struct Timings {
    splitting: Duration,
    finalisation: Duration,
    conversion: Duration,
}

impl Timings {
    pub fn splitting(&self) -> Duration {
        self.splitting
    }
    pub fn finalisation(&self) -> Duration {
        self.finalisation
    }
    pub fn conversion(&self) -> Duration {
        self.conversion
    }
}

/// Result of a pi computation: the formatted digits and phase timings.
#[derive(Debug)]
pub struct PiResult {
    text: String,
    timings: Timings,
    effective_threads: usize,
}

impl PiResult {
    /// `3.` followed by exactly the requested decimal places (no newline).
    pub fn text(&self) -> &str {
        &self.text
    }
    pub fn timings(&self) -> Timings {
        self.timings
    }
    /// Threads actually used (may be fewer than requested for small runs).
    pub fn effective_threads(&self) -> usize {
        self.effective_threads
    }
}

struct Pqt {
    p: Integer,
    q: Integer,
    t: Integer,
}

/// One Chudnovsky term (leaf of the splitting tree). Small factors are
/// batched in `u128` before touching GMP; at [`MAX_DIGITS`] the largest
/// term index is about 70.5 million, so `(6a)^3` fits comfortably.
fn leaf(a: u64) -> Pqt {
    if a == 0 {
        return Pqt {
            p: Integer::from(1),
            q: Integer::from(1),
            t: Integer::from(13_591_409),
        };
    }
    let a128 = u128::from(a);
    // P = (6a-5)(2a-1)(6a-1)
    let p128 = (6 * a128 - 5) * (2 * a128 - 1) * (6 * a128 - 1);
    let p = Integer::from(p128);
    // Q = a^3 * 640320^3 / 24 ; 640320^3/24 = 10939058860032000 exactly.
    let q = Integer::from(a128 * a128 * a128) * 10_939_058_860_032_000u64;
    // T = P * (13591409 + 545140134a), negated for odd a.
    let mut t = Integer::from(&p) * (13_591_409u64 + 545_140_134u64 * a);
    if a % 2 == 1 {
        t = -t;
    }
    Pqt { p, q, t }
}

/// Merge two adjacent ranges: P=P1P2, Q=Q1Q2, T=Q2*T1 + P1*T2.
fn merge(left: Pqt, right: Pqt, parallel: bool) -> Pqt {
    if parallel {
        // The four products are independent; near the root they are the
        // largest multiplications in the whole computation.
        let ((mut t, t_right), (p, q)) = rayon::join(
            || {
                rayon::join(
                    || Integer::from(&right.q * &left.t),
                    || Integer::from(&left.p * &right.t),
                )
            },
            || {
                rayon::join(
                    || Integer::from(&left.p * &right.p),
                    || Integer::from(&left.q * &right.q),
                )
            },
        );
        t += t_right;
        Pqt { p, q, t }
    } else {
        // addmul accumulates the second product in place, avoiding a
        // second Q*T-sized temporary.
        let mut t = Integer::from(&right.q * &left.t);
        t += &left.p * &right.t;
        let mut p = left.p;
        p *= right.p;
        let mut q = left.q;
        q *= right.q;
        Pqt { p, q, t }
    }
}

/// Evaluate a leaf range by pairwise merging, keeping operand sizes
/// balanced instead of growing one accumulator term by term.
fn leaf_range(a: u64, b: u64) -> Pqt {
    let mut level: Vec<Pqt> = (a..b).map(leaf).collect();
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len().div_ceil(2));
        let mut iter = level.into_iter();
        while let Some(left) = iter.next() {
            match iter.next() {
                Some(right) => next.push(merge(left, right, false)),
                None => next.push(left),
            }
        }
        level = next;
    }
    level.pop().expect("leaf range is non-empty")
}

/// Binary splitting over the term range `[a, b)`.
fn split(a: u64, b: u64, depth: u32, max_depth: u32, parallel_merge: bool) -> Pqt {
    if b - a <= LEAF_TERMS {
        return leaf_range(a, b);
    }
    // The right subtree holds larger operands, so give it slightly fewer
    // terms to balance finishing times.
    let mid = a + (b - a) * 45 / 100;
    let mid = mid.clamp(a + 1, b - 1);
    if depth < max_depth {
        let (left, right) = rayon::join(
            || split(a, mid, depth + 1, max_depth, parallel_merge),
            || split(mid, b, depth + 1, max_depth, parallel_merge),
        );
        let big = parallel_merge && left.q.significant_bits() > PARALLEL_MERGE_MIN_BITS;
        merge(left, right, big)
    } else {
        let left = split(a, mid, depth + 1, max_depth, parallel_merge);
        let right = split(mid, b, depth + 1, max_depth, parallel_merge);
        merge(left, right, false)
    }
}

/// Number of Chudnovsky terms needed for `digits` decimal places.
/// Caller guarantees `digits <= MAX_DIGITS`, so nothing overflows.
fn terms_for(digits: u64) -> u64 {
    ((digits + GUARD_DIGITS) as f64 / DIGITS_PER_TERM) as u64 + 10
}

/// Threads that will actually be used for a run: 1 below the serial
/// threshold, otherwise the request capped by the available work
/// (roughly one thread per 25,000 digits) and [`MAX_THREADS`].
pub fn effective_threads(digits: u64, threads: usize) -> usize {
    if digits < SERIAL_THRESHOLD_DIGITS || threads <= 1 {
        return 1;
    }
    let by_work = usize::try_from(digits / 25_000).unwrap_or(usize::MAX);
    threads.min(by_work.max(1)).min(MAX_THREADS)
}

fn compute_pi_inner(digits: u64, eff_threads: usize) -> Result<PiResult, PiError> {
    let terms = terms_for(digits);
    // Enough depth to feed every thread several times over.
    let max_depth = if eff_threads <= 1 {
        0
    } else {
        (usize::BITS - (eff_threads * 4).leading_zeros()).min(24)
    };

    let start = Instant::now();
    let pqt = split(0, terms, 0, max_depth, eff_threads > 1);
    let splitting = start.elapsed();

    // pi = 426880 * sqrt(10005) * Q / T, scaled by 10^(digits+guard).
    // P is dead after splitting and drops here.
    let Pqt { p: _, q, t } = pqt;
    let start = Instant::now();
    let scale_digits = digits + GUARD_DIGITS;
    let exponent = u32::try_from(2 * scale_digits)
        .map_err(|_| PiError::Internal("scale exponent overflow".into()))?;
    let mut radicand = Integer::from(10);
    radicand.pow_assign(exponent);
    radicand *= 10005;
    let mut sqrt_val: Integer = radicand.sqrt();
    sqrt_val *= 426_880;
    sqrt_val *= q;
    let pi_scaled: Integer = sqrt_val / t;
    let finalisation = start.elapsed();

    let start = Instant::now();
    let raw = pi_scaled.to_string();
    drop(pi_scaled);
    // pi * 10^(digits+guard) has exactly digits+guard+1 decimal digits,
    // the first being '3'. Anything else means the computation is wrong;
    // fail rather than emit a wrong-length result.
    let expected = usize::try_from(scale_digits + 1)
        .map_err(|_| PiError::Internal("digit count overflow".into()))?;
    if raw.len() != expected || !raw.starts_with('3') {
        return Err(PiError::Internal(format!(
            "scaled pi has {} digits, expected {expected}",
            raw.len()
        )));
    }
    let keep = usize::try_from(digits + 1)
        .map_err(|_| PiError::Internal("digit count overflow".into()))?;
    let mut text = String::with_capacity(keep + 1);
    text.push('3');
    text.push('.');
    text.push_str(&raw[1..keep]);
    let conversion = start.elapsed();

    Ok(PiResult {
        text,
        timings: Timings {
            splitting,
            finalisation,
            conversion,
        },
        effective_threads: eff_threads,
    })
}

/// Compute pi to `digits` decimal places using up to `threads` threads.
///
/// Builds its own dedicated rayon pool sized to the effective thread
/// count; no pool is built at all for serial runs. Invalid digit or
/// thread counts return an error rather than panicking.
pub fn compute_pi(digits: u64, threads: usize) -> Result<PiResult, PiError> {
    if digits == 0 || digits > MAX_DIGITS {
        return Err(PiError::InvalidDigits(digits));
    }
    if threads == 0 || threads > MAX_THREADS {
        return Err(PiError::InvalidThreads(threads));
    }
    let eff = effective_threads(digits, threads);
    if eff <= 1 {
        return compute_pi_inner(digits, 1);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(eff)
        .build()
        .map_err(|e| PiError::ThreadPool(e.to_string()))?;
    pool.install(|| compute_pi_inner(digits, eff))
}

/// Rough peak-memory estimate in bytes for a run, used by the RAM cap.
///
/// Model: 8 MiB fixed, 2 MiB per effective thread (stacks and pool),
/// plus per-digit cost of `20 + 4 * log2(effective_threads)` bytes.
/// Measured peak RSS at 1,000,000 digits was about 18 bytes/digit
/// including runtime overhead, so this stays conservative at tested
/// sizes without the old linear per-thread term that refused feasible
/// runs at high thread counts.
pub fn estimated_bytes(digits: u64, threads: usize) -> u128 {
    let eff = effective_threads(digits, threads) as u128;
    let log2_threads = 128 - eff.leading_zeros() as u128 - 1;
    let per_digit = 20 + 4 * log2_threads;
    8 * 1024 * 1024 + eff * 2 * 1024 * 1024 + u128::from(digits) * per_digit
}

/// Outcome of the RAM-cap check.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RamCap {
    /// Estimate fits within 40% of available memory.
    Allow,
    /// Estimate exceeds 40% of available memory.
    Refuse { estimate: u128, available: u128 },
    /// Available memory could not be determined; no cap applied.
    Unavailable,
}

/// Pure RAM-cap decision, separated from reading the system so it can be
/// tested deterministically without requesting an enormous run.
pub fn ram_cap_decision(digits: u64, threads: usize, available: Option<u128>) -> RamCap {
    match available {
        None => RamCap::Unavailable,
        Some(avail) => {
            let estimate = estimated_bytes(digits, threads);
            if estimate > avail * 2 / 5 {
                RamCap::Refuse {
                    estimate,
                    available: avail,
                }
            } else {
                RamCap::Allow
            }
        }
    }
}

fn parse_meminfo(meminfo: &str) -> Option<u128> {
    for line in meminfo.lines() {
        if let Some(rest) = line.strip_prefix("MemAvailable:") {
            let kb: u128 = rest.split_whitespace().next()?.parse().ok()?;
            return kb.checked_mul(1024);
        }
    }
    None
}

/// Remaining cgroup memory allowance, if a limit is set (v2 then v1).
fn cgroup_available() -> Option<u128> {
    // cgroup v2
    if let Ok(max) = std::fs::read_to_string("/sys/fs/cgroup/memory.max") {
        let max = max.trim();
        if max != "max" {
            if let Ok(limit) = max.parse::<u128>() {
                let current: u128 = std::fs::read_to_string("/sys/fs/cgroup/memory.current")
                    .ok()
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or(0);
                return Some(limit.saturating_sub(current));
            }
        }
        return None;
    }
    // cgroup v1
    let limit: u128 = std::fs::read_to_string("/sys/fs/cgroup/memory/memory.limit_in_bytes")
        .ok()?
        .trim()
        .parse()
        .ok()?;
    if limit > (1u128 << 60) {
        return None; // sentinel for "no limit"
    }
    let usage: u128 = std::fs::read_to_string("/sys/fs/cgroup/memory/memory.usage_in_bytes")
        .ok()
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(0);
    Some(limit.saturating_sub(usage))
}

/// Available memory in bytes: the smaller of host `MemAvailable`
/// (`/proc/meminfo`) and any cgroup limit, so a container run is not
/// approved beyond what the cgroup will actually allow.
pub fn available_memory() -> Option<u128> {
    let host = std::fs::read_to_string("/proc/meminfo")
        .ok()
        .and_then(|s| parse_meminfo(&s));
    match (host, cgroup_available()) {
        (Some(h), Some(c)) => Some(h.min(c)),
        (Some(h), None) => Some(h),
        (None, c) => c,
    }
}

/// Default thread count: available parallelism capped at [`MAX_THREADS`].
pub fn default_threads() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(MAX_THREADS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invalid_inputs_error_not_panic() {
        assert_eq!(compute_pi(0, 1).unwrap_err(), PiError::InvalidDigits(0));
        assert_eq!(
            compute_pi(MAX_DIGITS + 1, 1).unwrap_err(),
            PiError::InvalidDigits(MAX_DIGITS + 1)
        );
        assert_eq!(
            compute_pi(u64::MAX, 1).unwrap_err(),
            PiError::InvalidDigits(u64::MAX)
        );
        assert_eq!(compute_pi(100, 0).unwrap_err(), PiError::InvalidThreads(0));
        assert_eq!(
            compute_pi(100, MAX_THREADS + 1).unwrap_err(),
            PiError::InvalidThreads(MAX_THREADS + 1)
        );
    }

    #[test]
    fn effective_threads_capped_by_work() {
        assert_eq!(effective_threads(1_000, 1024), 1);
        assert_eq!(effective_threads(49_999, 4), 1);
        assert_eq!(effective_threads(50_000, 1024), 2);
        assert_eq!(effective_threads(100_000, 1024), 4);
        assert_eq!(effective_threads(1_000_000, 4), 4);
        assert_eq!(effective_threads(1_000_000, 1), 1);
    }

    #[test]
    fn ram_cap_decision_is_deterministic() {
        assert_eq!(ram_cap_decision(1000, 1, None), RamCap::Unavailable);
        assert_eq!(ram_cap_decision(1000, 1, Some(1 << 30)), RamCap::Allow);
        // 100 billion digits against 16 GiB must refuse, without running it.
        match ram_cap_decision(100_000_000_000, 4, Some(16 << 30)) {
            RamCap::Refuse { .. } => {}
            other => panic!("expected refusal, got {other:?}"),
        }
        // Tiny available memory refuses even a small run.
        match ram_cap_decision(1000, 1, Some(1024)) {
            RamCap::Refuse { .. } => {}
            other => panic!("expected refusal, got {other:?}"),
        }
    }

    #[test]
    fn estimate_not_linear_in_threads() {
        // 1024 requested threads on a 50,000-digit run must not charge
        // thousands of bytes per digit (effective threads cap applies).
        let est = estimated_bytes(50_000, 1024);
        assert!(est < 64 * 1024 * 1024, "estimate {est} too large");
        assert!(estimated_bytes(1_000_000, 4) > estimated_bytes(100_000, 4));
    }

    #[test]
    fn meminfo_parse() {
        assert_eq!(
            parse_meminfo("MemTotal: 100 kB\nMemAvailable: 2048 kB\n"),
            Some(2048 * 1024)
        );
        assert_eq!(parse_meminfo("MemTotal: 100 kB\n"), None);
    }
}
