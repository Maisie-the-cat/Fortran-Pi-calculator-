// SPDX-License-Identifier: GPL-3.0-only
//! Parallel Chudnovsky pi calculation via binary splitting.
//!
//! The series terms are combined with the classic P/Q/T binary-splitting
//! recurrence. Independent subtrees run in parallel on a rayon thread pool;
//! each task owns its [`Integer`] values outright, so no bignum is ever
//! shared between threads.

use rug::{ops::Pow, Integer};
use std::time::{Duration, Instant};

/// Guard digits computed beyond the requested count and then truncated.
/// Fifty guard digits make a last-digit error from the accumulated floor
/// operations practically impossible at any feasible size, though this is
/// standard practice rather than a formal proof (no Ziv loop).
pub const GUARD_DIGITS: u64 = 50;

/// Decimal digits contributed by each Chudnovsky term.
const DIGITS_PER_TERM: f64 = 14.181_647_462_725_477;

/// Ranges of at most this many terms are evaluated sequentially.
const LEAF_TERMS: u64 = 32;

/// Phase timings for one computation.
#[derive(Debug, Clone, Copy, Default)]
pub struct Timings {
    pub splitting: Duration,
    pub finalisation: Duration,
    pub conversion: Duration,
}

/// Result of a pi computation: the formatted digits and phase timings.
#[derive(Debug)]
pub struct PiResult {
    /// `3.` followed by exactly `digits` decimal places (no newline).
    pub text: String,
    pub timings: Timings,
}

struct Pqt {
    p: Integer,
    q: Integer,
    t: Integer,
}

/// One Chudnovsky term (leaf of the splitting tree).
fn leaf(a: u64) -> Pqt {
    if a == 0 {
        return Pqt {
            p: Integer::from(1),
            q: Integer::from(1),
            t: Integer::from(13_591_409),
        };
    }
    let a_i = Integer::from(a);
    // P = (6a-5)(2a-1)(6a-1)
    let p = (Integer::from(6 * a - 5)) * (2 * a - 1) * (6 * a - 1);
    // Q = a^3 * 640320^3 / 24 ; 640320^3/24 = 10939058860032000 exactly.
    let q = (Integer::from(&a_i * &a_i) * &a_i) * 10_939_058_860_032_000u64;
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
        let ((t_left, t_right), (p, q)) = rayon::join(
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
        Pqt {
            p,
            q,
            t: t_left + t_right,
        }
    } else {
        let t = Integer::from(&right.q * &left.t) + Integer::from(&left.p * &right.t);
        Pqt {
            p: left.p * right.p,
            q: left.q * right.q,
            t,
        }
    }
}

/// Binary splitting over the term range `[a, b)`.
fn split(a: u64, b: u64, depth: u32, max_depth: u32) -> Pqt {
    if b - a <= LEAF_TERMS {
        let mut acc = leaf(a);
        for term in (a + 1)..b {
            acc = merge(acc, leaf(term), false);
        }
        return acc;
    }
    // The right subtree holds larger operands, so give it slightly fewer
    // terms to balance finishing times.
    let mid = a + (b - a) * 45 / 100;
    let mid = mid.clamp(a + 1, b - 1);
    if depth < max_depth {
        let (left, right) = rayon::join(
            || split(a, mid, depth + 1, max_depth),
            || split(mid, b, depth + 1, max_depth),
        );
        // Parallel merge multiplications only near the root, where the
        // operands are large enough to repay task overhead.
        merge(left, right, depth < 2)
    } else {
        let left = split(a, mid, depth + 1, max_depth);
        let right = split(mid, b, depth + 1, max_depth);
        merge(left, right, false)
    }
}

/// Number of Chudnovsky terms needed for `digits` decimal places.
fn terms_for(digits: u64) -> u64 {
    ((digits + GUARD_DIGITS) as f64 / DIGITS_PER_TERM) as u64 + 10
}

/// Compute pi to `digits` decimal places using up to `threads` threads.
///
/// `threads == 1` runs fully serially. The caller is responsible for
/// building a rayon pool of the requested size when `threads > 1`
/// (see [`compute_pi_in_pool`]); this function uses the current pool.
pub fn compute_pi(digits: u64, threads: usize) -> PiResult {
    assert!(digits >= 1, "digits must be at least 1");
    let terms = terms_for(digits);
    // Enough depth to feed every thread several times over, bounded so
    // tiny computations do not spawn pointless tasks.
    let max_depth = if threads <= 1 || digits < 50_000 {
        0
    } else {
        (usize::BITS - (threads * 4).leading_zeros()).min(24)
    };

    let start = Instant::now();
    let pqt = split(0, terms, 0, max_depth);
    let splitting = start.elapsed();

    // pi = 426880 * sqrt(10005) * Q / T, scaled by 10^(digits+guard).
    // P is dead after splitting and drops here.
    let Pqt { p: _, q, t } = pqt;
    let start = Instant::now();
    let scale_digits = digits + GUARD_DIGITS;
    let radicand: Integer = Integer::from(10).pow(2u32 * scale_digits as u32) * 10005;
    let sqrt_val: Integer = radicand.sqrt();
    let pi_scaled: Integer = (sqrt_val * 426_880 * q) / t;
    let finalisation = start.elapsed();

    let start = Instant::now();
    let mut text = pi_scaled.to_string();
    // Truncate the guard digits, then insert the decimal point.
    text.truncate((digits + 1) as usize);
    text.insert(1, '.');
    let conversion = start.elapsed();

    PiResult {
        text,
        timings: Timings {
            splitting,
            finalisation,
            conversion,
        },
    }
}

/// Compute pi inside a dedicated rayon pool of `threads` threads.
pub fn compute_pi_in_pool(digits: u64, threads: usize) -> PiResult {
    if threads <= 1 {
        return compute_pi(digits, 1);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("failed to build thread pool");
    pool.install(|| compute_pi(digits, threads))
}

/// Rough peak-memory estimate in bytes for a run, used by the RAM cap.
/// Deliberately conservative and scaled by thread count, since parallel
/// subtrees hold partial P/Q/T triples simultaneously.
pub fn estimated_bytes(digits: u64, threads: usize) -> u128 {
    let per_digit = 40u128 + 8 * threads.max(1) as u128;
    digits as u128 * per_digit + 16 * 1024 * 1024
}

/// Available memory in bytes from `/proc/meminfo`, if readable.
pub fn available_memory() -> Option<u128> {
    let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
    for line in meminfo.lines() {
        if let Some(rest) = line.strip_prefix("MemAvailable:") {
            let kb: u128 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb * 1024);
        }
    }
    None
}

/// Parallelism helper kept for the CLI's default thread count.
pub fn default_threads() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
}

/// Re-export so the binary can sanity-check pool sizing.
pub fn current_pool_threads() -> usize {
    rayon::current_num_threads()
}
