// SPDX-License-Identifier: GPL-3.0-only
//! Parallel Chudnovsky pi calculation via binary splitting.
//!
//! The series terms are combined with the classic P/Q/T binary-splitting
//! recurrence. Independent subtrees run in parallel on a rayon thread pool;
//! each task owns its [`Integer`] values outright, so no bignum is ever
//! shared mutably between threads (parallel merge products only read the
//! same operands concurrently, which GMP permits).

use rug::{ops::PowAssign, Integer};
use std::collections::HashMap;
use std::fmt;
use std::sync::{Arc, Mutex, OnceLock};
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
#[derive(Debug)]
pub enum PiError {
    /// Digit count was zero or above [`MAX_DIGITS`].
    InvalidDigits(u64),
    /// Thread count was zero or above [`MAX_THREADS`].
    InvalidThreads(usize),
    /// The rayon thread pool could not be built.
    ThreadPool(rayon::ThreadPoolBuildError),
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

impl std::error::Error for PiError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            PiError::ThreadPool(e) => Some(e),
            _ => None,
        }
    }
}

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
        // Products are computed; free both child triples before the
        // final addition so peak memory does not hold children,
        // products and sum simultaneously.
        drop(left);
        drop(right);
        t += t_right;
        Pqt { p, q, t }
    } else {
        // rug's AddFrom for a product pair is GMP mpz_addmul: the
        // second product accumulates in place with no Q*T-sized
        // temporary.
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
    // Iterative pairwise merging in a single reused buffer: merge
    // adjacent pairs in place, halving the live count each pass.
    let mut level: Vec<Pqt> = (a..b).map(leaf).collect();
    let mut live = level.len();
    while live > 1 {
        let mut write = 0;
        let mut read = 0;
        while read < live {
            if read + 1 < live {
                // Take both operands out by swapping with a cheap dummy
                // leaf-0 triple; dummies beyond `live` are dropped with
                // the Vec and never read.
                let left = std::mem::replace(
                    &mut level[read],
                    Pqt {
                        p: Integer::new(),
                        q: Integer::new(),
                        t: Integer::new(),
                    },
                );
                let right = std::mem::replace(
                    &mut level[read + 1],
                    Pqt {
                        p: Integer::new(),
                        q: Integer::new(),
                        t: Integer::new(),
                    },
                );
                level[write] = merge(left, right, false);
                read += 2;
            } else {
                level.swap(write, read);
                read += 1;
            }
            write += 1;
        }
        live = write;
    }
    level.into_iter().next().expect("leaf range is non-empty")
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

/// Threads that will actually be used for a run: 0 if 0 requested
/// (rejected by [`compute_pi`]), 1 below the serial threshold,
/// otherwise the request capped by the available work (roughly one
/// thread per 25,000 digits), by the machine's actual parallelism
/// (an explicit `--threads 1024` on a 4-core machine builds a 4-thread
/// pool, not an oversubscribed 40-thread one), and by [`MAX_THREADS`].
pub fn effective_threads(digits: u64, threads: usize) -> usize {
    if threads == 0 {
        return 0;
    }
    if digits < SERIAL_THRESHOLD_DIGITS || threads == 1 {
        return 1;
    }
    let by_work = usize::try_from(digits / 25_000).unwrap_or(usize::MAX);
    threads
        .min(by_work.max(1))
        .min(default_threads())
        .min(MAX_THREADS)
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
    // Reuse the raw buffer: truncate guard digits and insert the
    // decimal point in place, so conversion peak is one string, not
    // two. The insert memmoves the digits once within the allocation.
    let mut bytes = raw.into_bytes();
    bytes.truncate(keep);
    bytes.insert(1, b'.');
    let text = String::from_utf8(bytes)
        .map_err(|_| PiError::Internal("digit conversion was not UTF-8".into()))?;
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
    let pool = pool_for(eff)?;
    pool.install(|| compute_pi_inner(digits, eff))
}

/// Thread pools cached by size, so repeated library calls do not
/// repay pool construction. At most one pool per distinct effective
/// thread count is retained for the life of the process.
fn pool_for(threads: usize) -> Result<Arc<rayon::ThreadPool>, PiError> {
    static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
    let pools = POOLS.get_or_init(|| Mutex::new(HashMap::new()));
    let mut guard = pools.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(pool) = guard.get(&threads) {
        return Ok(Arc::clone(pool));
    }
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(PiError::ThreadPool)?,
    );
    guard.insert(threads, Arc::clone(&pool));
    Ok(pool)
}

/// Rough peak-memory estimate in bytes for a run, used by the RAM cap.
///
/// Model: 4 MiB fixed, 512 KiB per effective thread (touched stack and
/// pool overhead, not full stack reservation), plus per-digit cost of
/// `14 + 2 * ceil(log2(effective_threads))` bytes. Measured peak RSS
/// at 1,000,000 digits on 4 threads was about 19 MiB; this model gives
/// about 24 MiB there, and the cap then compares against 40% of
/// available memory, so feasible runs are refused only well before
/// real exhaustion. Digit counts above [`MAX_DIGITS`] are estimated
/// at the ceiling (such runs are refused by [`ram_cap_decision`]
/// regardless); `threads == 0` is treated as 1 for estimation.
pub fn estimated_bytes(digits: u64, threads: usize) -> u128 {
    let digits = digits.min(MAX_DIGITS);
    let eff = effective_threads(digits, threads.max(1)).max(1) as u128;
    // ceil(log2(eff)): 0 for 1 thread, 1 for 2, 2 for 3-4, ...
    let ceil_log2 = 128 - (eff - 1).leading_zeros() as u128;
    let per_digit = 14 + 2 * ceil_log2;
    4 * 1024 * 1024 + eff * 512 * 1024 + u128::from(digits) * per_digit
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
    if digits == 0 || digits > MAX_DIGITS || threads == 0 || threads > MAX_THREADS {
        // Invalid runs are refused outright, consistent with compute_pi,
        // even when available memory is unknown.
        return RamCap::Refuse {
            estimate: estimated_bytes(digits, threads),
            available: available.unwrap_or(0),
        };
    }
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

/// Parse `/proc/self/cgroup` content into (hierarchy, path) pairs.
/// v2 lines look like `0::/user.slice/...`; v1 lines like
/// `5:memory:/docker/...`.
fn parse_self_cgroup(content: &str) -> Vec<(String, String)> {
    content
        .lines()
        .filter_map(|line| {
            let mut parts = line.splitn(3, ':');
            let _id = parts.next()?;
            let controllers = parts.next()?;
            let path = parts.next()?;
            Some((controllers.to_string(), path.to_string()))
        })
        .collect()
}

/// Ancestor cgroup directories from `path` up to the root, deepest
/// first: `/a/b/c` -> [`/a/b/c`, `/a/b`, `/a`, `/`].
fn cgroup_ancestors(path: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = path.trim_end_matches('/').to_string();
    loop {
        out.push(if cur.is_empty() {
            "/".into()
        } else {
            cur.clone()
        });
        if cur.is_empty() {
            break;
        }
        match cur.rfind('/') {
            Some(0) | None => cur.clear(),
            Some(i) => cur.truncate(i),
        }
    }
    out
}

fn read_u128(path: &std::path::Path) -> Option<u128> {
    std::fs::read_to_string(path).ok()?.trim().parse().ok()
}

/// Remaining allowance at one cgroup v2 directory, walking ancestors:
/// the tightest `memory.max` minus that level's `memory.current`.
/// A level containing `max` imposes no limit but ancestors may.
fn cgroup_v2_available(root: &std::path::Path, self_path: &str) -> Option<u128> {
    let mut tightest: Option<u128> = None;
    for anc in cgroup_ancestors(self_path) {
        let dir = root.join(anc.trim_start_matches('/'));
        let Ok(max) = std::fs::read_to_string(dir.join("memory.max")) else {
            continue;
        };
        let max = max.trim();
        if max == "max" {
            continue;
        }
        let Ok(limit) = max.parse::<u128>() else {
            continue;
        };
        let current = read_u128(&dir.join("memory.current")).unwrap_or(0);
        let remaining = limit.saturating_sub(current);
        tightest = Some(tightest.map_or(remaining, |t: u128| t.min(remaining)));
    }
    tightest
}

/// Remaining allowance for cgroup v1 memory hierarchy, walking
/// ancestors the same way.
fn cgroup_v1_available(root: &std::path::Path, self_path: &str) -> Option<u128> {
    let mut tightest: Option<u128> = None;
    for anc in cgroup_ancestors(self_path) {
        let dir = root.join(anc.trim_start_matches('/'));
        let Some(limit) = read_u128(&dir.join("memory.limit_in_bytes")) else {
            continue;
        };
        if limit > (1u128 << 60) {
            continue; // sentinel for "no limit"
        }
        let usage = read_u128(&dir.join("memory.usage_in_bytes")).unwrap_or(0);
        let remaining = limit.saturating_sub(usage);
        tightest = Some(tightest.map_or(remaining, |t: u128| t.min(remaining)));
    }
    tightest
}

/// Remaining cgroup memory allowance, if a limit is set. Reads the
/// process's own cgroup from `/proc/self/cgroup` and walks every
/// ancestor, so a nested limit tighter than the root is honoured —
/// the failure mode a root-only read misses.
fn cgroup_available() -> Option<u128> {
    let self_cgroup = std::fs::read_to_string("/proc/self/cgroup").unwrap_or_default();
    let entries = parse_self_cgroup(&self_cgroup);
    // v2: unified hierarchy has empty controller list.
    if let Some((_, path)) = entries.iter().find(|(c, _)| c.is_empty()) {
        if let Some(v) = cgroup_v2_available(std::path::Path::new("/sys/fs/cgroup"), path) {
            return Some(v);
        }
    }
    // v1: memory controller (possibly combined, e.g. "cpu,memory").
    if let Some((_, path)) = entries
        .iter()
        .find(|(c, _)| c.split(',').any(|x| x == "memory"))
    {
        if let Some(v) = cgroup_v1_available(std::path::Path::new("/sys/fs/cgroup/memory"), path) {
            return Some(v);
        }
    }
    // Fallback when /proc/self/cgroup is unreadable: root v2 only.
    if entries.is_empty() {
        return cgroup_v2_available(std::path::Path::new("/sys/fs/cgroup"), "/");
    }
    None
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
        assert!(matches!(compute_pi(0, 1), Err(PiError::InvalidDigits(0))));
        assert!(matches!(
            compute_pi(MAX_DIGITS + 1, 1),
            Err(PiError::InvalidDigits(n)) if n == MAX_DIGITS + 1
        ));
        assert!(matches!(
            compute_pi(u64::MAX, 1),
            Err(PiError::InvalidDigits(u64::MAX))
        ));
        assert!(matches!(
            compute_pi(100, 0),
            Err(PiError::InvalidThreads(0))
        ));
        assert!(matches!(
            compute_pi(100, MAX_THREADS + 1),
            Err(PiError::InvalidThreads(n)) if n == MAX_THREADS + 1
        ));
    }

    #[test]
    fn effective_threads_capped_by_work() {
        assert_eq!(effective_threads(1_000, 1024), 1);
        assert_eq!(effective_threads(49_999, 4), 1);
        assert_eq!(effective_threads(100_000, 0), 0);
        // Capped by work and by actual parallelism, whichever is less.
        assert_eq!(effective_threads(50_000, 1024), 2.min(default_threads()));
        assert_eq!(effective_threads(100_000, 1024), 4.min(default_threads()));
        assert_eq!(
            effective_threads(1_000_000, 1024),
            40.min(default_threads())
        );
        assert_eq!(effective_threads(1_000_000, 4), 4.min(default_threads()));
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
    #[test]
    fn cgroup_parsing_and_ancestors() {
        let entries = parse_self_cgroup("0::/user.slice/session.scope\n5:memory:/docker/abc\n");
        assert_eq!(entries[0], ("".into(), "/user.slice/session.scope".into()));
        assert_eq!(entries[1].0, "memory");
        assert_eq!(
            cgroup_ancestors("/a/b/c"),
            vec!["/a/b/c", "/a/b", "/a", "/"]
        );
        assert_eq!(cgroup_ancestors("/"), vec!["/"]);
    }

    #[test]
    fn cgroup_v2_nested_limit_is_tightest() {
        // Fake cgroup tree: root unlimited, parent 8 GiB, leaf 1 GiB.
        let base = std::env::temp_dir().join(format!(
            "pi-cgroup-test-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let leaf = base.join("parent/leaf");
        std::fs::create_dir_all(&leaf).unwrap();
        std::fs::write(base.join("memory.max"), "max\n").unwrap();
        std::fs::write(base.join("parent/memory.max"), "8589934592\n").unwrap();
        std::fs::write(base.join("parent/memory.current"), "0\n").unwrap();
        std::fs::write(leaf.join("memory.max"), "1073741824\n").unwrap();
        std::fs::write(leaf.join("memory.current"), "268435456\n").unwrap();
        let avail = cgroup_v2_available(&base, "/parent/leaf");
        assert_eq!(avail, Some(1073741824 - 268435456));
        let _ = std::fs::remove_dir_all(&base);
    }

    #[test]
    fn ram_cap_refuses_invalid_even_without_memory_info() {
        assert!(matches!(
            ram_cap_decision(MAX_DIGITS + 1, 1, None),
            RamCap::Refuse { .. }
        ));
        assert!(matches!(
            ram_cap_decision(1000, 0, Some(1 << 40)),
            RamCap::Refuse { .. }
        ));
    }

    #[test]
    fn estimate_recalibrated() {
        // About 24 MiB at 1M digits / 4 threads (measured RSS ~19 MiB),
        // not the old 44 MiB.
        let est = estimated_bytes(1_000_000, 4);
        assert!(est > 19 * 1024 * 1024 && est < 32 * 1024 * 1024, "{est}");
    }
}
