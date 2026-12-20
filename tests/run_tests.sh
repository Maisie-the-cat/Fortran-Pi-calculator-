#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-only
# Known-digit tests: 100 / 1,000 / 10,000 decimal places against the
# fixture (generated independently with mpmath at 10,050-digit
# precision), plus serial-vs-parallel equality at 10,000 places.
set -euo pipefail
cd "$(dirname "$0")/.."

fixture=tests/pi_digits_10000.txt
fail=0

check() {
    local digits=$1 threads=$2
    local expected actual
    expected=$(cut -c1-$((digits + 2)) "$fixture")
    actual=$(OMP_NUM_THREADS=$threads ./pi_parallel "$digits" --quiet)
    if [ "$actual" = "$expected" ]; then
        echo "ok: $digits digits, $threads thread(s)"
    else
        echo "FAIL: $digits digits, $threads thread(s)"
        fail=1
    fi
}

check 100 1
check 1000 1
check 10000 1
check 100 4
check 1000 4
check 10000 4

# Serial and parallel output must be byte-identical.
serial=$(OMP_NUM_THREADS=1 ./pi_parallel 10000 --quiet)
parallel=$(OMP_NUM_THREADS=4 ./pi_parallel 10000 --quiet)
if [ "$serial" = "$parallel" ]; then
    echo "ok: serial == parallel at 10000 digits"
else
    echo "FAIL: serial != parallel at 10000 digits"
    fail=1
fi

# --output writes the same digits to a file.
tmp=$(mktemp -u)
trap 'rm -f "$tmp"' EXIT
./pi_parallel 1000 --quiet --output "$tmp"
if [ "$(cat "$tmp")" = "$(cut -c1-1002 "$fixture")" ]; then
    echo "ok: --output file"
else
    echo "FAIL: --output file"
    fail=1
fi

# Invalid input is rejected.
if ./pi_parallel 0 --quiet >/dev/null 2>&1; then
    echo "FAIL: 0 digits accepted"
    fail=1
else
    echo "ok: 0 digits rejected"
fi
if ./pi_parallel --nonsense >/dev/null 2>&1; then
    echo "FAIL: unknown option accepted"
    fail=1
else
    echo "ok: unknown option rejected"
fi

# digits=1, strict CLI, output overwrite protection.
[ "$(./pi_parallel 1 --quiet)" = "3.1" ] && echo "ok: 1 digit" || { echo "FAIL: 1 digit"; fail=1; }
for bad in "100 200" "--threads 0" "--threads 99999" "--threads 4294967297" "--threads +4" "+100" "100," "--force --force" "--quiet --quiet"; do
    if ./pi_parallel $bad --quiet >/dev/null 2>&1; then
        echo "FAIL: accepted: $bad"; fail=1
    else
        echo "ok: rejected: $bad"
    fi
done
if ./pi_parallel 100 --quiet --output '' >/dev/null 2>&1; then
    echo "FAIL: empty --output accepted"; fail=1
else
    echo "ok: empty --output rejected"
fi
echo existing > "$tmp"
if ./pi_parallel 100 --quiet --output "$tmp" >/dev/null 2>&1; then
    echo "FAIL: silent overwrite"; fail=1
else
    echo "ok: overwrite refused"
fi
./pi_parallel 100 --quiet --output "$tmp" --overwrite
[ "$(cat "$tmp")" = "$(cut -c1-102 "$fixture")" ] && echo "ok: --overwrite" || { echo "FAIL: --overwrite"; fail=1; }
if ./pi_parallel 100 --quiet --output /nonexistent-dir/pi.txt >/dev/null 2>&1; then
    echo "FAIL: unwritable output accepted"; fail=1
else
    echo "ok: unwritable output rejected"
fi
# RAM cap refusal is deterministic via a fake meminfo, so this can
# never launch a huge run on a big-memory machine.
fake_meminfo=$(mktemp)
printf 'MemAvailable:       102400 kB\n' > "$fake_meminfo"
if PI_PARALLEL_MEMINFO="$fake_meminfo" ./pi_parallel 1000000 --quiet >/dev/null 2>&1; then
    echo "FAIL: RAM cap not refused with tiny fake meminfo"; fail=1
else
    echo "ok: RAM cap refusal (fake meminfo)"
fi
rm -f "$fake_meminfo"
# Odd thread count and trailing newline.
check 10000 3
./pi_parallel 100 --quiet --output "$tmp" --overwrite
if [ "$(tail -c 1 "$tmp" | od -An -tx1 | tr -d ' ')" = "0a" ]; then
    echo "ok: trailing newline"
else
    echo "FAIL: trailing newline"; fail=1
fi
# Atomic overwrite: no .partial left behind.
if ls "$tmp".partial.* >/dev/null 2>&1; then
    echo "FAIL: partial file left behind"; fail=1
else
    echo "ok: no partial file left"
fi

exit $fail
