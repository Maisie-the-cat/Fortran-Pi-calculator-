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
tmp=$(mktemp)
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

exit $fail
