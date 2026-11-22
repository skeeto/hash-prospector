#!/bin/sh
# Evensen's RRC test of a 64-bit mixer with PractRand: feed rotated,
# bit-reversed and complemented counters through the mixer, 256 subtests,
# and report the log2 byte length at which each subtest fails.
#
#   usage: ./rrc.sh MIXER [TLMAX]
#   e.g.   ./rrc.sh "[27 3c79ac492ba7b653 33 1c69b3f74ac4ae35 27]" 30
#
# TLMAX is the longest test, log2 bytes (default 30). A subtest that
# passes is reported as TLMAX+1. Environment:
#   RNG_TEST  PractRand's RNG_test (default: RNG_test in PATH)
#   XMX64     this repository's xmx64 (default: ./xmx64)
#   JOBS      parallel subtests (default: 8)
#
# This is free and unencumbered software released into the public domain.
RNG_TEST=${RNG_TEST:-RNG_test}
XMX64=${XMX64:-./xmx64}
JOBS=${JOBS:-8}
export RNG_TEST XMX64

# Internal: one subtest, writing "INDEX EXPONENT" to DIR/INDEX
if [ "$1" = "--subtest" ]; then
    mixer=$2 tlmax=$3 dir=$4 i=$5
    out=$("$XMX64" -O "$((i / 64)),$((i % 64))" -p "$mixer" |
          "$RNG_TEST" stdin64 -tf 2 -tlmin 10 -tlmax "$tlmax" 2>&1)
    if printf '%s\n' "$out" | grep -q FAIL; then
        e=$(printf '%s\n' "$out" |
            sed -n 's/.*(2^\([0-9]*\) bytes).*/\1/p' | tail -n 1)
    else
        e=$((tlmax + 1))
    fi
    echo "$i $e" >"$dir/$i"
    exit 0
fi

if [ $# -lt 1 ]; then
    echo "usage: $0 MIXER [TLMAX]" >&2
    exit 1
fi
mixer=$1
tlmax=${2:-30}
"$XMX64" -I -p "$mixer" >/dev/null || exit 1
command -v "$RNG_TEST" >/dev/null || {
    echo "$0: RNG_test not found; set RNG_TEST" >&2
    exit 1
}

dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
trap 'exit 1' INT TERM

i=0
while [ $i -lt 256 ]; do
    echo $i
    i=$((i + 1))
done | xargs -P "$JOBS" -n 1 "$0" --subtest "$mixer" "$tlmax" "$dir"

cat "$dir"/* | awk -v max="$((tlmax + 1))" -v mixer="$mixer" '
{ e[$1] = $2 }
END {
    split("fwd rev cmp rcmp", name, " ")
    worst = 99; sum = 0; pass = 0
    print mixer
    for (t = 0; t < 4; t++) {
        line = sprintf("  %-5s", name[t + 1])
        for (r = 0; r < 64; r++) {
            v = e[t*64 + r]
            line = line sprintf("%s%d", r ? " " : "", v)
            sum += v
            if (v < worst) worst = v
            if (v >= max) pass++
        }
        print line
    }
    printf "  worst 2^%d, mean %.2f, passed %d/256 (max 2^%d)\n",
           worst, sum/256, pass, max - 1
}'
