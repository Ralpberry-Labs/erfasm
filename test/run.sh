#!/bin/sh
# Run every check on every set of kernels this CPU has, and stop at the first failure.
# `make test` calls it with the folder of built programs and the names of the sets.
set -e
dir=$1
shift

"$dir/robust"
for kind in "$@"; do
    running=$(ERFASM=$kind "$dir/bits" 1 2>&1 >/dev/null)
    if [ "$running" != "$kind" ]; then
        echo "== $kind: SKIPPED, this CPU does not have the instructions"
        continue
    fi
    ERFASM=$kind
    export ERFASM
    echo "== $kind: ERFA's own tests"
    "$dir/t_erfa_c"
    "$dir/t_erfa_c_extra"
    echo "== $kind: against the original C"
    "$dir/compare" 10000
    echo "== $kind: same bits as every other CPU"
    "$dir/bits" 100000 >"$dir/bits.txt"
    diff "$dir/bits.txt" test/bits.expected
    echo identical
done
