#!/bin/zsh
# usage: run_one.sh <test_remesh> <cap seconds> <obj>: one thingi model at 0.02 smoothest, as the oct 27 run_one.sh
t0=$(python3 -c 'import time;print(time.time())')
out=$(OMP_NUM_THREADS=1 perl -e 'alarm shift; exec @ARGV' $2 $1 0.02 smoothest $3 2>&1); rc=$?
t1=$(python3 -c 'import time;print(time.time())')
q=$(echo "$out" | grep -o 'quads=[0-9]*' | tail -1)
err=$(echo "$out" | grep -E 'FAIL|CHECK|Abort|Assert|error|terminat' | head -1 | tr -s ' ' | cut -c1-220)
printf "%s rc=%s t=%.1f %s %s\n" "${3:t:r}" $rc $(python3 -c "print($t1-$t0)") "$q" "$err"
