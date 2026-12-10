#!/usr/bin/env bash
#
# Sweeps algorithm x matrix size x thread count and writes results.csv.
#
# Usage:
#   ./scripts/benchmark.sh
#   SIZES="256 512" THREADS="1 2 4" REPS=5 ./scripts/benchmark.sh
#
# Columns:
#   algorithm,size,threads,reps,mean_s,best_s,gflops,max_abs_diff,rel_diff
#
# Run on an otherwise idle machine. Close browsers and editors first:
# background load lands directly in wall-clock timings and is the usual cause
# of a speedup curve that is noisy or non-monotonic.
#
# Do NOT set OMP_PROC_BIND for this sweep. OpenBLAS spawns its own pthreads,
# which inherit the CPU affinity mask of the calling thread, so binding the
# OpenMP master pins every OpenBLAS thread onto one core and the openblas
# numbers come out roughly single-threaded.

set -euo pipefail

BIN=./build/mat_mult_prog
OUT=${OUT:-results.csv}
VERIFY_OUT=${VERIFY_OUT:-verification.csv}

ALGOS=${ALGOS:-"naive-ijk naive-ikj naive-jik naive-jki naive-kij naive-kji tiled simd strassen openblas"}
SIZES=${SIZES:-"256 512 1024"}

MAX_THREADS=${MAX_THREADS:-$(nproc)}
THREADS=${THREADS:-$(seq 1 "$MAX_THREADS" | tr '\n' ' ')}

REPS=${REPS:-5}

if [ ! -x "$BIN" ]; then
    echo "error: $BIN not found. Run 'make' first." >&2
    exit 1
fi

echo "algorithm,size,threads,reps,mean_s,best_s,gflops,max_abs_diff,rel_diff" > "$OUT"

total=0
for algo in $ALGOS; do
    for n in $SIZES; do
        for t in $THREADS; do
            total=$((total + 1))
        done
    done
done

done_count=0
for algo in $ALGOS; do
    for n in $SIZES; do
        for t in $THREADS; do
            done_count=$((done_count + 1))
            printf "[%d/%d] %-10s n=%-5s threads=%-3s " \
                "$done_count" "$total" "$algo" "$n" "$t" >&2

            # OpenBLAS sizes its thread pool from the environment; the
            # in-process openblas_set_num_threads() call is not reliably
            # honoured once the pool exists.
            line=$(OPENBLAS_NUM_THREADS="$t" "$BIN" "$algo" "$n" "$t" "$REPS")
            echo "$line" >> "$OUT"
            echo "$line" | awk -F, '{printf "%.4fs  %.1f GFLOP/s\n", $5, $7}' >&2
        done
    done
done

echo >&2
echo "wrote $OUT" >&2

# One correctness pass per algorithm, recorded separately.
echo "algorithm,size,threads,max_abs_diff,rel_diff" > "$VERIFY_OUT"
for algo in $ALGOS; do
    OPENBLAS_NUM_THREADS="$MAX_THREADS" "$BIN" "$algo" 256 "$MAX_THREADS" 1 --verify \
        | awk -F, '{print $1","$2","$3","$8","$9}' >> "$VERIFY_OUT"
done

echo "wrote $VERIFY_OUT" >&2
