#!/bin/bash
set -x
while pgrep -f "GSOI_gpu.py 500 10000 500 30 0 1e9" > /dev/null; do
    sleep 15
done
for kappa in 0.007 0.008 0.009 0.01 0.003; do
    logfile="gsoi_kappa${kappa}.log"
    python3 GSOI_gpu.py 500 10000 500 30 0 1e9 "$kappa" 2>&1 | tee "$logfile"
done
