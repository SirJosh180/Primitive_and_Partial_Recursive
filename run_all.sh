#!/usr/bin/env bash
# Reproduce all experiments of the paper. Run from this folder: bash run_all.sh
set -e
cd "$(dirname "$0")"
make
mkdir -p results
# E3: gated instances (seconds to a few minutes)
./gates ack            > results/e3_ack.csv
./gates collatz 1000000 > results/e3_collatz.csv
./gates tm2 10000      > results/e3_tm2.csv
./gates tm3 200000 2000 > results/e3_tm3.csv
# E2: horizon sweep on the 30 Batangas scenarios (hours; resumable)
python3 run_horizon.py ./rtdop
# E2b: certified bisection vs galloping mu-search (needs E2 results)
python3 run_mu.py ./rtdop
# E1: measured work vs primitive recursive bounds
python3 run_bounds.py ./rtdop
