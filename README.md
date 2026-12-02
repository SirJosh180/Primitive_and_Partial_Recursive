# Source code: Bounded vs. Unbounded Search in Tourist Itinerary Planning

Code and data for the experiments in the paper "Bounded vs. Unbounded Search in Tourist Itinerary Planning: A Primitive and Partial Recursive Classification of the Time-Dependent Orienteering Problem" (J. C. Abella).

## Contents

| Path | What it is |
|---|---|
| `rtdop.cpp` | Exact TD-OPTW solver: Held–Karp (`hk`), label-setting DP with dominance (`label`, `label_inc`), without dominance (`label_nodom`), without dominance and bounds (`label_plain`), an ILS heuristic (`ils`), and an independent route checker. |
| `gates.cpp` | Gated-instance experiments (E3): Ackermann gate, Collatz gate, 2- and 3-state busy-beaver gates. |
| `run_bounds.py` | E1: measured work vs. the PR bounds n·2^n (HK states) and ⌊e·n!⌋ (labels). |
| `run_horizon.py` | E2: OPT(T) on a 15-minute grid up to T̄ plus probes at T̄+60, T̄+240, 2T̄ for the 30 Batangas scenarios. |
| `run_mu.py` | E2b: Algorithm 1 (certified bisection) vs. Algorithm 2 (galloping μ-search). Needs the E2 results. |
| `run_all.sh` | Builds everything and runs E3, E2, E2b, E1 in order. |
| `data/batangas/` | 43 Batangas POIs; instance files `instances/*_{8,10,12}h.txt` (the paper uses the 30 `*_12h.txt` files) and OSRM travel times. |
| `data/solomon/` | Solomon OPTW instances (c101, r101, rc101 are used). |
| `results/` | The result files reported in the paper. |

## Requirements

- A C++17 compiler (`g++` 9 or newer)
- Python 3.8 or newer (standard library only)

## Build

```
make
```

## Run

To run everything:

```
bash run_all.sh
```

To run single steps:

```
./gates ack                      # Ackermann gate
./gates collatz 1000000          # Collatz gate, c <= 10^6
./gates tm2 10000                # all 2-state machines, cap 10^4 steps
./gates tm3 200000 2000          # 200,000 random 3-state machines, cap 2,000 steps
python3 run_horizon.py ./rtdop   # E2  (about 1.5 h on 4 cores)
python3 run_mu.py ./rtdop        # E2b (about 25 min; reuses E2)
python3 run_bounds.py ./rtdop    # E1  (a few minutes)
```

The solver on its own:

```
./rtdop <instance> matrix|toptw <algs> [--td breakpoints:factors] [--T minutes] [--n prefix] [--tl seconds]
# example: time-dependent Batangas instance, horizon 900 minutes
./rtdop data/batangas/instances/bat_heritage_Lipa_Sat_12h.txt matrix label --td 0,120,240,360,540,720:0.65,0.85,0.75,0.85,0.60,0.90 --T 900
```

Output columns: `instance,alg,n,profit,ub,seconds,labels,status,check_ok,check_profit,route`.

## Resuming and recomputing

E2 and E2b save one file per scenario in `results/parts_e2/` and `results/parts_mu/`. When a scenario file already exists, the script reuses it instead of solving the scenario again. That way an interrupted run picks up where it stopped. The shipped part files reproduce the paper's tables at once. To recompute from scratch, delete both folders first:

```
rm -rf results/parts_e2 results/parts_mu
```

## Notes

- **Batangas data.** POI locations come from OpenStreetMap (© OpenStreetMap contributors, ODbL). Free-flow driving times come from the OSRM demo server. POI utilities, service times, default opening hours and the congestion profile are assumed values, not measurements.
- **E2b oracle.** To save time, `run_mu.py` reuses E2 values where it can. Between two evaluated horizons with equal optimum, it uses monotonicity (Lemma 5). Above T̄, it uses Theorem 14(a). Every other horizon is solved exactly by the DP.
- **Timings.** Seconds depend on the machine. Counts and optimal values are deterministic. The 3-state sample uses seed 1.
