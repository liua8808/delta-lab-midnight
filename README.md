# Δ-Lab Midnight: Formation, Repair and Disturbance

A reproducible finite-state experiment comparing elementary cellular automata (ECA), with a focus on the contrasting behavior of **Rule 50** and **Rule 57**.

This is an exploratory experiment in minimal local structure, not a proof of autonomous life, learning, consciousness or general self-maintenance. Project by **liua8808**, prepared with Cookie (AI assistance). December 2026.

## Key findings

The initial search did not specify a target cycle. We exhaustively enumerated the state-transition graph of all 256 synchronous, binary, radius-1 rules on periodic rings of 8, 10, 12, 14 and 16 cells. A qualifying cycle cannot contain an all-zero or all-one state; every one-bit flip from every phase must ultimately return to that exact cycle (not necessarily the same phase at a fixed time). Rank each qualifying cycle by its exact basin size.

Rules 57 and 99 (spatial reflections of one another) tied for the largest qualifying basin on all five tested ring lengths. The attracting cycle is the alternating checkerboard. No qualifying cycle in this finite search also had at least half of the ring consecutively zero at every phase (a deliberately narrow proxy for a localized structure).

The follow-up study compares the checkerboard basins and pulse recovery on even rings of 8 to 22 cells:

| Metric (16 cells) | Rule 50 | Rule 57 |
|---|---:|---:|
| Initial states entering checkerboard | 4,410 / 65,536 (6.73%) | 38,606 / 65,536 (58.91%) |
| Single-bit recovery, both phases | 32/32 | 32/32 |
| Two-bit recovery, all distinct pairs | 208/240 | 240/240 |
| Three-bit recovery, all distinct triples | 704/1,120 | 1,088/1,120 |
| Worst recovery time after one flip | 2 steps | 8 steps |
| Repeated single flips every 2 steps, checkpoint success | 80,000/80,000 | 3,191/80,000 |

For the last row, each rule used 400 runs of 200 pulses, both starting in the same checkerboard phase and using the same seed/site sequence. A checkpoint is the state after the specified number of free synchronous updates following each flip. These percentages are not the fraction of all intermediate time steps spent in the original cycle.

Rule 57 has a wider basin and repairs more isolated damage in the tested rings, yet loses to Rule 50 under sufficiently frequent perturbations. Formation, isolated damage tolerance, repair latency and stability under persistent noise are different properties.

## Reproduce

Python 3.12 and NumPy 2.3.5 were used for the published run. No network or external data is needed for the experiment itself.

```bash
python -m pip install -r requirements.txt
python delta_midnight.py
```

This writes **midnight_results.json** alongside the script, overwriting it if it exists. Keep a copy of the released JSON if you want to compare. The full run is finite and requires memory for arrays of up to 4,194,304 states.

- `delta_midnight.py`: exact cycle/basin enumeration and seeded repeated perturbation.
- `midnight_results.json`: complete result and failure examples (bit positions count from the least significant bit, starting at zero).
- `run.txt`: console output from the run (local filesystem path removed).
- `Rule57_Report_ZH.pdf`: illustrated Chinese technical report (public edition).
- `README.zh-CN.md`: Chinese overview and scope.
- `requirements.txt`: tested NumPy version.
- `LICENSE`: MIT license.

## Local update conventions

With left neighbor L, center C, and right neighbor R, bit index 4L + 2C + R of rule number gives the new center cell. Updates are synchronous and wrap on the ring. Rule 57 flips C unless L=0 and R=1. Rule 50 sets the new bit to (NOT C) AND (L OR R).

The initial qualifying-cycle search is shape-agnostic, but recovery is defined by re-entry to the same exact finite cycle. The follow-up comparison explicitly chooses the checkerboard cycle to measure. The model has no adaptive rule, independent timing, resource exchange or reproduction. Finite evidence does not establish a universal result over untested ring lengths, asynchronous dynamics, arbitrary disturbances, or functional survival.

## License

MIT. See [LICENSE](LICENSE).
