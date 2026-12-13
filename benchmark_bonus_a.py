#!/usr/bin/env python
"""Bonus A -- parallel exponential search benchmark.

Benchmarks the three exponential workloads serially and with
``ProcessPoolExecutor`` at K = 1, 2, 4, 8 and verifies that the parallel
results exactly match the serial results:

* brute-force PDP (lab3)
* brute-force motif search (lab5)
* Lab 7 reversal-distance BFS

Usage (from the repository root):

    PYTHONPATH=src python benchmark_bonus_a.py --out bonus_benchmark.txt

or, after ``pip install -e .``:

    python benchmark_bonus_a.py

Guarding the entry point with ``if __name__ == "__main__":`` is required so
that worker processes (spawn start method) do not re-enter the benchmark.
"""

import argparse
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from biotoolkit import lab3_pdp_brute, lab5_motif_score, lab7_rearrangements
from biotoolkit import parallel

JOBS_LIST = (1, 2, 4, 8)

PDP_L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
MOTIF_LEN = 4
BFS_N = 6


def _load_motif():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "data", "motif_example.txt")
    if not os.path.exists(path):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "motif_example.txt")
    with open(path, encoding="utf-8") as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def _bench(name, serial_fn, parallel_fn, jobs_list, out_lines):
    """Run the serial baseline, then each parallel K, and record wall-clock
    time, speedup, and result equality in ``out_lines``."""
    t0 = time.time()
    serial_result = serial_fn()
    serial_time = time.time() - t0
    out_lines.append(f"{name}: serial wall={serial_time:.3f}s")
    ok_all = True
    for k in jobs_list:
        t0 = time.time()
        result = parallel_fn(jobs=k)
        wall = time.time() - t0
        matches = (result == serial_result)
        ok_all = ok_all and matches
        speedup = serial_time / wall if wall > 0 else float("inf")
        out_lines.append(f"  K={k:<2} wall={wall:.3f}s speedup={speedup:6.2f}x "
                         f"match={matches}")
    return ok_all


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="bonus_benchmark.txt",
                        help="benchmark report file (default: bonus_benchmark.txt)")
    args = parser.parse_args()

    motif = _load_motif()
    lines = []
    lines.append("BioToolkit Bonus A -- parallel exponential search benchmark")
    lines.append("=" * 60)
    lines.append(f"workloads: PDP(L={PDP_L}), motif n={len(motif)} motif_len={MOTIF_LEN}, "
                 f"BFS n={BFS_N}")
    lines.append("")

    ok = True
    ok = _bench("brute-force PDP",
                lambda: sorted(lab3_pdp_brute.brute_force_pdp(list(PDP_L))),
                lambda jobs: parallel.parallel_brute_force_pdp(list(PDP_L), jobs),
                JOBS_LIST, lines) and ok

    ok = _bench("brute-force motif search",
                lambda: lab5_motif_score.brute_force_motif(motif, MOTIF_LEN),
                lambda jobs: parallel.parallel_brute_force_motif(motif, MOTIF_LEN, jobs),
                JOBS_LIST, lines) and ok

    ok = _bench("reversal-distance BFS counting",
                lambda: lab7_rearrangements.bfs_distances(BFS_N),
                lambda jobs: parallel.parallel_bfs_distances(BFS_N, jobs),
                JOBS_LIST, lines) and ok

    lines.append("")
    lines.append(f"parallel results match serial: {ok}")
    report = "\n".join(lines) + "\n"
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(report)
    sys.stdout.write(report)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
