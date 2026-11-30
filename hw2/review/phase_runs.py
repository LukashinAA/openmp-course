"""Measure initialization and deposition separately from grid merging."""
import csv
import os
from pathlib import Path
import subprocess
import sys

variant = sys.argv[1] if len(sys.argv) > 1 else "8"
counts = (65536, 262144, 1048576, 5000000, 12000000)
output = Path("results")
output.mkdir(exist_ok=True)
with (output / "private_phases.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(["threads", "n", "rep", "scatter", "merge", "time", "result"])
    for threads in (1, 2, 4, 8):
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                   OMP_PROC_BIND="FALSE")
        for n in counts:
            for rep in range(6):
                out = subprocess.check_output(
                    ["./build/cic", variant, "private-phases", str(n)], env=env, text=True)
                fields = dict(line.split() for line in out.splitlines() if len(line.split()) == 2)
                if rep:
                    writer.writerow([threads, n, rep, *(fields[k] for k in
                                      ("SCATTER", "MERGE", "TIME", "RESULT"))])
