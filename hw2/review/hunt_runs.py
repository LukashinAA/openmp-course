"""Repeat TSan runs on the original seminar examples; save every outcome."""
import csv
import os
from pathlib import Path
import re
import subprocess

output = Path("results")
output.mkdir(exist_ok=True)
with (output / "hunt_tsan.csv").open("w", newline="") as stream, \
     (output / "hunt_tsan.log").open("w") as log:
    rows = csv.writer(stream)
    rows.writerow(["fragment", "requested_threads", "n", "rep",
                   "exit", "warnings", "result", "status"])
    for fragment in range(1, 9):
        for threads in (2, 4):
            for n in (2048, 100000):
                for rep in range(1, 6):
                    env = dict(os.environ, OMP_NUM_THREADS=str(threads),
                               OMP_DYNAMIC="FALSE",
                               TSAN_OPTIONS="ignore_noninstrumented_modules=1 halt_on_error=0 exitcode=66")
                    cmd = [f"./build/hunt{fragment}_tsan", str(n)]
                    try:
                        run = subprocess.run(cmd, env=env, text=True,
                                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=10)
                        code, out = run.returncode, run.stdout
                        status = "fatal" if "FATAL: ThreadSanitizer" in out else "completed"
                        if code not in (0, 66):
                            status = "failed"
                    except subprocess.TimeoutExpired as error:
                        code, status = "", "timeout"
                        out = (error.stdout or b"").decode(errors="replace")
                    found = re.search(r"^RESULT (\S+)", out, re.M)
                    rows.writerow([fragment, threads, n, rep, code,
                                   out.count("WARNING: ThreadSanitizer:"),
                                   found[1] if found else "", status])
                    log.write(f"\n===== hunt{fragment}, threads={threads}, N={n}, rep={rep} =====\n{out}")
