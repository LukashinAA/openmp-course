"""Check fixes against analytic or sequential references and collect examples."""
import csv
import math
import os
import subprocess
import sys

def run(program, n, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               OMP_PROC_BIND="FALSE")
    out = subprocess.check_output([f"./build/{program}", str(n)], env=env,
                                  text=True, timeout=20)
    fields = dict(line.split() for line in out.splitlines() if len(line.split()) == 2)
    return float(fields["RESULT"]), float(fields["TIME"])

def main():
    n = 100000
    expected = {1: run("hunt1", n, 1)[0], 2: run("fix2", n, 1)[0],
                3: n // 3 - 1, 4: 0, 5: run("hunt5", n, 1)[0],
                6: run("hunt6", n, 1)[0], 7: n * (n - 1) / 2,
                8: 2.5 * math.sqrt(2)}
    if abs(expected[2] - 0.746824) >= 0.008:
        raise ValueError("Оценка интеграла вне допустимой статистической погрешности")
    writer = csv.writer(sys.stdout)
    writer.writerow(["program", "threads", "n", "rep", "result", "time", "expected"])
    for k, reference in expected.items():
        fixed = f"fix{k}" if k != 8 else "hunt8"
        for threads in (1, 2, 4):
            value, time = run(fixed, n, threads)
            if not math.isclose(value, reference, rel_tol=1e-8, abs_tol=1e-9):
                raise ValueError((fixed, value, reference))
            writer.writerow([fixed, threads, n, 1, value, time, reference])
    if "--evidence" in sys.argv:
        for program, size, reference in (("hunt3", n, expected[3]),
                                         ("hunt2", 2000000, 0.746824),
                                         ("fix2", 2000000, 0.746824)):
            for threads in (1, 2, 4):
                for rep in range(1, 6):
                    value, time = run(program, size, threads)
                    writer.writerow([program, threads, size, rep, value, time, reference])

if __name__ == "__main__":
    main()
