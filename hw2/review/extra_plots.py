"""Plot relative-to-seq speedup, private phases and the 2D comparison."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def medians(file, keys, value):
    groups = defaultdict(list)
    with Path("results", file).open() as f:
        for row in csv.DictReader(f):
            groups[tuple(row[key] for key in keys)].append(float(row[value]))
    return {key: median(vals) for key, vals in groups.items()}

times = medians("methods.csv", ("method", "threads"), "time")
fig, ax = plt.subplots(layout="constrained")
for method in ("critical", "atomic", "private", "reduction"):
    threads = sorted(int(t) for m, t in times if m == method)
    ax.plot(threads, [times[("seq", "1")] / times[(method, str(t))] for t in threads],
            marker="o", label=method)
ax.axhline(1, linestyle="--", color="gray")
ax.set(xticks=threads, xlabel="Число потоков", ylabel="Ускорение относительно seq",
       title="Перенос заряда, вариант 8")
ax.legend()
ax.grid(alpha=0.3)
fig.savefig("plots/methods_vs_seq.png", dpi=150)
plt.close(fig)

scatter = medians("private_phases.csv", ("threads", "n"), "scatter")
merge = medians("private_phases.csv", ("threads", "n"), "merge")
threads = sorted({int(t) for t, _ in scatter})
fig, axs = plt.subplots(2, 2, figsize=(9, 6), sharex=True, sharey=True, layout="constrained")
for t, ax in zip(threads, axs.flat):
    counts = sorted(int(n) for th, n in scatter if int(th) == t)
    for label, series in (("Подготовка и раскладка", scatter), ("Слияние", merge)):
        ax.plot([n / 1048576 for n in counts], [1000 * series[(str(t), str(n))] for n in counts],
                marker="o", label=label)
    ax.set(xscale="log", title=f"{t} поток(а/ов)")
    ax.grid(alpha=0.3)
axs.flat[0].legend(fontsize=8)
fig.supxlabel("Частиц на узел")
fig.supylabel("Время, мс")
fig.savefig("plots/private_phases.png", dpi=150)
plt.close(fig)

external = medians("external.csv", ("v", "method", "threads"), "time")
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True, layout="constrained")
for v, ax in zip(("11", "12"), axs):
    for method in ("seq", "critical", "atomic", "private", "reduction", "external"):
        threads = sorted(int(t) for v0, m, t in external if v0 == v and m == method)
        ax.plot(threads, [1000 * external[(v, method, str(t))] for t in threads],
                marker="o", label=method)
    ax.set(yscale="log", xticks=threads, title=f"Вариант {v}", xlabel="Число потоков")
    ax.grid(alpha=0.3)
axs[0].set_ylabel("Время, мс")
axs[1].legend(fontsize=8)
fig.savefig("plots/external.png", dpi=150)
plt.close(fig)
