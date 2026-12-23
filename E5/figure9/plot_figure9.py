from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
source = Path(__file__).resolve().parent / "mechanism_summary.csv"
with source.open(encoding="utf-8-sig") as file:
    rows = list(csv.DictReader(file))
fig, axes = plt.subplots(1, 3, figsize=(7.1, 3.35), layout="constrained")
styles = [("shared", 0, "#2272b4", "-", "Shared, synchronous"),
          ("shared", 10, "#cf531e", "-", "Shared, delayed"),
          ("independent", 0, "#15806a", "--", "Separate, synchronous"),
          ("independent", 10, "#783e98", ":", "Separate, delayed")]
for ax, beta_r in zip(axes, (.15, .30, .50)):
    for pool, tau, color, line, label in styles:
        data = sorted((row for row in rows if row["mode"] == "factorial" and float(row["beta_r"]) == beta_r and row["pool"] == pool and int(row["tau"]) == tau), key=lambda row: float(row["beta_o"]))
        assert len(data) == 21
        x, mean, low, high = [[float(row[key]) for row in data] for key in ("beta_o", "nr_per_started_mean", "nr_per_started_mean95_low", "nr_per_started_mean95_high")]
        ax.plot(x, mean, color=color, linestyle=line, label=label)
        ax.fill_between(x, low, high, color=color, alpha=.15, linewidth=0)
    ax.set(title=rf"$\beta_R={beta_r:.2f}$", xticks=[0,.25,.5,.75,1])
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=.20)
axes[0].set_ylabel("Mean cumulative activated nodes\nper started repost source")
fig.supxlabel(r"Original-source transmission probability $\beta_O$", fontsize=10)
fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=2, frameon=False, fontsize=9)
fig.savefig(Path(__file__).resolve().parent / "pool_timing_verified.png", dpi=600)

