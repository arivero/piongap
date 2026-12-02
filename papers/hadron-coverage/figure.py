"""Plot the measured baryon/meson ordering directly from the archived mass scan."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
data = here.parents[1] / "lattice/staggered-hadrons/results/crossings-10.json"
fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.4, 3.1), constrained_layout=True)
for ax, entry in zip(axes, json.loads(data.read_text()), strict=True):
    points = entry["scan"] + entry["endpoints"]
    scan = sorted((row for row in points if row["mass"] <= 1), key=lambda row: row["mass"])
    ax.axhline(0, color="0.35", lw=0.8)
    ax.plot([row["mass"] for row in scan], [row["difference"] for row in scan],
            ".-", color="#195b78", lw=1.3, markersize=4)
    for lower, upper in entry["brackets"]:
        ax.axvline((upper+lower)/2, color="#a84a26", ls=":", lw=1)
    ax.set(title=f"Length {entry['cell_length']:g}", xlabel="Staggered mass")
axes[0].set_ylabel(r"$E_{B=1,0}-E_{B=0,1}$")
fig.savefig(here / "sector-ordering.png", dpi=210)
