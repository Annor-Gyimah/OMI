"""Figure 3: restart experiments, currents only, linear time interpolation."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))["series"]
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["font.size"] = 11
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
for ax, i, t, lab, ti in ((axes[0], 1, "2025-08-14 17:00:19", "a", "Drifter 1, restarted 14 August, 17:00 UTC"),
                          (axes[1], 2, "2025-08-06 19:30:17", "b", "Drifter 2, restarted 6 August, 19:30 UTC")):
    O, R, _ = S[(i, t)]
    O, R = O.loc[:192], R.loc[:192]
    ax.plot(O.index / 24, O - O[0], color="k", lw=1.8, label="Original trajectory (%.0f km at restart)" % O[0])
    ax.plot(R.index / 24, R - R[0], color="#C0392B", lw=1.8, label="Restarted at observed position (0 km at restart)")
    ax.axhline(0, color="k", lw=.7)
    ax.axvline(5, color="#555", ls=":", lw=1.3)
    ax.text(5.08, 218, "5 days\n(Table 2)", fontsize=9.5, color="#444", va="top")
    ax.set_xlim(0, 8)
    ax.set_ylim(-20, 290)
    ax.set_xlabel("Days since restart")
    ax.set_title(ti, fontsize=11.5)
    ax.grid(True, ls="--", alpha=.4)
    ax.legend(fontsize=10, loc="upper left", bbox_to_anchor=(.075, 1))
    ax.text(.012, .975, "(%s)" % lab, transform=ax.transAxes, fontsize=15, fontweight="bold", va="top")
axes[0].set_ylabel("Growth in separation since restart (km)")
fig.tight_layout()
fig.savefig("MODIFIED FIGURES/fig3_restart_results.png", dpi=350, bbox_inches="tight")
print("saved")
