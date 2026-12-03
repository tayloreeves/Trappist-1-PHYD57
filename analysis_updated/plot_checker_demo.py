# plot_checker_demo.py - closest planet pair over time for the checker_demo runs (Praditi)
# run checker_demo first, then: python plot_checker_demo.py
# saves results/checker_demo_report.png (white) and results/checker_demo_slides.png (dark)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# file, title, stab_check stop time, exploratory stop time, how it ended (times from checker_demo output)
runs = [
    ("results/checker_demo_f1.csv",  "Real masses", None,   None,   "no flags in 300 yr"),
    ("results/checker_demo_f10.csv", "Masses × 10", 61.459, 61.460, "d–e collide 0.001 yr later"),
    ("results/checker_demo_f30.csv", "Masses × 30", 0.095,  0.701,  "planet d escapes"),
]


def draw(dark):
    fg = "#fff5eb" if dark else "#191919"
    grey = "#999999" if dark else "#666666"
    plt.rcParams.update({"font.size": 12, "text.color": fg, "axes.labelcolor": fg,
                         "xtick.color": fg, "ytick.color": fg, "axes.edgecolor": grey})
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), sharey=True)
    if dark:
        fig.patch.set_facecolor("#191919")

    for a, (f, title, t1, t2, end) in zip(ax, runs):
        if dark:
            a.set_facecolor("#191919")
        d = np.genfromtxt(f, delimiter=",", names=True)
        a.semilogy(d["t_yr"], d["min_sep_hill"], color="#4c9be8", lw=1)

        # Hill radius line: below it the pair is flagged
        a.axhline(1.0, color="#4c9be8", ls="--", lw=1.2)
        a.text(0.02, 1.08, "mutual Hill radius (flag)", transform=a.get_yaxis_transform(),
               fontsize=9, color="#4c9be8")

        if t1 is not None:   # where stab_check stops
            a.axvline(t1, color="#e8a33d", lw=1.5)
            a.text(t1, 40, " stab_check\n stops here", color="#e8a33d", fontsize=9, va="top")
        if t2 is not None:   # where the exploratory checker stops
            a.axvline(t2, color="#e85d5d", lw=1.5, ls=":")
            a.text(0.98, 0.04, f"exploratory: {end}", transform=a.transAxes, ha="right",
                   fontsize=9.5, color="#e85d5d")
        else:
            a.text(0.98, 0.04, end, transform=a.transAxes, ha="right", fontsize=9.5, color=grey)

        a.set_title(title, color=fg)
        a.set_xlabel("time (years)")
        a.set_ylim(0.08, 60)
        a.grid(alpha=0.2)

    ax[0].set_ylabel("closest planet pair (mutual Hill radii)")
    fig.suptitle("Following systems past close encounters with stab_check_exploratory", color=fg)
    fig.tight_layout()
    out = "results/checker_demo_slides.png" if dark else "results/checker_demo_report.png"
    fig.savefig(out, dpi=200, facecolor=fig.get_facecolor())
    print("saved", out)


draw(False)
draw(True)
