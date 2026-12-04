# plot_boundaries.py - to-scale figure of the stability boundaries (Praditi)
# (a) collision, Roche limit, Roche lobe and Hill radii around planet b
# (b) star's Roche limit, infall and escape distances for the whole system
# python plot_boundaries.py -> results/boundaries_report.png (white), results/boundaries_slides.png (dark)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

# planet data (Agol et al. 2021), in AU and Msun
MS, ME, RE, RSUN = 0.0898, 3.0034896e-6, 4.26352e-5, 0.00465047
A  = np.array([0.01154,0.01580,0.02227,0.02925,0.03849,0.04683,0.06189])
M  = np.array([1.374,1.308,0.388,0.692,1.039,1.321,0.326])*ME
R  = np.array([1.116,1.097,0.788,0.920,1.045,1.129,0.755])*RE
RS = 0.1192*RSUN
rho = lambda m, r: m/(4/3*np.pi*r**3)   # mean density

# limits for the b-c pair, with both at b's distance
mb, mc, Rb, Rc, a = M[0], M[1], R[0], R[1], A[0]
hill_b   = a*(mb/(3*MS))**(1/3)
q        = mb/MS; q13 = q**(1/3)
lobe_b   = a*0.49*q13**2/(0.6*q13**2+np.log(1+q13))
mhill_bc = ((mb+mc)/(3*MS))**(1/3)*a
roche_bc = max(2.44*Rb*(rho(mb,Rb)/rho(mc,Rc))**(1/3), 2.44*Rc*(rho(mc,Rc)/rho(mb,Rb))**(1/3))
coll_bc  = Rb+Rc
# star-planet limits
roche_star = 2.44*RS*(rho(MS,RS)/rho(mb,Rb))**(1/3)
r_escape   = 2*A[6]
r_infall   = a - 2*hill_b      # drawn for a circular orbit

def draw(style):
    dark = style == "dark"
    fg = "#fff5eb" if dark else "#191919"; grey = "#999999" if dark else "#666666"
    plt.rcParams.update({"font.size": 12, "text.color": fg, "axes.labelcolor": fg,
                         "xtick.color": fg, "ytick.color": fg, "axes.edgecolor": grey})
    fig, ax = plt.subplots(1, 2, figsize=(14, 6.6))
    if dark:
        fig.patch.set_facecolor("#191919")
        for a_ in ax: a_.set_facecolor("#191919")

    # (a) around planet b, in units of 1e-4 AU
    s = 1e4
    rings = [
        (2*lobe_b,  "#e8a33d", "--", f"close encounter: 2 Roche lobes = {2*lobe_b*s:.1f}×10⁻⁴ AU  (stop / flag)"),
        (mhill_bc,  "#4c9be8", "-",  f"mutual Hill radius (b,c) = {mhill_bc*s:.1f}×10⁻⁴ AU  (flag)"),
        (hill_b,    "#4c9be8", ":",  f"Hill radius of b = {hill_b*s:.1f}×10⁻⁴ AU"),
        (lobe_b,    "#e8a33d", ":",  f"Roche lobe of b = {lobe_b*s:.1f}×10⁻⁴ AU"),
        (roche_bc,  "#e85d5d", "-",  f"Roche limit (b,c) = {roche_bc*s:.2f}×10⁻⁴ AU  (stop)"),
        (coll_bc,   "#9b59b6", "-",  f"collision: R_b + R_c = {coll_bc*s:.2f}×10⁻⁴ AU  (stop)"),
    ]
    for r, c, ls, lab in rings:
        ax[0].add_patch(Circle((0, 0), r*s, fill=False, color=c, ls=ls, lw=2, label=lab))
    ax[0].add_patch(Circle((0, 0), Rb*s, color=fg, alpha=0.85))
    ax[0].annotate("planet b (true size)", xy=(0.35, -0.3), xytext=(1.9, -4.3), fontsize=10, color=fg,
                   arrowprops=dict(arrowstyle="->", color=fg, lw=1))
    ax[0].plot([0, 0], [0, 0])
    ax[0].annotate("to star", xy=(-4.6, 0), xytext=(-3.4, 0), color=grey, fontsize=10,
                   arrowprops=dict(arrowstyle="->", color=grey), va="center")
    ax[0].set_xlim(-4.8, 4.8); ax[0].set_ylim(-4.8, 4.8); ax[0].set_aspect("equal")
    ax[0].set_xlabel("distance from planet b (10⁻⁴ AU)"); ax[0].set_ylabel("10⁻⁴ AU")
    ax[0].set_title("(a) Planet-pair boundaries around planet b (to scale)", color=fg)
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), fontsize=9.5, frameon=False, ncol=1)

    # (b) whole system, star at the centre
    th = np.linspace(0, 2*np.pi, 400)
    for k, ak in enumerate(A):
        ax[1].plot(ak*np.cos(th), ak*np.sin(th), color=grey, lw=0.8, alpha=0.6)
    ax[1].plot(r_escape*np.cos(th), r_escape*np.sin(th), color="#6fbf73", lw=2, ls="--",
               label=f"escape distance: 2 × a_h = {r_escape:.3f} AU (+ energy > 0, moving out)")
    ax[1].plot(r_infall*np.cos(th), r_infall*np.sin(th), color="#e8a33d", lw=2,
               label=f"infall: b's periapsis − 2 r_H = {r_infall:.4f} AU (0.95 a_b)")
    ax[1].add_patch(Circle((0, 0), roche_star, color="#e85d5d", alpha=0.35,
                           label=f"star's Roche limit for b = {roche_star:.4f} AU"))
    ax[1].add_patch(Circle((0, 0), RS, color="#ffb347", label=f"star (R = {RS:.5f} AU)"))
    ax[1].plot(A[6], 0, "o", color=fg, ms=4); ax[1].text(A[6]+0.004, 0.004, "h", color=fg, fontsize=10)
    ax[1].plot(A[0], 0, "o", color=fg, ms=4); ax[1].text(A[0]+0.002, 0.004, "b", color=fg, fontsize=10)
    ax[1].set_xlim(-0.135, 0.135); ax[1].set_ylim(-0.135, 0.135); ax[1].set_aspect("equal")
    # zoom on the inner region
    ins = ax[1].inset_axes([0.62, 0.02, 0.36, 0.36])
    if dark: ins.set_facecolor("#191919")
    ins.plot(A[0]*np.cos(th), A[0]*np.sin(th), color=grey, lw=1)
    ins.plot(r_infall*np.cos(th), r_infall*np.sin(th), color="#e8a33d", lw=2)
    ins.add_patch(Circle((0, 0), roche_star, color="#e85d5d", alpha=0.35))
    ins.add_patch(Circle((0, 0), RS, color="#ffb347"))
    ins.plot(A[0], 0, "o", color=fg, ms=4)
    ins.set_xlim(-0.014, 0.014); ins.set_ylim(-0.014, 0.014); ins.set_aspect("equal")
    ins.set_xticks([]); ins.set_yticks([])
    for sp in ins.spines.values(): sp.set_color(fg)
    ins.set_title("zoom: inner 0.014 AU", fontsize=9, color=fg)
    ax[1].indicate_inset_zoom(ins, edgecolor=fg)
    ax[1].set_xlabel("x (AU)"); ax[1].set_ylabel("y (AU)")
    ax[1].set_title("(b) Star-planet boundaries (grey: planet orbits)", color=fg)
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), fontsize=9.5, frameon=False)

    fig.tight_layout()
    out = "results/boundaries_slides.png" if dark else "results/boundaries_report.png"
    fig.savefig(out, dpi=200, facecolor=fig.get_facecolor())
    print("saved", out)

draw("light"); draw("dark")
