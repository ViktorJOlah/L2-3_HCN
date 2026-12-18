#%%
"""
Figure 4e,f  -  Dendritic NMDA receptor distribution in a L2/3 PC model (no HCN)

NMDA receptors are placed in a spine that is moved, one after the other, onto
each of the 37 apical dendritic sections. The NMDA:AMPA ratio of the synapse
(syn_g_duo.ntar) follows a Gaussian of the distance from the soma:

    ntar = 3 * exp(-0.5 * ((distance - pos) / width) ** 2)

and the activation voltage of the Mg2+ block is shifted by `vshift`.
For every (pos, width, vshift) the somatic EPSP half-width is measured for each
location, and the mean proximal (< 100 um) and distal (> 100 um) half-widths
are compared.

    Fig 4e : proximal / distal half-width ratio over the (pos, width) grid
    Fig 4f : EPSP half-width vs dendritic distance for the best fit
             (pos = 0 um, width = 150 um, vshift = 20 mV), with inset traces

Run from this folder, after compiling the mechanisms (see README.md):
    python NMDA_distribution.py
or cell by cell (#%%) in VS Code / Spyder / Jupyter.
Results (CSV + PNG/PDF) are written to ./results
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from neuron import h

h.load_file('stdrun.hoc')
h.load_file("init.hoc")          # morphology + biophysics (no HCN: gbar_Ih_OV = 0)

RESULTS_DIR = "results"
os.makedirs(RESULTS_DIR, exist_ok=True)

#%%
##### create detachable spine #####

spine_head = h.Section(name="spine_head")
spine_neck = h.Section(name="spine_neck")

spine_head.L = 0.6
spine_head.diam = 0.6
spine_neck.diam = 0.1
spine_neck.L = 2

spine_neck.Ra = 100
spine_head.Ra = 150
spine_neck.insert('pas')
spine_head.insert('pas')
spine_head.e_pas = -95.9708480834961
spine_neck.e_pas = -95.9708480834961

spine_head.connect(spine_neck(0), 1)
spine_neck.connect(h.apic[10](0), 1)

h.tstop = 400        # ms
SYN_ONSET = 50       # ms
N_APIC = 37          # number of apical sections in the reconstruction

#%%
##### EPSP half-width #####

def run_hwdt(v):
    """Half-width (ms) of the somatic EPSP. Baseline is taken at 40 ms."""
    v = np.asarray(v)
    peak_at = np.argmax(v)
    baseline = v[int((40/h.dt) - 1)]
    peak = np.max(v)
    hwdt_1 = 0
    hwdt_1_where = 0
    for i in range(peak_at-int(40/h.dt)):
        if v[peak_at-i] < (peak - (peak-baseline)/2):
            hwdt_1 = v[peak_at-i]
            hwdt_1_where = peak_at-i
            break

    for i in range(v.shape[0]-peak_at-1):
        if v[peak_at+i] < hwdt_1:
            hwdt_2_where = peak_at+i
            break
    try:
        hwdt = (hwdt_2_where - hwdt_1_where) * h.dt
    except NameError:
        hwdt = 0
    return hwdt

#%%
##### NMDA distribution #####
# With gmax = 0.0003 uS the results of Jayant et al. are recapitulated
# (<1 mV at the soma, ~26 mV spine head depolarization upon an EPSP).
# Gaussian: y = exp(-0.5*((x-xc)/w)^2). Changing its centre and width
# approximates many distributions (uniform, linear, exponential, hot-zone).

def set_NMDA(pos, hwdt_G, vshift1, keep_traces=False):
    """Move the spine over every apical section and measure the somatic EPSP.

    Returns a dict with the per-location distance, half-width and amplitude,
    the mean proximal (<100 um) and distal (>100 um) half-widths and,
    if keep_traces is True, the time and somatic voltage traces.
    """
    prox_list = []
    dist_list = []
    out = {"distance": [], "hwdt": [], "amplitude": [], "traces": []}

    syn = h.syn_g_duo(spine_head(0.5))
    t = h.Vector().record(h._ref_t)
    for i in range(N_APIC):
        spine_neck.connect(h.apic[i](0), 1)
        h.distance(0, h.soma(0.5))
        distance1 = h.distance(h.apic[i](0.5))

        syn.onset = SYN_ONSET
        syn.gmax = 0.0003
        ntar_adj = np.exp(-0.5*((distance1-pos)/hwdt_G)**2)
        syn.ntar = 3*ntar_adj
        syn.vshift = vshift1

        v = h.Vector().record(h.soma(0.5)._ref_v)
        h.run()

        v_baseline = v[int(45/h.dt)]
        amplitude = np.max(np.asarray(v)) - v_baseline
        hwdt_epsp = run_hwdt(v)

        if distance1 < 100 and hwdt_epsp > 0:
            prox_list.append(hwdt_epsp)
        elif distance1 > 100 and hwdt_epsp > 0:
            dist_list.append(hwdt_epsp)

        out["distance"].append(distance1)
        out["hwdt"].append(hwdt_epsp)
        out["amplitude"].append(amplitude)
        if keep_traces:
            out["traces"].append(np.asarray(v).copy())

    out["t"] = np.asarray(t).copy()
    out["prox"] = np.mean(np.asarray(prox_list))
    out["dist"] = np.mean(np.asarray(dist_list))
    print(pos, hwdt_G, vshift1, out["prox"], out["dist"])
    return out


#%%
##### Fig 4e: map the parameter space (no HCN) #####
# Original exploration: pos in range(0,300,50), width in range(50,550,100),
# vshift in range(4,24,2). Fig 4e shows the (pos, width) plane at the
# best-fit vshift. Add more vshift values to repeat the full 3D search
# (each parameter set takes ~20-30 s).

NMDA_POS = list(range(0, 300, 50))       # Gaussian centre, um from soma
NMDA_WIDTH = list(range(50, 550, 100))   # Gaussian half-width (dispersion), um
NMDA_VSHIFT = [20]                       # Mg block shift, mV

BEST_NMDA = (0, 150, 20)                 # (pos, width, vshift): red asterisk

FIG4E_CSV = os.path.join(RESULTS_DIR, "fig4e_NMDA_parameter_space.csv")
RERUN_SWEEP = False   # set True to recompute even if the CSV already exists

if RERUN_SWEEP or not os.path.exists(FIG4E_CSV):
    rows = []
    for j in NMDA_POS:
        for k in NMDA_WIDTH:
            for l in NMDA_VSHIFT:
                res = set_NMDA(j, k, l)
                rows.append([j, k, l, res["prox"], res["dist"], res["prox"]/res["dist"]])
    np.savetxt(FIG4E_CSV, np.asarray(rows), delimiter=",", fmt="%.6g",
               header="pos_um,width_um,vshift_mV,prox_hwdt_ms,dist_hwdt_ms,prox_dist_ratio",
               comments="")
grid4 = np.genfromtxt(FIG4E_CSV, delimiter=",", names=True)

#%%
##### Fig 4f: best solution #####
best = set_NMDA(*BEST_NMDA, keep_traces=True)

FIG4F_CSV = os.path.join(RESULTS_DIR, "fig4f_best_fit_hwdt_vs_distance.csv")
np.savetxt(FIG4F_CSV,
           np.column_stack([best["distance"], best["hwdt"], best["amplitude"]]),
           delimiter=",", fmt="%.6g",
           header="distance_um,hwdt_ms,amplitude_mV", comments="")

#%%
##### Plot Fig 4e,f #####

def plot_ratio_map(ax, x, y, z, xlabel, ylabel, best_xy=None):
    """Interpolated heat map of the proximal/distal half-width ratio."""
    xs, ys = np.unique(x), np.unique(y)
    Z = np.full((ys.size, xs.size), np.nan)
    for xi, yi, zi in zip(x, y, z):
        Z[np.searchsorted(ys, yi), np.searchsorted(xs, xi)] = zi
    im = ax.imshow(Z, origin="lower", aspect="auto", cmap="jet",
                   interpolation="bilinear",
                   extent=[xs[0], xs[-1], ys[0], ys[-1]])
    if best_xy is not None:
        ax.plot(*best_xy, marker="*", color="red", markersize=12, clip_on=False)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    cb = plt.colorbar(im, ax=ax)
    cb.set_label("proximal hwdt / distal hwdt")
    return im


fig, axs = plt.subplots(1, 2, figsize=(10, 4))

# --- Fig 4e ---
sel = grid4["vshift_mV"] == BEST_NMDA[2]
plot_ratio_map(axs[0], grid4["pos_um"][sel], grid4["width_um"][sel],
               grid4["prox_dist_ratio"][sel],
               "Distance from soma (\u00b5m)", "NMDA dispersion half-width (\u00b5m)",
               best_xy=BEST_NMDA[:2])
axs[0].set_title("e  NMDA params. (vshift = %g mV)" % BEST_NMDA[2], loc="left")

# --- Fig 4f ---
d = np.asarray(best["distance"])
hw = np.asarray(best["hwdt"])
ok = hw > 0
axs[1].plot(d[ok], hw[ok], "o", mfc="white", mec="black")
axs[1].set_xlabel("Dendritic distance (\u00b5m)")
axs[1].set_ylabel("EPSP halfwidth (ms)")
axs[1].set_xlim(-10, 310)
axs[1].set_ylim(0, None)
axs[1].set_title("f  NMDA best fit (no HCN)", loc="left")

# inset: amplitude-normalised EPSPs from a proximal (~50 um) and distal (~250 um) spine
ins = axs[1].inset_axes([0.06, 0.05, 0.42, 0.38])
for target, col in ((50, "#9ACD32"), (250, "#228B22")):
    idx = int(np.argmin(np.abs(d - target)))
    v = best["traces"][idx]
    base = v[int(45/h.dt)]
    tt = best["t"]
    win = (tt > 40) & (tt < 200)
    ins.plot(tt[win], (v[win]-base)/np.max(v[win]-base), color=col,
             label="%s (%d \u00b5m)" % ("proximal" if target < 100 else "distal", d[idx]))
ins.set_xticks([]); ins.set_yticks([])
ins.legend(fontsize=7, frameon=False)

fig.tight_layout()
fig.savefig(os.path.join(RESULTS_DIR, "Fig4ef.png"), dpi=300)
fig.savefig(os.path.join(RESULTS_DIR, "Fig4ef.pdf"))
plt.show()

# %%
