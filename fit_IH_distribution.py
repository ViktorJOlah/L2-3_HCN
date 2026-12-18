#%%
"""
Figure 6b,c  -  Dendritic HCN (Ih) distribution in a L2/3 PC model with NMDA

The best-fit NMDA distribution from Fig 4 (pos = 0 um, width = 150 um,
vshift = 20 mV) is kept, and HCN channels (Ih_OV.mod) are added with a
Gaussian density along the somato-dendritic axis:

    gbar_Ih_OV = g_max * exp(-0.5 * ((distance - pos) / width) ** 2)

    Fig 6b : proximal / distal EPSP half-width ratio over the
             (g_max, width) grid, HCN centred at the soma (pos = 0)
    Fig 6c : EPSP half-width change after HCN block
             (hwdt without HCN / hwdt with HCN) vs dendritic distance

"HCN block" is simulated as in the original analysis, by setting g_max to
1e-12 S/cm2 with the same set_Ih() function.

Run from this folder, after compiling the mechanisms (see README.md):
    python fit_IH_distribution.py
or cell by cell (#%%) in VS Code / Spyder / Jupyter.
Results (CSV + PNG/PDF) are written to ./results
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from neuron import h

h.load_file('stdrun.hoc')
h.load_file("init.hoc")

RESULTS_DIR = "results"
os.makedirs(RESULTS_DIR, exist_ok=True)

# As in the analysis used for the paper, the somatic value of the Gaussian is
# written to soma.g_pas (somatic leak) rather than to soma.gbar_Ih_OV.
# Keep True to reproduce the published Fig 6. Set False to put it into the
# somatic HCN conductance instead (this changes the results).
SOMA_VALUE_TO_G_PAS = True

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
spine_neck.insert('Ih_OV')
spine_neck.gbar_Ih_OV = 0
spine_neck.insert('pas')
spine_head.insert('Ih_OV')
spine_head.gbar_Ih_OV = 0
spine_head.insert('pas')
spine_head.e_pas = -95.9708480834961
spine_neck.e_pas = -95.9708480834961

spine_head.connect(spine_neck(0), 1)
spine_neck.connect(h.apic[10](0), 1)

h.tstop = 400        # ms
SYN_ONSET = 50       # ms
N_APIC = 37          # apical sections
N_DEND = 56          # basal sections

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
##### NMDA synapse (best fit from Fig 4) #####

syn = h.syn_g_duo(spine_head(0.5))
syn.onset = SYN_ONSET
syn.gmax = 0.0003

BEST_NMDA = (0, 150, 20)   # (pos um, width um, vshift mV), from NMDA_distribution.py


def set_NMDA(pos, hwdt_G, vshift1, keep_traces=False):
    """Move the spine over every apical section and measure the somatic EPSP."""
    prox_list = []
    dist_list = []
    out = {"distance": [], "hwdt": [], "traces": []}
    t = h.Vector().record(h._ref_t)

    for i in range(N_APIC):
        spine_neck.connect(h.apic[i](0), 1)
        h.distance(0, h.soma(0.5))
        distance1 = h.distance(h.apic[i](0.5))

        ntar_adj = np.exp(-0.5*((distance1-pos)/hwdt_G)**2)
        syn.ntar = 3*ntar_adj
        syn.vshift = vshift1

        v = h.Vector().record(h.soma(0.5)._ref_v)
        h.run()

        hwdt_epsp = run_hwdt(v)

        if distance1 < 100 and hwdt_epsp > 0:
            prox_list.append(hwdt_epsp)
        elif distance1 > 100 and hwdt_epsp > 0:
            dist_list.append(hwdt_epsp)

        out["distance"].append(distance1)
        out["hwdt"].append(hwdt_epsp)
        if keep_traces:
            out["traces"].append(np.asarray(v).copy())

    out["t"] = np.asarray(t).copy()
    out["prox"] = np.mean(np.asarray(prox_list))
    out["dist"] = np.mean(np.asarray(dist_list))
    return out

#%%
##### HCN distribution #####
# parameters: Gaussian peak (max conductance density, S/cm2),
#             Gaussian half-width (um), Gaussian centre (um from soma)

def set_Ih(max_cond_density, gauss_hwdt, gauss_pos):
    """Gaussian Ih_OV density on apical and basal dendrites, soma and spine."""
    h.distance(0, h.soma(0.5))
    for i in range(N_APIC):
        distance = h.distance(h.apic[i](0.5))
        h.apic[i].gbar_Ih_OV = max_cond_density * np.exp(-0.5*((distance-gauss_pos)/gauss_hwdt)**2)
    for i in range(N_DEND):
        distance = h.distance(h.dend[i](0.5))
        h.dend[i].gbar_Ih_OV = max_cond_density * np.exp(-0.5*((distance-gauss_pos)/gauss_hwdt)**2)

    soma_value = max_cond_density * np.exp(-0.5*((-gauss_pos)/gauss_hwdt)**2)
    if SOMA_VALUE_TO_G_PAS:
        h.soma.g_pas = soma_value          # as in the original analysis
    else:
        h.soma.gbar_Ih_OV = soma_value
    spine_neck.gbar_Ih_OV = soma_value
    spine_head.gbar_Ih_OV = soma_value


def run_all(arg, keep_traces=False):
    set_Ih(arg[0], arg[1], arg[2])
    res = set_NMDA(*BEST_NMDA, keep_traces=keep_traces)
    print(arg[0], arg[1], arg[2], res["prox"], res["dist"])
    return res

#%%
##### Fig 6b: map the parameter space #####
# Original search: g_max = j*5e-5 S/cm2 (j = 0 -> 1e-12, i.e. no HCN),
# width in range(50,550,100), centre in range(0,300,50); a width of 0.1 um
# restricts HCN to the soma/spine. Fig 6b shows HCN centred at the soma
# (pos = 0). The default grid below takes ~1 h; make it coarser to test.

G_BLOCK = 1e-12                                   # "HCN block"
HCN_G = [G_BLOCK] + [j*1e-4 for j in range(1, 21)]  # 0 ... 2e-3 S/cm2
HCN_WIDTH = [0.1, 50, 100, 150, 200, 250]         # um
HCN_POS = [0]                                     # um

BEST_HCN_6B = (1.4e-3, 50, 0)   # red asterisk in Fig 6b (g S/cm2, width um, pos um)
HCN_6C = (4e-4, 50, 0)          # HCN parameters used for Fig 6c

FIG6B_CSV = os.path.join(RESULTS_DIR, "fig6b_HCN_parameter_space.csv")
RERUN_SWEEP = False   # set True to recompute even if the CSV already exists

if RERUN_SWEEP or not os.path.exists(FIG6B_CSV):
    rows = []
    for cond_d in HCN_G:
        for k in HCN_WIDTH:
            for l in HCN_POS:
                res = run_all([cond_d, k, l])
                rows.append([cond_d, k, l, res["prox"], res["dist"], res["prox"]/res["dist"]])
    np.savetxt(FIG6B_CSV, np.asarray(rows), delimiter=",", fmt="%.6g",
               header="gmax_S_cm2,width_um,pos_um,prox_hwdt_ms,dist_hwdt_ms,prox_dist_ratio",
               comments="")
grid6 = np.genfromtxt(FIG6B_CSV, delimiter=",", names=True)

#%%
##### Fig 6c: effect of HCN block at every dendritic location #####
ctrl = run_all(list(HCN_6C), keep_traces=True)
block = run_all([G_BLOCK, HCN_6C[1], HCN_6C[2]], keep_traces=True)

d6 = np.asarray(ctrl["distance"])
hw_ctrl = np.asarray(ctrl["hwdt"])
hw_block = np.asarray(block["hwdt"])
ok6 = (hw_ctrl > 0) & (hw_block > 0)
change = np.full(d6.shape, np.nan)
change[ok6] = hw_block[ok6] / hw_ctrl[ok6]

FIG6C_CSV = os.path.join(RESULTS_DIR, "fig6c_HCN_block_effect.csv")
np.savetxt(FIG6C_CSV, np.column_stack([d6, hw_ctrl, hw_block, change]),
           delimiter=",", fmt="%.6g",
           header="distance_um,hwdt_ctrl_ms,hwdt_HCN_block_ms,hwdt_change_norm",
           comments="")

#%%
##### Plot Fig 6b,c #####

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

# --- Fig 6b ---
sel = grid6["pos_um"] == BEST_HCN_6B[2]
plot_ratio_map(axs[0], grid6["gmax_S_cm2"][sel], grid6["width_um"][sel],
               grid6["prox_dist_ratio"][sel],
               "g$_{HCN}$ density (S/cm$^2$)", "HCN dispersion half-width (\u00b5m)",
               best_xy=BEST_HCN_6B[:2])
axs[0].set_title("b  HCN params. (NMDA included)", loc="left")

# --- Fig 6c ---
axs[1].plot(d6[ok6], change[ok6], "o", mfc="white", mec="black")
axs[1].set_xlabel("Dendritic distance (\u00b5m)")
axs[1].set_ylabel("EPSP hwdt change w/ HCN block (norm.)")
axs[1].set_xlim(-10, 310)
axs[1].set_title("c  Model HCN blockade effect (NMDA included)", loc="left")

fig.tight_layout()
fig.savefig(os.path.join(RESULTS_DIR, "Fig6bc.png"), dpi=300)
fig.savefig(os.path.join(RESULTS_DIR, "Fig6bc.pdf"))
plt.show()

# %%
