#!/usr/bin/env python3
"""
Compares both runs with quasi-1D theory.

    python3 tools/postProcess.py            (from the folder that holds case_design/ and case_shock/)

Reads the last time folder of each case (Ma, p, T, U), the centreline graph and the
inlet/outlet mass flow from postProcessing/, and writes to results/:
    profiles_design.png, profiles_shock.png   CFD vs theory along the nozzle
    mach_contours.png                          both Mach fields
    convergence.png                            shock position and mass flow vs time
    summary.md                                 the numbers

Theory predicts a cross-sectional average, so the main CFD curve is the mass-weighted
Mach number (and area-averaged pressure) over each column of cells. The centreline is
plotted too; in a planar nozzle it over-expands, because the expansion waves from the
wall focus on the axis.
"""
import glob, os, re, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.tri as mtri
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theory as th, nozzle_geometry as geo

RG, G = 287.06, 1.4
CASES = {"design": 0.09393, "shock": 0.75}
NXC, NXD = 120, 300                       # cells along x per block, as in gen_cases.py
MDOT_THEORY = 0.11667
os.makedirs("results", exist_ok=True)


def read_list(fn, kind):
    s = open(fn).read()
    m = re.search(r"\n(\d+)\s*\n\(", s); n = int(m.group(1)); b = s[m.end():]
    if kind == "vec":
        return np.array(re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)", b)[:n], float)
    if kind == "face":
        return [list(map(int, x.split())) for x in re.findall(r"\d+\(([\d ]+)\)", b)[:n]]
    return np.array(b.split(")")[0].split()[:n], int)


def cell_centres(case):
    pm = f"{case}/constant/polyMesh"
    P = read_list(f"{pm}/points", "vec"); F = read_list(f"{pm}/faces", "face")
    own, nei = read_list(f"{pm}/owner", "lab"), read_list(f"{pm}/neighbour", "lab")
    fc = np.array([P[f].mean(0) for f in F]); n = own.max() + 1
    C = np.zeros((n, 3)); k = np.zeros(n)
    np.add.at(C, own, fc); np.add.at(k, own, 1); np.add.at(C, nei, fc[:len(nei)]); np.add.at(k, nei, 1)
    return C / k[:, None]


def field(fn):
    s = open(fn).read()
    m = re.search(r"internalField\s+nonuniform List<(\w+)>\s*\n(\d+)\s*\n\(", s)
    n, b = int(m.group(2)), s[m.end():]
    if m.group(1) == "scalar":
        return np.array(b.split(")")[0].split()[:n], float)
    return np.array(re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)", b)[:n], float)


def times(case):
    t = [d for d in os.listdir(case) if re.fullmatch(r"[0-9.eE+-]+", d) and float(d) > 0]
    return sorted(t, key=float)


def mass_flow(case, patch):
    f = sorted(glob.glob(f"{case}/postProcessing/massFlow{patch}/*/surfaceFieldValue.dat"))
    return np.vstack([np.loadtxt(x, comments="#") for x in f])


def shock_x(x, M):
    c = np.where((M[:-1] >= 1) & (M[1:] < 1) & (x[:-1] > geo.XT + 0.02))[0]
    return x[c[-1]] if len(c) else np.nan


C = cell_centres("case_design")
i = np.arange(len(C)); n0 = NXC * (len(C) // (NXC + NXD))
col = np.where(i < n0, i % NXC, NXC + (i - n0) % NXD)       # blockMesh numbers cells x-fastest
xcol = np.bincount(col, C[:, 0]) / np.bincount(col)
R, rows = {}, []

for case, pb in CASES.items():
    d = f"case_{case}"; t = times(d)[-1]
    M, p, T, U = (field(f"{d}/{t}/{f}") for f in ("Ma", "p", "T", "U"))
    w = p / (RG * T) * U[:, 0]
    Mavg = np.bincount(col, w * M) / np.bincount(col, w)
    pavg = np.bincount(col, p) / np.bincount(col) / 1e5
    g = np.loadtxt(glob.glob(f"{d}/postProcessing/axis/{t}/*.xy")[0])
    xa, Ma, pa = g[:, 0], np.hypot(g[:, 3], g[:, 4]) / np.sqrt(G * RG * g[:, 2]), g[:, 1] / 1e5
    Mt, Pt, _, xs = th.solution(xcol, pb)
    keep = np.abs(xcol - xs) > 0.02 if xs else np.ones_like(xcol, bool)
    mi, mo = mass_flow(d, "Inlet"), mass_flow(d, "Outlet")
    late = lambda m: np.abs(m[m[:, 0] > 0.75 * m[-1, 0], 1]).mean()
    R[case] = dict(M=M, t=t, xs=xs)

    xt = np.linspace(0, geo.L, 1401); Mth, Pth, _, _ = th.solution(xt, pb)
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    ax[0].plot(xt, Mth, "k", lw=2, label="quasi-1D theory")
    ax[0].plot(xcol, Mavg, c="#c0392b", lw=1.6, label="CFD, mass-averaged over each cross-section")
    ax[0].plot(xa, Ma, "--", c="#1f4e9c", lw=1, label="CFD, centreline")
    ax[1].plot(xt, Pth, "k", lw=2); ax[1].plot(xcol, pavg, c="#c0392b", lw=1.6); ax[1].plot(xa, pa, "--", c="#1f4e9c", lw=1)
    for a in ax: a.grid(alpha=0.3); a.axvline(geo.XT, c="0.5", ls=":", lw=0.8)
    ax[0].set_ylabel("Mach number"); ax[1].set_ylabel("p / p0"); ax[1].set_xlabel("x [m]")
    ax[0].set_title(f"pb/p0 = {pb:g}" + (", normal shock in the diverging part" if xs else ", design back pressure"))
    ax[0].legend(fontsize=9); fig.tight_layout(); fig.savefig(f"results/profiles_{case}.png", dpi=140); plt.close(fig)

    rows += [f"## {case} (pb/p0 = {pb:g}, t = {t} s)", "", "| | CFD | theory |", "|---|---|---|",
             f"| exit Mach, mass-averaged | {Mavg[-1]:.3f} | {Mt[-1]:.3f} |",
             f"| exit p/p0, area-averaged | {pavg[-1]:.4f} | {Pt[-1]:.4f} |",
             f"| mean / max Mach error (cross-section average{', away from the shock' if xs else ''}) | "
             f"{np.abs(Mavg - Mt)[keep].mean():.4f} / {np.abs(Mavg - Mt)[keep].max():.4f} | |",
             f"| mass flow in / out, last quarter of the run [kg/s] | {late(mi):.5f} / {late(mo):.5f} | {MDOT_THEORY} |"]
    if xs:
        rows.append(f"| shock position, cross-section average / centreline [m] | {shock_x(xcol, Mavg):.4f} / {shock_x(xa, Ma):.4f} | {xs:.4f} |")
    rows.append("")

# Mach contours, mirrored about the symmetry plane
tri = mtri.Triangulation(np.r_[C[:, 0], C[:, 0]], np.r_[C[:, 1], -C[:, 1]])
xc, yc = tri.x[tri.triangles].mean(1), tri.y[tri.triangles].mean(1)
tri.set_mask(np.abs(yc) > geo.height(xc))
xw = np.linspace(0, geo.L, 400); hw = geo.height(xw)
fig, ax = plt.subplots(2, 1, figsize=(11, 6.2))
for a, case in zip(ax, CASES):
    cs = a.tricontourf(tri, np.r_[R[case]["M"], R[case]["M"]], levels=np.linspace(0, 2.4, 25), cmap="turbo", extend="max")
    a.plot(xw, hw, "k", lw=1.2); a.plot(xw, -hw, "k", lw=1.2); a.set_aspect("equal"); a.set_xlim(-0.01, geo.L + 0.01)
    a.set_title(f"pb/p0 = {CASES[case]:g}" + (f": normal shock (theory x = {R[case]['xs']:.3f} m)" if R[case]["xs"] else ": shock-free"), fontsize=10)
    a.set_ylabel("y [m]")
ax[1].set_xlabel("x [m]"); fig.colorbar(cs, ax=ax, label="Mach number", shrink=0.9)
fig.savefig("results/mach_contours.png", dpi=140, bbox_inches="tight"); plt.close(fig)

# convergence: shock position and mass flow against time
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
ts = times("case_shock"); sx = []
for t in ts:
    g = np.loadtxt(glob.glob(f"case_shock/postProcessing/axis/{t}/*.xy")[0])
    sx.append(shock_x(g[:, 0], np.hypot(g[:, 3], g[:, 4]) / np.sqrt(G * RG * g[:, 2])))
ax[0].plot([float(t) * 1e3 for t in ts], sx, "o-"); ax[0].axhline(R["shock"]["xs"], c="k", ls="--", label="theory")
ax[0].set(xlabel="t [ms]", ylabel="shock position on the centreline [m]", title="shock case"); ax[0].legend(); ax[0].grid(alpha=0.3)
for case, c in (("design", "#1f4e9c"), ("shock", "#c0392b")):
    for patch, ls in (("Inlet", "-"), ("Outlet", "--")):
        m = mass_flow(f"case_{case}", patch)
        ax[1].plot(m[::50, 0] * 1e3, np.abs(m[::50, 1]), ls, c=c, lw=1, label=f"{case}, {patch.lower()}")
ax[1].axhline(MDOT_THEORY, c="k", lw=0.8)
ax[1].set(xlabel="t [ms]", ylabel="mass flow [kg/s]", ylim=(0.105, 0.125), title="mass flow (black: choked, theory)")
ax[1].legend(fontsize=8, ncol=2); ax[1].grid(alpha=0.3)
fig.tight_layout(); fig.savefig("results/convergence.png", dpi=140); plt.close(fig)

open("results/summary.md", "w").write("# de Laval nozzle: CFD vs quasi-1D theory\n\n" + "\n".join(rows))
print("\n".join(rows)); print("wrote results/")
