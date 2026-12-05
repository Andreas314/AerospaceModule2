#!/usr/bin/env python3
"""compare_ahmed.py - CFD wake vs Ahmed, Ramm & Faltin (1984), 25 deg slant.

Reads the planes written by system/ahmedComparison (function ahmedPlanesRaw, run by
./Allpost) and draws them in the SAME axes, normalisation and orientation as the paper,
so each PNG can be put next to the corresponding figure:

  fig7_symmetry_plane.png   Fig. 7  V_xz / V_inf in the wake central plane, 0 <= -x_A/l <= 0.5
  fig9a_x0.077.png          Fig. 9a cross-flow V_yz / V_inf at -x_A/l = 0.077
  fig9b_x0.192.png          Fig. 9b                         at -x_A/l = 0.192
  fig9c_x0.479.png          Fig. 9c                         at -x_A/l = 0.479

As in the paper: bubble boundary = total-pressure coefficient c_g = 0.1 (shaded inside),
reversed flow (u < 0) cross-hatched, y normalised by b/2, z_A (from the ground) by h.
A short quantitative report (bubble present / reversed flow / recirculation length /
side-edge vortex core) is printed and written to comparison_report.txt.

Usage: python3 compare_ahmed.py [--case .] [--time latest] [--b 0.389] [--h 0.288]
       (b, h = model width and height of the paper; the reference frame - base and
        ground position, l, U_inf, p_inf - is read from constant/caseSettings)
"""
import argparse, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

PLANES = {"planeA": 0.077, "planeB": 0.192, "planeC": 0.479}
SURFS = ["symmetryPlane", *PLANES]


# ------------------------------------------------------------------ input --
def read_settings(case):
    """scalars and vectors of constant/caseSettings ->  dict"""
    out = {}
    for line in (Path(case) / "constant/caseSettings").read_text().splitlines():
        m = re.match(r"\s*(\w+)\s+(.+?);", line)
        if not m:
            continue
        nums = [float(v) for v in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", m.group(2))]
        out[m.group(1)] = nums[0] if len(nums) == 1 else np.array(nums)
    return out


def latest_dir(root, time):
    times = [d for d in Path(root).iterdir() if d.is_dir() and re.fullmatch(r"[-+.\deE]+", d.name)]
    if not times:
        raise SystemExit(f"no time directories in {root} (run ./Allpost first)")
    if time != "latest":
        return Path(root) / time
    return max(times, key=lambda d: float(d.name))


def split_names(cols):
    """column names -> {field: [column indices]} ; U_x/Ux/U_0 style components grouped"""
    groups = {}
    for i, c in enumerate(cols):
        m = re.fullmatch(r"(.+?)[_(]?([xyz012])\)?", c) if len(c) > 1 else None
        name = m.group(1) if m and m.group(1) not in ("", "x", "y", "z") else c
        groups.setdefault(name, []).append(i)
    return groups


def read_raw(path, surf):
    """one OpenFOAM 'raw' surface file -> (xyz, {field: values}).
    Accepts both layouts: one file per field ('p_planeA.raw', columns x y z value...)
    or one file per surface with a header naming the columns."""
    header, rows = [], []
    for line in Path(path).read_text().splitlines():
        if line.lstrip().startswith("#"):
            header.append(line.lstrip("# \t").split())
        elif line.strip():
            rows.append([float(v) for v in line.split()])
    data = np.array(rows)
    if data.ndim != 2 or data.shape[1] < 4:
        return None, {}
    ncol = data.shape[1]
    names = next((h for h in reversed(header) if len(h) == ncol), None)
    xyz = data[:, :3]
    if names:
        groups = split_names(names[3:])
        fields = {k: data[:, [3 + i for i in v]].squeeze() for k, v in groups.items()}
    else:                                   # name from the file: <field>_<surface>.raw
        field = Path(path).stem.replace(surf, "").strip("_") or "value"
        fields = {field: data[:, 3:].squeeze()}
    return xyz, fields


def load_surfaces(case, time):
    root = Path(case) / "postProcessing/ahmedPlanesRaw"
    tdir = latest_dir(root, time)
    out = {}
    for f in sorted(f for f in tdir.rglob("*") if f.suffix in (".raw", ".xy", ".dat")):
        surf = next((s for s in sorted(SURFS, key=len, reverse=True) if s in f.stem), None)
        if surf is None:
            continue
        xyz, fields = read_raw(f, surf)
        if xyz is None:
            continue
        d = out.setdefault(surf, {"xyz": xyz, "f": {}})
        if len(xyz) != len(d["xyz"]):
            print(f"  skip {f.name}: {len(xyz)} points, other files of {surf} have {len(d['xyz'])}")
            continue
        d["f"].update(fields)
    return tdir.name, out


# --------------------------------------------------------------- analysis --
def grid_fields(X, Y, vals, xr, yr, n):
    """linear interpolation of scattered plane data on a regular grid (NaN outside)"""
    tri = mtri.Triangulation(X, Y)
    gx, gy = np.meshgrid(np.linspace(*xr, n[0]), np.linspace(*yr, n[1]))
    out = {}
    for k, v in vals.items():
        out[k] = np.ma.filled(mtri.LinearTriInterpolator(tri, v)(gx, gy), np.nan)
    return gx, gy, out


def draw(ax, gx, gy, g, cu, cv, key, title, xlabel, ylabel, outline, xr, yr, aspect, scale):
    cg, u = g["cg"], g["u"]
    if np.isfinite(cg).any() and np.nanmin(cg) < 0.1:
        ax.contourf(gx, gy, cg, levels=[-1e9, 0.1], colors=["0.85"])            # bubble (shaded)
        ax.contour(gx, gy, cg, levels=[0.1], colors="k", linewidths=1.0)
    if np.isfinite(u).any() and np.nanmin(u) < 0:
        ax.contourf(gx, gy, u, levels=[-1e9, 0], colors="none", hatches=["xx"])  # reversed flow
        ax.contour(gx, gy, u, levels=[0], colors="0.3", linewidths=0.6, linestyles="--")
    s = slice(None, None, 2)
    # angles="uv": true flow direction even though x and z are scaled by different lengths;
    # the horizontal axis is drawn reversed (as in the paper), so its component is mirrored
    q = ax.quiver(gx[s, s], gy[s, s], -g[cu][s, s], g[cv][s, s], angles="uv",
                  scale_units="width", scale=scale, width=0.0025)
    ax.quiverkey(q, 0.02, 1.02, 1.0, f"{key} = 1", labelpos="E", coordinates="axes")
    ox, oy = outline
    ax.plot(ox, oy, "k-.", lw=0.8)
    # x reversed as in the paper; aspect = true physical proportions
    ax.set(xlim=xr[::-1], ylim=yr, xlabel=xlabel, ylabel=ylabel, aspect=aspect)
    ax.set_title(title, fontsize=10, pad=20)


def vortex_core(gx, gy, g, win):
    """streamwise vorticity w_x = dw/dy - dv/dz on the grid (normalised units); core = max |w_x|
    in the window where the side-edge vortex C sits"""
    dz, dy = gy[1, 0] - gy[0, 0], gx[0, 1] - gx[0, 0]
    wx = np.gradient(g["w"], dy, axis=1) - np.gradient(g["v"], dz, axis=0)
    m = (gx >= win[0]) & (gx <= win[1]) & (gy >= win[2]) & (gy <= win[3]) & np.isfinite(wx)
    if not m.any():
        return None
    i = np.nanargmax(np.where(m, np.abs(wx), -1))
    return gx.flat[i], gy.flat[i], wx.flat[i]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default=".")
    ap.add_argument("--time", default="latest")
    ap.add_argument("--b", type=float, default=0.389, help="model width [m] (paper: 389 mm)")
    ap.add_argument("--h", type=float, default=0.288, help="model height [m] (paper: 288 mm)")
    a = ap.parse_args()

    st = read_settings(a.case)
    Uinf, l, xb, zg = st["magUInf"], st["lRef"], st["xBase"], st["zGround"]
    pinf = st.get("pressure", 0.0)
    time, surfs = load_surfaces(a.case, a.time)
    out = Path(a.case) / "postProcessing/ahmedComparison"
    out.mkdir(parents=True, exist_ok=True)
    clear = 0.050 / a.h                                     # paper: 50 mm ground clearance
    rep = [f"Ahmed (1984) comparison, time {time}, U_inf={Uinf:g} m/s, l={l:g} m, "
           f"b={a.b:g} m, h={a.h:g} m (z_A from the ground, x_A from the base)"]

    def prepare(name):
        d = surfs.get(name)
        if d is None or "U" not in d["f"] or "p" not in d["f"]:
            rep.append(f"{name}: not found (needs U and p in postProcessing/ahmedPlanesRaw)")
            return None
        U = np.atleast_2d(d["f"]["U"]) / Uinf
        cg = (d["f"]["p"] - pinf + 0.5 * (np.sum((U * Uinf) ** 2, axis=1))) / (0.5 * Uinf**2)
        return d["xyz"], {"u": U[:, 0], "v": U[:, 1], "w": U[:, 2], "cg": cg}

    # ---- Fig. 7: symmetry plane
    p = prepare("symmetryPlane")
    if p is not None:
        xyz, v = p
        X, Z = (xyz[:, 0] - xb) / l, (xyz[:, 2] - zg) / a.h
        xr, zr = (0.0, 0.5), (0.0, 1.3)
        m = (X >= xr[0] - 0.02) & (X <= xr[1] + 0.02) & (Z <= zr[1] + 0.05)
        gx, gz, g = grid_fields(X[m], Z[m], {k: x[m] for k, x in v.items()}, xr, zr, (61, 41))
        fig, ax = plt.subplots(figsize=(10, 4.4))
        draw(ax, gx, gz, g, "u", "w", "V_xz/V_inf",
             "CFD vs Ahmed Fig. 7 (25 deg): V_xz in the wake central plane",
             "-x_A / l", "z_A / h", ([0, 0], [clear, clear + 1]), xr, zr, a.h / l, 12)
        fig.tight_layout(); fig.savefig(out / "fig7_symmetry_plane.png", dpi=160); plt.close(fig)
        rev = np.isfinite(g["u"]) & (g["u"] < 0)
        Lr = gx[rev].max() if rev.any() else 0.0
        rep.append(f"symmetry plane: reversed flow up to -x_A/l = {Lr:.3f}  (recirculation length "
                   f"{Lr * l * 1000:.0f} mm; paper Fig. 7/9: bubble present at 0.077 and 0.192, closed at 0.479)")

    # ---- Fig. 9: three traverse planes
    for name, xa in PLANES.items():
        p = prepare(name)
        if p is None:
            continue
        xyz, v = p
        Y, Z = np.abs(xyz[:, 1]) / (a.b / 2), (xyz[:, 2] - zg) / a.h
        yr, zr = (0.0, 1.25), (0.0, 1.35)
        m = (Y <= yr[1] + 0.05) & (Z <= zr[1] + 0.05)
        gy, gz, g = grid_fields(Y[m], Z[m], {k: x[m] for k, x in v.items()}, yr, zr, (31, 35))
        fig, ax = plt.subplots(figsize=(5.2, 5.6))
        draw(ax, gy, gz, g, "v", "w", "|V_yz|/V_inf",
             f"CFD vs Ahmed Fig. 9{'abc'[list(PLANES).index(name)]} (25 deg): -x_A/l = {xa}",
             "-y_A / (b/2)", "-z_A / h", ([1, 1, 0], [clear, clear + 1, clear + 1]), yr, zr,
             a.h / (a.b / 2), 4)
        for zz in (clear, clear + 1):
            ax.axhline(zz, color="0.6", lw=0.5, ls=":")
        fig.tight_layout(); fig.savefig(out / f"fig9{'abc'[list(PLANES).index(name)]}_x{xa}.png", dpi=160)
        plt.close(fig)
        bubble = np.nanmin(g["cg"]) < 0.1 if np.isfinite(g["cg"]).any() else False
        rev = bool(np.isfinite(g["u"]).any() and np.nanmin(g["u"]) < 0)
        core = vortex_core(gy, gz, g, (0.3, 1.2, clear + 0.4, 1.35))
        cs = (f"side-edge vortex core at y/(b/2)={core[0]:.2f}, z_A/h={core[1]:.2f}" if core else "no vortex core found")
        rep.append(f"-x_A/l={xa}: bubble (c_g<0.1) {'yes' if bubble else 'no'}, reversed flow "
                   f"{'yes' if rev else 'no'}, {cs}")
        np.savetxt(out / f"fig9_{name}_grid.csv",
                   np.column_stack([gy.ravel(), gz.ravel(), *(g[k].ravel() for k in ("u", "v", "w", "cg"))]),
                   delimiter=",", header="y_over_b2,zA_over_h,u,v,w,cg  (velocities / U_inf)", comments="")

    rep.append(f"figures and grids: {out}/")
    (Path(a.case) / "comparison_report.txt").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))


if __name__ == "__main__":
    main()
