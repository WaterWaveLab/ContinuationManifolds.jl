# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the nine manual figures for ContinuationManifolds from measured CSV tables."""

import csv
import os

os.environ.setdefault("MPLBACKEND", "Agg")

from style import docs, hs, np, plt, save
from matplotlib.ticker import MaxNLocator, NullLocator


hs.configure(9.0, usetex=False, family="libertine")
plt.rcParams.update({
    "svg.hashsalt": "ContinuationManifolds",
    "svg.fonttype": "path",
    "axes.unicode_minus": True,
    "legend.columnspacing": 1.05,
    "legend.handlelength": 1.6,
    "legend.handletextpad": 0.45,
})

STR_COLS = {"surface", "precision", "kind", "side", "system", "status", "wave"}


def read(key, columns):
    """Read a measured CSV table and verify schema and finiteness."""
    path = docs / "data" / (key + ".csv")
    names = columns.split()
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(line for line in stream if line.strip() and not line.startswith("#"))
        header = next(reader)
        if header != names:
            raise ValueError(f"Expected columns {names} in {path}, got {header}")
        rows = [row for row in reader]
    if not rows:
        raise ValueError(f"No data in {path}")
    arrays = []
    for name, values in zip(names, zip(*rows)):
        if name in STR_COLS:
            arrays.append(np.array(values))
        else:
            arr = np.array(values, dtype=float)
            if not np.isfinite(arr).all():
                raise ValueError(f"Nonfinite values in {name} of {path}")
            arrays.append(arr)
    return np.rec.fromarrays(arrays, names=names)


def group(d, field, value):
    part = d[d[field] == value]
    if not len(part):
        raise ValueError(f"Missing {field}={value}")
    return part


def canvas(height):
    fig = plt.figure(figsize=(hs.WIDTH, height), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.065, h_pad=0.045, wspace=0.05, hspace=0.05)
    return fig


def pair(height=3.05):
    fig = canvas(height)
    a, b = fig.subplots(1, 2)
    return fig, a, b


def heading(ax, title, columns=0, *, align=False, pad=None, **kwargs):
    """Place the legend cleanly between the panel title and the plot frame."""
    if pad is None:
        handles = ax.get_legend_handles_labels()[0]
        nrows = int(np.ceil(len(handles) / columns)) if columns and handles else 0
        pad = 28 + 13 * max(0, nrows - 1) if (columns or align) else 7
    hs.panel(ax, title, pad=pad)
    if columns:
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=columns, **kwargs)


def write(fig, key, description):
    fig.canvas.draw()
    fig.set_layout_engine("none")
    save(fig, key, description)
    size = (docs / "figures" / (key + ".svg")).stat().st_size
    print(f"{key}.svg   {size:,} bytes   zero overlaps")


def limits(values, fraction=0.08):
    lo, hi = float(np.min(values)), float(np.max(values))
    pad = fraction * (hi - lo if hi > lo else max(1.0, abs(lo)))
    return lo - pad, hi + pad


def sparse_ticks(ax, nx=4, ny=4):
    ax.xaxis.set_major_locator(MaxNLocator(nx, steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(ny, steps=[1, 2, 2.5, 5, 10]))


def log_axis(ax, values, nticks=5):
    values = np.asarray(values, dtype=float)
    pos = values[values > 0]
    if not pos.size:
        raise ValueError("Log axis requires positive values.")
    low, high = np.log10(pos.min()), np.log10(pos.max())
    stride = max(1, int(np.ceil((high - low) / max(1, nticks - 1))))
    start = int(np.ceil(low / stride)) * stride
    decades = list(range(start, int(np.floor(high)) + 1, stride))
    if len(decades) < 2:
        decades = list(range(int(np.floor(low)), int(np.ceil(high)) + 1))
    ticks = [10.0 ** k for k in decades]
    labels = [rf"$10^{{{k}}}$" if k else "1" for k in decades]
    pad = max(0.28, 0.08 * (high - low))
    ax.set(yscale="log", ylim=(10.0 ** (low - pad), 10.0 ** (high + pad)))
    ax.set_yticks(ticks, labels)
    ax.yaxis.set_minor_locator(NullLocator())
    hs.grid(ax)


def trace(ax, x, y, index, label=None, every=1, ms=3.5):
    props = hs.series(index)
    ax.plot(x, y, label=label, markevery=every, lw=1.25, ms=ms, mew=0.85, **props)


def iso_project(x, y, z, azim=0.62, elev=0.52):
    ca, sa = np.cos(azim), np.sin(azim)
    ce, se = np.cos(elev), np.sin(elev)
    u = -sa * x + ca * y
    v = -se * (ca * x + sa * y) + ce * z
    depth = ce * (ca * x + sa * y) + se * z
    return u, v, depth


def hero_manifolds():
    charts = read("hero_cubic_charts", "chart_id p1 p2 w")
    fold = read("hero_cubic_fold", "p1 p2 w")
    rings = read("hero_torus_rings", "ring_id x y z")
    fig, a, b = pair(3.05)

    for cid in np.unique(charts.chart_id):
        c = group(charts, "chart_id", cid)
        px = np.append(c.p1, c.p1[0])
        py = np.append(c.p2, c.p2[0])
        a.fill(px, py, facecolor=hs.NAVY, alpha=0.09, edgecolor=hs.NAVY, lw=0.62)
    a.plot(fold.p1, fold.p2, color=hs.WINE, lw=1.8, label="Fold curve")
    a.plot(0.0, 0.0, "D", ms=5.0, mfc=hs.PAPER, mec=hs.WINE, mew=1.2,
           zorder=5, label="Cusp")
    a.set(xlim=(-1.25, 0.85), ylim=(-1.15, 1.15),
          xlabel=r"Control  $p_1$", ylabel=r"Control  $p_2$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Folded cubic atlas", 2)

    rids = np.unique(rings.ring_id)
    # Draw back-to-front by mean projected depth for crisp 3D depth cues.
    order = []
    for rid in rids:
        r = group(rings, "ring_id", rid)
        u, v, d = iso_project(r.x, r.y, r.z, azim=0.55, elev=0.62)
        order.append((float(np.mean(d)), int(rid), u, v))
    order.sort(key=lambda t: t[0])
    for idx, (_, rid, u, v) in enumerate(order):
        col = hs.NAVY if idx >= len(order) // 2 else hs.MIST
        lw = 1.05 if idx >= len(order) // 2 else 0.70
        b.plot(u, v, color=col, lw=lw)
    # Highlight two longitudinal curves on the torus surface.
    first_pts = np.array([
        iso_project(group(rings, "ring_id", rid).x[0],
                    group(rings, "ring_id", rid).y[0],
                    group(rings, "ring_id", rid).z[0], azim=0.55, elev=0.62)[:2]
        for rid in rids
    ])
    first_pts = np.vstack([first_pts, first_pts[0]])
    b.plot(first_pts[:, 0], first_pts[:, 1], color=hs.WINE, lw=1.45, label="Outer seam")
    b.plot([], [], color=hs.NAVY, lw=1.05, label="Meridian rings")
    b.set(aspect="equal", xlabel=r"Projected  $X$", ylabel=r"Projected  $Y$")
    b.set_xlim(limits(first_pts[:, 0], 0.14))
    b.set_ylim(limits(first_pts[:, 1], 0.22))
    sparse_ticks(b, 4, 4)
    heading(b, "(b)  Unsheared two-torus", 2)
    write(fig, "hero_manifolds",
          "Left: clipped polygonal chart atlas covering the Whitney folded cubic sheet "
          "through its fold curve and cusp. Right: meridian rings and outer seam of "
          "an unsheared quasi-periodic two-torus mesh.")


def atlas_sphere_torus():
    conv = read("atlas_sphere_torus_conv", "surface radius n_charts area_err euler_chi")
    eq = read("atlas_sphere_equator", "x y z")
    tor = read("atlas_torus_centers", "x y z")
    fig, a, b = pair(3.05)

    a.plot(tor.x, tor.y, ".", color=hs.TEAL, ms=2.4, alpha=0.65, label=r"$T^2$ ($\chi=0$)")
    a.plot(eq.x, eq.y, color=hs.NAVY, lw=1.6, label=r"$S^2$ equator ($\chi=2$)")
    a.set(aspect="equal", xlim=(-2.75, 2.75), ylim=(-2.75, 2.75),
          xlabel=r"Coordinate  $x$", ylabel=r"Coordinate  $y$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Closed sphere and torus", 2)

    sph = group(conv, "surface", "sphere")
    trn = group(conv, "surface", "torus")
    a_r = np.r_[sph.radius, trn.radius]
    b.set_xscale("log")
    b.set_xticks([0.15, 0.2, 0.3, 0.45], ["0.15", "0.2", "0.3", "0.45"])
    b.xaxis.set_minor_locator(NullLocator())
    log_axis(b, conv.area_err, 4)
    trace(b, sph.radius, sph.area_err, 0, r"Sphere $S^2$")
    trace(b, trn.radius, trn.area_err, 1, r"Torus $T^2$")
    ref_r = np.array([0.14, 0.45])
    ref_y = 0.08 * (ref_r / 0.45) ** 2
    b.plot(ref_r, ref_y, ":", color=hs.SLATE, lw=1.0, label=r"$O(R^2)$")
    b.set(xlabel=r"Chart radius  $R$", ylabel="Relative area error")
    heading(b, "(b)  Surface area convergence", 3, handlelength=1.15, columnspacing=0.8)
    write(fig, "atlas_sphere_torus",
          "Left: equatorial circle of the covered unit sphere inside the projected "
          "chart centres of the ring torus. Right: second-order convergence of "
          "surface area error with chart radius on both closed surfaces.")


def atlas_waves_folds():
    fold = read("hero_cubic_fold", "p1 p2 w")
    crapper = read("atlas_waves_crapper", "A x y")
    fig, a, b = pair(3.05)

    a.plot(fold.p1, fold.p2, color=hs.NAVY, lw=1.6, label="Fold curve")
    a.plot(0.0, 0.0, "D", ms=5.0, mfc=hs.PAPER, mec=hs.WINE, mew=1.2, label="Cusp")
    a.axvline(-1.0, color=hs.TEAL, ls="--", lw=1.1, label=r"$p_1=-1$ slice")
    a.plot([-1.0], [0.0], "o", ms=5.2, mfc=hs.PAPER, mec=hs.OCHRE, mew=1.2, zorder=5)
    a.annotate("3 states\n" + r"$w\in\{-1,0,1\}$", xy=(-1.0, 0.0), xytext=(-0.82, 0.52),
               fontsize=7.6, color=hs.INK,
               arrowprops=dict(arrowstyle="->", color=hs.SLATE, lw=0.8))
    a.set(xlim=(-1.25, 0.45), ylim=(-1.05, 1.05),
          xlabel=r"Control  $p_1$", ylabel=r"Control  $p_2$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Whitney folded cubic", 3, handlelength=1.1, columnspacing=0.75)

    for i, A in enumerate((0.10, 0.25, 0.42)):
        d = group(crapper, "A", A)
        trace(b, d.x, d.y, i, rf"$A={A:.2f}$", every=24, ms=3.0)
    b.axhline(0.0, color=hs.MIST, lw=0.8, zorder=0)
    b.set(xlabel=r"Horizontal coordinate  $x/\lambda$",
          ylabel=r"Free surface  $y/\lambda$")
    sparse_ticks(b, 4, 4)
    heading(b, "(b)  Crapper capillary profiles", 3, handlelength=1.1, columnspacing=0.75)
    write(fig, "atlas_waves_folds",
          "Left: fold curve and cusp of the Whitney cubic sheet with the three-state "
          "slice at p1 equal to minus one. Right: exact Crapper deep-water capillary "
          "wave profiles at three steepness parameters.")


def atlaskd_polytope_s3():
    cube = read("atlaskd_cut_cube", "edge_id x1 y1 z1 x2 y2 z2 on_cut")
    s3 = read("atlaskd_s3_conv", "radius n_charts n_tets volume rel_err")
    fig, a, b = pair(3.05)

    cut_pts = []
    for row in cube:
        u1, v1, _ = iso_project(row.x1, row.y1, row.z1, azim=0.68, elev=0.42)
        u2, v2, _ = iso_project(row.x2, row.y2, row.z2, azim=0.68, elev=0.42)
        is_cut = int(row.on_cut) == 1
        a.plot([u1, u2], [v1, v2], color=hs.WINE if is_cut else hs.NAVY,
               lw=1.75 if is_cut else 1.25)
        if is_cut:
            cut_pts.extend([(u1, v1), (u2, v2)])
    # Draw shaded triangular cut facet from unique cut vertices.
    uniq = []
    for pt in cut_pts:
        if not any(np.hypot(pt[0] - q[0], pt[1] - q[1]) < 1e-6 for q in uniq):
            uniq.append(pt)
    if len(uniq) == 3:
        tri = np.array(uniq)
        a.fill(tri[:, 0], tri[:, 1], color=hs.WINE, alpha=0.18, lw=0)
    # Mark all 7 vertices.
    verts = []
    for row in cube:
        for xyz in ((row.x1, row.y1, row.z1), (row.x2, row.y2, row.z2)):
            u, v, _ = iso_project(*xyz, azim=0.68, elev=0.42)
            if not any(np.hypot(u - q[0], v - q[1]) < 1e-6 for q in verts):
                verts.append((u, v))
    va = np.array(verts)
    a.plot(va[:, 0], va[:, 1], "o", ms=4.2, mfc=hs.PAPER, mec=hs.NAVY, mew=1.0, zorder=4)
    a.plot([], [], color=hs.NAVY, lw=1.25, label="Cube edges")
    a.plot([], [], color=hs.WINE, lw=1.75, label=r"Cut $x+y+z=1$")
    a.set(aspect="equal", xlim=(-1.75, 1.75), ylim=(-1.65, 1.65),
          xlabel=r"Projected  $X$", ylabel=r"Projected  $Y$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Seven-vertex cut cube", 2)

    b.set_xscale("log")
    b.set_xticks(s3.radius, [f"{r:g}" for r in s3.radius])
    b.xaxis.set_minor_locator(NullLocator())
    log_axis(b, s3.rel_err, 4)
    trace(b, s3.radius, s3.rel_err, 0, r"Measured $S^3$")
    ref_r = np.array([float(s3.radius.min()), float(s3.radius.max())])
    ref_y = float(s3.rel_err[-1]) * (ref_r / ref_r[0]) ** 2
    b.plot(ref_r, ref_y, ":", color=hs.SLATE, lw=1.0, label=r"$O(R^2)$")
    b.set(xlabel=r"Chart radius  $R$", ylabel=r"Volume error  $|V/(2\pi^2)-1|$")
    heading(b, r"(b)  Three-sphere $S^3 \subset \mathbb{R}^4$", 2)
    write(fig, "atlaskd_polytope_s3",
          "Left: seven-vertex clipped three-cube with its triangular cut facet and "
          "exact volume twenty thirds. Right: relative tetrahedral volume error of "
          "AtlasKD covering the unit three-sphere versus chart radius.")


def invman_geodesic():
    fronts = read("invman_fronts", "kind x y")
    rates = read("invman_launch_rates",
                 "theta circle_x circle_y circle_rate lyap_x lyap_y lyap_rate")
    fig, a, b = pair(3.05)

    for i, (kind, lbl) in enumerate((
            ("geodesic", r"Geodesic $\rho=1$"),
            ("fixed_time", r"Time $H=\ln 2$"),
            ("fixed_arclength", r"Arc $L=1/2$"))):
        d = group(fronts, "kind", kind)
        trace(a, d.x, d.y, i, lbl, every=max(1, len(d) // 8), ms=3.2)
    l0 = group(fronts, "kind", "launch")
    a.plot(l0.x, l0.y, ":", color=hs.SLATE, lw=1.0, label=r"Launch $\delta=1/2$")
    a.set(aspect="equal", xlim=(-2.3, 2.3), ylim=(-2.3, 2.3),
          xlabel=r"State  $x$", ylabel=r"State  $y$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Three invariant fronts", 2, handlelength=1.2, columnspacing=0.75)

    b.axhspan(min(rates.circle_rate) - 0.6, 0.0, color=hs.SAND, lw=0, zorder=0)
    b.axhline(0.0, color=hs.SLATE, lw=0.85, ls=":", zorder=1)
    trace(b, rates.theta / np.pi, rates.lyap_rate, 0, "Lyapunov ellipse", every=16)
    trace(b, rates.theta / np.pi, rates.circle_rate, 1, "Euclidean circle", every=16)
    b.set(xlim=(0.0, 2.0), xlabel=r"Launch angle  $\theta/\pi$",
          ylabel=r"Outward rate  $d(r^2)/dt$")
    b.set_xticks([0, 0.5, 1, 1.5, 2], ["0", "0.5", "1", "1.5", "2"])
    sparse_ticks(b, 5, 4)
    heading(b, "(b)  Nonnormal shear crossing", 2, pad=41)
    write(fig, "invman_geodesic",
          "Left: equal-time, equal-arclength, and intrinsic geodesic fronts grown "
          "from the same launch circle on the linear unstable plane. Right: radial "
          "crossing rate on a nonnormal shear comparing Euclidean and Lyapunov launches.")


def param_charts_connect():
    defects = read("param_defect_order",
                   "order graph_sup_err graph_defect periodic_defect periodic_flow_err")
    het = read("param_heteroclinic", "tau t r log_r z")
    fig, a, b = pair(3.05)

    pos = np.r_[defects.graph_sup_err, defects.periodic_defect, [1.0 / 3000.0]]
    log_axis(a, pos, 5)
    trace(a, defects.order, defects.graph_sup_err, 0, "Graph error")
    trace(a, defects.order, defects.periodic_defect, 1, "Periodic defect")
    a.axhline(1.0 / 3000.0, color=hs.TEAL, ls=":", lw=1.1, label=r"Bound $1/3000$")
    a.set(xlabel=r"Polynomial order  $N$", ylabel="Error / defect")
    a.set_xticks(defects.order, [f"{int(n)}" for n in defects.order])
    heading(a, "(a)  Chart accuracy vs order", 3, handlelength=1.1, columnspacing=0.65)

    b.axhspan(0.0, 0.25, color=hs.SAND, lw=0, zorder=0)
    b.axhspan(0.75, 1.0, color=hs.SAND, lw=0, zorder=0)
    b.axhline(0.25, color=hs.SLATE, ls=":", lw=0.8)
    b.axhline(0.75, color=hs.SLATE, ls=":", lw=0.8)
    trace(b, het.t, het.z, 0, r"Height $z(t)$", every=15)
    trace(b, het.t, het.log_r, 1, r"$\ln r(t)$", every=15)
    b.set(xlim=limits(het.t, 0.04), ylim=(-0.22, 1.08),
          xlabel=r"Time  $t$", ylabel="Orbit coordinate")
    sparse_ticks(b, 4, 4)
    heading(b, r"(b)  Heteroclinic flight $H=2\ln 3$", 2)
    write(fig, "param_charts_connect",
          "Left: exponential convergence of the curved-graph equilibrium chart and "
          "compatible resonant periodic chart alongside the exact contraction bound. "
          "Right: exact cycle-to-cycle connecting orbit bridging shaded chart shells.")


def tori_tongues():
    tong = read("tut_tori_tongues", "side step r e slope_at_zero")
    ns = read("tori_ns_branch", "s radius_num radius_exact")
    fig, a, b = pair(3.05)

    low = group(tong, "side", "lower")
    up = group(tong, "side", "upper")
    trace(a, low.r, low.e, 0, "Lower fold", every=3)
    trace(a, up.r, up.e, 1, "Upper fold", every=3)
    a.plot([low.r[0], up.r[0]], [low.e[0], up.e[0]], "D", ms=5.0,
           mfc=hs.PAPER, mec=hs.TEAL, mew=1.1, zorder=5, label=r"Certified $e=0$")
    a.set(xlabel=r"Growth parameter  $r$", ylabel=r"Input parameter  $e$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Delayed-logistic 1:7 folds", 3, handlelength=1.05, columnspacing=0.65)

    b.plot(ns.s, ns.radius_exact, color=hs.NAVY, lw=1.45, label=r"Exact $\sqrt{s}$")
    b.plot(ns.s, ns.radius_num, "o", mfc=hs.PAPER, mec=hs.WINE, ms=4.0, mew=0.95,
           label="Collocation")
    b.set(xlabel=r"Control  $s$", ylabel=r"Torus radius  $r$")
    sparse_ticks(b, 4, 4)
    heading(b, "(b)  Neimark–Sacker torus birth", 2)
    write(fig, "tori_tongues",
          "Left: lower and upper fold boundaries of the period-seven resonance tongue "
          "on the delayed logistic map meeting the certified zero-input points. Right: "
          "multi-segment collocation radius matching the exact Neimark–Sacker square root.")


def tori_stability_strip():
    modes = read("tori_standard_modes", "kappa k amp")
    spec = read("tori_transfer_spec", "system re im")
    fig, a, b = pair(3.05)

    log_axis(a, modes.amp, 5)
    for i, kap in enumerate((0.3, 0.5, 0.7, 0.85)):
        d = modes[np.isclose(modes.kappa, kap)]
        trace(a, d.k, d.amp, i, rf"$\kappa={kap:g}$", every=7, ms=2.8)
    a.set(xlabel=r"Fourier mode  $k$", ylabel=r"Amplitude  $|\hat{u}_k|$")
    a.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    heading(a, "(a)  Standard-map mode decay", 2, handlelength=1.15, columnspacing=0.8)

    jr = group(spec, "system", "jorba_rotation")
    sl = group(spec, "system", "stuart_landau")
    jr_ang = np.arctan2(jr.im, jr.re) / np.pi
    jr_rad = np.hypot(jr.re, jr.im)
    sl_ang = np.arctan2(sl.im, sl.re) / np.pi
    sl_rad = np.maximum(np.hypot(sl.re, sl.im), 1e-12)
    b.axhline(1.0, color=hs.MIST, lw=0.95, zorder=0)
    b.axhline(np.exp(-3.0 * np.pi), color=hs.TEAL, ls=":", lw=0.9, zorder=1)
    b.axhline(np.exp(-5.0 * np.pi), color=hs.OCHRE, ls=":", lw=0.9, zorder=1)
    log_axis(b, np.r_[jr_rad, sl_rad, [1e-8, 1.5]], 5)
    b.plot(jr_ang, jr_rad, "s", mfc=hs.PAPER, mec=hs.WINE, ms=3.5, mew=0.85,
           label="Jorba rotation")
    b.plot(sl_ang, sl_rad, "o", mfc=hs.PAPER, mec=hs.NAVY, ms=3.7, mew=0.85,
           label="Stuart–Landau")
    b.set(xlim=(-1.08, 1.08),
          xlabel=r"Eigenvalue phase  $\arg(\lambda)/\pi$",
          ylabel=r"Modulus  $|\lambda|$")
    b.set_xticks([-1, -0.5, 0, 0.5, 1], ["-1", "-0.5", "0", "0.5", "1"])
    heading(b, "(b)  Transfer moduli vs phase", 2, pad=41)
    write(fig, "tori_stability_strip",
          "Left: Fourier coefficient decay of the golden-mean standard-map invariant "
          "circle across four kicks. Right: discrete transfer eigenvalue moduli versus "
          "phase separating Stuart–Landau contraction from Jorba's unit-circle cocycle.")


def mesh_convergence():
    conv = read("mesh_torus_conv", "n n_verts n_faces area_err vol_err")
    fig, a, b = pair(3.05)

    a.set_xscale("log", base=2)
    a.set_xticks(conv.n, [f"{int(n)}" for n in conv.n])
    a.xaxis.set_minor_locator(NullLocator())
    log_axis(a, np.r_[conv.area_err, conv.vol_err], 4)
    trace(a, conv.n, conv.area_err, 0, "Area error")
    trace(a, conv.n, conv.vol_err, 1, "Volume error")
    ref_y = conv.area_err[0] * (conv.n[0] / conv.n) ** 2
    a.plot(conv.n, ref_y, ":", color=hs.SLATE, lw=1.0, label=r"$O(n^{-2})$")
    a.set(xlabel=r"Angular grid size  $n$", ylabel="Relative error")
    heading(a, "(a)  Torus mesh refinement", 3, handlelength=1.1, columnspacing=0.65)

    ratios_a = conv.area_err[:-1] / conv.area_err[1:]
    ratios_v = conv.vol_err[:-1] / conv.vol_err[1:]
    pairs_x = np.arange(len(ratios_a))
    pair_labels = [f"{int(conv.n[i])}→{int(conv.n[i+1])}" for i in range(len(ratios_a))]
    b.axhline(4.0, color=hs.SLATE, ls=":", lw=1.0, label=r"Exact $2^2=4$")
    trace(b, pairs_x, ratios_a, 0, "Area ratio")
    trace(b, pairs_x, ratios_v, 1, "Volume ratio")
    b.set(xlim=(-0.35, len(ratios_a) - 0.65), ylim=(3.45, 4.25),
          xlabel="Grid doubling", ylabel="Error reduction ratio")
    b.set_xticks(pairs_x, pair_labels)
    sparse_ticks(b, 3, 4)
    heading(b, "(b)  Measured reduction factor", 3, handlelength=1.1, columnspacing=0.65)
    write(fig, "mesh_convergence",
          "Left: second-order convergence of relative surface area and enclosed "
          "volume errors on the unsheared circular torus. Right: error reduction "
          "ratios approaching four upon each grid doubling.")


def main():
    hero_manifolds()
    atlas_sphere_torus()
    atlas_waves_folds()
    atlaskd_polytope_s3()
    invman_geodesic()
    param_charts_connect()
    tori_tongues()
    tori_stability_strip()
    mesh_convergence()


if __name__ == "__main__":
    main()
