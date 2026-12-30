# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the five static tutorial figures and five animations with vector key-frame montages."""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

from draw import (canvas, group, heading, limits, log_axis, pair, read,
                  sparse_ticks, trace, write)
from style import docs, hs, np, plt
from anim_helper import fig_to_rgb, save_gif
from matplotlib.ticker import MaxNLocator, NullLocator
from matplotlib.transforms import blended_transform_factory


def frames(key, columns):
    rows = read(key, columns)
    ids = np.unique(rows.frame)
    return [group(rows, "frame", n) for n in ids]


def sequence(data, field):
    return np.array([d[field][0] for d in data])


def tut_atlas_fold_waves():
    fold = read("hero_cubic_fold", "p1 p2 w")
    kaw = read("tut_atlas_kawahara", "branch beta c_two c_eight amp1 amp2")
    fig, a, b = pair(3.05)

    a.plot(fold.p1, fold.p2, color=hs.NAVY, lw=1.6, label="Fold curve")
    a.plot(0.0, 0.0, "D", ms=5.0, mfc=hs.PAPER, mec=hs.WINE, mew=1.2, label="Cusp")
    a.axvline(-1.0, color=hs.TEAL, ls="--", lw=1.1, label=r"Slice $p_1=-1$")
    a.plot([-1.0], [0.0], "o", ms=5.0, mfc=hs.PAPER, mec=hs.OCHRE, mew=1.1, zorder=5)
    a.set(xlim=(-1.25, 0.45), ylim=(-1.05, 1.05),
          xlabel=r"Control  $p_1$", ylabel=r"Control  $p_2$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Whitney cubic fold", 3, pad=41, handlelength=1.1, columnspacing=0.65)

    bm = group(kaw, "branch", -1.0)
    bp = group(kaw, "branch", 1.0)
    b.plot(bm.amp1 * 1e3, bm.c_two, color=hs.MIST, lw=1.2, ls="--", label="Two-mode seed")
    b.plot(bp.amp1 * 1e3, bp.c_two, color=hs.MIST, lw=1.2, ls="--")
    trace(b, bm.amp1 * 1e3, bm.c_eight, 0, r"Branch $\sigma=-1$ ($N=8$)")
    trace(b, bp.amp1 * 1e3, bp.c_eight, 1, r"Branch $\sigma=+1$ ($N=8$)")
    b.axhline(0.8, color=hs.SLATE, ls=":", lw=0.85)
    b.set(xlabel=r"Fundamental amplitude  $10^3 a_1$", ylabel=r"Wave speed  $c$")
    sparse_ticks(b, 4, 4)
    heading(b, "(b)  Kawahara Wilton ripples", 2, handlelength=1.15, columnspacing=0.7)
    write(fig, "tut_atlas_fold_waves",
          "Left: Whitney cubic fold curve ending at the cusp with the three-root slice. "
          "Right: resonant Kawahara Wilton-ripple wave speeds comparing the exact "
          "two-mode seed against eight Fourier modes on both branches.")


def tut_global_paraboloid_lorenz():
    pb = read("tut_global_paraboloid",
              "ring rho_num rho_exact r_xy z_num z_exact radius_err height_err")
    lor = read("tut_global_lorenz", "ring x y z")
    sec = read("tut_global_lorenz_sec", "seg x1 y1 z1 x2 y2 z2")
    fig, a, b = pair(3.05)

    a.plot(pb.r_xy, pb.rho_exact, color=hs.NAVY, lw=1.5, label=r"Exact $\rho(r)$")
    a.plot(pb.r_xy, pb.rho_num, "o", mfc=hs.PAPER, mec=hs.WINE, ms=3.8, mew=0.9,
           markevery=2, label="Geodesic rings")
    a.set(xlabel=r"Planar radius  $r$", ylabel=r"Geodesic radius  $\rho$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Rotating paraboloid", 2)

    for ri in np.unique(lor.ring):
        d = group(lor, "ring", ri)
        b.plot(d.x, d.z, color=hs.NAVY, lw=0.85, alpha=0.78)
    for row in sec:
        b.plot([row.x1, row.x2], [row.z1, row.z2], color=hs.WINE, lw=1.8, zorder=4)
    b.plot([], [], color=hs.NAVY, lw=0.95, label="Geodesic rings")
    b.plot([], [], color=hs.WINE, lw=1.8, label=r"Section $z=0.075$")
    b.set(xlabel=r"State  $x$", ylabel=r"State  $z$")
    sparse_ticks(b, 4, 4)
    heading(b, "(b)  Lorenz stable manifold", 2)
    write(fig, "tut_global_paraboloid_lorenz",
          "Left: rotating paraboloid geodesic ring radii matching the exact meridian "
          "integral. Right: global stable manifold rings of the Lorenz origin with "
          "the transverse section curve at z equal to 0.075.")


def tut_param_defect_connect():
    defects = read("tut_param_defect",
                   "order graph_sup_err graph_defect periodic_defect periodic_flow_err")
    het = read("param_heteroclinic", "tau t r log_r z")
    shells = read("tut_param_shells", "kind s r z")
    fig, a, b = pair(3.05)

    log_axis(a, np.r_[defects.graph_sup_err, defects.periodic_defect, defects.periodic_flow_err], 5)
    trace(a, defects.order, defects.graph_sup_err, 0, "Graph error")
    trace(a, defects.order, defects.periodic_defect, 1, "Periodic defect")
    trace(a, defects.order, defects.periodic_flow_err, 2, "Flow error")
    a.set(xlabel=r"Chart order  $N$", ylabel="Error / defect")
    a.set_xticks(defects.order, [f"{int(n)}" for n in defects.order])
    heading(a, "(a)  Invariance defect decay", 3, pad=41, handlelength=1.05, columnspacing=0.6)

    so = group(shells, "kind", "outgoing")
    si = group(shells, "kind", "incoming")
    b.plot(so.r, so.z, color=hs.TEAL, lw=2.2, label="Outgoing shell")
    b.plot(si.r, si.z, color=hs.OCHRE, lw=2.2, ls="--", label="Incoming shell")
    b.plot(het.r, het.z, color=hs.NAVY, lw=1.55, label="Connecting orbit")
    b.plot([het.r[0], het.r[-1]], [het.z[0], het.z[-1]], "o",
           ms=4.4, mfc=hs.PAPER, mec=hs.WINE, mew=1.0, zorder=5)
    b.set(xlim=limits(np.r_[het.r, so.r, si.r], 0.14), ylim=(-0.08, 1.08),
          xlabel=r"Radial coordinate  $r$", ylabel=r"Vertical state  $z$")
    sparse_ticks(b, 4, 4)
    heading(b, "(b)  Cycle-to-cycle connection", 2, handlelength=1.15, columnspacing=0.7)
    write(fig, "tut_param_defect_connect",
          "Left: exponential invariance defect decay on the curved-graph equilibrium "
          "chart and the compatible resonant periodic chart. Right: heteroclinic orbit "
          "bridging the outgoing and incoming local chart shells in radius-height coordinates.")


def tut_tori_wave_tongues():
    tong = read("tut_tori_tongues", "side step r e slope_at_zero")
    waves = read("tut_tori_waves_modes", "wave mode_idx freq amp")
    fig, a, b = pair(3.05)

    low = group(tong, "side", "lower")
    up = group(tong, "side", "upper")
    trace(a, low.r, low.e, 0, "Lower fold", every=3)
    trace(a, up.r, up.e, 1, "Upper fold", every=3)
    a.plot([low.r[0], up.r[0]], [low.e[0], up.e[0]], "D", ms=4.8,
           mfc=hs.PAPER, mec=hs.TEAL, mew=1.1, zorder=5, label=r"$e=0$ bounds")
    a.set(xlabel=r"Growth parameter  $r$", ylabel=r"Input parameter  $e$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Period-seven tongue", 3, handlelength=1.05, columnspacing=0.65)

    cm = group(waves, "wave", "crossing_mnls")
    bi = group(waves, "wave", "bichromatic")
    log_axis(b, waves.amp, 5)
    floor = b.get_ylim()[0]
    b.vlines(cm.mode_idx - 0.14, floor, cm.amp, color=hs.NAVY, lw=1.35)
    b.plot(cm.mode_idx - 0.14, cm.amp, "o", mfc=hs.PAPER, mec=hs.NAVY, ms=4.0,
           mew=0.95, label="Crossing MNLS")
    b.vlines(bi.mode_idx + 0.14, floor, bi.amp, color=hs.WINE, lw=1.35, ls="--")
    b.plot(bi.mode_idx + 0.14, bi.amp, "s", mfc=hs.PAPER, mec=hs.WINE, ms=3.8,
           mew=0.95, label="Bichromatic wave")
    b.set(xlabel="Ordered two-torus mode", ylabel=r"Mode norm  $\|\hat{u}_{k_1,k_2}\|$")
    b.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    heading(b, "(b)  Water-wave torus modes", 2)
    write(fig, "tut_tori_wave_tongues",
          "Left: lower and upper fold boundaries of the delayed-logistic period-seven "
          "resonance tongue meeting zero input. Right: Fourier mode magnitudes of the "
          "crossing gravity-wave envelope torus and bichromatic standing-wave torus.")


def tut_stability_mesh_checks():
    strip = read("tut_standard_strip", "kappa delta strip_min strip_max sobolev_tail status")
    mconv = read("mesh_torus_conv", "n n_verts n_faces area_err vol_err")
    fig, a, b = pair(3.05)

    a.fill_between(strip.kappa, strip.strip_min, strip.strip_max,
                   color=hs.SAND, lw=0, zorder=0, label="Window range")
    trace(a, strip.kappa, strip.delta, 0, r"Strip width $\delta$")
    a.set(xlabel=r"Standard-map kick  $\kappa$", ylabel=r"Analytic strip  $\delta$")
    sparse_ticks(a, 4, 4)
    heading(a, "(a)  Shrinking analytic strip", 2)

    b.set_xscale("log", base=2)
    b.set_xticks(mconv.n, [f"{int(n)}" for n in mconv.n])
    b.xaxis.set_minor_locator(NullLocator())
    log_axis(b, np.r_[mconv.area_err, mconv.vol_err], 4)
    trace(b, mconv.n, mconv.area_err, 0, "Area error")
    trace(b, mconv.n, mconv.vol_err, 1, "Volume error")
    b.plot(mconv.n, mconv.area_err[0] * (mconv.n[0] / mconv.n) ** 2,
           ":", color=hs.SLATE, lw=1.0, label=r"$O(n^{-2})$")
    b.set(xlabel=r"Angular grid size  $n$", ylabel="Relative mesh error")
    heading(b, "(b)  Surface mesh convergence", 3, handlelength=1.1, columnspacing=0.65)
    write(fig, "tut_stability_mesh_checks",
          "Left: shrinking analytic strip width of the golden-mean standard-map "
          "invariant circle with shaded fit-window range. Right: second-order "
          "convergence of surface area and signed volume on the triangulated torus.")


# Shared tile geometry for all five tutorial animations and vector 2x2 key-frame montages.
TILE_HEIGHT = 2.52


def tile(fig, side, cell):
    row, col = divmod(cell, side)

    def axes(y, h):
        return fig.add_axes(
            [(col + 0.178) / side, (side - 1 - row + y) / side, 0.764 / side, h / side],
            facecolor=hs.PAPER,
        )

    main, track = axes(0.495, 0.332), axes(0.147, 0.141)
    for ax in (main, track):
        ax.tick_params(axis="both", labelsize=7.45, pad=1.7, length=2.4)
        ax.xaxis.labelpad = 1.0
        ax.yaxis.labelpad = 2.0
        sparse_ticks(ax, 4, 3 if ax is main else 2)
    return main, track


def badge_label(ax, track, title, badge, color=hs.NAVY):
    tx = blended_transform_factory(track.transAxes, ax.transAxes)
    ax.text(0.0, 1.28, title, ha="left", va="center", transform=tx,
            color=hs.INK, fontsize=8.5)
    ax.text(1.0, 1.28, badge, ha="right", va="center", transform=tx,
            color=color, fontsize=8.1,
            bbox=dict(boxstyle="round,pad=.26", fc=hs.PAPER, ec=hs.MIST, lw=0.75))


def cursor(ax, abscissa, values, i, color=hs.TEAL):
    ax.plot(abscissa, values, color=hs.MIST, lw=1.3)
    ax.plot(abscissa[:i + 1], values[:i + 1], color=hs.NAVY, lw=1.3)
    ax.plot(abscissa[i], values[i], "o", ms=4.8, color=color, mec=hs.PAPER, mew=0.75)
    ax.set(xlim=limits(abscissa, 0.04), ylim=limits(values, 0.18))


def movie(key, count, snapshots, render, description, *, cyclic=False):
    path = docs / "figures" / (key + ".gif")
    if len(set(snapshots)) != 4 or not all(0 <= i < count for i in snapshots):
        raise ValueError(f"{key} needs four distinct measured frames, got {snapshots}")
    with plt.rc_context({"axes.labelsize": 8.0, "figure.facecolor": hs.PAPER,
                         "axes.facecolor": hs.PAPER}):
        for dpi in (200, 170, 145):
            fig = plt.figure(figsize=(hs.WIDTH / 2, TILE_HEIGHT), dpi=dpi, layout="none")
            rgb = []
            for i in range(count):
                fig.clear()
                render(*tile(fig, 1, 0), i)
                problems = hs.check_overlaps(fig)
                if problems:
                    raise ValueError(f"{key}, frame {i}: {problems}")
                frame = fig_to_rgb(fig)
                paper = frame[0, 0].copy()
                frame[np.all(frame >= paper - 5, axis=2)] = paper
                rgb.append(frame)
            plt.close(fig)
            save_gif(rgb, path, fps=10.0, end_hold_ms=0 if cyclic else 650,
                     max_colors=64, dither=False)
            if path.stat().st_size < 500_000:
                break
        else:
            raise ValueError(f"{key}.gif exceeds 500 kB limit")
        print(f"{key}.gif   {count} frames   {path.stat().st_size:,} bytes   zero overlaps")
        fig = plt.figure(figsize=(hs.WIDTH, 2 * TILE_HEIGHT), layout="none")
        for cell, i in enumerate(snapshots):
            render(*tile(fig, 2, cell), i)
        write(fig, key, description)


def atlas_anim():
    data = frames("tut_atlas_anim_frames",
                  "frame n_charts area_est chart_id lambda c is_newest")
    ncharts = sequence(data, "n_charts")
    area = sequence(data, "area_est")
    xlim = limits(np.concatenate([d["lambda"] for d in data]), 0.06)
    ylim = limits(np.concatenate([d.c for d in data]), 0.08)

    def render(a, b, i):
        d = data[i]
        for cid in np.unique(d.chart_id):
            c = group(d, "chart_id", cid)
            px = np.append(c["lambda"], c["lambda"][0])
            py = np.append(c.c, c.c[0])
            is_new = c.is_newest[0] == 1
            a.fill(px, py, facecolor=hs.WINE if is_new else hs.NAVY,
                   alpha=0.28 if is_new else 0.15,
                   edgecolor=hs.WINE if is_new else hs.NAVY,
                   lw=1.15 if is_new else 0.72)
        a.set(xlim=xlim, ylim=ylim, xlabel=r"Wavelength  $\lambda$", ylabel=r"Speed  $c$")
        badge_label(a, b, "Crapper wave atlas", rf"$N={int(ncharts[i])}$")
        cursor(b, ncharts, area, i, hs.WINE)
        b.set(xlabel="Accepted charts", ylabel="Cell area")

    snaps = np.rint(np.linspace(0, len(data) - 1, 4)).astype(int)
    movie("tut_atlas_anim", len(data), snaps, render,
          "Four stages of Atlas2D covering the Crapper capillary wave sheet. The "
          "newest chart polygon is highlighted in wine while the lower cursor tracks "
          "total covered cell area.")


def global_anim():
    data = frames("tut_global_anim_frames", "frame ring_count rho n_pts ring_id x y z")
    rhos = sequence(data, "rho")
    npts = sequence(data, "n_pts")
    lim = max(float(np.max(np.abs(np.concatenate([d.x for d in data])))),
              float(np.max(np.abs(np.concatenate([d.y for d in data]))))) * 1.15

    def render(a, b, i):
        d = data[i]
        rids = np.unique(d.ring_id)
        last_rid = rids[-1]
        for rid in rids:
            r = group(d, "ring_id", rid)
            is_last = rid == last_rid
            a.plot(r.x, r.y, color=hs.WINE if is_last else hs.NAVY,
                   lw=1.45 if is_last else 0.72, alpha=1.0 if is_last else 0.65)
            if is_last:
                a.plot(r.x[:-1], r.y[:-1], "o", ms=2.3, mfc=hs.PAPER,
                       mec=hs.WINE, mew=0.65)
        a.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal",
              xlabel=r"State  $x$", ylabel=r"State  $y$")
        badge_label(a, b, "Geodesic level sets", rf"$\rho={rhos[i]:.2f}$")
        cursor(b, rhos, npts, i, hs.WINE)
        b.set(xlabel=r"Geodesic radius  $\rho$", ylabel="Vertices")

    snaps = np.rint(np.linspace(0, len(data) - 1, 4)).astype(int)
    movie("tut_global_anim", len(data), snaps, render,
          "Four stages of Krauskopf–Osinga geodesic ring growth on the rotating "
          "paraboloid. The newest front is highlighted in wine while the lower trace "
          "counts accumulated surface vertices versus intrinsic radius.")


def param_anim():
    shells = read("tut_param_shells", "kind s r z")
    so = group(shells, "kind", "outgoing")
    si = group(shells, "kind", "incoming")
    f = read("tut_param_anim_frames", "frame tau t r log_r z")
    rlim = limits(np.r_[f.r, so.r, si.r], 0.16)

    def render(a, b, i):
        a.plot(so.r, so.z, color=hs.TEAL, lw=2.0)
        a.plot(si.r, si.z, color=hs.OCHRE, lw=2.0, ls="--")
        a.plot(f.r, f.z, color=hs.MIST, lw=1.1)
        a.plot(f.r[:i + 1], f.z[:i + 1], color=hs.NAVY, lw=1.5)
        a.plot(f.r[i], f.z[i], "o", ms=4.8, mfc=hs.WINE, mec=hs.PAPER, mew=0.75, zorder=5)
        a.set(xlim=rlim, ylim=(-0.08, 1.08),
              xlabel=r"Radius  $r$", ylabel=r"Height  $z$")
        badge_label(a, b, "Heteroclinic bridge", rf"$\tau={f.tau[i]:.2f}$")
        cursor(b, f.t, f.log_r, i, hs.WINE)
        b.set(xlabel=r"Time  $t$", ylabel=r"$\ln r$")

    snaps = np.rint(np.linspace(0, len(f) - 1, 4)).astype(int)
    movie("tut_param_anim", len(f), snaps, render,
          "Four instants along the transverse heteroclinic connecting orbit bridging "
          "the outgoing and incoming local periodic chart shells. The lower trace "
          "follows the logarithmic radial excursion across exact flight time 2 ln 3.")


def tori_anim():
    data = frames("tut_tori_anim_frames", "frame s r_num r_exact angle x1 x2")
    svals = sequence(data, "s")
    rvals = sequence(data, "r_num")
    lim = float(np.max(rvals)) * 1.22
    th = np.linspace(0.0, 2.0 * np.pi, 180)

    def render(a, b, i):
        d = data[i]
        r_ex = d.r_exact[0]
        a.plot(r_ex * np.cos(th), r_ex * np.sin(th), color=hs.NAVY, lw=1.4)
        a.plot(d.x1[:-1], d.x2[:-1], "o", ms=3.4, mfc=hs.PAPER, mec=hs.WINE, mew=0.85)
        a.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal",
              xlabel=r"Mode  $x_1$", ylabel=r"Mode  $x_2$")
        badge_label(a, b, "Neimark–Sacker torus", rf"$s={svals[i]:.3f}$")
        cursor(b, svals, rvals, i, hs.WINE)
        b.set(xlabel=r"Control  $s$", ylabel=r"Radius  $r$")

    snaps = np.rint(np.linspace(0, len(data) - 1, 4)).astype(int)
    movie("tut_tori_anim", len(data), snaps, render,
          "Four stages of the newborn quasi-periodic two-torus growing from a "
          "Neimark–Sacker bifurcation. Open wine circles mark collocation segments "
          "on the exact circle of radius square root of s.")


def stability_anim():
    data = frames("tut_stability_anim_frames", "frame kappa delta sobolev_tail theta y_val")
    kappas = sequence(data, "kappa")
    deltas = sequence(data, "delta")
    ylim = limits(np.concatenate([d.y_val for d in data]), 0.12)

    def render(a, b, i):
        d = data[i]
        a.plot(d.theta, d.y_val, color=hs.NAVY, lw=1.45)
        a.set(xlim=(0.0, 1.0), ylim=ylim,
              xlabel=r"Angle  $\theta/(2\pi)$", ylabel=r"Momentum  $y$")
        badge_label(a, b, "Golden-mean circle", rf"$\kappa={kappas[i]:.2f}$")
        cursor(b, kappas, deltas, i, hs.WINE)
        b.set(xlabel=r"Kick  $\kappa$", ylabel=r"Strip  $\delta$")

    snaps = np.rint(np.linspace(0, len(data) - 1, 4)).astype(int)
    movie("tut_stability_anim", len(data), snaps, render,
          "Four stages of the golden-mean invariant circle of the standard map "
          "deforming as the kick strength increases. The lower trace follows the "
          "shrinking analytic strip width.")


def main():
    tut_atlas_fold_waves()
    tut_global_paraboloid_lorenz()
    tut_param_defect_connect()
    tut_tori_wave_tongues()
    tut_stability_mesh_checks()
    atlas_anim()
    global_anim()
    param_anim()
    tori_anim()
    stability_anim()


if __name__ == "__main__":
    main()
