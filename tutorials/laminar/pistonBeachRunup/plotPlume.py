#!/usr/bin/env python3
"""Image of the airborne sand plume at breaking (pistonBeachRunup).

Post-processes a finished case (serial or reconstructPar-ized) with fluidfoam
and renders the breaking / run-up region of the flume:

  - packed sand bed  (alpha.solid >= 0.30)                    -> tan
  - water column     (gamma >= 0.50)                          -> translucent blue
  - airborne plume   (1e-4 <= alpha.solid < alphasMinFriction
                      in air, gamma < 0.50)                    -> inferno, log scale
  - shoreline        (contour alpha.solid = 0.25)             -> dashed brown
  - free surface     (contour gamma = 0.5)                    -> dark blue

By default the time is chosen automatically: the instant that maximises the
airborne plume mass sum(alpha.solid) (proxy for the plume peak at breaking).
Use --time T to force an instant, or --times T1 T2 ... for a multi-instant
strip.  The thresholds mirror constant/twophaseRASProperties (gammaAir 1e-3,
alphasMinFriction 0.57).

Usage:
    python3 plotPlume.py [case] [--time T|auto] [--times T1 T2 ...]
                         [--out FILE] [--quiver] [--xlim X0 X1]
                         [--ylim Y0 Y1] [--dpi N]

Examples:
    ./Allclean && ./Allrun -parallel          # then, in the case directory:
    python3 plotPlume.py                      # peak plume (breaking) image
    python3 plotPlume.py . --time 11.5 --quiver
    python3 plotPlume.py . --times 4.5 8.5 11.5
"""
import argparse
import os
import sys

import numpy as np

import fluidfoam
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import tri
from matplotlib.colors import LogNorm, ListedColormap

# --- thresholds (mirror constant/twophaseRASProperties of the tutorial) ---
GAMMA_WAT = 0.50        # water/air interface
AS_PLUME_LO = 1e-4      # plume visibility threshold (dilute grains)
AS_MIN_FRIC = 0.57      # alphasMinFriction: below it grains are in flight
AS_BED = 0.30           # minimum density of the packed bed body

C_WATER = "#8fb7d9"
C_BED = "#d8b370"
C_SHORELINE = "#8a6d3b"
C_SURFACE = "#16455f"

_CACHE = {}


def _scalar(case, t, name):
    v = fluidfoam.readscalar(case, t, name, verbose=False)
    return np.asarray(v[0] if isinstance(v, (tuple, list)) else v).ravel()


def _vector(case, t, name):
    v = np.asarray(fluidfoam.readvector(case, t, name, verbose=False))
    return v[0].ravel(), v[1].ravel(), v[2].ravel()


def _mesh(case, t):
    key = (os.path.abspath(case), t)
    if key not in _CACHE:
        x, y, _z = fluidfoam.readmesh(case, time_name=t)
        _CACHE[key] = (np.asarray(x).ravel(), np.asarray(y).ravel())
    return _CACHE[key]


def times_of(case):
    ts = sorted(
        (d for d in os.listdir(case)
         if d and d[0].isdigit() and "_" not in d and float(d) > 0.0),
        key=float,
    )
    if not ts:
        print("{}: no reconstructed time directories "
              "(run reconstructPar first?)".format(case))
        sys.exit(2)
    return ts


def plume_metric(case, t):
    """Airborne plume mass at instant t (sum of alpha.solid, no volumes)."""
    a = _scalar(case, t, "alpha.solid")
    g = _scalar(case, t, "gamma")
    m = (g < GAMMA_WAT) & (a >= AS_PLUME_LO) & (a < AS_MIN_FRIC)
    n = int(m.sum())
    return {
        "t": float(t),
        "mass": float(a[m].sum()) if n else 0.0,
        "n": n,
        "amax": float(a[m].max()) if n else 0.0,
    }


def _plume_quiver(ax, x, y, g, a, ux, uy):
    """Velocity arrows (U.solid) in and above the plume, subsampled."""
    if ux is None:
        return
    mq = (g < GAMMA_WAT) & (a >= AS_PLUME_LO)
    uu = np.hypot(ux, uy)
    mq &= (uu >= 0.15) & (uu <= 4.0)
    idx = np.where(mq)[0]
    step = max(1, len(idx) // 300)
    idx = idx[::step]
    if len(idx) == 0:
        return
    ax.quiver(
        x[idx], y[idx], ux[idx], uy[idx],
        angles="xy", scale_units="xy", scale=8.0,
        width=0.0028, color="0.12", alpha=0.75, zorder=6,
    )


def draw_time(ax, case, t, x, y, tris, quiver=False):
    a = _scalar(case, t, "alpha.solid")
    g = _scalar(case, t, "gamma")
    ux = uy = None
    if quiver:
        ux, uy, _uz = _vector(case, t, "U.solid")

    am = a[tris].mean(axis=1)          # per-triangle value (centroid)
    gm = g[tris].mean(axis=1)
    amax_t = a[tris].max(axis=1)
    gmin_t = g[tris].min(axis=1)

    # 1) packed bed body (explicit triangle subset, no mask)
    keep = am >= AS_BED
    if keep.any():
        Ta = tri.Triangulation(x, y, triangles=tris[keep])
        ax.tripcolor(Ta, np.full(int(keep.sum()), 1.0),
                     cmap=ListedColormap([C_BED]), vmin=0.0, vmax=1.0,
                     shading="flat", zorder=2)

    # 2) translucent water column (above the bed)
    keep = gm >= GAMMA_WAT
    if keep.any():
        Ta = tri.Triangulation(x, y, triangles=tris[keep])
        ax.tripcolor(Ta, np.full(int(keep.sum()), 1.0),
                     cmap=ListedColormap([C_WATER]), vmin=0.0, vmax=1.0,
                     shading="flat", alpha=0.85, zorder=3)

    # 3) airborne plume (values centred on the dilute cells)
    keep = (amax_t >= AS_PLUME_LO) & (amax_t < AS_MIN_FRIC) & (gmin_t < GAMMA_WAT)
    if keep.any():
        Ta = tri.Triangulation(x, y, triangles=tris[keep])
        cval = am[keep]
        ax.tripcolor(Ta, cval, cmap="inferno",
                     norm=LogNorm(vmin=AS_PLUME_LO, vmax=AS_MIN_FRIC),
                     shading="flat", zorder=4)

    # 4) shoreline (as 0.25) and free surface (gamma 0.5) contours
    ax.tricontour(tri.Triangulation(x, y), a, levels=[0.25],
                  colors=[C_SHORELINE], linewidths=0.6,
                  linestyles="--", zorder=5)
    ax.tricontour(tri.Triangulation(x, y), g, levels=[GAMMA_WAT],
                  colors=[C_SURFACE], linewidths=0.7, zorder=5)

    if quiver:
        _plume_quiver(ax, x, y, g, a, ux, uy)

    ax.set_aspect("equal")
    ax.autoscale(tight=True)
    return a, g


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(
        description="Image of the airborne sand plume at breaking "
                    "(pistonBeachRunup).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("Examples:")[-1],
    )
    ap.add_argument("case", nargs="?", default=here,
                    help="reconstructed case directory (default: this tutorial)")
    ap.add_argument("--time", default="auto",
                    help="instant to plot ('auto' = plume peak at breaking)")
    ap.add_argument("--times", nargs="+", type=float, default=None,
                    help="list of instants -> multi-panel strip")
    ap.add_argument("--out", default=None, help="output PNG file")
    ap.add_argument("--quiver", action="store_true",
                    help="overlay the U.solid velocity field (arrows)")
    ap.add_argument("--xlim", nargs=2, type=float, default=None)
    ap.add_argument("--ylim", nargs=2, type=float, default=None)
    ap.add_argument("--dpi", type=int, default=170)
    args = ap.parse_args()

    case = args.case
    if not os.path.isdir(case):
        print("{}: not found".format(case))
        sys.exit(2)
    times = times_of(case)
    t0s = np.array(sorted(float(t) for t in times))
    x, y = _mesh(case, times[0])
    tris = tri.Triangulation(x, y).triangles

    # --- time selection: plume peak (breaking) or explicit list ---
    if args.times:
        use = [float(t) for t in args.times]
        bad = [t for t in use if not np.isclose(t, t0s).any()]
        if bad:
            print("unavailable instants: {}".format(bad))
            sys.exit(2)
        sl = ["{:g}".format(t) for t in use]
    else:
        met = [plume_metric(case, t) for t in times]
        met.sort(key=lambda m: m["t"])
        print("--- airborne plume mass sum(alpha.solid) per instant ---")
        for m in met:
            print("   t={:6.1f} s  mass={:9.3g}  nCells={:5d}  maxAs={:.4g}"
                  .format(m["t"], m["mass"], m["n"], m["amax"]))
        if args.time == "auto":
            best = max(met, key=lambda m: m["mass"])
            use_t = best["t"]
            print("-> plume peak (breaking): t={:g} s, mass={:.3g}, "
                  "nCells={}, maxAs={:.4g}".format(
                      use_t, best["mass"], best["n"], best["amax"]))
        else:
            use_t = float(args.time)
            if not np.isclose(use_t, t0s).any():
                print("unavailable instant: {:g}".format(use_t))
                sys.exit(2)
            m = next(k for k in met if k["t"] == use_t)
            print("-> forced instant: t={:g} s, mass={:.3g}, "
                  "nCells={}, maxAs={:.4g}".format(
                      use_t, m["mass"], m["n"], m["amax"]))
        sl = ["{:g}".format(use_t)]

    n = len(sl)
    fig, axs = plt.subplots(1, n, figsize=(9.2 * n, 3.4),
                            squeeze=False, constrained_layout=True)
    for k, ts in enumerate(sl):
        ax = axs[0][k]
        a, g = draw_time(ax, case, ts, x, y, tris, quiver=args.quiver)
        m = plume_metric(case, ts)
        mask = (g < GAMMA_WAT) & (a >= AS_PLUME_LO)
        ytop = float(y[mask].max()) if np.any(mask) else 0.0
        ax.set_title("t = {:.1f} s\nplume: {} cells (mass {:.4g}, "
                     "top y = {:.2f} m)".format(
                         float(ts), m["n"], m["mass"], ytop), fontsize=9)
        if args.xlim:
            ax.set_xlim(*args.xlim)
        if args.ylim:
            ax.set_ylim(*args.ylim)
        else:
            ax.set_ylim(0.0, float(y.max()))
        ax.set_xlabel("x (m)")
        if k == 0:
            ax.set_ylabel("y (m)")

    # colorbar of the plume (log)
    sm = plt.cm.ScalarMappable(
        cmap="inferno", norm=LogNorm(vmin=AS_PLUME_LO, vmax=AS_MIN_FRIC))
    sm.set_array([])
    cb = fig.colorbar(sm, ax=axs[0], fraction=0.025, pad=0.02)
    cb.set_label("alpha_solid airborne (log)")

    if args.out:
        out = args.out
    else:
        tag = "_".join(sl)
        out = "{}_plume_t{}.png".format(
            os.path.basename(os.path.abspath(case)), tag)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print("-> image: {}".format(out))


if __name__ == "__main__":
    main()
