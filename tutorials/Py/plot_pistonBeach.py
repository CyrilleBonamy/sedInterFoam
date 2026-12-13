#!/usr/bin/env python3
"""Figures of the pistonBeach tutorial for the sedInterFoam manual.

The script post-processes a finished run with fluidfoam and writes the PNG
files used by the manual (doc/images/):

    python3 plot_pistonBeach.py [case] [figdir] [wave_case]

The default case is ../../tutorials/laminar/pistonBeach and the default
figure directory is ../../doc/images.  The run must contain the time
directories it needs: the latest time for the bed profile and the beach
figure, and the intermediate outputs for the free-surface time series.

The free-surface time series is sampled much more finely than the 0.5 s
output interval of the tutorial (three samples per period: the harmonics of
a 1.5 s wave fold onto the fundamental), so a second run can be given as
wave_case; it only provides the time series.

The mesh has three blocks (flume, water above the beach, sand under the
rigid floor).  Space is periodic in z (one cell), so every block is a
structured (nx, ny) grid; blockMesh numbers the cells with the x index
running fastest and a field is reshaped with (nx, ny) and order='F'.
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')                       # no display on the cluster
import matplotlib.pyplot as plt             # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402
import fluidfoam                            # noqa: E402

# Blocks of system/blockMeshDict: (nx, ny, offset in the cell list).
BLOCKS = {
    'flume': (300, 52, 0),
    'beach': (100, 52, 300 * 52),
    'sand': (100, 8, 300 * 52 + 100 * 52),
}

# Geometry of the case (m).
X_TOE = 15.0          # upstream end of the beach
X_CREST = 17.4        # beach top: the 1:8 slope spans 2.4 m for 0.30 m
X_END = 20.0          # outlet
Y_FLOOR = 0.16        # rigid floor and sand base
Y_CREST = 0.46        # flat crest of the beach
Y_TOP = 1.20          # lid of the flume
H_WATER = 0.59        # water depth over the rigid floor
STROKE = 0.0418       # piston amplitude (m)
OMEGA = 4.18879       # piston pulsation (rad/s), period 1.5 s
DX, DY = 0.05, 0.02   # cell size (m)
ALPHA_PACK = 0.62     # alpha.solid of the packed bed

SAND = '#d9b26f'
WATER = '#3f7fb5'
GREY = '#666666'


def read_block(case, time, name, block):
    """Read a field and reshape it as (nx, ny) for one block."""
    nx, ny, offset = BLOCKS[block]
    data = fluidfoam.readfield(case, time, name, verbose=False)
    return np.asarray(data[offset:offset + nx * ny]).reshape(
        (nx, ny), order='F')


def read_vector_block(case, time, name, block):
    """Read a vector field and reshape it as two (nx, ny) arrays."""
    nx, ny, offset = BLOCKS[block]
    data = np.asarray(fluidfoam.readvector(case, time, name, verbose=False))
    n = nx * ny
    return (data[0, offset:offset + n].reshape((nx, ny), order='F'),
            data[1, offset:offset + n].reshape((nx, ny), order='F'))


_CENTRES = {}


def read_centres(case, time, block):
    """Cell centres of one block as two (nx, ny) arrays.

    fluidfoam.readmesh() costs a few seconds on this mesh, so the centres are
    read once per (case, time) and reused.
    """
    key = (os.path.abspath(case), time)
    if key not in _CENTRES:
        x, y, _ = fluidfoam.readmesh(case, time, verbose=False)
        _CENTRES[key] = (np.asarray(x), np.asarray(y))
    x, y = _CENTRES[key]
    nx, ny, offset = BLOCKS[block]
    n = nx * ny
    return (x[offset:offset + n].reshape((nx, ny), order='F'),
            y[offset:offset + n].reshape((nx, ny), order='F'))


def grid(case, time):
    """(x, y) of the flume+beach grid as 1D arrays (nx, ny)."""
    x1, y1 = read_centres(case, time, 'flume')
    x2, y2 = read_centres(case, time, 'beach')
    if not np.allclose(y1[0, :], y2[0, :], atol=1e-9):
        sys.exit('the two blocks do not share the same y distribution')
    return np.concatenate((x1[:, 0], x2[:, 0])), y1[0, :]


def edges(x, y):
    """Cell edges from 1D cell centres."""
    xe = np.concatenate(([x[0] - 0.5 * DX], 0.5 * (x[:-1] + x[1:]),
                         [x[-1] + 0.5 * DX]))
    ye = np.concatenate(([y[0] - 0.5 * DY], 0.5 * (y[:-1] + y[1:]),
                         [y[-1] + 0.5 * DY]))
    return xe, ye


def phases(case, time, mesh_time=None):
    """(x, y, alpha.water, alpha.solid), the fields transposed to (ny, nx)."""
    mesh_time = mesh_time or time
    x, y = grid(case, mesh_time)
    w = np.concatenate((read_block(case, time, 'alpha.water', 'flume'),
                        read_block(case, time, 'alpha.water', 'beach')),
                       axis=0).T
    s = np.concatenate((read_block(case, time, 'alpha.solid', 'flume'),
                        read_block(case, time, 'alpha.solid', 'beach')),
                       axis=0).T
    return x, y, w, s


def velocity(case, time):
    """(ux, uy) of the flume+beach grid, transposed to (ny, nx)."""
    ux1, uy1 = read_vector_block(case, time, 'U.fluid', 'flume')
    ux2, uy2 = read_vector_block(case, time, 'U.fluid', 'beach')
    return (np.concatenate((ux1, ux2), axis=0).T,
            np.concatenate((uy1, uy2), axis=0).T)


def initial_bed(x):
    """Analytic initial bed level.

    alpha.solid at t = 0 is a #codeStream field, which fluidfoam cannot read;
    the initial bed is known analytically, so it is computed here.
    """
    x = np.asarray(x, dtype=float)
    bed = np.full(x.shape, Y_CREST)
    bed[x <= X_TOE] = Y_FLOOR
    slope = (x > X_TOE) & (x < X_CREST)
    bed[slope] = Y_FLOOR + (x[slope] - X_TOE) * (Y_CREST - Y_FLOOR) / \
        (X_CREST - X_TOE)
    return bed


def free_surface(case, time, mesh_time=None):
    """Free surface y(x), with the sub-cell position given by alpha.water."""
    x, y, water, sand = phases(case, time, mesh_time)
    eta = np.full(x.shape, np.nan)
    for i in range(x.size):
        wet = np.where((water[:, i] > 0.5) & (sand[:, i] < 0.5))[0]
        if wet.size:
            j = wet[-1]
            eta[i] = y[j] - 0.5 * DY + min(water[j, i], 1.0) * DY
    return x, eta


def bed_profile(case, time):
    """Bed level y(x), with the sub-cell position given by alpha.solid."""
    x, y, water, sand = phases(case, time)
    bed = np.full(x.shape, np.nan)
    for i in range(x.size):
        full = np.where(sand[:, i] > 0.5)[0]
        if full.size:
            j = full[-1]
            bed[i] = y[j] - 0.5 * DY + \
                min(sand[j, i] / ALPHA_PACK, 1.0) * DY
    return x, bed


def piston_position(case, times):
    """Piston displacement read in pointDisplacement: the largest mesh
    displacement is the one of the piston face."""
    pos = []
    for t in times:
        d = np.asarray(fluidfoam.readvector(case, t, 'pointDisplacement',
                                            verbose=False))
        dx = d[0, :]
        pos.append(float(dx[np.argmax(np.abs(dx))]))
    return np.array(pos)


def fig_banner(case, time, path):
    """Wide picture of the beach: streamwise velocity, sand, free surface."""
    fig, ax = plt.subplots(figsize=(14, 2.7))
    x, y, water, sand = phases(case, time)
    ux, uy = velocity(case, time)
    xe, ye = edges(x, y)
    ux = np.where(water > 0.5, ux, np.nan)
    pc = ax.pcolormesh(xe, ye, ux, cmap='RdBu_r', vmin=-0.5, vmax=0.5)
    ax.pcolormesh(xe, ye, np.ma.masked_where(sand < 0.5, sand),
                  cmap='YlOrBr', vmin=0.5, vmax=1.0, shading='flat')
    ax.contour(x, y, water, levels=[0.5], colors='k', linewidths=1.2)
    ax.plot([0, X_TOE], [Y_FLOOR, Y_FLOOR], color='k', lw=1.0)
    ax.plot([X_TOE, X_CREST, X_END], [Y_FLOOR, Y_CREST, Y_CREST],
            color='k', lw=1.0, ls='--')
    ax.set_xlim(13.9, 20.1)
    ax.set_ylim(0, 0.92)
    ax.set_aspect('equal')
    ax.set_xlabel('x (m)')
    ax.set_ylabel('y (m)')
    ax.set_title('sedInterFoam, pistonBeach: $u_x$ (m/s), sand and free '
                 'surface, t = {} s'.format(time), fontsize=10)
    fig.colorbar(pc, ax=ax, pad=0.01)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def fig_scheme(case, time, path):
    """(a) geometry of the case, (b) wave maker and mesh-motion buffer."""
    fig = plt.figure(figsize=(11, 7.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.35], hspace=0.42)
    # ---------------------------------------------------------------- (a)
    ax = fig.add_subplot(gs[0])
    ax.add_patch(Polygon([[X_TOE, 0], [X_END, 0], [X_END, Y_CREST],
                          [X_CREST, Y_CREST], [X_TOE, Y_FLOOR]],
                         closed=True, facecolor=SAND, edgecolor='none'))
    ax.add_patch(Polygon([[0, Y_FLOOR], [X_TOE, Y_FLOOR],
                          [X_CREST, Y_CREST], [X_END, Y_CREST],
                          [X_END, Y_FLOOR + H_WATER], [0, Y_FLOOR + H_WATER]],
                         closed=True, facecolor=WATER, alpha=0.35,
                         edgecolor='none'))
    ax.plot([0, 0], [Y_FLOOR, Y_TOP], color='k', lw=4)
    ax.plot([0, X_TOE], [Y_FLOOR, Y_FLOOR], color=GREY, lw=2)
    ax.plot([X_TOE, X_CREST, X_END], [Y_FLOOR, Y_CREST, Y_CREST],
            color=GREY, lw=2)
    ax.plot([0, X_END], [Y_TOP, Y_TOP], color=GREY, lw=1)
    ax.plot([X_END, X_END], [Y_FLOOR, Y_TOP], color=GREY, lw=1)
    for x0 in np.arange(2.4, 12.5, 2.4):
        ax.annotate('', xy=(x0 + 1.2, 0.52), xytext=(x0, 0.52),
                    arrowprops=dict(arrowstyle='-|>', color=WATER, lw=1.1))
    ax.annotate('piston\n$a$ = 4.18 cm, $T$ = 1.5 s', xy=(0.04, 0.90),
                xytext=(0.7, 1.55), fontsize=8.5, va='center',
                arrowprops=dict(arrowstyle='->', color='k'))
    ax.annotate('wave: $H\\approx$ 11 cm, $L\\approx$ 3 m', xy=(7.8, 0.52),
                xytext=(8.6, 1.55), fontsize=8.5, ha='center', va='center',
                color=WATER, arrowprops=dict(arrowstyle='->', color=WATER))
    ax.annotate('erodible beach, 1:8\nsand $d$ = 500 $\\mu$m',
                xy=(16.2, 0.30), xytext=(15.6, 1.55), fontsize=8.5,
                ha='center', va='center',
                arrowprops=dict(arrowstyle='->', color='k'))
    ax.annotate('', xy=(-0.35, Y_FLOOR), xytext=(-0.35, Y_FLOOR + H_WATER),
                arrowprops=dict(arrowstyle='<->', color=WATER, lw=1.0))
    ax.text(-0.55, Y_FLOOR + 0.5 * H_WATER, '$h$ = 0.59 m', rotation=90,
            fontsize=8.5, va='center', ha='center', color=WATER)
    ax.annotate('flat crest', xy=(19.2, Y_CREST), xytext=(18.2, 0.92),
                fontsize=8.5, va='center',
                arrowprops=dict(arrowstyle='->', color='k'))
    ax.annotate('', xy=(0, -0.22), xytext=(X_TOE, -0.22),
                arrowprops=dict(arrowstyle='<->', color='k', lw=0.8))
    ax.text(0.5 * X_TOE, -0.30, 'rigid floor over 15 m', fontsize=8,
            ha='center', va='top')
    ax.set_xlim(-0.9, 20.3)
    ax.set_ylim(-0.60, 1.80)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title('(a) geometry of the flume (to scale)', fontsize=10)

    # ---------------------------------------------------------------- (b)
    b = fig.add_subplot(gs[1])
    xz1 = 2.6
    b.add_patch(Rectangle((0, Y_FLOOR), 1.5, Y_TOP - Y_FLOOR,
                          facecolor='#ebebeb', edgecolor='none', zorder=0))
    b.add_patch(Rectangle((0, Y_FLOOR), xz1, H_WATER, facecolor=WATER,
                          alpha=0.30, edgecolor='none', zorder=1))
    # mesh: the vertical faces of the flume block at the end of the run
    xc, _ = read_centres(case, time, 'flume')
    faces = 0.5 * (xc[:-1, 0] + xc[1:, 0])
    for xf in faces[faces < xz1][::2]:
        b.plot([xf, xf], [Y_FLOOR, Y_TOP], color='#9a9a9a', lw=0.4,
               zorder=2)
    b.plot([0, 0], [Y_FLOOR, Y_TOP], color='k', lw=5, zorder=3)
    b.plot([0, xz1], [Y_FLOOR, Y_FLOOR], color=GREY, lw=2, zorder=3)
    b.plot([0, xz1], [Y_TOP, Y_TOP], color=GREY, lw=1, zorder=3)
    b.annotate('', xy=(0.06, 1.02), xytext=(0.42, 1.02),
               arrowprops=dict(arrowstyle='<->', mutation_scale=10,
                               color='k', lw=1.2))
    b.text(0.55, 1.03, 'piston: $a$ = 4.18 cm, $T$ = 1.5 s', fontsize=8.5,
           va='center')
    b.text(0.74, 0.84, 'buffer: the piston stroke\nis absorbed by the mesh',
           fontsize=8.5, ha='center', va='center')
    b.text(2.08, 0.95, 'the mesh is carried\nrigidly: it does not\nstretch',
           fontsize=8.5, ha='center', va='center')
    b.set_xlim(-0.05, xz1 + 0.02)
    b.set_ylim(0.10, 1.30)
    b.set_xlabel('x (m)')
    b.set_ylabel('y (m)')
    b.set_yticks([0.2, 0.6, 1.0])
    b.set_title('(b) wave maker and mesh-motion buffer '
                '(constant/motionDiffusivity)', fontsize=10)
    xg = np.linspace(0.0, xz1, 600)
    gamma = 1e-4 + (1 - 1e-4) * 0.5 * (1 + np.tanh((xg - 1.5) / 0.1))
    g = b.twinx()
    g.semilogy(xg, gamma, color='k', lw=1.8, zorder=4)
    g.set_ylabel('mesh diffusivity $\\Gamma$ (m$^2$/s)')
    g.set_ylim(5e-5, 3e0)
    g.text(0.25, 1.4e-4, '$\\Gamma = 10^{-4}$', fontsize=8.5, color='k',
           va='bottom')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)


def fig_mesh(case, time, path):
    """The mesh, and a zoom on the staircase of the beach toe."""
    x, y, water, sand = phases(case, time)
    x3, y3 = read_centres(case, time, 'sand')
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 3.6),
                               gridspec_kw={'width_ratios': [2.5, 1]})
    for xl, yl in ((x, y), (x3[:, 0], y3[0, :])):
        for xf in xl[::5]:
            a.plot([xf, xf], [yl[0] - 0.5 * DY, yl[-1] + 0.5 * DY],
                   color='#a8a8a8', lw=0.4)
        for yf in yl[::4]:
            a.plot([xl[0] - 0.5 * DX, xl[-1] + 0.5 * DX], [yf, yf],
                   color='#a8a8a8', lw=0.4)
    a.plot([0, X_TOE], [Y_FLOOR, Y_FLOOR], color='k', lw=1)
    a.plot([X_TOE, X_CREST, X_END], [Y_FLOOR, Y_CREST, Y_CREST],
           color='k', lw=1)
    a.set_xlim(-0.05, 20.05)
    a.set_ylim(0, 1.22)
    a.set_xlabel('x (m)')
    a.set_ylabel('y (m)')
    a.set_title('21 600 cells, $dx$ = 5 cm, $dy$ = 2 cm (one face in 5)')
    # zoom: the sand is a staircase of full cells below the 1:8 slope
    k = (x < X_TOE + 1.4)
    xk = x[k]
    for xf in np.concatenate(([xk[0] - 0.5 * DX], 0.5 * (xk[:-1] + xk[1:]),
                              [xk[-1] + 0.5 * DX])):
        b.plot([xf, xf], [Y_FLOOR - 0.02, 0.50], color='#999999', lw=0.5)
    for yf in np.concatenate(([y[0] - 0.5 * DY], 0.5 * (y[:-1] + y[1:]),
                              [y[-1] + 0.5 * DY])):
        b.plot([X_TOE - 0.1, X_TOE + 1.35], [yf, yf], color='#999999',
               lw=0.5)
    mask = np.ma.masked_where(sand[:, k] < 0.5, sand[:, k])
    pc = b.pcolormesh(*edges(xk, y), mask, cmap='YlOrBr', vmin=0.57,
                      vmax=0.62, shading='flat')
    b.plot([X_TOE, X_CREST], [Y_FLOOR, Y_CREST], color='k', lw=1.2, ls='--')
    b.set_xlim(X_TOE - 0.12, X_TOE + 1.35)
    b.set_ylim(0.05, 0.45)
    b.set_xlabel('x (m)')
    b.set_title('beach toe: dense cells, loose cells under the slope',
                fontsize=9)
    cb = fig.colorbar(pc, ax=b, orientation='horizontal', pad=0.16,
                      fraction=0.05)
    cb.set_label('alpha.solid (0.58-0.60: cut by the slope; dashed: 1:8)',
                 fontsize=8)
    cb.ax.tick_params(labelsize=7)
    b.set_aspect('equal')
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def fig_wave(case, times, path, stations=(5.0, 12.0, 15.5)):
    """Piston motion and free surface at three stations."""
    pos = piston_position(case, times)
    t = np.array([float(i) for i in times])
    fig, (a, b) = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True)
    a.plot(t, 100 * STROKE * np.sin(OMEGA * t), '-', color='k', lw=1.2,
           label='$a\\sin(\\omega t)$')
    a.plot(t, 100 * pos, 'o', ms=2.5, mfc='none', color=WATER,
           label='piston (pointDisplacement)')
    a.set_ylabel('piston displacement (cm)')
    a.legend(fontsize=8, loc='upper right')
    a.grid(alpha=0.3)
    # the mesh displacement is < 0.1 mm at x > 1.5 m: one mesh for all times
    for xs, style in zip(stations, ('-', '--', ':')):
        eta = []
        for ti in times:
            x, e = free_surface(case, ti, times[0])
            eta.append(float(np.interp(xs, x, e)))
        b.plot(t, 100 * (np.array(eta) - Y_FLOOR - H_WATER), style,
               color=WATER, label='$x$ = {:g} m'.format(xs))
    b.axhline(0, color='k', lw=0.8, ls=':')
    b.set_xlabel('t (s)')
    b.set_ylabel('free surface $\\eta - h$ (cm)')
    b.set_xlim(0, t[-1])
    b.legend(fontsize=8, loc='upper left', ncol=2)
    b.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def fig_profile(case, path):
    """Bed and free surface at the end of the run, against the initial bed."""
    x, bed = bed_profile(case, 'latestTime')
    etha_x, eta = free_surface(case, 'latestTime')
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.fill_between(x, 0, bed, color=SAND, alpha=0.9, step='mid',
                    label='sand, end of the run')
    ax.plot(x, initial_bed(x), color='k', lw=1.2, ls='--',
            label='initial bed')
    keep = etha_x > X_TOE - 0.1
    ax.plot(etha_x[keep], eta[keep], color=WATER, lw=2,
            label='free surface, end of the run')
    ax.set_xlim(X_TOE - 0.2, X_END + 0.2)
    ax.set_ylim(0, 0.85)
    ax.set_xlabel('x (m)')
    ax.set_ylabel('y (m)')
    ax.legend(fontsize=8, loc='upper left')
    ax.set_title('bed and free surface at the end of the run (t = {:.1f} s)'
                 .format(float(time_dirs(case)[-1])))
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def time_dirs(case):
    """Time directories written by the solver, sorted by value."""
    skip = ('0', '0_org', 'constant', 'system', 'postProcessing',
            'dynamicCode')
    times = sorted((d for d in os.listdir(case)
                    if d not in skip and not d.startswith('processor')
                    and d.replace('.', '', 1).isdigit()),
                   key=float)
    if not times:
        sys.exit('no time directory found in {}'.format(case))
    return times


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    case = (sys.argv[1] if len(sys.argv) > 1
            else os.path.join(here, '..', 'laminar', 'pistonBeach'))
    out = (sys.argv[2] if len(sys.argv) > 2
           else os.path.join(here, '..', '..', 'doc', 'images'))
    # The free-surface time series needs a fine output interval, much finer
    # than the 0.5 s of the tutorial, so a second run can be given.
    wave_case = sys.argv[3] if len(sys.argv) > 3 else case
    os.makedirs(out, exist_ok=True)
    times = time_dirs(case)
    wave_times = time_dirs(wave_case)
    print('case:  {}'.format(case))
    print('times: {} ... {} ({} outputs)'.format(times[0], times[-1],
                                                 len(times)))
    if wave_case != case:
        print('wave:  {} ({} outputs)'.format(wave_case, len(wave_times)))
    fig_scheme(case, times[-1], os.path.join(out,
                                             'pistonBeachScheme.png'))
    fig_mesh(case, times[0], os.path.join(out, 'pistonBeachMesh.png'))
    tnum = np.array([float(t) for t in times])
    tshow = (times[int(np.argmin(np.abs(tnum - 17.5)))] if tnum[-1] > 5
             else times[-1])
    fig_banner(case, tshow, os.path.join(out, 'pistonBeachBanner.png'))
    fig_wave(wave_case, wave_times, os.path.join(out,
                                                 'pistonBeachWave.png'))
    fig_profile(case, os.path.join(out, 'pistonBeachProfile.png'))
    print('figures written in {}'.format(out))


if __name__ == '__main__':
    main()
