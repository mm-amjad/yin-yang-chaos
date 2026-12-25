"""
manifolds_of_h.py
=================
Stable and unstable manifolds of the single hyperbolic orbit h, and where they cross
the E-section.  See heteroclinic_crossings.py for the h0-to-h1 heteroclinic picture.

Figure 1 : W^u (red) and W^s (blue) fibres in configuration space.
Figure 2 : section crossings, dtheta1 and p1 against theta1, split by sheet.
"""

import numpy as np
import matplotlib.pyplot as plt

from pendulum_helpers import apply_pi_ticks, get_physical_parameters
from section_helpers import (
    ORBIT_E_PERIOD, ORBIT_E_Y0, ORBIT_H_PERIOD, ORBIT_H_Y0, TARGET_ENERGY,
    build_ribbons,
    draw_hills_region,
    fit_section_spline,
    footprint_sheet,
    get_orbit_e_footprint,
    integrate_orbit,
    trace_manifold,
)

MANIFOLD_DURATION = 2.5    # integration time per fibre (s)
NUM_RIBBON_SLICES = 100    # seed points along orbit h

INTERSECT_XLIM = (-8, 8)
INTERSECT_YLIM = (-8, 8)


def plot_fibres(params, wu_fibres, ws_fibres):
    """Configuration-space view of both manifolds over the Hill's region."""
    fig, ax = plt.subplots(figsize=(6, 12))
    draw_hills_region(ax, params, (-np.pi, np.pi), (-2 * np.pi, 2 * np.pi))

    for label, y0, period, colour in [('Orbit H', ORBIT_H_Y0, ORBIT_H_PERIOD, 'blue'),
                                      ('Orbit E', ORBIT_E_Y0, ORBIT_E_PERIOD, 'black')]:
        y = integrate_orbit(y0, period, params)
        ax.plot(y[0], y[1], color=colour, lw=3, label=label, zorder=10)

    for label, colour, fibres in [(r'$W^u$ (unstable)', 'red',  wu_fibres),
                                  (r'$W^s$ (stable)',   'blue', ws_fibres)]:
        for y in fibres:
            ax.plot(y[0], y[1], color=colour, alpha=0.1, lw=0.5)
        ax.plot([], [], color=colour, alpha=0.6, label=label)

    ax.set_title(f"Hill's Region & Manifolds  (E = {TARGET_ENERGY})")
    ax.set_xlabel(r'$\theta_1$')
    ax.set_ylabel(r'$\theta_2$')
    apply_pi_ticks(ax)
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)
    plt.tight_layout()


def plot_intersections_2x2(wu_pts, ws_pts, orbit_e, spline):
    """Columns: S-sheet | T-sheet.   Rows: dtheta1 | p1, against theta1."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    fig.suptitle("Manifold Intersections with E-Section  "
                 r"($W^u_H \cap \Sigma_E$  and  $W^s_H \cap \Sigma_E$)", fontsize=13)

    for row, (col_idx, ylabel) in enumerate([(4, r'$\dot{\theta}_1$'), (2, r'$p_1$')]):
        for col, (name, title) in enumerate([('S', '$S$-sheet (upward)'),
                                             ('T', '$T$-sheet (downward)')]):
            ax = axes[row, col]
            for pts, colour, label in [(wu_pts, 'red', r'$W^u$'), (ws_pts, 'blue', r'$W^s$')]:
                sheet = footprint_sheet(pts, spline, name)
                if len(sheet):
                    ax.scatter(sheet[:, 0], sheet[:, col_idx], color=colour, s=1,
                               alpha=0.6, label=label)
            ax.scatter(orbit_e[:, 0], orbit_e[:, col_idx], color='black', s=0.5, label='Orbit E')

            ax.set_title(title)
            ax.set_xlabel(r'$\theta_1$')
            ax.set_ylabel(ylabel)
            apply_pi_ticks(ax, axes='x')
            ax.set_xlim(*INTERSECT_XLIM)
            ax.set_ylim(*INTERSECT_YLIM)
            ax.legend(loc='upper right', fontsize='small', markerscale=5)
            ax.grid(True, alpha=0.3)
    plt.tight_layout()


def main():
    params    = get_physical_parameters()
    spline    = fit_section_spline(params)
    ribbon, _ = build_ribbons(params, NUM_RIBBON_SLICES)

    wu_fibres, wu_pts = trace_manifold(ribbon, params, MANIFOLD_DURATION, True,  spline)
    ws_fibres, ws_pts = trace_manifold(ribbon, params, MANIFOLD_DURATION, False, spline)
    print(f"Section crossings: W^u {len(wu_pts)}, W^s {len(ws_pts)}")

    plot_fibres(params, wu_fibres, ws_fibres)
    plot_intersections_2x2(wu_pts, ws_pts, get_orbit_e_footprint(params), spline)
    plt.show()


if __name__ == "__main__":
    main()
