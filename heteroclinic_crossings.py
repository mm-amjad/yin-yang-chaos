"""
heteroclinic_crossings.py
=========================
Heteroclinic manifold footprints on the E-section, between the hyperbolic orbit h0
and its +2π translate h1 (the SD/SE and TD/TE pictures of the transit-map analysis).

    python heteroclinic_crossings.py --section S     W^u(h0) and W^s(h1), upward transit
    python heteroclinic_crossings.py --section T     W^s(h0) and W^u(h1), downward transit

Figure 1 : the fibres in configuration space, over the Hill's region.
Figure 2 : their crossings of the section in (theta1, p1), split by sign of dtheta2.

Red is always h0 and blue is always h1.  In the notation of the report W^u is W^-
and W^s is W^+.
"""

import argparse

import numpy as np
import matplotlib.pyplot as plt

from pendulum_helpers import apply_pi_ticks, get_physical_parameters
from section_helpers import (
    ORBIT_E_PERIOD, ORBIT_E_Y0, ORBIT_H_PERIOD, ORBIT_H_Y0, TARGET_ENERGY, TWO_PI_TH2,
    build_ribbons,
    draw_hills_region,
    fit_section_spline,
    get_orbit_e_footprint,
    integrate_orbit,
    trace_manifold,
)

MANIFOLD_DURATION = 2.5    # integration time per fibre (s)
NUM_RIBBON_SLICES = 500    # seed points along each hyperbolic orbit

XLIM_TH1 = (-np.pi, np.pi)
YLIM_P1  = (-8, 8)


def plot_fibres(params, manifolds):
    """Configuration-space view: h0, h1, e and the manifold fibres."""
    fig, ax = plt.subplots(figsize=(7, 10))
    draw_hills_region(ax, params, (-np.pi, np.pi), (-1.5 * np.pi, 1.5 * np.pi))

    for label, y0, period, colour in [
        ('$h_0$', ORBIT_H_Y0,              ORBIT_H_PERIOD, 'darkred'),
        ('$h_1$', ORBIT_H_Y0 + TWO_PI_TH2, ORBIT_H_PERIOD, 'darkblue'),
        ('$e$',   ORBIT_E_Y0,              ORBIT_E_PERIOD, 'black'),
    ]:
        y = integrate_orbit(y0, period, params)
        ax.plot(y[0], y[1], color=colour, lw=2.5, label=label, zorder=10)

    for label, colour, fibres, _ in manifolds:
        for y in fibres:
            ax.plot(y[0], y[1], color=colour, alpha=0.15, lw=0.6)
        ax.plot([], [], color=colour, alpha=0.7, lw=1.5, label=label)

    ax.set_title(f"Hill's Region  (E = {TARGET_ENERGY})")
    ax.set_xlabel(r'$\theta_1$')
    ax.set_ylabel(r'$\theta_2$')
    apply_pi_ticks(ax)
    ax.legend(loc='upper right', fontsize='small')
    ax.grid(True, alpha=0.3)
    plt.tight_layout()


def plot_footprints(manifolds, orbit_e, section):
    """Section crossings in (theta1, p1), one panel per sheet."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    fig.suptitle(rf"{section}D/{section}E representation: "
                 + " and ".join(label + r"$\,\cap\,\Sigma_E$" for label, *_ in manifolds),
                 fontsize=13)

    for ax, sign, title in zip(axes, (+1, -1),
                               (r'$\dot{\theta}_2 > 0$', r'$\dot{\theta}_2 < 0$')):
        for label, colour, _, pts in manifolds:
            sheet = pts[sign * pts[:, 5] > 0]
            if len(sheet):
                ax.scatter(sheet[:, 0], sheet[:, 2], color=colour, s=2, alpha=0.7, label=label)
        ax.scatter(orbit_e[:, 0], orbit_e[:, 2], color='black', s=1, label='Orbit $e$')

        ax.set_title(title)
        ax.set_xlabel(r'$\theta_1$')
        ax.set_ylabel(r'$p_1$')
        apply_pi_ticks(ax, axes='x')
        ax.set_xlim(*XLIM_TH1)
        ax.set_ylim(*YLIM_P1)
        ax.legend(loc='upper right', fontsize='small', markerscale=5)
        ax.grid(True, alpha=0.3)
    plt.tight_layout()


def main():
    parser = argparse.ArgumentParser(description="Manifold footprints on the E-section.")
    parser.add_argument('--section', choices=('S', 'T'), default='S',
                        help="S: dtheta2 > 0 (upward).  T: dtheta2 < 0 (downward).")
    section = parser.parse_args().section

    params  = get_physical_parameters()
    spline  = fit_section_spline(params)
    ribbons = build_ribbons(params, NUM_RIBBON_SLICES)

    # Upward transit leaves h0 and approaches h1; downward transit is the reverse.
    h0_unstable = section == 'S'
    manifolds = []
    for name, colour, ribbon, unstable in [('h_0', 'red',  ribbons[0], h0_unstable),
                                           ('h_1', 'blue', ribbons[1], not h0_unstable)]:
        label = f"$W^{'u' if unstable else 's'}({name})$"
        fibres, pts = trace_manifold(ribbon, params, MANIFOLD_DURATION, unstable, spline)
        print(f"{label}: {len(pts)} section crossings")
        manifolds.append((label, colour, fibres, pts))

    plot_fibres(params, manifolds)
    plot_footprints(manifolds, get_orbit_e_footprint(params), section)
    plt.show()


if __name__ == "__main__":
    main()
