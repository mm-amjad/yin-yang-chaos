"""
long_run_section.py
===================
Long-run Poincaré section of a single orbit started next to the hyperbolic orbit h,
displaced along its unstable eigenvector.

Upward crossings of Σ_E and all its 2π copies, those where theta2 - f(theta1) is
increasing, are plotted in the canonical section coordinates
(theta1, p1~ = p1 + f'(theta1) p2), inside the energy boundary.

    python long_run_section.py                    full run (100 000 s of pendulum time)
    python long_run_section.py --duration 1000    quick look
    python long_run_section.py --show-section     also draw the section surface itself
"""

import argparse

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

from pendulum_helpers import (
    apply_pi_ticks,
    get_angular_velocities,
    get_lyapunov_vectors,
    get_physical_parameters,
    hamiltonian_dynamics,
)
from section_helpers import (
    ORBIT_E_PERIOD, ORBIT_E_Y0, ORBIT_H_PERIOD, ORBIT_H_Y0, TARGET_ENERGY,
    canonical_p1,
    crossing_rate,
    draw_hills_region,
    fit_section_spline,
    get_orbit_e_footprint,
    integrate_orbit,
    section_boundary,
)

DURATION           = 100_000   # default integration time (s)
START_DISPLACEMENT = 1e-3      # distance from h along the unstable eigenvector


def integrate_near_h(spline, params, duration):
    """
    Returns (crossings, sol): the upward (S-sheet) crossings as (N, 4) states, and the
    solve_ivp solution.

    sin((theta2 - f(theta1)) / 2) vanishes on every 2π copy of the section, but its
    slope alternates in sign from one copy to the next.  An event direction filter
    would therefore drop every other copy, so all zeros are recorded and the sheet is
    selected afterwards from the sign of d/dt (theta2 - f(theta1)).  Selecting on dtheta2
    instead leaves the lower spike of the section empty.  Crossings outside the fitted
    theta1 range, where the spline only extrapolates, are discarded.
    """
    vec_u, _ = get_lyapunov_vectors(ORBIT_H_Y0, ORBIT_H_PERIOD, params)
    if vec_u is None:
        raise RuntimeError("No unstable direction found for orbit h.")

    def section_event(t, y, params):
        return np.sin((y[1] - spline(y[0])) / 2.0)

    print(f"Integrating near-h orbit for {duration} s ...")
    sol = solve_ivp(hamiltonian_dynamics, [0, duration],
                    ORBIT_H_Y0 + START_DISPLACEMENT * vec_u, args=(params,),
                    events=section_event, method='DOP853', rtol=1e-9, atol=1e-9, max_step=0.05)

    states   = sol.y_events[0].reshape(-1, 4)
    upward   = crossing_rate(states[:, 0], *get_angular_velocities(states.T, params), spline) > 0
    in_range = (states[:, 0] >= spline.x[0]) & (states[:, 0] <= spline.x[-1])
    print(f"Upward crossings: {np.sum(upward & in_range)}"
          f"  ({np.sum(upward & ~in_range)} outside the fitted range discarded)")
    return states[upward & in_range], sol


def plot_trajectory(params, sol):
    """The near-h trajectory and orbit h over the Hill's region."""
    fig, ax = plt.subplots(figsize=(5, 10))
    draw_hills_region(ax, params, (-np.pi, np.pi), (-2 * np.pi, 2 * np.pi))
    ax.plot(sol.y[0], sol.y[1], color='red', lw=0.3, alpha=0.5, label='near-$h$ trajectory')
    y = integrate_orbit(ORBIT_H_Y0, ORBIT_H_PERIOD, params)
    ax.plot(y[0], y[1], color='blue', lw=2, label='orbit $h$', zorder=5)
    ax.set_title(f"Hill's region  (E = {TARGET_ENERGY})")
    _finish_configuration_axes(ax)


def plot_section_surface(params, spline):
    """
    The surface the crossing event detects: the fitted arc (orbit e), its spline
    extrapolation beyond the data, and the 2π copies.
    """
    xlim = (-np.pi, np.pi)
    fig, ax = plt.subplots(figsize=(7, 12))
    draw_hills_region(ax, params, xlim, (-3 * np.pi, 3 * np.pi))

    y = integrate_orbit(ORBIT_E_Y0, ORBIT_E_PERIOD, params)
    ax.plot(y[0], y[1], color='black', lw=3.2, label='orbit $e$', zorder=9)

    fitted, full = np.linspace(spline.x[0], spline.x[-1], 400), np.linspace(*xlim, 600)
    ax.plot(full, spline(full), color='darkorange', lw=2, ls='--', label='spline (extrapolated)')
    ax.plot(fitted, spline(fitted), color='darkorange', lw=1.4, zorder=11,
            label=r'spline $\theta_2 = f(\theta_1)$ (fitted)')
    for k in (-1, +1):
        ax.plot(full, spline(full) + 2 * np.pi * k, color='darkorange', lw=1, ls=':',
                alpha=0.6, label=r'section $+2\pi k$' if k == 1 else None)
    for edge in (spline.x[0], spline.x[-1]):
        ax.axvline(edge, color='gray', lw=0.8, ls=':', alpha=0.7)

    ax.set_title(f"E-section on the energy landscape  (E = {TARGET_ENERGY})")
    _finish_configuration_axes(ax)


def _finish_configuration_axes(ax):
    ax.set_xlabel(r'$\theta_1$')
    ax.set_ylabel(r'$\theta_2$')
    apply_pi_ticks(ax)
    ax.legend(loc='upper right', fontsize='small')
    ax.grid(True, alpha=0.3)
    plt.tight_layout()


def plot_section(crossings, spline, params):
    """Crossings in canonical coordinates, with orbit e and the energy boundary."""
    e = get_orbit_e_footprint(params)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(crossings[:, 0],
               canonical_p1(crossings[:, 0], crossings[:, 2], crossings[:, 3], spline),
               s=1, c='red', alpha=0.5, label='near-$h$ orbit')
    ax.plot(*section_boundary(spline, params), color='tab:green', lw=1.2, label='energy boundary')
    ax.plot(e[:, 0], canonical_p1(e[:, 0], e[:, 2], e[:, 3], spline), 'k--', lw=1.5,
            label='orbit $e$')
    ax.set_xlabel(r'$\theta_1$')
    ax.set_ylabel(r"$\tilde{p}_1 = p_1 + f'(\theta_1)\,p_2$")
    ax.set_title(r'Near-$h$ orbit: upward crossings of $\Sigma_E$')
    apply_pi_ticks(ax, axes='x')
    ax.legend(markerscale=5)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()


def main():
    parser = argparse.ArgumentParser(description="Poincaré section of an orbit near h.")
    parser.add_argument('--duration', type=float, default=DURATION, help="integration time (s)")
    parser.add_argument('--show-section', action='store_true',
                        help="also plot the section surface and its extrapolation")
    args = parser.parse_args()

    params = get_physical_parameters()
    spline = fit_section_spline(params)
    crossings, sol = integrate_near_h(spline, params, args.duration)

    if args.show_section:
        plot_section_surface(params, spline)
    plot_trajectory(params, sol)
    plot_section(crossings, spline, params)
    plt.show()


if __name__ == "__main__":
    main()
