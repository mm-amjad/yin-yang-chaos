"""
yin_yang_spirals.py
===================
Transit-map images of the line p1 = 0 on the S-section, showing the yin-yang spirals.

The line is seeded across the whole accessible region of S (upward crossings) and each seed
is classified by which manifold footprints contain it:

  region  colour      membership                               integrated
  0       light grey  outside both, lower theta1               backward to T
  1       red         inside W^u(h0) only          (SD-)       backward to S
  2       purple      inside W^u(h0) and W^s(h1)   (transit)   forward to S by default
  3       blue        inside W^s(h1) only          (SE+)       forward to S
  4       dark grey   outside both, higher theta1              forward to T

(The report numbers these 1 to 5.)  Each seed is followed to its first crossing of the
target sheet, on the original section or either ±2π translate.

    python yin_yang_spirals.py                       purple seeds forward   (report Fig. 11)
    python yin_yang_spirals.py --purple backward     purple seeds backward  (report Fig. 12)
"""

import argparse
from collections import Counter

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from pendulum_helpers import (
    apply_pi_ticks,
    calculate_total_energy,
    get_angular_velocities,
    get_physical_parameters,
    hamiltonian_dynamics,
)
from section_helpers import (
    TARGET_ENERGY,
    build_ribbons,
    fit_section_spline,
    footprint_sheet,
    get_orbit_e_footprint,
    trace_manifold,
)

# =============================================================================
# CONFIGURATION
# =============================================================================

MANIFOLD_DURATION = 2.5      # integration time per manifold fibre (s)
NUM_RIBBON_SLICES = 250      # seed points along each hyperbolic orbit
N_SEEDS           = 5000     # theta1 grid points across the section
MAX_TIME          = 150.0    # safety cap; crossings happen much sooner
BURNIN_TIME       = 0.125    # move off the section before looking for crossings

REGION_NAMES  = ['light grey', 'red', 'purple', 'blue', 'dark grey']
REGION_COLORS = ['#bbbbbb', '#cc0000', '#7700cc', '#0033cc', '#444444']
REGION_LABELS = [
    r'outside both (left) $SD^{-c}\!\cap\!SE^{+c}$',
    r'$W^u(h_0)$ only  $SD^-$',
    r'$W^u \cap W^s$  (transit)',
    r'$W^s(h_1)$ only  $SE^+$',
    r'outside both (right) $SD^{-c}\!\cap\!SE^{+c}$',
]
DRAW_ORDER = [0, 4, 1, 3, 2]   # transit seeds on top

# region -> (target sheet, integrate backward?)
REGION_TARGETS = {0: ('T', True), 1: ('S', True), 2: ('S', False),
                  3: ('S', False), 4: ('T', False)}

# =============================================================================
# SEEDS
# =============================================================================

def boundary_polygon(footprint, sheet, spline):
    """
    Closed (theta1, p1) boundary of a manifold footprint on one sheet, ordered by
    angle about its centroid.  Returns None if there are too few crossings.
    """
    xy = footprint_sheet(footprint, spline, sheet)[:, [0, 2]]
    if len(xy) < 4:
        return None
    dx, dy = (xy - xy.mean(axis=0)).T
    xy = xy[np.argsort(np.arctan2(dy, dx))]
    return np.vstack([xy, xy[0]])


def solve_p2_upward(th1, th2, params):
    """The p2 with H(th1, th2, 0, p2) = E and dtheta2 > 0, or None if there is none.

    On the line p1 = 0 this root is always the one on the S-sheet.
    """
    def residual(p2):
        return calculate_total_energy([th1, th2, 0.0, p2], params) - TARGET_ENERGY

    for lo, hi in [(-20.0, 0.0), (0.0, 20.0)]:
        if residual(lo) * residual(hi) < 0:
            p2 = brentq(residual, lo, hi, xtol=1e-10, rtol=1e-10)
            if get_angular_velocities([th1, th2, 0.0, p2], params)[1] > 0:
                return p2
    return None


def make_seeds(wu_boundary, ws_boundary, spline, params):
    """Seeds along p1 = 0 on S.  Returns (seeds (N, 4), region codes (N,))."""
    seeds = []
    # The two end points are the rest points of e itself, so they are not on S.
    for th1 in np.linspace(spline.x[0], spline.x[-1], N_SEEDS)[1:-1]:
        th2 = float(spline(th1))
        p2  = solve_p2_upward(th1, th2, params)
        if p2 is not None:
            seeds.append([th1, th2, 0.0, p2])
    seeds = np.array(seeds)

    in_wu = MplPath(wu_boundary).contains_points(seeds[:, [0, 2]])
    in_ws = MplPath(ws_boundary).contains_points(seeds[:, [0, 2]])
    left  = seeds[:, 0] < seeds[in_wu | in_ws, 0].min()
    regions = np.select([in_wu & in_ws, in_wu, in_ws, left], [2, 1, 3, 0], default=4)

    print(f"\nSeeds: {len(seeds)}  "
          + "  ".join(f"{name}={np.sum(regions == r)}" for r, name in enumerate(REGION_NAMES)))
    return seeds, regions


# =============================================================================
# TRANSIT MAP
# =============================================================================

def first_crossing(seed, sheet, backward, spline, params):
    """
    Follows a seed to its first crossing of the given sheet, on the section or a ±2π
    translate.  Returns {state, translate, time}, or None if nothing valid was hit.

    The event direction acts on theta2 - f(theta1), so it selects the sheet by itself.
    """
    t_sign    = -1 if backward else 1
    rate_sign = 1 if sheet == 'S' else -1

    def make_event(offset):
        def event(t, y, params):
            return y[1] - spline(y[0]) - offset
        event.direction = rate_sign * t_sign   # a crossing reverses in backward time
        event.terminal  = True
        return event

    translates = (0, +1, -1)
    burnin = solve_ivp(hamiltonian_dynamics, [0, t_sign * BURNIN_TIME], seed, args=(params,),
                       method='DOP853', rtol=1e-10, atol=1e-10)
    sol = solve_ivp(hamiltonian_dynamics, [0, t_sign * MAX_TIME], burnin.y[:, -1],
                    args=(params,), events=[make_event(2 * np.pi * k) for k in translates],
                    method='DOP853', rtol=1e-9, atol=1e-9, max_step=0.1)

    hits = [(abs(t[0]), k, y[0]) for t, k, y in zip(sol.t_events, translates, sol.y_events)
            if len(t)]
    if not hits:
        return None
    time, k, state = min(hits, key=lambda hit: hit[0])
    return {'state': state, 'translate': k, 'time': time}


def print_summary(images, regions, targets):
    """Which section each region lands on, and how long it takes after the burn-in."""
    print("\nregion       found  lands on           time after burn-in: mean, min, max (s)")
    for r, name in enumerate(REGION_NAMES):
        hits = [im for im, reg in zip(images, regions) if reg == r and im is not None]
        if not hits:
            print(f"{name:<11}      0")
            continue
        lands = Counter(targets[r][0] + {0: '', 1: '+2π', -1: '-2π'}[im['translate']]
                        for im in hits)
        t = [im['time'] for im in hits]
        print(f"{name:<11}  {len(hits):>5}  {dict(lands)!s:<17}  "
              f"{np.mean(t):.3f}, {np.min(t):.3f}, {np.max(t):.3f}")
    print(f"No valid crossing: {sum(im is None for im in images)} of {len(images)}")


# =============================================================================
# PLOTTING
# =============================================================================

def draw_section(ax, sheet, lobes, orbit_e, spline):
    """Manifold footprints and orbit e on one sheet.  lobes: (footprint, fill, edge, label)."""
    for footprint, fill, edge, label in lobes:
        polygon = boundary_polygon(footprint, sheet, spline)
        if polygon is not None:
            ax.fill(*polygon[:-1].T, fc=fill, ec=edge, alpha=0.25, lw=1.5, ls='--',
                    zorder=2, label=label)
            ax.scatter(*polygon[:-1].T, s=1, c=edge, alpha=0.3, zorder=1)
    ax.plot(orbit_e[:, 0], orbit_e[:, 2], 'k--', lw=1, zorder=5)
    ax.axhline(0, color='k', lw=0.4, ls=':', alpha=0.35)
    ax.set_xlabel(r'$\theta_1$')
    ax.set_ylabel(r'$p_1$')
    apply_pi_ticks(ax, axes='x')
    ax.grid(True, alpha=0.20)


def plot_results(s_lobes, t_lobes, orbit_e, spline, seeds, regions, images, targets):
    """Left: seeds on S.   Centre: first crossings of T.   Right: first crossings of S."""
    fig, axes = plt.subplots(1, 3, figsize=(20, 6), sharey=True)
    draw_section(axes[0], 'S', s_lobes, orbit_e, spline)
    draw_section(axes[1], 'T', t_lobes, orbit_e, spline)
    draw_section(axes[2], 'S', s_lobes, orbit_e, spline)

    def scatter(ax, r, th1, p1):
        ax.scatter(th1, p1, s=10, c=REGION_COLORS[r], zorder=7, lw=0.2, label=REGION_LABELS[r])

    for r in DRAW_ORDER:
        scatter(axes[0], r, seeds[regions == r, 0], seeds[regions == r, 2])
        hits = np.array([im['state'] for im, reg in zip(images, regions)
                         if reg == r and im is not None])
        if len(hits):
            scatter(axes[1 if targets[r][0] == 'T' else 2], r, hits[:, 0], hits[:, 2])

    axes[0].set_title(r"Seeds at $p_1=0$ on $S$", fontsize=10)
    axes[1].set_title("$T$-section crossings (downward)", fontsize=10)
    axes[2].set_title("$S$-section crossings (upward)", fontsize=10)
    for ax in axes:
        ax.legend(fontsize=7, markerscale=1.8, loc='upper right', framealpha=0.88)
    plt.tight_layout()


# =============================================================================
# MAIN
# =============================================================================

def main():
    parser = argparse.ArgumentParser(description="Transit-map images of the line p1 = 0.")
    parser.add_argument('--purple', choices=('forward', 'backward'), default='forward',
                        help="time direction for the transit seeds (default: forward)")
    targets = dict(REGION_TARGETS)
    targets[2] = ('S', parser.parse_args().purple == 'backward')

    params  = get_physical_parameters()
    spline  = fit_section_spline(params, method='DOP853')
    ribbon_h0, ribbon_h1 = build_ribbons(params, NUM_RIBBON_SLICES)

    def footprint(ribbon, unstable):
        return trace_manifold(ribbon, params, MANIFOLD_DURATION, unstable, spline, 'DOP853')[1]

    wu_h0, ws_h1 = footprint(ribbon_h0, True),  footprint(ribbon_h1, False)   # cross S
    ws_h0, wu_h1 = footprint(ribbon_h0, False), footprint(ribbon_h1, True)    # cross T

    seeds, regions = make_seeds(boundary_polygon(wu_h0, 'S', spline),
                                boundary_polygon(ws_h1, 'S', spline),
                                spline, params)
    images = [first_crossing(seed, *targets[r], spline, params)
              for seed, r in zip(seeds, regions)]
    print_summary(images, regions, targets)

    s_lobes = [(wu_h0, '#ffcccc', '#cc0000', None), (ws_h1, '#cce0ff', '#0033cc', None)]
    t_lobes = [(ws_h0, '#ffe0b0', '#cc6600', r'$W^s(h_0)$ boundary'),
               (wu_h1, '#b0f0f0', '#007777', r'$W^u(h_1)$ boundary')]
    plot_results(s_lobes, t_lobes, get_orbit_e_footprint(params), spline,
                 seeds, regions, images, targets)
    plt.show()


if __name__ == "__main__":
    main()
