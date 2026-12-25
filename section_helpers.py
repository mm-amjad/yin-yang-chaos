"""
section_helpers.py
==================
The two reference orbits, the Poincaré section they define, and the ribbon
method for growing invariant manifolds onto that section.

  h  : hyperbolic brake orbit crossing the lower (DU) saddle.  h0 is the copy at
       theta2 ≈ -2.43; h1 is its +2π translate in theta2.
  e  : elliptic brake orbit in the well between h0 and h1.  Its configuration-space
       arc theta2 = f(theta1) defines the section Σ_E.
       It has two sheets, on which theta2 - f(theta1) is
           S-sheet: increasing         T-sheet: decreasing
       (see crossing_rate).  The sign of dtheta2 alone is not enough, because the
       arc is steep: near e it differs on about 4% of each sheet.

Footprints on the section are (N, 6) arrays with columns
    th1, th2, p1, p2, dth1, dth2.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from pendulum_helpers import (
    calculate_potential_energy,
    get_angular_velocities,
    get_lyapunov_vectors,
    get_ribbon_initial_states,
    hamiltonian_dynamics,
    _mass_matrix_terms,
)

# =============================================================================
# REFERENCE ORBITS  (E = -4.9 J, uniform rods; found with brake_orbits.py)
# =============================================================================

TARGET_ENERGY = -4.9

ORBIT_H_Y0     = np.array([0.9448363140203059, -2.432028621407272, 0.0, 0.0])
ORBIT_H_PERIOD = 1.7092

ORBIT_E_Y0     = np.array([1.419936017863799, 0.9906881074286839, 0.0, 0.0])
ORBIT_E_PERIOD = 2.5432

TWO_PI_TH2 = np.array([0.0, 2 * np.pi, 0.0, 0.0])   # shift taking h0 to h1

PERTURBATION_EPS = 1e-4   # displacement along the eigenvector when seeding fibres


def integrate_orbit(y0, period, params, n_pts=500, tol=1e-12):
    """One full period of an orbit, sampled at n_pts equal times.  Returns (4, n_pts)."""
    sol = solve_ivp(hamiltonian_dynamics, [0, period], y0, args=(params,),
                    method='DOP853', rtol=tol, atol=tol, dense_output=True)
    return sol.sol(np.linspace(0, period, n_pts))


# =============================================================================
# THE E-SECTION
# =============================================================================

def fit_section_spline(params, method='RK45'):
    """
    Fits a CubicSpline theta2 = f(theta1) to orbit e.

    e is a brake orbit, so its second half retraces the first; the half-period
    sweep is monotone in theta1.  The spline nodes are the integrator's own
    steps, so `method` sets the node density (RK45 takes more, smaller steps).
    The fitted domain is [spline.x[0], spline.x[-1]]; beyond it the spline
    extrapolates.
    """
    sol = solve_ivp(hamiltonian_dynamics, [0, ORBIT_E_PERIOD / 2], ORBIT_E_Y0,
                    args=(params,), method=method, rtol=1e-12, atol=1e-12)
    order  = np.argsort(sol.y[0])
    spline = CubicSpline(sol.y[0][order], sol.y[1][order], extrapolate=True)
    print(f"E-section spline fitted on theta1 in [{spline.x[0]:.4f}, {spline.x[-1]:.4f}]")
    return spline


def get_orbit_e_footprint(params):
    """Orbit e over a full period, as an (N, 6) footprint for overlay plots."""
    y = integrate_orbit(ORBIT_E_Y0, ORBIT_E_PERIOD, params)
    return np.column_stack([y.T, *get_angular_velocities(y, params)])


def canonical_p1(th1, p1, p2, spline):
    """
    Momentum conjugate to theta1 on the section theta2 = f(theta1):
        p1~ = p1 + f'(theta1) p2.
    (theta1, p1~) are symplectic coordinates on Σ_E; (theta1, p1) are not.
    """
    return p1 + spline(th1, 1) * p2


def crossing_rate(th1, dth1, dth2, spline):
    """
    d/dt (theta2 - f(theta1)) at a crossing of the section.
    Positive on the S-sheet, negative on the T-sheet, zero only on orbit e.
    """
    return dth2 - spline(th1, 1) * dth1


def footprint_sheet(footprint, spline, sheet):
    """The rows of an (N, 6) footprint that lie on one sheet, 'S' or 'T'."""
    rate = crossing_rate(footprint[:, 0], footprint[:, 4], footprint[:, 5], spline)
    return footprint[rate > 0] if sheet == 'S' else footprint[rate < 0]


def section_boundary(spline, params, n=400):
    """
    Edge of the energetically accessible part of Σ_E in (theta1, p1~):
        p1~² = 2 (E - V) (A + 2 C f' + B f'²).
    Returns one closed loop (theta1, p1~).
    """
    th1 = np.linspace(spline.x[0], spline.x[-1], n)
    A, B, C, _ = _mass_matrix_terms(th1, spline(th1), params)
    fp  = spline(th1, 1)
    K   = np.clip(TARGET_ENERGY - calculate_potential_energy(th1, spline(th1), params), 0, None)
    p1t = np.sqrt(2.0 * K * (A + 2 * C * fp + B * fp**2))
    return np.concatenate([th1, th1[::-1]]), np.concatenate([p1t, -p1t[::-1]])


# =============================================================================
# INVARIANT MANIFOLDS  (ribbon method)
# =============================================================================

def build_ribbons(params, num_slices):
    """
    Transports the unstable/stable eigenvectors of h around the orbit.

    Returns (ribbon_h0, ribbon_h1).  The Hamiltonian is 2π-periodic, so h1 has the
    same eigenvectors as h0 and only its base points move.
    """
    vec_u, vec_s = get_lyapunov_vectors(ORBIT_H_Y0, ORBIT_H_PERIOD, params)
    if vec_u is None or vec_s is None:
        raise RuntimeError("Could not identify stable/unstable directions for orbit h.")
    return tuple(
        get_ribbon_initial_states(y0, ORBIT_H_PERIOD, vec_u, vec_s, params, num_slices)
        for y0 in (ORBIT_H_Y0, ORBIT_H_Y0 + TWO_PI_TH2)
    )


def trace_manifold(ribbon, params, duration, unstable, spline=None, method='RK45'):
    """
    Grows W^u (unstable=True, forward in time) or W^s (unstable=False, backward)
    from a ribbon, launching one fibre on each side of every ribbon point.

    Returns (fibres, footprint): the fibres as a list of (4, N) arrays, and every
    crossing of Σ_E as an (N, 6) array (empty if no spline is given).
    """
    t_end = duration if unstable else -duration
    key   = 'vec_u' if unstable else 'vec_s'

    def section_event(t, y, params):
        return y[1] - spline(y[0])

    fibres, crossings = [], []
    for point in ribbon:
        for sign in (+1, -1):
            start = point['state'] + sign * PERTURBATION_EPS * point[key]
            sol = solve_ivp(hamiltonian_dynamics, [0, t_end], start, args=(params,),
                            events=section_event if spline else None,
                            method=method, rtol=1e-9, atol=1e-9)
            fibres.append(sol.y)
            if spline:
                for y in sol.y_events[0]:
                    crossings.append([*y, *get_angular_velocities(y, params)])

    return fibres, np.array(crossings).reshape(-1, 6)


# =============================================================================
# PLOTTING
# =============================================================================

def draw_hills_region(ax, params, xlim, ylim, n_pts=(200, 600)):
    """Shades the forbidden region V > E and draws the zero-velocity curves."""
    TH1, TH2 = np.meshgrid(np.linspace(*xlim, n_pts[0]), np.linspace(*ylim, n_pts[1]))
    V = calculate_potential_energy(TH1, TH2, params)
    ax.contourf(TH1, TH2, V, levels=[TARGET_ENERGY, np.inf], colors='lightgray', alpha=0.6)
    ax.contour(TH1, TH2, V, levels=[TARGET_ENERGY], colors='black', linewidths=1.5)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
