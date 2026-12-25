"""
pendulum_helpers.py
===================
Shared physics engine and utility functions for the double-pendulum system.
"""

import numpy as np
import matplotlib.ticker as mticker
from fractions import Fraction
from scipy.integrate import solve_ivp
from numpy.linalg import eig, norm

# =============================================================================
# 1. PHYSICAL PARAMETERS
# =============================================================================

def get_physical_parameters(model='uniform'):
    """
    Returns a dictionary of physical parameters for the double pendulum.

    model = 'uniform' : two uniform rods of unit mass and length (used throughout)
    model = 'kaheman' : the experimental rig of Kaheman et al.
    """
    if model == 'uniform':
        m1 = l1 = m2 = l2 = 1.0
        return {'m1': m1, 'm2': m2, 'l1': l1, 'a1': l1 / 2.0, 'a2': l2 / 2.0,
                'J1': (1/12) * m1 * l1**2, 'J2': (1/12) * m2 * l2**2, 'g': 9.81}
    if model == 'kaheman':
        return {'m1': 0.0938, 'm2': 0.1376, 'l1': 0.1727, 'a1': 0.1086, 'a2': 0.1168,
                'J1': 10e-4, 'J2': 10e-4, 'g': 9.808}
    raise ValueError(f"Unknown parameter model: {model!r}")


# =============================================================================
# 2. CORE HAMILTONIAN DYNAMICS
# =============================================================================

def _mass_matrix_terms(th1, th2, params):
    """Returns (A, B, C, det_M) — the components of the mass-inertia matrix."""
    m1, m2, l1, a1, a2, J1, J2 = (
        params[k] for k in ('m1', 'm2', 'l1', 'a1', 'a2', 'J1', 'J2'))
    A = m1 * a1**2 + m2 * l1**2 + J1
    B = m2 * a2**2 + J2
    C = m2 * l1 * a2 * np.cos(th1 - th2)
    det_M = A * B - C**2
    return A, B, C, det_M


def get_angular_velocities(state, params):
    """
    Returns (dth1_dt, dth2_dt) by inverting the mass matrix.

    Accepts state as a length-4 array-like [th1, th2, p1, p2] or a
    (4, N) array for batch evaluation.
    """
    state = np.asarray(state)
    th1, th2, p1, p2 = state[0], state[1], state[2], state[3]
    A, B, C, det_M = _mass_matrix_terms(th1, th2, params)
    dth1 = (B * p1 - C * p2) / det_M
    dth2 = (A * p2 - C * p1) / det_M
    return dth1, dth2


def hamiltonian_dynamics(t, state, params):
    """
    RHS of Hamilton's equations for the double pendulum.

    state = [theta1, theta2, p1, p2]
    Returns a plain list (compatible with scipy solve_ivp).
    """
    th1, th2, p1, p2 = state
    m1, m2, l1, a1, a2, g = (params[k] for k in ('m1', 'm2', 'l1', 'a1', 'a2', 'g'))

    A, B, C, det_M = _mass_matrix_terms(th1, th2, params)
    dth1 = (B * p1 - C * p2) / det_M
    dth2 = (A * p2 - C * p1) / det_M

    # Explicit-velocity derivatives of kinetic energy
    dT_dth1 = -m2 * l1 * a2 * np.sin(th1 - th2) * dth1 * dth2
    dT_dth2 =  m2 * l1 * a2 * np.sin(th1 - th2) * dth1 * dth2

    # Gradient of potential energy
    dV_dth1 = g * (m1 * a1 + m2 * l1) * np.sin(th1)
    dV_dth2 = g * m2 * a2 * np.sin(th2)

    dp1 = dT_dth1 - dV_dth1
    dp2 = dT_dth2 - dV_dth2

    return [dth1, dth2, dp1, dp2]


def calculate_potential_energy(th1, th2, params):
    """V(theta1, theta2) — works with scalars or numpy arrays."""
    m1, m2, l1, a1, a2, g = (params[k] for k in ('m1', 'm2', 'l1', 'a1', 'a2', 'g'))
    return -g * (m1 * a1 * np.cos(th1) + m2 * (l1 * np.cos(th1) + a2 * np.cos(th2)))


def zvc_theta1(th2, energy, params):
    """
    Positive root theta1 of V(theta1, th2) = energy, i.e. the right-hand
    zero-velocity curve.  V is even in theta1, so the left-hand curve is minus
    this.  Returns nan where the curve does not exist at that th2.
    """
    m1, m2, l1, a1, a2, g = (params[k] for k in ('m1', 'm2', 'l1', 'a1', 'a2', 'g'))
    cos_th1 = -(energy / g + m2 * a2 * np.cos(th2)) / (m1 * a1 + m2 * l1)
    with np.errstate(invalid='ignore'):
        return np.arccos(cos_th1)


def calculate_total_energy(state, params):
    """H = T + V for a single state vector [th1, th2, p1, p2]."""
    th1, th2, p1, p2 = state
    m1, m2, l1, a1, a2, J1, J2 = (
        params[k] for k in ('m1', 'm2', 'l1', 'a1', 'a2', 'J1', 'J2'))

    dth1, dth2 = get_angular_velocities(state, params)
    T = 0.5 * (
        m1 * a1**2 * dth1**2
        + m2 * (l1**2 * dth1**2 + a2**2 * dth2**2
                + 2 * l1 * a2 * dth1 * dth2 * np.cos(th1 - th2))
        + J1 * dth1**2 + J2 * dth2**2
    )
    return T + calculate_potential_energy(th1, th2, params)


# =============================================================================
# 3. POINCARÉ SECTION EVENTS
# =============================================================================

def make_section_event(angle=0.0, on='th2', direction=0):
    """
    Factory that returns a solve_ivp event function for a Poincaré section at
    a configurable angle on either theta1 or theta2.

    The  sin((θ - angle) / 2)  formulation fires at  θ = angle + 2kπ  for
    any integer k, correctly handling angle wrap-around without discontinuities.

    Parameters
    ----------
    angle     : float   Target angle in radians (e.g. 0.0 or -np.pi).
    on        : 'th1' or 'th2'   Which coordinate defines the section.
    direction : int    0 = both crossings, +1 = positive only, -1 = negative only.

    Returns
    -------
    event : callable with .direction and .terminal attributes set.
    """
    idx = 1 if on == 'th2' else 0   # index into state vector

    def event(t, y, params):
        return np.sin((y[idx] - angle) / 2.0)

    event.direction = direction
    event.terminal  = False
    event.__name__  = f'section_{on}={angle/np.pi:.3g}π'
    return event


def collect_section_crossings(sol, params):
    """
    Post-processes a solve_ivp solution whose event list has exactly one
    section event.  Returns two lists of dicts split by the sign of dth2:

        pos_dot  –  crossings where dth2 > 0
        neg_dot  –  crossings where dth2 < 0

    Each dict has keys: th1, th2, p1, p2, dth1, dth2.
    """
    pos_dot, neg_dot = [], []
    if sol.t_events[0].size == 0:
        return pos_dot, neg_dot

    for y in sol.y_events[0]:
        dth1, dth2 = get_angular_velocities(y, params)
        entry = {'th1': y[0], 'th2': y[1], 'p1': y[2], 'p2': y[3],
                 'dth1': dth1, 'dth2': dth2}
        if dth2 >= 0:
            pos_dot.append(entry)
        else:
            neg_dot.append(entry)

    return pos_dot, neg_dot


# =============================================================================
# 4. VARIATIONAL / MONODROMY MACHINERY  (used by both manifolds & brake orbits)
# =============================================================================

def get_jacobian_numerical(state, params, epsilon=1e-7):
    """Central-difference Jacobian of the Hamiltonian vector field."""
    state = np.asarray(state, dtype=float)
    n = len(state)
    J = np.zeros((n, n))
    for i in range(n):
        pert = np.zeros(n)
        pert[i] = epsilon
        f_plus  = np.array(hamiltonian_dynamics(0, state + pert, params))
        f_minus = np.array(hamiltonian_dynamics(0, state - pert, params))
        J[:, i] = (f_plus - f_minus) / (2 * epsilon)
    return J


def variational_dynamics(t, combined_state, params):
    """
    Augmented ODE that simultaneously integrates the trajectory and the
    fundamental matrix solution (state-transition matrix Phi).

    combined_state = [state (4,) | phi.flatten() (16,)]  →  length 20
    """
    state = combined_state[:4]
    phi   = combined_state[4:].reshape((4, 4))
    d_state = np.array(hamiltonian_dynamics(t, state, params))
    J_mat   = get_jacobian_numerical(state, params)
    d_phi   = J_mat @ phi
    return np.concatenate([d_state, d_phi.flatten()])


def get_monodromy_matrix(y0, T, params, rtol=1e-11, atol=1e-11):
    """
    Integrates the variational equations over one period T and returns the
    full 4×4 monodromy matrix Phi(T, 0).
    """
    phi_0 = np.eye(4).flatten()
    ic    = np.concatenate([y0, phi_0])
    sol   = solve_ivp(variational_dynamics, [0, T], ic, args=(params,),
                      rtol=rtol, atol=atol, method='DOP853')
    return sol.y[4:, -1].reshape((4, 4))


def compute_greene_residue(y0, T, params):
    """
    Greene's residue of a periodic orbit from the full 4x4 monodromy matrix.

    The energy and time-translation directions contribute two unit multipliers,
    so Tr(M_reduced) = Tr(M) - 2 and R = (2 - Tr(M_reduced)) / 4 = (4 - Tr(M)) / 4.

    Returns (R, classification).
    """
    R = (4.0 - np.trace(get_monodromy_matrix(y0, T, params))) / 4.0
    if R < 0:
        return R, "Hyperbolic (Unstable)"
    if R < 1:
        return R, "Elliptic (Stable)"
    return R, "Inv-hyperbolic (Unstable)"


def get_lyapunov_vectors(y0, T, params, stability_threshold=1e-5):
    """
    Computes the monodromy matrix, diagonalises it, and returns the
    (normalised real) unstable and stable eigenvectors.

    Returns
    -------
    vec_u, vec_s : ndarray or None
        Unstable / stable eigenvectors. None if no hyperbolic direction found.
    """
    phi_final = get_monodromy_matrix(y0, T, params)
    multipliers, eigenvectors = eig(phi_final)
    exponents = np.log(np.abs(multipliers)) / T

    print(f"\nStability Analysis (T={T:.2f}):")
    for i, chi in enumerate(exponents):
        print(f"  Lyapunov exp [{i}]: {chi:.4f}")

    vec_u, chi_u = None, -np.inf
    vec_s, chi_s = None,  np.inf

    for i, chi in enumerate(exponents):
        if chi >  stability_threshold and chi > chi_u:
            chi_u = chi
            vec_u = np.real(eigenvectors[:, i])
        if chi < -stability_threshold and chi < chi_s:
            chi_s = chi
            vec_s = np.real(eigenvectors[:, i])

    if vec_u is not None:
        print(f"  Max Lyapunov exp (unstable): {chi_u:.4f}")
    return vec_u, vec_s


def get_ribbon_initial_states(y0, T, vec_u_0, vec_s_0, params, num_slices,
                               rtol=1e-11, atol=1e-11):
    """
    Integrates the variational equations along the orbit and returns, at
    `num_slices` equally-spaced times, the state plus the transported
    unstable/stable tangent vectors.

    Returns
    -------
    list of dicts with keys: 'state', 'vec_u', 'vec_s'
    """
    phi_0 = np.eye(4).flatten()
    ic    = np.concatenate([y0, phi_0])
    t_eval = np.linspace(0, T, num_slices)

    sol = solve_ivp(variational_dynamics, [0, T], ic, t_eval=t_eval,
                    args=(params,), rtol=rtol, atol=atol)

    ribbon = []
    for i in range(len(t_eval)):
        state = sol.y[:4, i]
        phi_t = sol.y[4:, i].reshape((4, 4))

        v_u = phi_t @ vec_u_0;  v_u /= norm(v_u)
        v_s = phi_t @ vec_s_0;  v_s /= norm(v_s)

        ribbon.append({'state': state, 'vec_u': v_u, 'vec_s': v_s})

    return ribbon


# =============================================================================
# 5. PLOTTING UTILITIES
# =============================================================================

def pi_formatter(x, pos):
    """Formats axis tick labels as rational multiples of π."""
    frac = Fraction(x / np.pi).limit_denominator(100)
    num, den = frac.numerator, frac.denominator
    if den == 1:
        if num ==  0: return "0"
        if num ==  1: return "π"
        if num == -1: return "-π"
        return f"{num}π"
    if num ==  1: return f"π/{den}"
    if num == -1: return f"-π/{den}"
    return f"{num}π/{den}"


def apply_pi_ticks(ax, axes='both'):
    """Applies the π formatter and a π-spaced major locator to an Axes object."""
    fmt = mticker.FuncFormatter(pi_formatter)
    if axes in ('x', 'both'):
        ax.xaxis.set_major_locator(mticker.MultipleLocator(np.pi))
        ax.xaxis.set_major_formatter(fmt)
    if axes in ('y', 'both'):
        ax.yaxis.set_major_locator(mticker.MultipleLocator(np.pi))
        ax.yaxis.set_major_formatter(fmt)
