"""
brake_orbits.py
===============
Searches for brake orbits on a given energy level, integrates them, and
optionally computes Greene's Residue for stability classification.

The code uses a linear-combination Poincaré condition
    scan_a * dth2 + scan_b * dth1 = 0
to define the "turning surface".  Adjust SCAN_A / SCAN_B and TARGET_E below.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from pendulum_helpers import (
    get_physical_parameters,
    hamiltonian_dynamics,
    calculate_potential_energy,
    compute_greene_residue,
    get_angular_velocities,
    zvc_theta1,
)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

TARGET_E = -4.9       # Total energy of the orbits to search for

SCAN_A   = 0.3        # Coefficient for dth2 in the turning condition
SCAN_B   = 0.7        # Coefficient for dth1 in the turning condition

N_SCAN   = 80         # Number of theta2 seed points along the ZVC scan

# Set to a list of integer indices to plot only those orbits, or None for all.
# Example: SELECTED_INDICES = [0, 2, 4]
SELECTED_INDICES = None

COMPUTE_RESIDUE = True   # Toggle Greene's Residue calculation on/off

# =============================================================================
# ZVC / BRAKE-ORBIT SEARCH
# =============================================================================

def _event_turning(t, state, params):
    """Fires when  SCAN_A * dth2 + SCAN_B * dth1 = 0  (the turning condition)."""
    dth1, dth2 = get_angular_velocities(state, params)
    return SCAN_A * dth2 + SCAN_B * dth1

_event_turning.terminal = True


def _simulate_to_turn(theta2_init, params):
    """
    Launches from rest on the ZVC and integrates until the turning condition fires.

    Returns (final_state, time_to_turn), or (None, None) on failure.
    """
    theta1_init = zvc_theta1(theta2_init, TARGET_E, params)
    if np.isnan(theta1_init):
        return None, None

    y0      = [theta1_init, theta2_init, 0.0, 0.0]
    dt_kick = 0.01   # step off the ZVC, where the turning condition holds trivially

    sol_kick = solve_ivp(hamiltonian_dynamics, [0, dt_kick], y0, args=(params,),
                         rtol=1e-11, atol=1e-11)
    sol = solve_ivp(hamiltonian_dynamics, [dt_kick, 100], sol_kick.y[:, -1],
                    args=(params,), events=_event_turning, rtol=1e-11, atol=1e-11)

    if sol.t_events[0].size > 0:
        return sol.y[:, -1], sol.t_events[0][0]
    return None, None


def _trajectory_residual(theta2_init, params):
    """
    SCAN_B * dth2 - SCAN_A * dth1 at the turning point.  Together with the turning
    condition this vanishes only when both velocities do, so it changes sign at a
    brake orbit.
    """
    final, _ = _simulate_to_turn(theta2_init, params)
    if final is None:
        return None
    dth1, dth2 = get_angular_velocities(final, params)
    return SCAN_B * dth2 - SCAN_A * dth1


# =============================================================================
# MAIN
# =============================================================================

def main():
    params = get_physical_parameters()

    print(f"Scanning for brake orbits at E = {TARGET_E:.4f}")
    print(f"  Turning condition: {SCAN_A:.2f}·dθ₂ + {SCAN_B:.2f}·dθ₁ = 0\n")

    # ------------------------------------------------------------------
    # Step 1: Coarse scan along the ZVC
    # ------------------------------------------------------------------
    theta2_scan = np.linspace(-np.pi, np.pi, N_SCAN)
    valid_th2, residuals = [], []

    for th2 in theta2_scan:
        r = _trajectory_residual(th2, params)
        if r is not None:
            valid_th2.append(th2)
            residuals.append(r)

    valid_th2  = np.array(valid_th2)
    residuals  = np.array(residuals)

    if len(residuals) < 2:
        print("Not enough valid ZVC points found — try lowering |TARGET_E| or changing SCAN_A/B.")
        return

    sign_changes = np.where(np.diff(np.sign(residuals)))[0]
    print(f"Detected {len(sign_changes)} sign change(s) → potential brake orbits.")

    # ------------------------------------------------------------------
    # Step 2: Refine each root
    # ------------------------------------------------------------------
    orbit_data = []

    for i, idx in enumerate(sign_changes):
        th2_a, th2_b = valid_th2[idx], valid_th2[idx + 1]
        try:
            root_th2 = brentq(
                lambda x: _trajectory_residual(x, params),
                th2_a, th2_b, xtol=1e-7
            )
        except (TypeError, ValueError):   # no turning point, or bracket lost
            print(f"  Refinement failed for candidate {i}.")
            continue
        root_th1 = zvc_theta1(root_th2, TARGET_E, params)
        orbit_data.append({'id': i, 'th1': root_th1, 'th2': root_th2})

    if not orbit_data:
        print("Root refinement failed for all candidates.")
        return

    # ------------------------------------------------------------------
    # Step 3: Period & optional stability
    # ------------------------------------------------------------------
    print(f"\n{'Orbit':<6} | {'th1':>12} | {'th2':>12} | {'Period':>10}", end="")
    if COMPUTE_RESIDUE:
        print(f" | {'Residue R':>12} | Prediction", end="")
    print()
    print("-" * (60 + (30 if COMPUTE_RESIDUE else 0)))

    for data in orbit_data:
        _, t_turn = _simulate_to_turn(data['th2'], params)
        T = 2 * t_turn
        data['T'] = T

        row = f"{data['id']:<6} | {data['th1']:>12.6f} | {data['th2']:>12.6f} | {T:>10.4f}"

        if COMPUTE_RESIDUE:
            y0 = [data['th1'], data['th2'], 0.0, 0.0]
            R, pred = compute_greene_residue(y0, T, params)
            data['R'] = R
            row += f" | {R:>12.4f} | {pred}"
        else:
            data['R'] = None

        print(row)

    # ------------------------------------------------------------------
    # Step 4: Plots
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))

    indices_to_plot = SELECTED_INDICES if SELECTED_INDICES is not None else range(len(orbit_data))
    colors = cm.tab10(np.linspace(0, 1, max(len(indices_to_plot), 1)))

    all_x, all_y = [], []

    for i, idx in enumerate(indices_to_plot):
        data  = orbit_data[idx]
        color = colors[i]
        y0    = [data['th1'], data['th2'], 0.0, 0.0]

        sol = solve_ivp(hamiltonian_dynamics, [0, data['T']], y0, args=(params,),
                        rtol=1e-11, atol=1e-11, dense_output=True)
        t_fine = np.linspace(0, data['T'], 500)
        y_fine = sol.sol(t_fine)

        # Build label
        if COMPUTE_RESIDUE and data['R'] is not None:
            label = f"Orbit {data['id']}: R={data['R']:.2f}"
        else:
            label = f"Orbit {data['id']}"

        ax1.plot(y_fine[0], y_fine[1], color=color, lw=2, label=label)
        ax1.plot(data['th1'], data['th2'], 'o', color=color, markersize=5)
        all_x.extend(y_fine[0])
        all_y.extend(y_fine[1])

        ax2.plot(data['th2'], 0, 'o', color=color, markersize=10, label=f"Root {data['id']}")

    # Forbidden-region shading
    if all_x:
        pad = 0.5
        x_min, x_max = np.min(all_x) - pad, np.max(all_x) + pad
        y_min, y_max = np.min(all_y) - pad, np.max(all_y) + pad
        TH1, TH2 = np.meshgrid(np.linspace(x_min, x_max, 200),
                                np.linspace(y_min, y_max, 200))
        V_grid = calculate_potential_energy(TH1, TH2, params)
        ax1.contourf(TH1, TH2, V_grid, levels=[TARGET_E, np.inf],
                     colors=['#e0e0e0'], alpha=0.5)
        ax1.contour(TH1, TH2, V_grid, levels=[TARGET_E],
                    colors='k', linestyles='dashed', linewidths=1.0)
        ax1.set_xlim(x_min, x_max)
        ax1.set_ylim(y_min, y_max)

    title = 'Brake Orbits'
    if COMPUTE_RESIDUE:
        title += ' with Greene\'s Residue'
    title += f'  (E = {TARGET_E})'
    ax1.set_title(title)
    ax1.set_xlabel(r'$\theta_1$');  ax1.set_ylabel(r'$\theta_2$')
    ax1.legend(loc='upper right', fontsize='small')
    ax1.grid(True, alpha=0.3)

    ax2.plot(valid_th2, residuals, 'k.-', alpha=0.3, label='Residual scan')
    ax2.axhline(0, color='k', linestyle='--', alpha=0.5)
    ax2.set_title('Search Residuals')
    ax2.set_xlabel(r'Initial $\theta_2$ on ZVC')
    ax2.legend()
    ax2.grid(True)

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
