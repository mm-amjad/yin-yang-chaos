"""
dynamics_visualisation.py
=========================
Simulate the double pendulum and choose which plots to display.

CONFIGURE THE TOGGLES BELOW to pick what you see, then set the initial
conditions, time window, section angle, and optional plot ranges.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from scipy.integrate import solve_ivp

from pendulum_helpers import (
    get_physical_parameters,
    hamiltonian_dynamics,
    calculate_potential_energy,
    calculate_total_energy,
    make_section_event,
    collect_section_crossings,
    pi_formatter,
    apply_pi_ticks,
)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

# --- Initial state [theta1, theta2, p1, p2] ---
# Released from rest, [0, pi/2, 0, 0] gives E = -14.7 J (below the lower saddle) and
# [pi/2, 0, 0, 0] gives E = -4.9 J (the working energy of the project).
Y0 = [np.pi, np.pi / 2, 0.0, 0.0]

# --- Time window ---
T_START = 0
T_END   = 300          # seconds
T_PTS   = (T_END - T_START) * 100

# --- Angle time-series plot: how many seconds to show on the x-axis ---
TIME_SERIES_XLIM = 10  # seconds

# --- Poincaré / invariant section ---
# on    : 'th2' (section at theta2 = angle)  or  'th1' (section at theta1 = angle)
# angle : target value in radians, e.g. 0.0, np.pi, -np.pi
SECTION_ON    = 'th2'
SECTION_ANGLE = 0.0

# Axis limits for the four Poincaré sub-panels. Set to None for auto.
POINCARE_XLIM = (-8, 8)   # theta1 axis  (wrapped)
POINCARE_YLIM = (-8, 8)   # dth1 / p1 axis

# --- Potential energy plot range (xmin, xmax, ymin, ymax) ---
POTENTIAL_RANGE = (-10, 10, -10, 10)

# --- Display toggles ---
SHOW_TIME_SERIES = False    # theta_1(t), theta_2(t)
SHOW_POINCARE    = False    # 2x2 section (dth1 & p1  x  sign of dth2)
SHOW_POTENTIAL   = True    # Potential energy landscape + ZVC
SHOW_3D_PHASE    = False    # 3-D (theta1, theta2, p2) trajectory
SHOW_ENERGY      = False    # Energy conservation check

# =============================================================================
# PLOTTING FUNCTIONS
# =============================================================================

def plot_time_series(t, sol, time_xlim=10):
    """theta_1(t) and theta_2(t) wrapped to [-pi, pi]."""
    th1 = np.arctan2(np.sin(sol.y[0]), np.cos(sol.y[0]))
    th2 = np.arctan2(np.sin(sol.y[1]), np.cos(sol.y[1]))

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(t, th1, label=r'$\theta_1$')
    ax.plot(t, th2, label=r'$\theta_2$')
    ax.set_title(f'Angle Dynamics (First {time_xlim} s)')
    ax.set_xlabel('Time (s)')
    ax.set_ylabel('Angle (rad)')
    ax.set_xlim(0, time_xlim)
    ax.legend()
    ax.grid(True)
    plt.tight_layout()


def plot_poincare_2x2(pos_dot, neg_dot, section_on, section_angle,
                      xlim=(-8, 8), ylim=(-8, 8)):
    """
    2x2 grid of Poincare section plots:

        columns : dth2 < 0  (left)  |  dth2 > 0  (right)
        rows    : dth1 vs th1 (top) |  p1 vs th1 (bottom)

    pos_dot / neg_dot : lists of dicts from collect_section_crossings().
    """
    angle_str = f'{section_angle / np.pi:.4g}pi'
    var_latex  = r'\theta_2' if section_on == 'th2' else r'\theta_1'
    suptitle   = rf'Poincaré Section:  ${var_latex} = {angle_str}$'

    fig, axes = plt.subplots(2, 2, figsize=(13, 10), sharex=True)
    fig.suptitle(suptitle, fontsize=14)

    col_titles = [r'$\dot{\theta}_2 < 0$', r'$\dot{\theta}_2 > 0$']

    def _panel(ax, data, y_key, ylabel, col_title):
        if data:
            arr  = np.array([[d['th1'], d[y_key]] for d in data])
            th1w = np.arctan2(np.sin(arr[:, 0]), np.cos(arr[:, 0]))
            ax.scatter(th1w, arr[:, 1], s=2, alpha=0.5, c='steelblue')
        ax.set_ylabel(ylabel)
        ax.set_title(col_title)
        ax.grid(True, alpha=0.3)
        apply_pi_ticks(ax, axes='x')   # sets both MultipleLocator(π) AND formatter
        if xlim: ax.set_xlim(*xlim)
        if ylim: ax.set_ylim(*ylim)

    _panel(axes[0, 0], neg_dot, 'dth1', r'$\dot{\theta}_1$', col_titles[0])
    _panel(axes[0, 1], pos_dot, 'dth1', r'$\dot{\theta}_1$', col_titles[1])
    _panel(axes[1, 0], neg_dot, 'p1',   r'$p_1$',            col_titles[0])
    _panel(axes[1, 1], pos_dot, 'p1',   r'$p_1$',            col_titles[1])

    for ax in axes[1, :]:
        ax.set_xlabel(r'$\theta_1$ (rad)')

    print(f"  Section crossings — dth2>0: {len(pos_dot)},  dth2<0: {len(neg_dot)}")
    plt.tight_layout()


def plot_potential_energy_and_accessible_region(params, E_total, plot_range,
                                                 n_points=400):
    """Contour map of V(theta1, theta2) with the zero-velocity curve overlaid."""
    xmin, xmax, ymin, ymax = plot_range
    TH1, TH2 = np.meshgrid(np.linspace(xmin, xmax, n_points),
                            np.linspace(ymin, ymax, n_points))
    V_grid   = calculate_potential_energy(TH1, TH2, params)

    fig, ax = plt.subplots(figsize=(10, 8))
    cs = ax.contour(TH1, TH2, V_grid, 20, cmap='viridis', alpha=0.7)
    ax.clabel(cs, inline=True, fontsize=8)
    ax.contour(TH1, TH2, V_grid, levels=[E_total],
               colors='red', linewidths=3, linestyles='dashed', zorder=2)
    ax.contourf(TH1, TH2, V_grid, levels=[-np.inf, E_total],
                colors='gray', alpha=0.3, zorder=1)

    equilibria = [
        (0,     0,      'rx', r'$E_1$ (stable)'),
        (0,     np.pi,  'gx', r'$E_2$ (unstable)'),
        (np.pi, 0,      'gx', r'$E_3$ (unstable)'),
        (np.pi, np.pi,  'bx', r'$E_4$ (stable)'),
    ]
    i_rng = range(int(np.floor(xmin/(2*np.pi)))-1, int(np.ceil(xmax/(2*np.pi)))+2)
    j_rng = range(int(np.floor(ymin/(2*np.pi)))-1, int(np.ceil(ymax/(2*np.pi)))+2)
    labelled = {eq[3]: True for eq in equilibria}
    for i in i_rng:
        for j in j_rng:
            for th1b, th2b, style, lbl in equilibria:
                th1, th2 = th1b + 2*i*np.pi, th2b + 2*j*np.pi
                if xmin < th1 < xmax and ymin < th2 < ymax:
                    l = lbl if labelled[lbl] else None
                    ax.plot(th1, th2, style, markersize=10, mew=2, label=l)
                    if l: labelled[lbl] = False

    ax.set_title(fr'Potential Energy $V(\theta_1, \theta_2)$  (E = {E_total:.2f})')
    ax.set_xlabel(r'$\theta_1$ (rad)');  ax.set_ylabel(r'$\theta_2$ (rad)')
    apply_pi_ticks(ax)
    ax.set_xlim(xmin, xmax);  ax.set_ylim(ymin, ymax)
    ax.legend(loc='upper left');  ax.grid(True)


def plot_3d_phasespace(sol, stride=5):
    """3-D trajectory plot in (theta1, theta2, p2) phase space."""
    p2       = sol.y[3]
    plot_th1 = np.arctan2(np.sin(sol.y[0]), np.cos(sol.y[0]))
    plot_th2 = np.arctan2(np.sin(sol.y[1]), np.cos(sol.y[1]))

    fig = plt.figure(figsize=(10, 8))
    ax  = fig.add_subplot(111, projection='3d')
    ax.plot(plot_th1[::stride], plot_th2[::stride], p2[::stride],
            lw=0.5, color='purple')
    ax.set_title(r'3-D Phase Space $(\theta_1,\, \theta_2,\, p_2)$', fontsize=16)
    ax.set_xlabel(r'$\theta_1$ (rad)', fontsize=12)
    ax.set_ylabel(r'$\theta_2$ (rad)', fontsize=12)
    ax.set_zlabel(r'$p_2$', fontsize=12)
    fmt = mticker.FuncFormatter(pi_formatter);  loc = mticker.MultipleLocator(np.pi)
    ax.xaxis.set_major_locator(loc);  ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_locator(loc);  ax.yaxis.set_major_formatter(fmt)


def plot_energy(t, total_energy, E0):
    """Total energy vs time — conservation check."""
    fig, ax = plt.subplots(figsize=(10, 3))
    ax.plot(t, total_energy, lw=0.8)
    ax.axhline(E0, color='r', linestyle='--', lw=1, label=f'E₀ = {E0:.4f}')
    ax.set_title('Total Energy (Conservation Check)')
    ax.set_xlabel('Time (s)');  ax.set_ylabel('Energy (J)')
    ax.legend();  ax.grid(True)
    plt.tight_layout()


# =============================================================================
# MAIN
# =============================================================================

def main():
    params = get_physical_parameters()

    # Build configurable section event
    section_event = make_section_event(angle=SECTION_ANGLE, on=SECTION_ON,
                                       direction=0)   # 0 = both crossing directions

    t_span = [T_START, T_END]
    t_eval = np.linspace(T_START, T_END, T_PTS)

    print("Integrating equations of motion...")
    sol = solve_ivp(
        hamiltonian_dynamics, t_span, Y0, args=(params,),
        t_eval=t_eval, method='DOP853',
        rtol=1e-12, atol=1e-12,
        events=section_event
    )
    print("Integration complete.")

    # Energy
    print("Calculating total energy...")
    total_energy = np.array([calculate_total_energy(y, params) for y in sol.y.T])
    E0 = total_energy[0]
    print(f"  E = {E0:.4f}")

    # Section crossings split by sign of dth2
    pos_dot, neg_dot = collect_section_crossings(sol, params)

    # --- Selective plotting ---
    if SHOW_TIME_SERIES:
        plot_time_series(sol.t, sol, time_xlim=TIME_SERIES_XLIM)

    if SHOW_POINCARE:
        plot_poincare_2x2(pos_dot, neg_dot,
                          section_on=SECTION_ON,
                          section_angle=SECTION_ANGLE,
                          xlim=POINCARE_XLIM,
                          ylim=POINCARE_YLIM)

    if SHOW_POTENTIAL:
        plot_potential_energy_and_accessible_region(params, E0, POTENTIAL_RANGE)

    if SHOW_3D_PHASE:
        plot_3d_phasespace(sol)

    if SHOW_ENERGY:
        plot_energy(sol.t, total_energy, E0)

    print("Displaying plots.")
    plt.show()


if __name__ == "__main__":
    main()
