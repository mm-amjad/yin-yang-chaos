"""
hills_regions.py
================
Accessible (Hill's) regions and zero-velocity curves at three energies: below the
lower saddle, between the two saddles (the regime studied), and above the upper one.
"""

import numpy as np
import matplotlib.pyplot as plt

from pendulum_helpers import (
    apply_pi_ticks,
    calculate_potential_energy,
    get_physical_parameters,
)

# (theta1, theta2, colour) of the equilibria, repeated with period 2π
EQUILIBRIA = [
    (0,     0,     '#2ca02c'),   # DD, stable
    (0,     np.pi, '#b57bee'),   # DU, lower saddle
    (np.pi, 0,     '#6a0dad'),   # UD, upper saddle
    (np.pi, np.pi, '#d62728'),   # UU, maximum
]


def main():
    params = get_physical_parameters()
    V_dd, V_du, V_ud, V_uu = (calculate_potential_energy(th1, th2, params)
                              for th1, th2, _ in EQUILIBRIA)

    # (energy, fill colour, ZVC colour, theta1 half-range, theta2 half-range)
    panels = [
        ((V_dd + V_du) / 2, '#4878CF', '#1F3A8A', np.pi,     2 * np.pi),
        ((V_du + V_ud) / 2, '#E24A33', '#8B1A0A', np.pi,     2 * np.pi),
        ((V_ud + V_uu) / 2, '#6ACC65', '#276B27', 2 * np.pi, 2 * np.pi),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(14, 5.5),
                             gridspec_kw={'width_ratios': [1, 1, 2], 'wspace': 0.08})

    for ax, (E, fill, edge, xl, yl) in zip(axes, panels):
        TH1, TH2 = np.meshgrid(np.linspace(-xl, xl, 800), np.linspace(-yl, yl, 800))
        V = calculate_potential_energy(TH1, TH2, params)
        ax.contourf(TH1, TH2, V, levels=[-np.inf, E], colors=[fill], alpha=0.45)
        ax.contour(TH1, TH2, V, levels=[E], colors=[edge], linewidths=2.0)

        for th1, th2, colour in EQUILIBRIA:
            for i in range(-2, 3):
                for j in range(-2, 3):
                    x, y = th1 + 2 * i * np.pi, th2 + 2 * j * np.pi
                    if abs(x) <= xl and abs(y) <= yl:
                        ax.plot(x, y, 'x', color=colour, markersize=8,
                                markeredgewidth=2.0, zorder=4)

        apply_pi_ticks(ax)
        ax.set_xlim(-xl, xl)
        ax.set_ylim(-yl, yl)
        ax.set_xlabel(r'$\theta_1$', fontsize=12)
        ax.set_aspect('equal')
        ax.grid(True, alpha=0.25, linewidth=0.5, color='grey')

    axes[0].set_ylabel(r'$\theta_2$', fontsize=12)
    plt.show()


if __name__ == "__main__":
    main()
