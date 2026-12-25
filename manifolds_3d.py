"""
manifolds_3d.py
===============
Orbit h and its manifolds under the map from the energy surface to R^3
(report, Section II.D):

    F     = exp(alpha * theta2)
    cos Θ = 2 (theta1 - theta1_-) / (theta1_+ - theta1_-) - 1
    φ     = arctan2(p2, p1)
    X = F sinΘ cosφ,   Y = F sinΘ sinφ,   Z = F cosΘ

where theta1_±(theta2) are the zero-velocity curves.  In the notation of the report
W^-(h) is the unstable manifold and W^+(h) the stable one.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from pendulum_helpers import get_physical_parameters, zvc_theta1
from section_helpers import (
    ORBIT_H_PERIOD, ORBIT_H_Y0, TARGET_ENERGY,
    build_ribbons,
    integrate_orbit,
    trace_manifold,
)

ALPHA             = 0.2    # radial separation of successive theta2 sheets
NUM_RIBBON_SLICES = 200    # seed points along orbit h
MANIFOLD_DURATION = 2.1    # integration time per fibre (s)


def project(y, params):
    """Maps states (4, N) = [th1, th2, p1, p2] to R^3, returning (3, N)."""
    th1, th2, p1, p2 = y
    F = np.exp(ALPHA * th2)

    # V is even in theta1, so theta1_- = -theta1_+ and cosΘ reduces to theta1 / theta1_+
    cos_Theta = np.clip(th1 / zvc_theta1(th2, TARGET_ENERGY, params), -1.0, 1.0)
    sin_Theta = np.sqrt(1.0 - cos_Theta**2)
    phi = np.arctan2(p2, p1)

    return np.array([F * sin_Theta * np.cos(phi), F * sin_Theta * np.sin(phi), F * cos_Theta])


def main():
    params = get_physical_parameters()
    ribbon, _ = build_ribbons(params, NUM_RIBBON_SLICES)

    fig = plt.figure(figsize=(14, 11))
    ax  = fig.add_subplot(111, projection='3d')

    for unstable, colour in [(True, 'red'), (False, 'blue')]:
        fibres, _ = trace_manifold(ribbon, params, MANIFOLD_DURATION, unstable, method='DOP853')
        for y in fibres:
            ax.plot(*project(y, params), color=colour, lw=0.35, alpha=0.35)

    ax.plot(*project(integrate_orbit(ORBIT_H_Y0, ORBIT_H_PERIOD, params), params),
            color='black', lw=2.5, zorder=10)

    ax.legend(handles=[
        Line2D([], [], color='black', lw=2.5, label='Orbit $h$'),
        Line2D([], [], color='red',   lw=2,   label=r'$W^-(h)$  unstable'),
        Line2D([], [], color='blue',  lw=2,   label=r'$W^+(h)$  stable'),
    ], fontsize=11, loc='upper left')
    ax.set_xlabel('X', labelpad=8)
    ax.set_ylabel('Y', labelpad=8)
    ax.set_zlabel('Z', labelpad=8)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.fill = False
    ax.view_init(elev=25, azim=-60)
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
