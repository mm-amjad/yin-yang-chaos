"""Shared plot style."""

import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm

ink = "#0b0b0b"
mut = "#52514e"
BG = "#fcfcfb"
B = "#257de0"
O = "#f47230"
Gn = "#00b894"
Rd = "#d03b3b"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "text.color": ink,
        "axes.labelcolor": mut,
        "xtick.color": mut,
        "ytick.color": mut,
        "axes.edgecolor": "#c3c2b7",
        "axes.facecolor": BG,
        "figure.facecolor": BG,
        "savefig.facecolor": BG,
        "axes.titlesize": 11,
        "axes.titlelocation": "left",
        "legend.frameon": False,
    }
)


def clean(*A):
    for a in A:
        [a.spines[s].set_visible(False) for s in ("top", "right")]


def edge(n, neck=True):
    """boundary of the section disc = the bounding orbit"""
    from dpc import P

    h = np.array(open("" + n + ".tab").readline().split(), float)
    m, l, E = h[:3]
    p = P(m, l)
    T = np.loadtxt("" + n + ".tab", skiprows=1)
    kap = 0 if neck else h[7]
    X = h[3] if neck else h[6]
    v, s = (T[:, 0], T[:, 1]) if neck else (T[:, 2], T[:, 3])
    c = np.pi if neck else 0
    u = np.linspace(0, X, len(v))
    b = c + v
    a = u - kap * v
    K = np.maximum(E - p.V(a, b), 0)
    cc = p.K * np.cos(a - b)
    ad = 1 - kap * s
    # along the orbit d theta=(1-kap s, s)*du ; speed from kinetic energy
    q = p.A * ad**2 + 2 * cc * ad * s + p.B * s**2
    r = np.sqrt(2 * K / q)
    ta, tb = ad * r, s * r
    p1 = p.A * ta + cc * tb
    p2 = cc * ta + p.B * tb
    P_ = p1 + s * (p2 - kap * p1)
    # points with +u and the point reflection
    return np.r_[u, u[::-1], -u, -u[::-1]], np.r_[P_, -P_[::-1], -P_, P_[::-1]]
