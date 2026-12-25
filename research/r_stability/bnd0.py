"""Residue of r from hill.py."""

import sys, numpy as np
from hill import *


def R(m, l, s, it):
    try:
        p, th, P, e, j = orbit(m, l, s, it=it)
    except ValueError:
        return np.nan
    if it > 5 and e > 1e-7:
        return np.nan
    try:
        q, abc = hill(p, th, P)
    except ValueError:
        return np.nan
    return Rhill(q) if it == 1 else Rnum(abc)
