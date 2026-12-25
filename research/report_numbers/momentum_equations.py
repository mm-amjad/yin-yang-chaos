"""Sign of the coupling term in the momentum equations."""

import dp, numpy as np

y = (0.7, -0.4, 1.3, 0.6)
F = dp.f_(*y, 9.8)
s = 0.5 * np.sin(y[0] - y[1]) * F[0] * F[1]
print(
    "true pdot",
    F[2:],
    "opposite sign",
    (s - 9.8 * 1.5 * np.sin(y[0]), -s - 9.8 * 0.5 * np.sin(y[1])),
    "equations used",
    (-s - 9.8 * 1.5 * np.sin(y[0]), s - 9.8 * 0.5 * np.sin(y[1])),
)
