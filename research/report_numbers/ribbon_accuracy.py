"""Accuracy of the transported eigenvectors in pendulum_helpers.py."""

import sys

sys.path.insert(0, "../..")
import numpy as np, dp, io, contextlib
import matplotlib

matplotlib.use("Agg")
import pendulum_helpers as ph

par = ph.get_physical_parameters()
y0 = np.array([0.9448363140203059, -2.432028621407272, 0, 0])
T = 1.7092
with contextlib.redirect_stdout(io.StringIO()):
    u, s = ph.get_lyapunov_vectors(y0, T, par)
rb = ph.get_ribbon_initial_states(y0, T, u, s, par, 500)
# truth: v_s(t) = iota v_u(T-t)
r2 = ph.get_ribbon_initial_states(y0, T, u, s, par, 500)
err = []
for i in range(500):
    v = rb[499 - i]["vec_u"] * [1, 1, -1, -1]
    c = abs(v @ rb[i]["vec_s"])
    err.append(np.sqrt(max(0, 1 - c * c)))
err = np.array(err)
print(
    "sin angle error of transported stable vector at t/T=0,.25,.5,.75,.9,1:",
    err[[0, 125, 250, 375, 450, 499]],
    "n>0.01",
    (err > 0.01).sum(),
    "n>0.1",
    (err > 0.1).sum(),
)
H = [ph.calculate_total_energy(np.array(r["state"]) + 1e-4 * r["vec_u"], par) + 4.9 for r in rb]
print("max energy offset of seeds", np.abs(H).max())
