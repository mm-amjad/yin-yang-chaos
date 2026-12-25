"""The rotating orbit."""

from hs import *

R = np.array(
    follow(0.25025484, 1, 0, 1.00728184, -0.004, 0.2, "r")[::-1][:-1]
    + follow(0.25025484, 1, 0, 1.00728184, 0.004, 0.5, "r")
)
np.savetxt("br_r.txt", R)
print(R[::12, [0, 3, 4, 5]])
