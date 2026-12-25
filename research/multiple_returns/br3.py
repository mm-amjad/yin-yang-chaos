"""The third orbit with sequence 1 5."""

from hs import *

R = np.array(
    follow(0.31, 2, -0.32010, 0.20926, -0.002, 0.2, "t")[::-1][:-1]
    + follow(0.31, 2, -0.32010, 0.20926, 0.002, 0.42, "t")
)
np.savetxt("br_t.txt", R)
print(R[:: max(1, len(R) // 14)][:, [0, 3, 4, 5]])
for i in range(len(R) - 1):
    for v in (0, 0.75, 1):
        if (R[i, 3] - v) * (R[i + 1, 3] - v) < 0:
            w = (v - R[i, 3]) / (R[i + 1, 3] - R[i, 3])
            print("R =", v, "at E = %.4f" % (R[i, 5] + w * (R[i + 1, 5] - R[i, 5])))
