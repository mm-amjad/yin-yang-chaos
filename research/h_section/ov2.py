"""The same on a finer grid."""

import sys

src = open("ov.py").read().split("if sys.argv")[0]
exec(src)
if sys.argv[1] == "1":
    go(1, 1, 0.0, 0.25, 0.990688, 2.54319 / 4, [0.1, 0.026, 0.024, 0.0235, 0.023, 0.022])
else:
    go(3, 1.25, 0.3, 0.7, 1.0931233, 3.051587 / 4, [0.35, 0.1, 0.058, 0.056, 0.055, 0.054])
