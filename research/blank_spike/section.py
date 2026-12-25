# Geometry of the section theta2=f(theta1) in canonical coordinates (theta1, P=p1+f' p2); sheet=+1 where theta2-f(theta1) increases
import numpy as np
import os

L = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "e_section.txt")).read().split()
E, a, n = float(L[0]), float(L[1]), int(L[2])
t = np.array(L[3:], float).reshape(-1, 2)
g = 9.81
A = 4 / 3
B = 1 / 3


def F(x):
    i = np.linspace(0, a, n + 1)
    return np.sign(x) * np.interp(abs(x), i, t[:, 0]), np.interp(abs(x), i, t[:, 1])


def geom(x):
    f, q = F(x)
    c = 0.5 * np.cos(x - f)
    K = np.maximum(0, E + g * (1.5 * np.cos(x) + 0.5 * np.cos(f)))
    Q = A + 2 * c * q + B * q * q
    return q, c, K, Q, np.sqrt(2 * K * Q), A * B - c * c


def dth2(x, P, sheet):
    # velocity = u(1,q)+(0,w): P=Q u+(c+Bq) w ; 2K = P^2/Q + (D/Q) w^2
    q, c, K, Q, Pm, D = geom(x)
    w = sheet * np.sqrt(np.maximum(0, (2 * K - P * P / Q) * Q / D))
    u = (P - (c + B * q) * w) / Q
    return q * u + w
