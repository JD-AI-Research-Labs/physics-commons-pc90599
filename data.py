from fractions import Fraction as F
from math import isqrt

C = F(109, 800)
ETA = F(31, 36)
M = 10**9


def upper_sqrt(x):
    y = F(x) * M * M
    return F(isqrt(y.numerator // y.denominator) + 1, M)


def stage(s, h, weights):
    pairs = [(0, 0), (210, 0), (415, 0), (500, 200), (630, 310), (720, 400)]
    pairs = pairs[: len(weights) - 1] + [(s, h)]
    return [(F(a, 1000), F(b, 1000), F(c, 1000)) for (a, b), c in zip(pairs, weights)]


FREE = stage(820, 470, [778, 703, 514, 416, 259, 140, 7])
A1 = stage(630, 300, [620, 455, 295, 199, 19])
A2 = stage(720, 420, [532, 450, 310, 234, 118, 8])
A3 = stage(780, 440, [552, 480, 351, 280, 169, 87, 31])
A4 = stage(780, 440, [600, 520, 374, 297, 175, 80, 8])
k0, k1 = F(3, 5), F(14, 25)
Q, U = F(65, 100), F(29, 100)
steps = [
    (FREE, FREE, k0, F(".002"), F(".031")),
    (A1, A2, k1, F(".00002"), F(0)),
    (A2, A3, k1, F(".001"), F(0)),
    (A3, A4, k1, F(".001"), F(".0265")),
    (A4, A4, k1, F(".004"), F(".052")),
]


def tests():
    for prev, curr, k, J, T in steps:
        pts = [(x, sign * g, f) for x, g, f in prev for sign in ([1, -1] if g else [1])]
        for s, h, m in curr:
            v = 1 - J - T * (1 + 2 * upper_sqrt(1 + (3 * s / 2) ** 2)) / 3
            w = s - s * T
            for eta in [ETA, F(1)]:
                req = [
                    v,
                    w,
                    -C * eta * s,
                    -C,
                    -2 * C,
                    -2 * C * h,
                    F(0),
                    F(0),
                    F(0),
                    -2 * C * s / 3,
                ]
                for first in [True, False]:
                    D = [(F(x == 0) if first else f) for x, g, f in pts]
                    yield pts, req, D, m * k
