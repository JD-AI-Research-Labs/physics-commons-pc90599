"""Verify the beta=1/2 certificate. Run as 'python verify.py'."""

import sys
from pathlib import Path
import json
import subprocess
import tempfile
from data import F, C, ETA, M, Q, U, FREE, A1, A3, A4, steps, tests, upper_sqrt, k0, k1
from series import S, run
from bounds import scalar_bound, endpoint, cycles

if not __debug__:
    sys.exit("Run without -O so certificate checks are enabled.")

ROOT = Path(__file__).resolve().parent


def check_tables():
    arrays = json.loads((ROOT / "tables.json").read_text())
    cases = list(tests())
    assert len(cases) == len(arrays)
    margin = F(1)
    for (pts, b, d, t), a in zip(cases, arrays):
        assert len(a) == len(pts)
        assert all(len(v) == 6 and all(type(x) is int for x in v) for v in a)
        x = [[F(u, M) for u in row] for row in a]
        # Eliminate the rounding residuals. Use the zero-field row for
        # total mass/polarization. Use the final +/- pair for every moment.
        for j in [0, 1]:
            x[0][j] = b[j] - sum(y[j] for y in x[1:])
        assert x[0][2:] == [0] * 4
        r, h, _ = pts[-2]
        assert pts[-1][:2] == (r, -h) and r * h > 0
        for j in range(2, 6):
            u = (b[j] - sum(p[0] * a[j] for p, a in zip(pts, x[:-2]))) / r
            v = (b[j + 4] - sum(p[1] * a[j] for p, a in zip(pts, x[:-2]))) / h
            x[-2][j], x[-1][j] = (u + v) / 2, (u - v) / 2
        for j in range(2, 6):
            for i in [0, 1]:
                assert sum(p[i] * a[j] for p, a in zip(pts, x)) == b[j + 4 * i]
        for j in [0, 1]:
            assert sum(y[j] for y in x) == b[j]
        for s in [-1, 1]:
            margin = min(
                margin,
                sum(h * (y[0] + s * y[1]) for h, y in zip(d, x)) - t,
                d[0] * (b[0] + s * b[1]) - t,
            )
            for v, w, u, r, y, z in x:
                margin = min(
                    margin, v + s * r - upper_sqrt((w + s * u) ** 2 + y * y + z * z)
                )
    assert margin > 0
    print(len(arrays), "two-qubit tables checked, minimum slack", float(margin))


def check_start():
    for s, h, t in FREE:
        assert 1 - s >= k0 * t
    slack = F(1)
    for s, h, t in A1:
        for e in [ETA, 1]:
            p = 1 - k1 * t
            assert p >= e * Q * s
            # Remaining squared determinant is a*x*x+b*x+c, |x|<=1.
            a = (e * Q * s) ** 2 + (Q * h + U * s) ** 2
            b = 2 * p * e * Q * s - 2 * Q * s
            c = p * p - Q * Q - s * s - (Q * h + U * s) ** 2
            xs = [F(-1), F(1)]
            if a and abs(b) <= 2 * a:
                xs.append(-b / (2 * a))
            slack = min(slack, *(a * x * x + b * x + c for x in xs))
    assert slack > 0
    print("first-site determinant slack", float(slack))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def mv(A, v):
    return [dot(row, v) for row in A]


def trace10(A):
    B = A
    for _ in range(9):
        B = [[dot(r, c) for c in zip(*A)] for r in B]
    return sum(r[i] for i, r in enumerate(B))


def matrices():
    T = [[F(0)] * 8 for _ in range(8)]
    for i in range(8):
        for j in range(8):
            p, q = i // 2, j // 2
            if (i + j) % 2 != int(p != q and p * q != 0):
                continue
            if p == q:
                a = 52 if p == 0 else (71 if i % 2 else 144)
            else:
                a = 61 if p * q == 0 else 102
            T[i][j] = F(a, 1000)
    N = [[F(0)] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(6):
            if i == j and i < 3:
                N[i][j] = C
            if i % 3 != j % 3 and i // 3 != j // 3:
                N[i][j] = C / 3 if i < 3 else C
    return T, N


def tail(T, left, r, x, k, m):
    """Sum left^T T^(n-m) r / k^n for n>=10 and its first moment."""
    a = max(map(sum, T)) / k
    assert a < 1
    v = r
    s = t = F(0)
    for n in range(m, 28):
        if n >= 10:
            b = x * dot(left, v) / k**n
            s += b
            t += n * b
        v = mv(T, v)
    b = x * sum(left) * max(v) / k**28
    return s + b / (1 - a), t + b * (28 / (1 - a) + a / (1 - a) ** 2)


def sums(T, N, w, k):
    q = [1, 1, 1, 0, 0, 0]
    a, b = tail(T, w, w, 1, k, 9)
    u, v = tail(N, q, q, C, k, 1)
    return a + u, b + v


def check_shifts(errors, w, T, N):
    for (prev, curr, k, J, V), count in zip(steps, [None, 1, 2, 3, None]):
        x = sum(F(j, S) / k**m for m, (r, j) in enumerate(errors[:count], 1))
        y = sum(F(r - j, S) / k**m for m, (r, j) in enumerate(errors[:count], 1))
        if count is None:
            x += sums(T, N, w, k)[0]
        if not V:
            x, y = x + y, F(0)
        u, v = x / prev[0][2], y / prev[0][2]
        print("shift", count, float(u), float(v), "caps", float(J), float(V))
        assert u <= J and v <= V


def check_close(errors, w, ring, T, N):
    assert A3[-1][:2] == A4[-1][:2]
    s, g = A3[-1][:2]
    a, b = F(".666"), F(".133")
    x, y = F(".424"), F(".517")
    for v, left, r, j in [(a, x, y, 1), (b, 3 * C / s - x, 3 * C / Q - y, -1)]:
        t = C * C * (1 / (s * U) + j / (g * Q))
        for eta in [ETA, 1]:
            p = 3 * C * C * eta / (s * Q)
            assert p < 2 * v
            z = p * left * r / v - p * p / 4 - t * t
            assert 2 * z <= left * left + r * r and v * v - left * left - r * r + z > 0
    f = FREE[0][2]
    u, v = sums(T, N, w, k0)
    tailcost = (v + (2 * f - 1) * u) / (f * f)
    for L, rem in zip((4, 6, 8, 10), ring + [trace10(T) + trace10(N)]):
        total = a + b + rem / (f * k0 ** (L - 1))
        total += sum(
            F(r, S) * (m - 1 + 2 * f) / (f * f * k0**m)
            for m, (r, j) in enumerate(errors[: L - 1], 1)
        )
        if L == 10:
            total += tailcost
        print("ring", L if L < 10 else ">=10 even", "slack", float(1 - total))
        assert total < F(124, 125)


def main():
    check_tables()
    check_start()
    with tempfile.TemporaryDirectory() as t:
        exe = Path(t) / "moments"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(ROOT / "moments.cpp"), "-o", str(exe)],
            check=True,
        )
        with tempfile.TemporaryFile() as f:
            subprocess.run([str(exe)], stdout=f, check=True)
            f.seek(0)
            D, cp, zs, errors, A = run(f)
            assert cp[0][1].bound() <= C * S
            scalar_bound(A, cp, zs)
            w = endpoint(D)
            ring = cycles(f, D, cp, zs)
            assert not f.read()
    T, N = matrices()
    check_shifts(errors, w, T, N)
    check_close(errors, w, ring, T, N)
    print("PASS")


if __name__ == "__main__":
    main()
