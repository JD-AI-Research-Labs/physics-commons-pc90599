from flint import fmpz_poly as Poly
from math import comb, factorial, lcm

K = 36
S = 2**120


def up(a, b):
    return -(-a // b)


def norm(p):
    return sum(abs(int(v)) for v in p.coeffs())


class Ball:
    """f(t)=P(t)/S with sup error <= e/S on [0,1]."""

    __slots__ = ("p", "e", "b")

    def __init__(self, p, e=0):
        self.p = p
        self.e = e
        self.b = norm(p)

    def __add__(x, y):
        return Ball(x.p + y.p, x.e + y.e)

    def __sub__(x, y):
        return Ball(x.p - y.p, x.e + y.e)

    def __neg__(x):
        return Ball(-x.p, x.e)

    def __mul__(x, y):
        if isinstance(y, int):
            return Ball(x.p * y, x.e * abs(y))
        z = x.p * y.p
        tail = norm(z.right_shift(K + 1))
        err = up(tail + x.b * y.e + x.e * (y.b + y.e), S)
        return Ball(z.truncate(K + 1) // S, err + K + 1)

    def div(x, d):
        assert d > 0
        return Ball(x.p // d, up(x.e, d) + K + 1)

    def reciprocal(x):
        # Candidate inverse from coefficient matching. Certify via residual.
        assert x.p[0] == S
        y = [S]
        for j in range(1, K + 1):
            y.append(-sum(y[j - i] * int(x.p[i]) for i in range(1, j + 1)) // S)
        out = Ball(Poly(y))
        residual = one - x * out
        lo = x.lower()
        assert lo > 0
        return Ball(out.p, up(S * (residual.b + residual.e), lo))

    def lower(x):
        return min(x.bernstein()) - x.e

    def bound(x):
        # Triangle shortcut for monomials with common sign.
        if x.b == abs(int(x.p(1))):
            return x.b + x.e
        return max(abs(a) for a in x.bernstein()) + x.e + 1

    def bernstein(x):
        a = [int(v) for v in x.p.coeffs()]
        # floor each Bernstein coefficient
        return [sum(t * u for t, u in zip(row, a)) // scale for row in rows]


scale = lcm(*(comb(K, j) for j in range(K + 1)))
rows = [
    [comb(i, j) * (scale // comb(K, j)) for j in range(i + 1)] for i in range(K + 1)
]
zero = Ball(Poly())
one = Ball(Poly([S]))
eta = Ball(Poly([S, -S // 6, S // 36]), 2)
den = [factorial(k) * 8**k for k in range(K + 2)]


def read(f, m, ring):
    m0, r, n = map(int, f.readline().split())
    assert (m0, r) == (m, int(ring))
    codes = list(map(int, f.readline().split()))
    assert len(codes) == len(set(codes)) == n
    width = m if ring else max(0, m - 2)
    assert all(0 <= a < 4**width and a == canonical(a) for a in codes)
    assert sum(map(orbit, codes)) == 4**width
    vals = [[] for _ in codes]
    z = 3 * (m + int(ring))
    tail = up(S * z ** (K + 1) * 8 * (K + 2), den[K + 1] * (8 * (K + 2) - z))
    for k in range(K + 1):
        col = f.readline().split()
        assert len(col) == n * 3
        for i, v in enumerate(vals):
            a = (
                int(col[3 * i], 16)
                + (int(col[3 * i + 1], 16) << 64)
                + (int(col[3 * i + 2], 16) << 128)
            )
            if a >= 2**191:
                a -= 2**192
            assert abs(a) <= z**k
            v.append((a * S) // den[k])
    return {i: Ball(Poly(v), tail + K + 1) for i, v in zip(codes, vals)}


def canonical(v):
    table = {0: 0}
    out = 0
    for j in range((v.bit_length() + 1) // 2 - 1, -1, -1):
        a = (v >> (2 * j)) & 3
        out = 4 * out + table.setdefault(a, len(table))
    return out


def orbit(v):
    if not v:
        return 1
    a = 0
    while v:
        t = v & 3
        if t:
            if a and a != t:
                return 6
            a = t
        v >>= 2
    return 3


def power(y, m):
    v = [one]
    for _ in range(m):
        v.append(v[-1] * y)
    return v


def eps(i, j):
    return (j - i) % 3 == 1


def base(v, m, c, cache):
    # Start on unprimed bond, multiply a site and next bond.
    assert m > 0
    a = v & 3
    if not a:
        return zero
    odd = False
    minus = True
    p = e = 0
    for _ in range(1, m):
        v >>= 2
        b = v & 3
        if not b:
            return zero
        if a == b:
            if odd:
                return zero
            e += 1
            minus = not minus
        else:
            minus ^= not eps(a, b)
            odd = not odd
            p += odd
        a = b
    if odd:
        return zero
    key = m, p, e, minus
    if key not in cache:
        y = (c[0][m] * c[1][e]).div(3**p)
        cache[key] = -y if minus else y
    return cache[key]


def run(f):
    errors = []
    A = read(f, 1, False)[0]
    Z = read(f, 2, False)[0]
    print("A(1/2), Z(1/2)", int(A.p(1)) / S, int(Z.p(1)) / S, flush=True)
    inv = Z.reciprocal()
    z = A * inv
    print("z(1/2)", int(z.p(1)) / S, flush=True)
    X = [{0: one}]
    D = [{0: one}]
    cp = None
    cache = {}
    zs = power(z, 9)
    for m in range(1, 10):
        p = read(f, m + 2, False)
        x = {}
        d = {}
        y = inv * zs[m]
        for v, a in p.items():
            b = x[v] = a * y
            for j in range(m):
                if (v >> (2 * j)) & 3:
                    continue
                left = canonical(v % (4**j))
                r = canonical(v >> (2 * j + 2))
                b = b - D[j][left] * X[m - j - 1][r]
            d[v] = b
        X.append(x)
        D.append(d)
        if cp is None:
            c = -d[1]
            print("c upper bound", c.bound() / S, flush=True)
            cp = power(c, 9), power(eta, 9)
        R = E = T = J = 0
        for v, a in d.items():
            r = a - base(v, m, cp, cache)
            w = orbit(v)
            R += w * r.bound()
            E += w * r.e
            T += w * abs(int(r.p(1)))
            # The two endpoint norms agree by path reflection.
            if v % 4 == 0:
                J += w * r.bound()
        print(
            m,
            len(p),
            "R=%.9g last I=%.9g err=%.6g value(t=1)=%.9g"
            % (R / S, J / S, E / S, T / S),
            flush=True,
        )
        errors.append((R, J))
    return D, cp, zs, errors, A
