from series import K, S, Poly, Ball, den, read, canonical, orbit, one, zero, eps
from data import F, upper_sqrt


def cyc_base(p, cp):
    if 0 in p:
        return zero
    out = zero
    for start in [False, True]:
        odd = start
        neg = False
        r = e = 0
        for a, b in zip(p, p[1:] + p[:1]):
            if a == b:
                if odd:
                    break
                neg = not neg
                e += 1
            else:
                odd = not odd
                neg ^= not eps(a, b)
            r += odd
        else:
            if odd == start:
                t = (cp[0][len(p)] * cp[1][e]).div(3**r)
                out = out - t if neg else out + t
    return out


def cycles(f, D, cp, zs):
    out = []
    for L in (4, 6, 8):
        ring = read(f, L - 1, True)
        total = 0
        for v, y in ring.items():
            b = y * zs[L]
            for a in range(4):
                p = [((v >> (2 * j)) & 3) ^ a for j in range(L)]
                b = b - cyc_base(p, cp)
                vacant = [i for i in range(L) if p[i] == 0]
                for mask in range(1, 1 << len(vacant)):
                    ii = [i for j, i in enumerate(vacant) if (mask >> j) & 1]
                    t = one
                    for i, j in zip(ii, ii[1:] + [ii[0] + L]):
                        w = 0
                        for q in range(i + 1, j):
                            w = w * 4 + p[q % L]
                        t = t * D[j - i - 1][canonical(w)]
                    b = b - t
            total += orbit(v) * b.bound()
        print("cycle", L, total / S)
        out.append(F(total, S))
    return out


def endpoint(D):
    out = [F(0)] * 8
    for t in range(4**5):
        h = [(t >> (2 * j)) & 3 for j in range(5)]
        parity = sum(bool(a and b and a != b) for a, b in zip(h, h[1:])) % 2
        w = 0
        for a in h + h[-2::-1]:
            w = 4 * w + a
        out[2 * h[-1] + parity] += upper_sqrt(F(D[9][canonical(w)].bound(), S))
    print("endpoint", [float(a) for a in out])
    return out


def scalar_bound(A, cp, zs):
    b = Ball(
        Poly([((3**k - (-1) ** k) * S) // (4 * den[k]) for k in range(K + 1)]), K + 2
    )
    assert b.bound() * 1000 < 144 * S
    assert 144**2 <= 2 * 102**2
    assert (A - one).bound() * 2 * 1000 < 52 * S
    assert (b * b - Ball(Poly([0, 0, S // 64]))).bound() * 10**6 < 71**2 * S
    phi = A * b * zs[2] - cp[0][1]
    print("kernel off-diagonal", (phi.bound() / S) ** 0.5)
    assert phi.bound() * 10**6 < 61**2 * S
