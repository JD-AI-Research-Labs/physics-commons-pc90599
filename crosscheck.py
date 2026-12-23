"""Independent small-chain check using computational-basis spin swaps."""

from pathlib import Path
import subprocess
import tempfile


def spin_matrix_check(n, ring, codes, raw):
    dim = 2**n
    bonds = n if ring else n - 1
    moves = []
    for i in range(dim):
        shifts = []
        for j in range(bonds):
            a = 1 << j
            b = 1 << ((j + 1) % n)
            shifts.append(i if bool(i & a) == bool(i & b) else i ^ a ^ b)
        moves.append(shifts)
    masks = []
    for v in codes:
        if not ring:
            v *= 4
        p = [0] + [(v >> (2 * j)) & 3 for j in range(n - 1)] + [0]
        w = [a ^ b for a, b in zip(p, p[1:])]
        flips = sum(1 << j for j, a in enumerate(w) if a in [1, 2])
        phase = sum(1 << j for j, a in enumerate(w) if a in [2, 3])
        turns = w.count(2)
        masks.append((flips, phase, turns))
    X = [[int(i == j) for j in range(dim)] for i in range(dim)]
    for k, row in enumerate(raw):
        for t, (flip, mask, turns) in enumerate(masks):
            a = sum(
                (-1) ** ((i & mask).bit_count()) * X[i][i ^ flip] for i in range(dim)
            )
            assert turns % 2 == 0 or a == 0
            a *= (-1) ** (turns // 2)
            v = sum(int(row[3 * t + j], 16) << (64 * j) for j in range(3))
            if v >= 2**191:
                v -= 2**192
            assert a == dim * v, (n, ring, k, codes[t], a, dim * v)
        # -4H = sum of I minus twice the neighboring swap.
        X = [
            [bonds * x - 2 * sum(X[i][q] for q in moves[j]) for j, x in enumerate(r)]
            for i, r in enumerate(X)
        ]


def main():
    m = Path(__file__).with_name("moments.cpp")
    count = 0
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "moments"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(m), "-o", str(path)], check=True
        )
        with tempfile.TemporaryFile() as f:
            subprocess.run([str(path)], stdout=f, check=True)
            f.seek(0)
            while header := f.readline():
                size, ring, orbits = map(int, header.split())
                codes = list(map(int, f.readline().split()))
                if size > 5:
                    for _ in range(37):
                        f.readline()
                    continue
                rows = [f.readline().split() for _ in range(37)]
                spin_matrix_check(size + 1, ring, codes, rows)
                count += orbits * 37
    print(count, "exact Pauli moments agree with the spin-swap calculation.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    main()
