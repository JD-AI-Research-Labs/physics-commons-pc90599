"""Optional search. The verifier only needs the stored rational tables."""

from data import M, tests
import numpy as np
import cvxpy as cp
import json


def solve(test):
    pts, req, D, goal = test
    q, u, _ = np.array(pts, float).T
    V = cp.Variable((6, len(q)))
    t = cp.Variable()
    v, w, a, b, y, z = V
    cond = [
        cp.hstack(
            [
                cp.sum(v),
                cp.sum(w),
                q @ a,
                q @ b,
                q @ y,
                q @ z,
                u @ a,
                u @ b,
                u @ y,
                u @ z,
            ]
        )
        == np.array(req, float),
        V[2:, 0] == 0,
    ]
    for h in (1, -1):
        cond.extend(
            [
                cp.SOC(v + h * b - t, cp.vstack([w + h * a, y, z]), axis=0),
                np.array(D, float) @ (v + h * w) >= float(goal) + t,
            ]
        )
    P = cp.Problem(cp.Maximize(t), cond)
    return P.solve(solver="CLARABEL"), V.value


out = []
worst = (1.0, -1)
for j, case in enumerate(tests()):
    x, y = solve(case)
    if x < 1e-7 or y is None:
        raise RuntimeError(f"No feasible table at index {j}")
    worst = min(worst, (x, j))
    out.append(np.rint(y.T * M).astype(int).tolist())
print(worst)
with open("candidate.json", "w") as f:
    f.write(
        "[\n" + ",\n".join(json.dumps(a, separators=(",", ":")) for a in out) + "\n]\n"
    )
