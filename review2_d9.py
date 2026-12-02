"""Trace test for program 2 (verify2_d9.py): 240 real 9-point sets that satisfy the constraints must never be thrown
away or cut out by program 2's rules; in-cut copies of the optimum must end in a ball skip."""
import json, time
import numpy as np
import verify2_d9 as v2
from review_d9 import normalise, Q0, n

Dt9, C, R = v2.inputs()


def to_box(u):
    B = [np.zeros((1, 9)) for _ in range(4)]
    B[0][0, 1] = B[1][0, 1] = u[0]
    for q, k in enumerate(range(2, 9)):
        B[0][0, k] = B[1][0, k] = u[1 + 2 * q]; B[2][0, k] = B[3][0, k] = u[2 + 2 * q]
    return B


def inside(B, P):
    return all((B[0][0] <= P[0][0]).tolist()) and all((P[1][0] <= B[1][0]).tolist()) and \
           all((B[2][0] <= P[2][0]).tolist()) and all((P[3][0] <= B[3][0]).tolist())


def trace(u, Dt):
    P = to_box(u); B = v2.root(Dt)
    for depth in range(3000):
        if not inside(B, P): return "BUG: point left the box"
        if v2.ball(*B, C, R)[0]: return "ball"
        B2 = v2.contract([a.copy() for a in B], Dt)
        if B2[0].shape[0] == 0: return "BUG: box holding a real point was thrown away"
        B = B2
        if not inside(B, P): return "BUG: narrowing cut the point out"
        S, _ = v2.split(B)
        B = [a[0:1] for a in S] if inside([a[0:1] for a in S], P) else [a[1:2] for a in S]
        w = max((B[1] - B[0]).max(), (B[3] - B[2]).max())
        if w < 1e-9: return "tiny box reached (ok)"
    return "depth cap (ok)"


def one(trial):
    rng = np.random.default_rng(5000 + trial)
    sig = [0.0005, 0.003, 0.01, 0.03, 0.06][trial % 5]
    Pt = Q0 + rng.normal(0, sig, Q0.shape); Pt = Pt @ np.linalg.qr(rng.normal(size=(2, 2)))[0]
    D = np.sqrt(((Pt[:, None] - Pt[None]) ** 2).sum(-1))[np.triu_indices(n, 1)]
    Pt = Pt / D.min() * (1 + 1e-9); ratio = D.max() / D.min()
    u, d = normalise(Pt)
    return trace(u, max(Dt9, ratio * (1 + 1e-9) + 1e-9))


if __name__ == "__main__":
    from multiprocessing import Pool
    T0 = time.time(); counts = {}
    with Pool(6) as p:
        for out in p.imap_unordered(one, range(240)):
            counts[out] = counts.get(out, 0) + 1
    im = json.load(open("certificates/images_n9.json"))["images"]
    for k in range(len(C)):
        out = trace(C[k] * (1 + 1e-10), Dt9 + 1e-8)
        tag = ("in-cuts copy -> " if im[k]["satisfies_cuts"] else "outside-cuts copy -> ") + out
        counts[tag] = counts.get(tag, 0) + 1
    bugs = sum(c for k, c in counts.items() if k.startswith("BUG")) + \
           sum(c for k, c in counts.items() if k.startswith("in-cuts") and not k.endswith("ball")) + \
           sum(c for k, c in counts.items() if k.startswith("outside-cuts") and "thrown away" not in k)
    print(counts); print("PROGRAM 2 TRACE TEST:", "NO BUGS" if bugs == 0 else f"{bugs} PROBLEMS", f"({time.time() - T0:.0f} s)")
