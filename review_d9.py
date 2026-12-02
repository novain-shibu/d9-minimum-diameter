"""Self-review tests for the D(9) proof (attack the weakest points).
T1 trace: real 9-point sets that satisfy the search's constraints must NEVER be thrown away by rules R1-R5.
   Each set is normalised by Lemma 3.2 (written again here, separately from the search), then followed down the
   search tree from the root box: after every rule step the box must still contain it.
T2 conventions: the safe-zone centres, read with the SEARCH's coordinate layout, must have 11 distances = 1,
   5 = D*, the rest strictly inside, sorted x, and satisfy-or-not the cuts as recorded.
T3 rounding: the outward-rounding helpers really bracket exact results (exact fractions) for +, -, *, sqrt."""
import itertools, json, math, os, random, sys
from fractions import Fraction as Fr
import numpy as np
import verify_d9 as v

n = 9; rng = np.random.default_rng(7); bugs = 0


def normalise(P):
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); np.fill_diagonal(D, 0)
    a, b = np.unravel_index(D.argmax(), D.shape); d = D[a, b]
    def frame(a, b):
        e = (P[b] - P[a]) / d; f = np.array([-e[1], e[0]])
        return np.stack([(P - P[a]) @ e, (P - P[a]) @ f], 1)
    Q = frame(a, b); rest = [k for k in range(n) if k not in (a, b)]
    if Q[rest, 0].sum() > 7 * d / 2:                 # Lemma 3.2: swap ends (reflection in x = d/2)
        a, b = b, a; Q = frame(a, b)
    if Q[rest, 1].sum() < 0:
        Q[:, 1] *= -1
    rest = sorted(rest, key=lambda k: Q[k, 0])
    return np.r_[Q[b, 0], np.concatenate([Q[k] for k in rest])], d


def trace(u, Dt, C, R):
    lo, hi = v.root(Dt); LO, HI = lo[None].copy(), hi[None].copy(); Rz = np.zeros_like(R)
    for depth in range(2000):
        if not ((LO[0] <= u).all() and (u <= HI[0]).all()):
            return "BUG: point left the box", depth
        if v.ball_skip(LO, HI, C, R)[0]:
            return "ball", depth
        L2, H2, _ = v.step(LO.copy(), HI.copy(), Dt, C, Rz)
        if L2.shape[0] == 0:
            return "BUG: box holding a real point was thrown away", depth
        LO, HI = L2, H2
        if not ((LO[0] <= u).all() and (u <= HI[0]).all()):
            return "BUG: narrowing cut the point out", depth
        W = HI[0] - LO[0]; k = W.argmax()
        if W[k] < 1e-9:
            return "tiny box reached (ok)", depth
        m = (LO[0, k] + HI[0, k]) / 2
        if u[k] <= m: HI[0, k] = m
        else: LO[0, k] = m
    return "depth cap (ok)", depth


def _one(trial):
    rng_ = np.random.default_rng(1000 + trial)
    sig = [0.0005, 0.003, 0.01, 0.03, 0.06][trial % 5]
    P = Q0 + rng_.normal(0, sig, Q0.shape)
    P = P @ np.linalg.qr(rng_.normal(size=(2, 2)))[0]          # random rotation/reflection
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))[np.triu_indices(n, 1)]
    P = P / D.min() * (1 + 1e-9)                               # min distance just above 1
    ratio = D.max() / D.min()
    Dt = max(Dt9, ratio * (1 + 1e-9) + 1e-9)                    # a search level this set must survive
    u, d = normalise(P)
    out, depth = trace(u, Dt, C, R)
    return trial, sig, ratio, out, depth


Dt9, C, R = v.load()
Q0 = np.load("maxmin_opt_n9.npy")
if __name__ == "__main__":
    import time
    from multiprocessing import Pool
    print("T1 trace test (240 perturbed shapes + 20 optimum copies, 6 cores)", flush=True)
    counts = {}; T0 = time.time()
    with Pool(6) as pool:
        for i, (trial, sig, ratio, out, depth) in enumerate(pool.imap_unordered(_one, range(int(os.environ.get("TRACES", "240"))))):
            key = "BUG" if out.startswith("BUG") else out
            counts[key] = counts.get(key, 0) + 1
            if out.startswith("BUG"):
                bugs += 1; print("  ", out, "trial", trial, "sigma", sig, "ratio", ratio, "depth", depth, flush=True)
            if (i + 1) % 24 == 0:
                print(f"  {i + 1}/240 shapes traced, {time.time() - T0:.0f} s, {counts}", flush=True)
    # copies of the optimum: those INSIDE the mirror cuts must survive every rule and end in a ball skip; those
    # outside the cuts are not in F (a different labelling of the same set is), so being dropped there is correct.
    imj = json.load(open("certificates/images_n9.json"))["images"]
    for k in range(len(C)):
        out, depth = trace(C[k] * (1 + 1e-10), Dt9 + 1e-8, C, R)
        if imj[k]["satisfies_cuts"]:
            ok = out == "ball"; tag = "in-cuts copy -> " + out
        else:
            ok = out.startswith("BUG: box holding"); tag = "outside-cuts copy -> dropped" if ok else "outside-cuts copy -> " + out
        if not ok: bugs += 1; print("  image", k, "UNEXPECTED:", out)
        counts[tag] = counts.get(tag, 0) + 1
    print("  results:", counts, flush=True)

    # ---- T2
    print("T2 coordinate conventions", flush=True)
    im = json.load(open("certificates/images_n9.json"))["images"]
    Dstar = 2.5692369799514058346
    for k, c in enumerate(C):
        xl, xh, yl, yh = v.points(c[None], c[None])
        P = np.stack([xl[0], yl[0]], 1)
        D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))[np.triu_indices(n, 1)]
        ones = int((abs(D - 1) < 1e-12).sum()); tops = int((abs(D - Dstar) < 1e-12).sum())
        inside = ((D > 1 + 1e-3) & (D < Dstar - 1e-3)).sum()
        srt = bool((np.diff(P[2:, 0]) >= -1e-12).all())
        cuts = bool(P[2:, 1].sum() >= -1e-12 and P[2:, 0].sum() <= 3.5 * P[1, 0] + 1e-12)
        ok = ones == 11 and tops == 5 and inside == 20 and srt and cuts == im[k]["satisfies_cuts"]
        if not ok: bugs += 1; print("  image", k, "MISMATCH", ones, tops, inside, srt, cuts)
    print("  20 centres checked", flush=True)

    # ---- T3
    print("T3 rounding brackets (exact fractions)", flush=True)
    bad = 0; N = 20000
    a = rng.uniform(-5, 5, N) * 10.0 ** rng.integers(-6, 2, N); b = rng.uniform(-5, 5, N) * 10.0 ** rng.integers(-6, 2, N)
    for op, f in (("+", lambda x, y: x + y), ("-", lambda x, y: x - y), ("*", lambda x, y: x * y)):
        r = f(a, b); L = v.dn(r); U = v.up(r)
        for i in range(0, N, 7):
            ex = f(Fr(a[i]), Fr(b[i]))
            if not (Fr(L[i]) <= ex <= Fr(U[i])): bad += 1
    s = np.abs(a); r = np.sqrt(s); L = v.dn(r); U = v.up(r)
    for i in range(0, N, 7):
        if not (Fr(L[i]) ** 2 <= Fr(s[i]) <= Fr(U[i]) ** 2): bad += 1
    bugs += bad
    print("  bracket failures:", bad, flush=True)
    print("SELF-REVIEW:", "NO BUGS FOUND" if bugs == 0 else f"{bugs} PROBLEMS", flush=True)
