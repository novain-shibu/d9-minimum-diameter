"""SECOND, INDEPENDENT rigorous search for D(9), written from PROOF_D9_FULL.md only (not from verify_d9.py / mm_vec.py).
Deliberate differences from the first program:
  * rounding: every IEEE result r is widened by |r| * 2^-50 + 2^-1000 (not nextafter). Since |r - exact| <= 2^-53 |exact|
    (+ 2^-1075 for subnormals) and the widening subtraction itself errs by <= 2^-53 |r| (1 + 2^-50), the widened value is
    a true bound with ~7 ulps to spare.
  * storage: 18 point coordinates per box (x0..x8, y0..y8) as intervals; the fixed ones (p0, y1) are the interval [0, 0]
    and are narrowed like the others (an empty result kills the box).
  * narrowing: projection on squared differences: Sx + Sy in [1, U], so Sx in [1 - Sy_hi, U - Sy_lo], so |dx| in [A, B],
    then x_i in (x_j - [A, B]) u (x_j + [A, B]) intersected with x_i, take the hull (both sides are kept, not only one).
  * lens also narrows x to [0, hi(d)].
  * tree: the root is cut by 7 bisections of its WIDEST coordinate (not the first 8 coordinates).
Same theorem-level inputs: Dt >= D* from certificates/krawczyk_n9.json, safe balls from certificates/images_n9.json.
Usage: python verify2_d9.py [workers=6] [Dt_override or -] [radius_scale]"""
import itertools, json, sys, time
import numpy as np
from multiprocessing import Pool

N_PTS = 9
SH = 2.0 ** -50; TINY = 2.0 ** -1000


def lo_(r): return r - (np.abs(r) * SH + TINY)
def hi_(r): return r + (np.abs(r) * SH + TINY)


def sq_iv(a, b):
    """exact-safe enclosure of {t^2 : t in [a, b]}"""
    aa = a * a; bb = b * b
    lo = np.where(a >= 0, lo_(aa), np.where(b <= 0, lo_(bb), 0.0))
    hi = hi_(np.maximum(aa, bb))
    return np.maximum(lo, 0.0), hi


def inputs(scale=1.0):
    k = json.load(open("certificates/krawczyk_n9.json"))
    Dt = hi_(float(k["D9_hi"].strip("[]").split(",")[1]))
    im = json.load(open("certificates/images_n9.json"))["images"]
    C = np.array([c["centre"] for c in im]); R = np.array([c["r_float"] for c in im]) * scale
    return Dt, C, R


def free_vec(XL, XH, YL, YH, use_hi):
    """search coordinates (d, x2, y2, ..., x8, y8) of the box corners (as in the certificate file)"""
    X = XH if use_hi else XL; Y = YH if use_hi else YL
    cols = [X[:, 1]]
    for k in range(2, N_PTS): cols += [X[:, k], Y[:, k]]
    return np.stack(cols, 1)


def ball(XL, XH, YL, YH, C, R):
    L = free_vec(XL, XH, YL, YH, False); H = free_vec(XL, XH, YL, YH, True)
    hit = np.zeros(L.shape[0], dtype=bool)
    small = (H - L).max(1) <= 2 * R.max()
    if not small.any(): return hit
    L = L[small]; H = H[small]; h = np.zeros(L.shape[0], dtype=bool)
    for c, r in zip(C, R):
        far = hi_(np.maximum(np.abs(L - c), np.abs(H - c)))
        s = hi_(far[:, 0] * far[:, 0])
        for t in range(1, L.shape[1]): s = hi_(s + hi_(far[:, t] * far[:, t]))
        h |= s <= lo_(r * r)
    hit[small] = h
    return hit


def project(ML, MH, OL, OH, A, B):
    """me in (other - [A,B]) u (other + [A,B]), intersected with [ML, MH]; returns hull and emptiness"""
    l1 = np.maximum(ML, lo_(OL - B)); h1 = np.minimum(MH, hi_(OH - A))      # left piece
    l2 = np.maximum(ML, lo_(OL + A)); h2 = np.minimum(MH, hi_(OH + B))      # right piece
    e1 = l1 > h1; e2 = l2 > h2
    nl = np.where(e1, l2, l1); nh = np.where(e2, h1, h2)
    return nl, nh, e1 & e2


def contract(B, Dt, sweeps=3):
    XL, XH, YL, YH = B; alive = np.ones(XL.shape[0], dtype=bool)
    # cuts and order (necessary conditions of the normalisation)
    alive &= ~(XL[:, 2:-1] > XH[:, 3:]).any(1)
    sy = YH[:, 2].copy()
    for k in range(3, N_PTS): sy = hi_(sy + YH[:, k])
    sx = XL[:, 2].copy()
    for k in range(3, N_PTS): sx = lo_(sx + XL[:, k])
    alive &= (sy >= 0) & (sx <= hi_(7 * XH[:, 1]) / 2)
    # lens: 0 <= x <= d, |y| <= sqrt(min(D^2 - x^2, 2Dx - x^2)) evaluated at clamp(D/2)
    D = XH[:, 1:2]
    XH[:, 2:] = np.minimum(XH[:, 2:], D); XL[:, 2:] = np.maximum(XL[:, 2:], 0.0)
    xc = np.clip(D / 2, XL[:, 2:], XH[:, 2:])
    xc2 = lo_(xc * xc)
    v = np.minimum(hi_(hi_(D * D) - xc2), hi_(hi_(hi_(2 * D) * xc) - xc2))
    ym = hi_(np.sqrt(np.maximum(v, 0.0)))
    YL[:, 2:] = np.maximum(YL[:, 2:], -ym); YH[:, 2:] = np.minimum(YH[:, 2:], ym)
    alive &= ~((XL > XH).any(1) | (YL > YH).any(1))
    # pair projections
    for _ in range(sweeps):
        U = hi_(np.minimum(XH[:, 1], Dt) ** 2)
        for i, j in itertools.combinations(range(N_PTS), 2):
            dxl = lo_(XL[:, i] - XH[:, j]); dxh = hi_(XH[:, i] - XL[:, j])
            dyl = lo_(YL[:, i] - YH[:, j]); dyh = hi_(YH[:, i] - YL[:, j])
            Sxl, Sxh = sq_iv(dxl, dxh); Syl, Syh = sq_iv(dyl, dyh)
            alive &= ~((lo_(Sxl + Syl) > U) | (hi_(Sxh + Syh) < 1.0))
            for (P_L, P_H, Q_L, Q_H, Sl, Sh, Tl, Th) in ((XL, XH, None, None, Sxl, Sxh, Syl, Syh),
                                                       (YL, YH, None, None, Syl, Syh, Sxl, Sxh)):
                nl = np.maximum(Sl, lo_(1.0 - Th)); nh = np.minimum(Sh, hi_(U - Tl))
                bad = (nh < 0) | (nl > nh); alive &= ~bad
                A = lo_(np.sqrt(np.maximum(nl, 0.0))); Bq = hi_(np.sqrt(np.maximum(nh, 0.0)))
                li, hi_i, ei = project(P_L[:, i], P_H[:, i], P_L[:, j], P_H[:, j], A, Bq)
                lj, hj, ej = project(P_L[:, j], P_H[:, j], li, hi_i, A, Bq)
                alive &= ~(ei | ej)
                P_L[:, i] = np.where(alive, li, P_L[:, i]); P_H[:, i] = np.where(alive, hi_i, P_H[:, i])
                P_L[:, j] = np.where(alive, lj, P_L[:, j]); P_H[:, j] = np.where(alive, hj, P_H[:, j])
        alive &= ~((XL > XH).any(1) | (YL > YH).any(1))
    return [a[alive] for a in (XL, XH, YL, YH)]


FREE = [("x", 1)] + [(ax, k) for k in range(2, N_PTS) for ax in ("x", "y")]   # splittable coordinates


def split(B):
    XL, XH, YL, YH = B
    W = np.stack([(XH if ax == "x" else YH)[:, k] - (XL if ax == "x" else YL)[:, k] for ax, k in FREE], 1)
    t = W.argmax(1); rows = np.arange(XL.shape[0])
    A = [a.copy() for a in B]; Bb = [a.copy() for a in B]
    for q, (ax, k) in enumerate(FREE):
        m = rows[t == q]
        if m.size == 0: continue
        Lr, Hr = (0, 1) if ax == "x" else (2, 3)
        mid = (B[Lr][m, k] + B[Hr][m, k]) / 2
        A[Hr][m, k] = mid; Bb[Lr][m, k] = mid                     # children [lo, mid] and [mid, hi] cover the parent
    return [np.concatenate([a, b]) for a, b in zip(A, Bb)], W.max(1).min() if W.size else 0


def solve(B, Dt, C, R, chunk=50_000, min_w=1e-9):
    stack = [B]; boxes = 0; skips = 0
    while stack:
        B = stack.pop(); n = B[0].shape[0]; boxes += n
        assert all(np.isfinite(a).all() for a in B)
        hit = ball(*B, C, R); skips += int(hit.sum())
        B = [a[~hit] for a in B]
        if B[0].shape[0] == 0: continue
        B = contract(B, Dt)
        if B[0].shape[0] == 0: continue
        XL, XH, YL, YH = B
        wmax = np.maximum((XH - XL).max(1), (YH - YL).max(1))
        if wmax.min() < min_w:
            return {"result": "FAIL", "boxes": boxes, "skips": skips}
        S, _ = split(B)
        for s0 in range(0, S[0].shape[0], chunk): stack.append([a[s0:s0 + chunk] for a in S])
    return {"result": "CLOSED", "boxes": boxes, "skips": skips}


def root(Dt):
    XL = np.zeros((1, N_PTS)); XH = np.zeros((1, N_PTS)); YL = np.zeros((1, N_PTS)); YH = np.zeros((1, N_PTS))
    XL[0, 1] = 1.0; XH[0, 1] = Dt; XH[0, 2:] = Dt; YL[0, 2:] = -Dt; YH[0, 2:] = Dt
    return [XL, XH, YL, YH]


def _task(a):
    B, Dt, C, R = a; t = time.time(); r = solve(B, Dt, C, R); r["sec"] = round(time.time() - t, 1); return r


if __name__ == "__main__":
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    scale = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    Dt, C, R = inputs(scale)
    if len(sys.argv) > 2 and sys.argv[2] != "-": Dt = float(sys.argv[2])
    import platform
    print("verify2_d9 | python", platform.python_version(), "numpy", np.__version__, f"| Dt = {Dt!r} | balls {len(C)} "
          f"r in [{R.min():.10f}, {R.max():.10f}]", flush=True)
    # interface check: read every stored centre with THIS program's layout (d, x2, y2, ..., x8, y8)
    for k, c in enumerate(C):
        P_ = np.array([[0, 0], [c[0], 0]] + [[c[1 + 2 * q], c[2 + 2 * q]] for q in range(N_PTS - 2)])
        D_ = np.sqrt(((P_[:, None] - P_[None]) ** 2).sum(-1))[np.triu_indices(N_PTS, 1)]
        assert (abs(D_ - 1) < 1e-12).sum() == 11 and (abs(D_ - D_.max()) < 1e-12).sum() == 5, f"centre {k}"
        assert abs(D_.max() - 2.5692369799514058) < 1e-12 and D_.min() > 1 - 1e-12, f"centre {k} range"
        assert (np.diff(P_[2:, 0]) >= -1e-12).all() and (P_[2:, 0] >= -1e-12).all(), f"centre {k} order/lens"
    print("interface check: all", len(C), "centres: 11 unit + 5 diameter distances, sorted x, x >= 0", flush=True)
    tasks = [root(Dt)]
    for _ in range(7):                                  # 128 root pieces by widest-coordinate bisection
        S, _ = split([np.concatenate([t[q] for t in tasks]) for q in range(4)])
        tasks = [[a[i:i + 1] for a in S] for i in range(S[0].shape[0])]
    T0 = time.time(); res = []
    with Pool(workers) as p:
        for i, r in enumerate(p.imap_unordered(_task, [(t, Dt, C, R) for t in tasks], chunksize=1)):
            res.append(r)
            if r["result"] != "CLOSED": print("  NOT CLOSED:", r, flush=True)
            if (i + 1) % 16 == 0:
                print(f"  {i + 1}/{len(tasks)} pieces, {sum(x['boxes'] for x in res):,} boxes, {time.time() - T0:.0f} s", flush=True)
    bad = [r for r in res if r["result"] != "CLOSED"]
    print({"result": "ALL CLOSED (program 2, independent rounding)" if not bad else f"{len(bad)} pieces NOT closed",
           "pieces": len(tasks), "boxes": sum(r["boxes"] for r in res), "ball_skips": sum(r["skips"] for r in res),
           "seconds": round(time.time() - T0, 1)}, flush=True)
