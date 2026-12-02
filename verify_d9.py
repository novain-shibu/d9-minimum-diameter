"""RIGOROUS global search for D(9): outward-rounded float interval arithmetic, rewritten separately from mm_vec.py.
Every computed lower bound is rounded down and every upper bound up (np.nextafter after each correctly rounded IEEE
operation +, -, *, sqrt), so a box is thrown away only if it truly holds no point of
   F = { search coordinates : 1 <= |p_i - p_j| <= min(Dt, d) for all pairs },  Dt = a float >= D*(9),
except boxes lying inside a certified ball (certificates/images_n9.json: each image's own safe radius r_k).
Search coordinates: p0 = (0,0), p1 = (d,0) a diametral pair, u = (d, x2, y2, ..., x8, y8), x2 <= x3 <= ... <= x8,
mirror cuts  sum y >= 0  and  sum x <= 7 d / 2.   Rules used (each is a necessary condition for a point of F):
  R1 sorted x;  R2 mirror cuts;  R3 lens |y_k| <= sqrt(min(d^2 - x^2, 2 d x - x^2));  R4 pair bounds;  R5 HC4.
Usage: python verify_d9.py [workers=6] [split=8] [Dt_override] [radius_scale]"""
import itertools, json, math, os, sys, time
import numpy as np
from multiprocessing import Pool

n = 9; DIM = 2 * n - 3
INF = np.inf
up = lambda a: np.nextafter(a, INF)
dn = lambda a: np.nextafter(a, -INF)
PAIRS = list(itertools.combinations(range(n), 2))
IU = np.array([p for p, q in PAIRS]); JU = np.array([q for p, q in PAIRS])


def load(radius_scale=1.0):
    k = json.load(open("certificates/krawczyk_n9.json"))
    hi = k["D9_hi"].strip("[]").split(",")[1]
    Dt = up(float(hi))                                       # float >= D*_hi >= D*
    im = json.load(open("certificates/images_n9.json"))
    C = np.array([c["centre"] for c in im["images"]])
    R = np.array([c["r_float"] for c in im["images"]]) * radius_scale
    return Dt, C, R


def points(LO, HI):
    N = LO.shape[0]; z = np.zeros((N, n))
    xl, xh, yl, yh = z.copy(), z.copy(), z.copy(), z.copy()
    xl[:, 1] = LO[:, 0]; xh[:, 1] = HI[:, 0]
    xl[:, 2:] = LO[:, 1::2]; xh[:, 2:] = HI[:, 1::2]; yl[:, 2:] = LO[:, 2::2]; yh[:, 2:] = HI[:, 2::2]
    return xl, xh, yl, yh


def col(k, ax):           # column of free coordinate (point k, axis ax) or None if it is the constant 0
    if k == 0: return None
    if k == 1: return 0 if ax == 0 else None
    return 1 + 2 * (k - 2) + ax


def ball_skip(LO, HI, C, R):
    """Box inside ball(C_k, R_k) for some k: max-corner distance (rounded up) <= R_k^2 (rounded down)."""
    out = np.zeros(LO.shape[0], dtype=bool)
    small = (HI - LO).max(-1) <= 2 * R.max()
    if not small.any(): return out
    L = LO[small]; H = HI[small]; res = np.zeros(L.shape[0], dtype=bool)
    for k in range(C.shape[0]):
        f = np.maximum(up(np.abs(L - C[k])), up(np.abs(H - C[k])))
        f2 = up(f * f); s = f2[:, 0].copy()
        for t in range(1, DIM): s = up(s + f2[:, t])
        res |= s <= dn(R[k] * R[k])
    out[small] = res
    return out


def hc4(LO, HI, Dt, sweeps=3):
    N = LO.shape[0]; alive = np.ones(N, dtype=bool); zero = np.zeros(N)
    def get(k, ax):
        c = col(k, ax)
        return (zero, zero) if c is None else (LO[:, c], HI[:, c])
    for _ in range(sweeps):
        dmax = np.minimum(HI[:, 0], Dt); U = up(dmax * dmax)              # |p_i - p_j|^2 <= U
        for i, j in PAIRS:
            for ax in (0, 1):
                ot = 1 - ax
                bil, bih = get(i, ot); bjl, bjh = get(j, ot)
                dlo = dn(bil - bjh); dhi = up(bih - bjl)                    # other-axis difference interval
                gap = np.where(dlo > 0, dlo, np.where(dhi < 0, -dhi, 0.0))
                dmin2 = dn(gap * gap)
                big = np.maximum(np.abs(dlo), np.abs(dhi)); dmax2 = up(big * big)
                rem = up(U - dmin2)
                alive &= rem >= 0
                sq = up(np.sqrt(np.maximum(rem, 0.0)))                      # |diff on this axis| <= sq
                a2 = dn(1.0 - dmax2); has_a = a2 > 0
                a = np.where(has_a, dn(np.sqrt(np.maximum(a2, 0.0))), 0.0)  # |diff on this axis| >= a
                for me, other in ((i, j), (j, i)):
                    c = col(me, ax)
                    if c is None: continue
                    ol, oh = get(other, ax)
                    nlo = np.maximum(LO[:, c], dn(ol - sq)); nhi = np.minimum(HI[:, c], up(oh + sq))
                    left_end = up(oh - a); right_start = dn(ol + a)          # me <= left_end  or  me >= right_start
                    no_right = has_a & (nhi < right_start); no_left = has_a & (nlo > left_end)
                    nhi = np.where(no_right, np.minimum(nhi, left_end), nhi)
                    nlo = np.where(no_left, np.maximum(nlo, right_start), nlo)
                    alive &= ~(no_right & no_left)
                    alive &= nlo <= nhi
                    LO[:, c] = nlo; HI[:, c] = nhi
    return LO[alive], HI[alive]


def step(LO, HI, Dt, C, R):
    """One batch: returns surviving narrowed boxes and the number of ball skips."""
    assert np.isfinite(LO).all() and np.isfinite(HI).all(), "non-finite bound"     # NaN would make tests unsafe
    ib = ball_skip(LO, HI, C, R); LO = LO[~ib]; HI = HI[~ib]; skips = int(ib.sum())
    # R1 sorted x
    keep = ~(LO[:, 1:-2:2] > HI[:, 3::2]).any(-1)
    # R2 mirror cuts
    sy = HI[:, 2].copy()
    for t in range(4, DIM, 2): sy = up(sy + HI[:, t])
    sx = LO[:, 1].copy()
    for t in range(3, DIM, 2): sx = dn(sx + LO[:, t])
    keep &= (sy >= 0) & (sx <= up((n - 2) * HI[:, 0]) / 2)
    LO = LO[keep].copy(); HI = HI[keep].copy()
    if LO.shape[0] == 0: return LO, HI, skips
    # R3 lens (d <= HI0, x >= 0; maximum of min(d^2-x^2, 2dx-x^2) over the x-interval is at clamp(d/2))
    d = HI[:, :1]; xl = LO[:, 1::2]; xh = HI[:, 1::2]
    xc = np.minimum(np.maximum(d / 2, xl), xh)
    dd = up(d * d); xc2 = dn(xc * xc)
    v = np.minimum(up(dd - xc2), up(up(2 * d * xc) - xc2))
    ym = up(np.sqrt(np.maximum(v, 0.0)))
    LO[:, 2::2] = np.maximum(LO[:, 2::2], -ym); HI[:, 2::2] = np.minimum(HI[:, 2::2], ym)
    ok = ~(LO > HI).any(-1); LO = LO[ok]; HI = HI[ok]
    if LO.shape[0] == 0: return LO, HI, skips
    # R4 pair bounds
    xl, xh, yl, yh = points(LO, HI)
    gx = np.maximum(0.0, np.maximum(dn(xl[:, IU] - xh[:, JU]), dn(xl[:, JU] - xh[:, IU])))
    gy = np.maximum(0.0, np.maximum(dn(yl[:, IU] - yh[:, JU]), dn(yl[:, JU] - yh[:, IU])))
    dmin2 = dn(dn(gx * gx) + dn(gy * gy))
    mx = np.maximum(up(xh[:, IU] - xl[:, JU]), up(xh[:, JU] - xl[:, IU]))
    my = np.maximum(up(yh[:, IU] - yl[:, JU]), up(yh[:, JU] - yl[:, IU]))
    dmax2 = up(up(mx * mx) + up(my * my))
    dcap = np.minimum(HI[:, :1], Dt); U = up(dcap * dcap)
    keep = ~((dmin2 > U).any(-1) | (dmax2 < 1.0).any(-1))
    LO = LO[keep]; HI = HI[keep]
    if LO.shape[0] == 0: return LO, HI, skips
    # R5 HC4
    LO, HI = hc4(LO, HI, Dt)
    assert np.isfinite(LO).all() and np.isfinite(HI).all(), "non-finite bound after HC4"
    return LO, HI, skips


def run(lo, hi, Dt, C, R, chunk=100_000, min_w=1e-9):
    stack = [(np.array(lo)[None].copy(), np.array(hi)[None].copy())]; boxes = 0; skips = 0
    while stack:
        LO, HI = stack.pop(); boxes += LO.shape[0]
        LO, HI, s = step(LO, HI, Dt, C, R); skips += s
        if LO.shape[0] == 0: continue
        W = HI - LO
        if W.max() < min_w:
            return {"result": "FAIL", "boxes": boxes, "skips": skips, "box_lo": LO[W.max(-1).argmin()].tolist()}
        k = W.argmax(-1); rows = np.arange(LO.shape[0]); mid = (LO[rows, k] + HI[rows, k]) / 2
        A_hi = HI.copy(); A_hi[rows, k] = mid; B_lo = LO.copy(); B_lo[rows, k] = mid   # children cover [lo,mid] u [mid,hi]
        CL = np.concatenate([LO, B_lo]); CH = np.concatenate([A_hi, HI])
        for s0 in range(0, CL.shape[0], chunk): stack.append((CL[s0:s0 + chunk], CH[s0:s0 + chunk]))
    return {"result": "CLOSED", "boxes": boxes, "skips": skips}


def root(Dt):
    lo = np.r_[1.0, np.tile([0.0, -Dt], n - 2)]; hi = np.r_[Dt, np.tile([Dt, Dt], n - 2)]   # |y| <= d <= Dt, 0 <= x <= d
    return lo, hi


def _sub(a):
    lo, hi, Dt, C, R = a; t = time.time(); r = run(lo, hi, Dt, C, R); r["sec"] = round(time.time() - t, 1); return r


if __name__ == "__main__":
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6; split = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    scale = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    Dt, C, R = load(scale)
    if len(sys.argv) > 3 and sys.argv[3] != "-": Dt = float(sys.argv[3])
    import platform; print("python", platform.python_version(), "numpy", np.__version__, platform.machine(), flush=True)
    assert Dt > 2.5692369799514058347 and (lambda r: (r[1::2] >= 0).all())(root(Dt)[0]), "Dt or x>=0 check"
    # interface check (Step 4 <-> Step 5): read every certified centre with THIS file's coordinate layout
    for k, c in enumerate(C):
        xl_, xh_, yl_, yh_ = points(c[None], c[None]); P_ = np.stack([xl_[0], yl_[0]], 1)
        D_ = np.sqrt(((P_[:, None] - P_[None]) ** 2).sum(-1))[np.triu_indices(n, 1)]
        assert (D_ >= 1 - 1e-13).all() and (D_ <= 2.5692369799514059 + 1e-13).all(), f"centre {k}: distances"
        assert (abs(D_ - 1) < 1e-12).sum() == 11 and (abs(D_ - 2.5692369799514059) < 1e-12).sum() == 5, f"centre {k}: tight set"
        assert (np.diff(P_[2:, 0]) >= -1e-12).all() and (P_[2:, 0] >= 0).all(), f"centre {k}: sorted x / lens"
    print("interface check: all", len(C), "centres have 11 unit + 5 diameter distances, sorted x, in the lens", flush=True)
    print(f"verify_d9: Dt = {Dt!r}  images = {len(C)}  radii in [{R.min():.10f}, {R.max():.10f}]  workers={workers} split={split}", flush=True)
    lo0, hi0 = root(Dt); subs = []
    for bits in itertools.product((0, 1), repeat=split):
        lo, hi = lo0.copy(), hi0.copy()
        for k, b in enumerate(bits):
            m = (lo0[k] + hi0[k]) / 2
            if b: lo[k] = m
            else: hi[k] = m
        subs.append((lo, hi, Dt, C, R))
    T0 = time.time(); res = []
    with Pool(workers) as p:
        for i, r in enumerate(p.imap_unordered(_sub, subs, chunksize=1)):
            res.append(r)
            if r["result"] != "CLOSED": print("  NOT CLOSED:", r, flush=True)
            if (i + 1) % 32 == 0:
                print(f"  {i + 1}/{len(subs)} done, {sum(x['boxes'] for x in res):,} boxes, {time.time() - T0:.0f} s", flush=True)
    bad = [r for r in res if r["result"] != "CLOSED"]
    print({"result": "ALL CLOSED (rigorous rounding)" if not bad else f"{len(bad)} sub-boxes NOT closed",
           "sub_boxes": len(subs), "boxes": sum(r["boxes"] for r in res), "ball_skips": sum(r["skips"] for r in res),
           "seconds": round(time.time() - T0, 1)}, flush=True)
