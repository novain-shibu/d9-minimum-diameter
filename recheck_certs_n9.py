"""INDEPENDENT re-check of the 20 safe balls in certificates/images_n9.json (does not use krawczyk_n9.py or
cert_images_n9.py). For each stored centre c and radius r:
 1. tight pairs read off c (11 at distance 1, 5 at the max distance);
 2. own Krawczyk test in SEARCH coordinates (unknowns: d, x2, y2, ..., x8, y8, t; 16 equations), interval arithmetic,
    giving an exact root z (enclosed) of this image, with t = D*;  then delta >= |c - z|;
 3. gradients G of the 16 tight constraints at z (intervals). 16 vectors in R^15 with full rank => conv(G) is a
    simplex. Barycentric coordinates lambda(x) = M^-1 [x; 1] with M = [[g_1 .. g_16], [1 .. 1]]. The largest ball
    around 0 inside the simplex has radius gamma = min_q b_q / |a_q|, (a_q, b_q) = row q of M^-1 (a_q: first 15
    entries). EXACT inradius at 0 (the first certificate used a smaller cross-polytope bound).
    M^-1 enclosed rigorously: X = approx inverse, E = I - X M (interval), if ||E||_inf < 1 then
    M^-1 = (I - E)^-1 X  is enclosed by X + [-e, e] with e = ||E|| ||X|| / (1 - ||E||)   (Neumann series).
 4. H = 2 / (dmin - sqrt2 rho), and the check rho H < 2 gamma at rho = r + delta.  PASS => stored r is safe."""
import itertools, json, math
import numpy as np
import mpmath as mm
from mpmath import iv

mm.mp.dps = 50; iv.dps = 50
n = 9; dim = 15
im = json.load(open("certificates/images_n9.json"))["images"]


def pts(u, zero):   # u = (d, x2, y2, ..., x8, y8) -> 9 points
    P = [[zero, zero], [u[0], zero]] + [[u[1 + 2 * k], u[2 + 2 * k]] for k in range(n - 2)]
    return P


def col(p, ax):
    if p == 0: return None
    if p == 1: return 0 if ax == 0 else None
    return 1 + 2 * (p - 2) + ax


def eqs(z, zero, A, B):
    P = pts(z, zero); t = z[dim]
    sq = lambda i, j: (P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2
    return [sq(i, j) - 1 for i, j in A] + [sq(i, j) - t * t for i, j in B]


def jac(z, zero, A, B):
    P = pts(z, zero); t = z[dim]; rows = []
    for e, (i, j) in enumerate(A + B):
        r = [zero] * (dim + 1)
        for ax in (0, 1):
            dlt = P[i][ax] - P[j][ax]
            if col(i, ax) is not None: r[col(i, ax)] += 2 * dlt
            if col(j, ax) is not None: r[col(j, ax)] -= 2 * dlt
        if e >= len(A): r[dim] = -2 * t
        rows.append(r)
    return rows


worst = None; all_ok = True
for k, rec in enumerate(im):
    c = np.array(rec["centre"]); r = rec["r_float"]
    P = np.array([[0, 0], [c[0], 0]] + [[c[1 + 2 * q], c[2 + 2 * q]] for q in range(n - 2)])
    Dm = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); top = Dm.max()
    A = [(i, j) for i, j in itertools.combinations(range(n), 2) if abs(Dm[i, j] - 1) < 1e-9]
    B = [(i, j) for i, j in itertools.combinations(range(n), 2) if abs(Dm[i, j] - top) < 1e-9]
    assert len(A) == 11 and len(B) == 5, (k, len(A), len(B))
    # Newton in mp, then Krawczyk
    z = [mm.mpf(x) for x in c] + [mm.mpf(top)]
    for _ in range(10):
        dz = mm.lu_solve(mm.matrix(jac(z, mm.mpf(0), A, B)), mm.matrix([-f for f in eqs(z, mm.mpf(0), A, B)]))
        z = [z[q] + dz[q] for q in range(dim + 1)]
    Y = mm.inverse(mm.matrix(jac(z, mm.mpf(0), A, B))); m = dim + 1
    rad = mm.mpf(10) ** -30
    X = [iv.mpf([zq - rad, zq + rad]) for zq in z]; yI = [iv.mpf(zq) for zq in z]
    fy = eqs(yI, iv.mpf(0), A, B); JX = jac(X, iv.mpf(0), A, B)
    K = []
    for p in range(m):
        acc = yI[p] - sum(iv.mpf(Y[p, q]) * fy[q] for q in range(m))
        for q in range(m):
            mpq = (iv.mpf(1) if p == q else iv.mpf(0)) - sum(iv.mpf(Y[p, s]) * JX[s][q] for s in range(m))
            acc += mpq * (X[q] - yI[q])
        K.append(acc)
    assert all(K[q].a > X[q].a and K[q].b < X[q].b for q in range(m)), f"Krawczyk failed for image {k}"
    Z = K[:dim]; T = K[dim]
    Pk = pts(Z, iv.mpf(0)); tight = set(A) | set(B)
    for i, j in itertools.combinations(range(n), 2):          # achievability: every other distance strictly in (1, D*)
        if (i, j) in tight: continue
        d2 = (Pk[i][0] - Pk[j][0]) ** 2 + (Pk[i][1] - Pk[j][1]) ** 2
        assert d2.a > 1 and d2.b < (T * T).a, f"image {k}: pair {(i, j)} not strictly inside (1, D*)"
    delta = iv.sqrt(sum((iv.mpf(float(c[q])) - Z[q]) ** 2 for q in range(dim)))
    # gradients of f = d - 1 (A) and f = D* - d (B) at z, in intervals
    Pz = pts(Z, iv.mpf(0)); G = []
    for (i, j), s in [(pr, 1) for pr in A] + [(pr, -1) for pr in B]:
        dd = iv.sqrt((Pz[i][0] - Pz[j][0]) ** 2 + (Pz[i][1] - Pz[j][1]) ** 2)
        g = [iv.mpf(0)] * dim
        for ax in (0, 1):
            e = (Pz[i][ax] - Pz[j][ax]) / dd
            if col(i, ax) is not None: g[col(i, ax)] += s * e
            if col(j, ax) is not None: g[col(j, ax)] -= s * e
        G.append(g)
    M = [[G[q][row] for q in range(16)] for row in range(dim)] + [[iv.mpf(1)] * 16]
    Mm = mm.matrix([[mm.mpf(x.mid) for x in rw] for rw in M]); Xi = mm.inverse(Mm)
    XI = [[iv.mpf(Xi[p, q]) for q in range(16)] for p in range(16)]
    E = [[(iv.mpf(1) if p == q else iv.mpf(0)) - sum(XI[p][s] * M[s][q] for s in range(16)) for q in range(16)] for p in range(16)]
    nE = max(sum(abs(E[p][q]).b for q in range(16)) for p in range(16))
    nX = max(sum(abs(XI[p][q]).b for q in range(16)) for p in range(16))
    assert nE < 1
    e = iv.mpf(nE) * iv.mpf(nX) / (1 - iv.mpf(nE))
    Minv = [[XI[p][q] + iv.mpf([-e.b, e.b]) for q in range(16)] for p in range(16)]
    gam = None
    for q in range(16):
        bq = Minv[q][15]; aq = iv.sqrt(sum(Minv[q][s] ** 2 for s in range(dim)))
        assert bq.a > 0, "origin not strictly inside the simplex"
        g_q = bq / aq
        gam = g_q if gam is None or g_q.a < gam.a else gam
    dmin = min((iv.sqrt((Pz[i][0] - Pz[j][0]) ** 2 + (Pz[i][1] - Pz[j][1]) ** 2) for i, j in A + B), key=lambda v: v.a)
    rho = iv.mpf(r) + delta
    H = 2 / (dmin - iv.sqrt(2) * rho)
    ok = bool((dmin - iv.sqrt(2) * rho).a > 0 and (rho * H).b < (2 * gam).a)
    slack = float(((2 * gam) / H).a) / float(rho.b)
    all_ok &= ok
    worst = slack if worst is None else min(worst, slack)
    print(f"image {k:2d}: Krawczyk ok, 20 others strictly inside, delta <= {float(delta.b):.1e}, exact gamma >= {float(gam.a):.6f}, "
          f"stored r = {r:.7f}, check {'PASS' if ok else 'FAIL'} (allowed radius / used = {slack:.3f})", flush=True)
print("INDEPENDENT CERTIFICATE RE-CHECK:", "ALL 20 PASS" if all_ok else "SOME FAIL", f"| smallest safety factor {worst:.3f}")
