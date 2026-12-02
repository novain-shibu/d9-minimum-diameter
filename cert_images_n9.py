"""Rigorous local certificates for ALL normalised copies (images) of the 9-point optimum, each in its own search
coordinates. An image = ordered diametral pair (i0 -> j0) placed at p0=(0,0), p1=(d,0), optional y-flip, other points
labelled by increasing x. Per image (interval arithmetic throughout):
  * x-order of the 7 other points is strict (x intervals disjoint), so the labelling is unique;
  * every point lies in a tight pair (no rattlers), so the ball covers all 15 coordinates;
  * ball(gamma) in conv(gradients of tight constraints)  (exact rational convex weights, interval error);
  * rho*H < 2*gamma with H = 2/(dmin - sqrt2*rho)  => no other configuration with all distances in [1, D*] within rho;
  * the float centre c is within delta of the exact image; the search may skip boxes inside ball(c, r), r = rho - delta.
Output: certificates/images_n9.json (centres, r as exact rational and as a float rounded DOWN)."""
import itertools, json, math
from fractions import Fraction as Fr
import numpy as np
import mpmath as mm
from mpmath import iv
from scipy.optimize import linprog

mm.mp.dps = 60; iv.dps = 60
exec(open("krawczyk_n9.py").read().split("# ---- achievability")[0])   # K (certified box), coords, A, B, n, m
P = coords(K, iv.mpf(0)); t = K[m - 1]
mid = lambda z: float(z.mid)
dim = 2 * n - 3
tight_pts = {a for pr in A + B for a in pr}
assert tight_pts == set(range(n)), "rattlers present: ball mask needed"


def fidx(lbl, ax):
    if lbl == 0: return None
    if lbl == 1: return 0 if ax == 0 else None
    return 1 + 2 * (lbl - 2) + ax


def certify(i0, j0, flip, perm=None):
    vx, vy = P[j0][0] - P[i0][0], P[j0][1] - P[i0][1]
    cs, sn = vx / t, vy / t           # |p_j0 - p_i0| = t exactly (diameter pair)
    S = {}
    for k in range(n):
        x, y = P[k][0] - P[i0][0], P[k][1] - P[i0][1]
        S[k] = [cs * x + sn * y, flip * (-sn * x + cs * y)]
    rest = sorted([k for k in range(n) if k not in (i0, j0)], key=lambda k: mid(S[k][0]))
    if perm is None:   # return the tie groups: consecutive points whose x intervals are not strictly separated
        groups = [[rest[0]]]
        for a, b in zip(rest, rest[1:]):
            if S[a][0].b < S[b][0].a: groups.append([b])
            else: groups[-1].append(b)
        return groups
    rest = perm
    for a, b in zip(rest, rest[1:]):
        assert S[a][0].a <= S[b][0].b, "order not x-consistent"
    order = [i0, j0] + rest; Z = [S[k] for k in order]; lab = {o: L for L, o in enumerate(order)}
    G = []
    for (a, b), sign in [(pr, +1) for pr in A] + [(pr, -1) for pr in B]:
        la, lb = lab[a], lab[b]
        d = iv.sqrt((Z[la][0] - Z[lb][0]) ** 2 + (Z[la][1] - Z[lb][1]) ** 2)
        g = [iv.mpf(0)] * dim
        for ax in (0, 1):
            e = (Z[la][ax] - Z[lb][ax]) / d
            if fidx(la, ax) is not None: g[fidx(la, ax)] += sign * e
            if fidx(lb, ax) is not None: g[fidx(lb, ax)] -= sign * e
        G.append(g)
    Gm = np.array([[mid(x) for x in g] for g in G]); mG = len(G)
    targets = [s * np.eye(dim)[k] for k in range(dim) for s in (1, -1)]

    def max_a(tv):
        Aeq = np.zeros((dim + 1, mG + 1)); Aeq[:dim, :mG] = Gm.T; Aeq[:dim, mG] = -tv; Aeq[dim, :mG] = 1
        r = linprog(np.r_[np.zeros(mG), -1], A_eq=Aeq, b_eq=np.r_[np.zeros(dim), 1], bounds=[(0, None)] * (mG + 1), method="highs")
        return r.x[mG] if r.status == 0 else 0.0
    a = 0.95 * min(max_a(tv) for tv in targets); assert a > 0
    aF = Fr(a); a_iv = iv.mpf(aF.numerator) / aF.denominator
    eps_iv = iv.mpf(0)
    for tv in targets:
        Aeq = np.zeros((dim + 1, mG)); Aeq[:dim, :] = Gm.T; Aeq[dim, :] = 1
        r = linprog(np.zeros(mG), A_eq=Aeq, b_eq=np.r_[a * tv, 1], bounds=[(0, None)] * mG, method="highs")
        assert r.status == 0
        w = [Fr(float(max(v, 0))).limit_denominator(10 ** 15) for v in r.x]; s_ = sum(w); w = [x / s_ for x in w]
        assert all(x >= 0 for x in w) and sum(w) == 1
        err2 = iv.mpf(0)
        for k in range(dim):
            pk = sum(iv.mpf(x.numerator) / x.denominator * G[q][k] for q, x in enumerate(w) if x)
            err2 += (pk - a_iv * float(tv[k])) ** 2
        e_iv = iv.sqrt(err2)
        if e_iv.b > eps_iv.b: eps_iv = iv.mpf([0, e_iv.b])
    # ball(a/sqrt(dim)) lies in the cross-polytope conv(+-a e_k); each vertex is matched within eps => ball(gamma) in conv(G)
    gamma = iv.mpf((a_iv / iv.sqrt(dim) - eps_iv).a); assert gamma.a > 0
    dts = [iv.sqrt((Z[lab[p]][0] - Z[lab[q]][0]) ** 2 + (Z[lab[p]][1] - Z[lab[q]][1]) ** 2) for p, q in A + B]
    dmin = iv.mpf(min(dts, key=lambda z: float(z.a.mid)).a)
    g_f, d_f, rho = float(gamma.a.mid), float(dmin.a.mid), 1e-3
    for _ in range(80):
        rho = g_f / (2 / (d_f - math.sqrt(2) * rho))
    rhoF = Fr(float(rho)).limit_denominator(10 ** 12) * Fr(999, 1000)
    rho_iv = iv.mpf(rhoF.numerator) / rhoF.denominator
    H = 2 / (dmin - iv.sqrt(2) * rho_iv)
    assert (dmin - iv.sqrt(2) * rho_iv).a > 0 and (rho_iv * H).b < (2 * gamma).a      # STRICT
    zfree = [Z[1][0]] + [c for L in range(2, n) for c in Z[L]]
    centre = [float(z.mid) for z in zfree]
    delta2 = iv.mpf(0)
    for c, z in zip(centre, zfree):
        dev = max(abs(iv.mpf(c) - z.a).b, abs(iv.mpf(c) - z.b).b); delta2 += iv.mpf(dev) ** 2
    delta = iv.sqrt(delta2)
    r_iv = rho_iv - delta; assert r_iv.a > 0
    r_float = math.nextafter(math.nextafter(float(r_iv.a.mid), 0), 0)   # a float just below the rigorous lower end
    assert (iv.mpf(r_float) <= r_iv.a) is True or iv.mpf(r_float).b < r_iv.a.a
    r_lo = Fr(r_float)                                                  # exact value of that float
    sumy = sum(z for L in range(2, n) for z in [Z[L][1]]); sumx = sum(Z[L][0] for L in range(2, n))
    return {"pair": [i0, j0], "flip": flip, "order": order, "centre": centre, "rho": f"{rhoF.numerator}/{rhoF.denominator}",
            "gamma_lower": float(gamma.a.mid), "H_upper": float(H.b.mid), "delta_upper": float(delta.b.mid),
            "r_exact_lower": f"{r_lo.numerator}/{r_lo.denominator}", "r_float": r_float,
            "satisfies_cuts": bool(sumy.b >= 0 and sumx.a <= (n - 2) * Z[1][0].b / 2)}


out = []; seen = set()
for (p, q) in B:
    for (i0, j0) in ((p, q), (q, p)):
        for flip in (1, -1):
          groups = certify(i0, j0, flip)
          for orders in itertools.product(*[list(itertools.permutations(g)) for g in groups]):
            c = certify(i0, j0, flip, [k for o in orders for k in o])
            key = tuple(round(v, 9) for v in c["centre"])
            if key in seen: continue
            seen.add(key); c["tie_groups"] = [g for g in groups if len(g) > 1]; out.append(c)
            print(f"image {len(out):2d}: pair {i0}->{j0} flip {flip:+d} order {c['order'][2:]}  gamma>={c['gamma_lower']:.6f}  r={c['r_float']:.10f}  in-cuts={c['satisfies_cuts']}", flush=True)
json.dump({"n": n, "count": len(out), "images": out, "r_min": min(c["r_float"] for c in out)}, open("certificates/images_n9.json", "w"), indent=1)
print(f"ALL {len(out)} IMAGES CERTIFIED (interval). smallest safe radius r = {min(c['r_float'] for c in out):.10f}")
