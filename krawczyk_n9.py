"""Krawczyk certificate: the 16 tight equations of the best 9-point configuration have EXACTLY ONE solution in a tiny box
around the high-precision approximation. Then D(9)* is a well-defined exact number, enclosed to ~50 digits.
Unknowns: free coordinates after fixing p_i0 = (0,0) and p_j0 = (x, 0) for the first unit pair, plus t = D*.
Equations: |p_i - p_j|^2 - 1 = 0 (11 unit pairs), |p_i - p_j|^2 - t^2 = 0 (5 diameter pairs).
Krawczyk: K(X) = y - Y f(y) + (I - Y J(X)) (X - y). If K(X) lies strictly inside X, X holds a unique root.
All arithmetic in mpmath interval mode (outward rounding)."""
import itertools, json
import numpy as np
import mpmath as mm
from mpmath import iv

mm.mp.dps = 90; iv.dps = 90
Q = np.load("maxmin_opt_n9.npy"); n = 9
D = np.sqrt(((Q[:, None] - Q[None]) ** 2).sum(-1)); Dstar = D[np.triu_indices(n, 1)].max()
A = [(i, j) for i, j in itertools.combinations(range(n), 2) if abs(D[i, j] - 1) < 1e-7]
B = [(i, j) for i, j in itertools.combinations(range(n), 2) if abs(D[i, j] - Dstar) < 1e-7]
i0, j0 = A[0]; v = Q[j0] - Q[i0]; ang = np.arctan2(v[1], v[0]); c, s = np.cos(-ang), np.sin(-ang)
R = (Q - Q[i0]) @ np.array([[c, -s], [s, c]]).T
free = [(k, a) for k in range(n) for a in range(2) if not (k == i0) and not (k == j0 and a == 1)]
m = len(free) + 1
idx = {fa: q for q, fa in enumerate(free)}


def coords(z, zero):
    P = [[zero, zero] for _ in range(n)]
    for (k, a), q in idx.items():
        P[k][a] = z[q]
    return P


def F(z, zero):
    P = coords(z, zero); t = z[m - 1]
    return [(P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2 - 1 for i, j in A] + \
           [(P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2 - t * t for i, j in B]


def J(z, zero):
    P = coords(z, zero); t = z[m - 1]; rows = []
    for e, (i, j) in enumerate(A + B):
        row = [zero] * m
        dx = P[i][0] - P[j][0]; dy = P[i][1] - P[j][1]
        for (k, a), q in idx.items():
            if k == i:
                row[q] = 2 * (dx if a == 0 else dy)
            elif k == j:
                row[q] = -2 * (dx if a == 0 else dy)
        if e >= len(A):
            row[m - 1] = -2 * t
        rows.append(row)
    return rows


# 1) high-precision approximate root y (Newton in mp floats)
z = [mm.mpf(R[k, a]) for k, a in free] + [mm.mpf(Dstar)]
for _ in range(8):
    f = F(z, mm.mpf(0)); Jm = mm.matrix(J(z, mm.mpf(0)))
    dz = mm.lu_solve(Jm, mm.matrix([-x for x in f])); z = [z[q] + dz[q] for q in range(m)]
y = z
Y = mm.inverse(mm.matrix(J(y, mm.mpf(0))))           # approximate inverse (any matrix works for Krawczyk)
r = mm.mpf(10) ** -40
X = [iv.mpf([yq - r, yq + r]) for yq in y]
yI = [iv.mpf(yq) for yq in y]
fy = F(yI, iv.mpf(0)); JX = J(X, iv.mpf(0))
YI = [[iv.mpf(Y[p, q]) for q in range(m)] for p in range(m)]
K = []
for p in range(m):
    acc = yI[p] - sum(YI[p][q] * fy[q] for q in range(m))
    for q in range(m):
        # (I - Y J(X))_{pq}
        mpq = (iv.mpf(1) if p == q else iv.mpf(0)) - sum(YI[p][k] * JX[k][q] for k in range(m))
        acc += mpq * (X[q] - yI[q])
    K.append(acc)
inside = all((K[q].a > X[q].a) and (K[q].b < X[q].b) for q in range(m))
t_enc = K[m - 1]
print("Krawczyk K(X) strictly inside X:", inside)
print("=> unique exact root in the box; D*(9) enclosed in [", mm.nstr(t_enc.a, 50), ",", mm.nstr(t_enc.b, 50), "]")
json.dump({"inside": bool(inside), "D9_lo": mm.nstr(t_enc.a, 60), "D9_hi": mm.nstr(t_enc.b, 60), "box_radius": "1e-40",
           "unit_pairs": A, "diameter_pairs": B}, open("certificates/krawczyk_n9.json", "w"), indent=1)

# ---- achievability: every NON-tight pair distance lies strictly inside (1, D*) for every point of the certified box
Kbox = K  # K(X) is inside X and contains the unique root
P = coords(Kbox, iv.mpf(0)); t = Kbox[m - 1]
tight = set(A) | set(B); ok = True; worst_lo, worst_hi = None, None
for i, j in itertools.combinations(range(n), 2):
    if (i, j) in tight:
        continue
    d2 = (P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2
    lo_ok = d2.a > 1; hi_ok = d2.b < (t * t).a
    ok = ok and lo_ok and hi_ok
    gap_lo = d2.a - 1; gap_hi = (t * t).a - d2.b
    worst_lo = gap_lo if worst_lo is None or gap_lo < worst_lo else worst_lo
    worst_hi = gap_hi if worst_hi is None or gap_hi < worst_hi else worst_hi
print("achievability: all 20 non-tight distances strictly inside (1, D*):", bool(ok),
      "| smallest margins (squared):", mm.nstr(worst_lo, 6), mm.nstr(worst_hi, 6))
json.dump({"inside": bool(inside), "D9_lo": mm.nstr(t_enc.a, 60), "D9_hi": mm.nstr(t_enc.b, 60), "box_radius": "1e-40",
           "unit_pairs": A, "diameter_pairs": B, "achievability_nontight_strict": bool(ok),
           "min_margin_sq_above_1": mm.nstr(worst_lo, 10), "min_margin_sq_below_Dsq": mm.nstr(worst_hi, 10)},
          open("certificates/krawczyk_n9.json", "w"), indent=1)
