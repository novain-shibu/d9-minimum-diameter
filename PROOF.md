# D(9): full proof structure (computer-assisted; draft for expert review, 2026-12-01)

Status: every step below is either proved here on paper or checked by a program with rigorous (interval / outward-rounded)
arithmetic. Computer-assisted; independent review welcome.

## 0. Statement
For a finite set S of at least two DISTINCT points in the plane let ratio(S) = max distance / min distance, and
D(n) = inf { ratio(S) : |S| = n }. All norms are Euclidean (l2), in the plane and in R^15.  (The infimum is attained by compactness; not needed below.)

**Theorem.** D(9) = D*, where D* = 2.56923697995140583463509005463711832539531320317159448445404... is the t-component
of the unique solution, in the box certified in Step 1, of the 16 equations
|p_a - p_b|^2 = 1 for the 11 pairs in A,  |p_a - p_b|^2 = t^2 for the 5 pairs in B
(A, B listed in certificates/krawczyk_n9.json; coordinates normalised p_{i0} = (0,0), p_{j0} on the x-axis).

Proof = Step 1 (D(9) <= D*) + Steps 2-6 (no 9-point set has ratio < D*).

Conventions. D(9)^2 = 6.60097865914982054666683774091532197780599... (tables such as E. Friedman's "Minimizing the
Ratio of Maximum to Minimum Distance", AlphaEvolve and Berthold et al. list r^2 = 6.600978659 for n = 9). Equivalent forms:
the least diameter of 9 points with all mutual distances >= 1 (Bateman-Erdos), or the least diameter of 9 non-overlapping
unit-diameter disks minus 1. NOT the same as packing disks into the smallest circle (circumradius problem).

## 1. Upper bound: a set with ratio exactly D* exists   [krawczyk_n9.py]
Krawczyk's theorem (Krawczyk 1969; Moore 1977; Rump 1983): for F: R^m -> R^m smooth, a box X, a point y in X, any matrix Y,
let K(X) = y - Y F(y) + (I - Y F'(X))(X - y) evaluated in interval arithmetic. If K(X) lies in the interior of X, then F
has exactly one zero in X, and it lies in K(X).
The program evaluates K with mpmath interval arithmetic (outward rounding, 90 digits) for the 16 equations in 16 unknowns
(15 free coordinates + t), box radius 1e-40, and finds K(X) strictly inside X. Let z* be the zero; t = D* its last
component. For the 20 pairs not in A or B, the squared distance, evaluated over the whole box K(X), lies in
[1 + 0.19, D*^2 - 0.68]. So at z*: min distance = 1 (pairs A), max distance = D* (pairs B), and ratio = D*.
Hence D(9) <= D*.

## 2. Reduction to a feasibility question
Let Dt = 2.5692369799514063 (a binary64 float). Dt >= D*: Dt is the next float above float(D9_hi), where D9_hi is the
certified upper end of the t-interval, and one ulp (4.4e-16) dominates the conversion error (<= 2.2e-16) and the printing
error (< 1e-80). Numerically Dt - D* ~ 4.7e-16 > 0.
Suppose S has 9 points and ratio(S) < D*. Scale S so its min distance is 1. Then every distance lies in [1, ratio(S)],
a subset of [1, D*) and of [1, Dt].   (*)
We derive a contradiction.

## 3. Normalisation (search coordinates)
Pick a diametral pair a, b of S (|a - b| = d = max distance, so 1 <= d <= Dt). Apply an isometry moving a to (0,0) and
b to (d,0). Call them p0, p1. Every other point q satisfies |q - p0| <= d and |q - p1| <= d   (lens).
**Lemma 3.1 (lens).** If x^2 + y^2 <= d^2 and (x-d)^2 + y^2 <= d^2 then 0 <= x <= d and
y^2 <= min(d^2 - x^2, 2dx - x^2).  Proof: the second inequality gives (x-d)^2 <= d^2, so 0 <= x <= 2d; the first gives
x <= d. Expand the two inequalities for the bound on y^2.  []
**Lemma 3.2 (two mirror cuts, both at once).** The 7 other points can be labelled p2..p8 so that x2 <= x3 <= ... <= x8,
and the normalisation can be chosen so that also
(C1) y2 + ... + y8 >= 0   and   (C2) x2 + ... + x8 <= 7d/2.
Proof. The sums do not depend on the labels. If (C2) fails, use the normalisation with a and b exchanged: the map
(x, y) -> (d - x, y) is an isometry (reflection in the line x = d/2), it sends p0 <-> p1, and it sends the sum of x to
7d - (sum of x) < 7d/2. The sum of y is unchanged. If now (C1) fails, apply (x, y) -> (x, -y). It fixes p0, p1, every x,
and so (C2), and it makes the sum of y non-negative. Finally sort the 7 points by x (any order for ties).  []
Search coordinates: u = (d, x2, y2, ..., x8, y8) in R^15. By Lemma 3.1 and d <= Dt, u lies in the root box
d in [1, Dt], x_k in [0, Dt], y_k in [-Dt, Dt].
Let F = { u in the root box : x2 <= ... <= x8, (C1), (C2), and 1 <= |p_i - p_j| <= min(d, Dt) for all 36 pairs },
where p0 = (0,0), p1 = (d, 0), p_k = (x_k, y_k). By (*) and Lemmas 3.1-3.2, S gives a point u_S of F whose own distances
all lie in [1, D*).

## 4. Local uniqueness around the optimum's copies   [cert_images_n9.py -> certificates/images_n9.json]
An image of the optimum: choose an ordered pair (i0, j0) in B, put it at p0, p1, optionally flip y, and label the other
points by x (every order inside groups whose x-intervals overlap). The program finds 20 distinct images (some pairs give
identical vectors because of the shape's symmetry; with pair 6-7 as axis, points 1, 2, 3 have equal x, giving 6 orders).
Completeness of this list is NOT needed for correctness (Step 6 only uses that each skipped ball is certified); a missing
image could only make the search fail to close.
For an image with exact vector z (enclosed in intervals from Step 1), and the 16 tight constraint functions
f_a(u) = |p_a - p_b| - 1 (pairs in A), f_b(u) = D* - |p_a - p_b| (pairs in B), let G = {grad f_q(z)} in R^15.
**Lemma 4.1 (ball in the hull).** Suppose for each signed unit vector s e_k (k = 1..15) there are convex weights w with
|sum_q w_q g_q - a s e_k| <= eps. Then conv(G) contains the ball of radius gamma = a/sqrt(15) - eps.
Here a > 0 is ONE common value for all 30 directions and eps is the MAXIMUM error over them; the program checks
gamma = a/sqrt(15) - eps > 0.
Proof. Let P be the hull of the 30 points sum_q w_q g_q; P lies in conv(G). If |y| <= gamma and y were not in P, there
would be a unit vector h with h.y > max over P of h.p >= max_k a |h_k| - eps >= a/sqrt(15) - eps = gamma >= |y| >= h.y,
a contradiction (we used max_k |h_k| >= 1/sqrt(15) for a unit h).  []
The program finds weights with scipy, then makes them exact rationals summing to 1, and bounds eps in interval
arithmetic with the TRUE gradients (enclosed). Results per image: gamma >= 0.00607 .. 0.00804.
**Lemma 4.2 (Hessian).** |p_a - p_b| = |L u + c| where L: R^15 -> R^2 has entries in {0, +1, -1}, each output a
difference of at most two inputs, so ||L||^2 <= 2. Hence ||Hess|p_a - p_b||| <= ||L||^2 / |p_a - p_b| <= 2 / |p_a - p_b|,
and on the ball of radius rho around z, |p_a - p_b| >= dmin - sqrt(2) rho (dmin = smallest tight distance at z, = 1).
The program checks dmin - sqrt2 rho > 0, so no pair collides on the ball and every |p_a - p_b| is smooth there.
||L||^2 by pair type: (p_a, p_b) with a, b >= 2: 2;  (p_1, p_k): 2;  (p_0, p_k): 1;  (p_0, p_1): |p_0 - p_1| = d is linear.  []
**Lemma 4.3 (local uniqueness).** Let H = 2/(dmin - sqrt2 rho) with rho H < 2 gamma. If |v - z| <= rho and v != z,
then v has some distance < 1 or > D*.
Proof. Let w = v - z. Since -gamma w/|w| is in conv(G), some q has g_q . w <= -gamma |w|. By Taylor with Lemma 4.2,
f_q(v) <= f_q(z) + g_q . w + (H/2)|w|^2 <= |w| (-gamma + H rho / 2) < 0, and f_q(z) = 0. (For f_a = d - 1 the
Hessian is positive semidefinite with norm <= H; for f_b = D* - d it is negative semidefinite, so the remainder is <= 0;
either way it is <= (H/2)|w|^2.) So pair q is shorter than 1
or longer than D*.  []
The program checks rho H < 2 gamma strictly, in intervals, per image, and then sets the skip radius
r = rho - delta, where delta bounds |c - z| for the float centre c the search uses (rounded down to a float).
Smallest r over the 20 images: 0.0030205312.
**Corollary 4.4.** If |u - c| <= r for some image, and all distances of u lie in [1, D*], then u = z, so ratio = D*.

## 5. Box rules (each removes or shrinks a box only if it loses no point of F)   [verify_d9.py]
A box is a product of 15 intervals. Each rule is a necessary condition for u in F.
- R1 sorted x: drop if lo(x_k) > hi(x_{k+1}).
- R2 cuts: drop if (upper bound of the sum of y) < 0, or (lower bound of the sum of x) > (upper bound of 7 hi(d)) / 2.
- R3 lens: by Lemma 3.1 with d <= hi(d) = D and x >= 0: min(d^2 - x^2, 2dx - x^2) <= min(D^2 - x^2, 2Dx - x^2). The first
  term decreases in x and the second increases on [0, D], and they cross at D/2, so the maximum over the box's x-interval
  is at clamp(D/2). Shrink y to [-ym, ym], ym = sqrt of an upper bound of that value.
- R4 pair bounds: |p_i - p_j|^2 >= gx^2 + gy^2 (gx, gy = gaps between the coordinate intervals); drop if > min(D, Dt)^2.
  |p_i - p_j|^2 <= mx^2 + my^2 (largest coordinate spreads); drop if < 1.
- R5 HC4 (box consistency, Benhamou et al. 1999), per pair and axis: with dy in [dlo, dhi],
  dx^2 = |p_i - p_j|^2 - dy^2 <= U - min dy^2, so |dx| <= s;  dx^2 >= 1 - max dy^2 = a^2, so |dx| >= a when a^2 > 0.
  Each coordinate is intersected with [other - s, other + s]; if one side of {|dx| >= a} is impossible, the other side is
  kept; the box is dropped if empty. All coordinates stay supersets of the feasible part of the box.
- Split: widest coordinate at any float m into [lo, m] and [m, hi]; the children cover the parent.
- Ball skip: drop a box if, for some image, sum over coordinates of max(|lo - c|, |hi - c|)^2 <= r^2, i.e. the whole box
  lies in that image's ball of radius r.
**Rounding.** IEEE 754 binary64 +, -, *, sqrt are correctly rounded (error <= half an ulp of the result). Each computed
lower bound is then moved down one float and each upper bound up one float (numpy nextafter), so it is a true bound.
All bounds are built from true bounds by monotone operations, so every inequality the program uses implies the exact
one. A non-finite value would break this (comparisons with NaN are False), so the program asserts all bounds are finite
at every step (version v2 run).

## 6. Conclusion
The search starts from the root box, split into 2^8 = 256 sub-boxes, and applies R1-R5, the ball skip and splitting
until no box is left. Result (certificates/n9_rigorous_search_v3_2026-12-02.txt: NaN guard + built-in interface check, python 3.12.10, numpy 2.5.3): all 256 closed, 52,504,440 boxes,
6,634 ball skips. Hence every point of F lies in some skipped ball.
Now u_S (Step 3) is in F, so it lies in a ball of Corollary 4.4; its distances are in [1, D*) by (*), so u_S equals
an image z of the optimum and ratio(S) = D*, contradicting ratio(S) < D*. Therefore D(9) >= D*, and with Step 1, D(9) = D*.  []

**Corollary (uniqueness).** Every 9-point set with ratio exactly D* is similar to the optimum of Step 1.
Proof. Run the same argument with ratio(S) = D*: after scaling all distances lie in [1, D*], a subset of [1, Dt], so u_S
is in F, hence in some skipped ball, and Corollary 4.4 (which allows distances in [1, D*]) gives u_S = z, an image of
the optimum.  []

## 6b. Self-review 2026-12-01 (review_d9.py) and an outside AI audit
Rounding audit (requested by a second AI reviewer): every single +, -, *, sqrt is rounded outward on its own, including
each addition inside the 7-term and 15-term sums (verify_d9.py lines 55, 104, 106), 7*hi(d) rounded up (107),
lens 2Dx - x^2 as up(up(2Dx) - dn(x^2)) (114), HC4 s, a, interval ends and one-side tests (76-86). x_lo > D in R3
gives ym = 0 (a superset of the empty feasible set; R4 then drops the box), so it is sound.
Interface check now inside verify_d9.py: all 20 centres read with the search's own layout have 11 unit + 5 diameter
distances, sorted x, x >= 0.
Self-review tests (review_d9.py, certificates/n9_self_review_2026-12-01.txt):
- T1 trace: 240 real 9-point sets (the optimum perturbed by noise 0.0005-0.06, random rotations/reflections, min distance
  just above 1, each searched at a level Dt just above its own ratio), normalised by Lemma 3.2 written separately, then
  followed down the search tree: none was ever thrown away or cut out by R1-R5 (240/240 reached a tiny box).
  The 8 copies of the optimum inside the cuts survive every rule and end in a ball skip; the 12 outside the cuts are
  dropped by R2 as they should be (first run of this test wrongly expected them to survive; corrected).
- T2: all 20 centres read with the search layout: 11 unit + 5 diameter distances, 20 strictly inside, sorted x,
  cut status matches the certificate file.
- T3: 11,432 random +, -, *, sqrt results: the down/up rounded values bracket the exact (fraction) result every time.
Note: the 12 copies on pair 6-7 lie exactly ON the cut sum x = 7d/2; the cut is non-strict and the code keeps them.

## 6c. Independent second checks (2026-12-02)
- Program 2 (verify2_d9.py), written from this document only: different rounding (relative widening by 2^-50 instead
  of nextafter), 18-coordinate interval storage with fixed coordinates as [0,0], a stronger two-sided projection
  instead of one-sided HC4, lens also bounds x <= d, different root tree (7 widest-coordinate bisections).
  Result: ALL 128 pieces CLOSED, 53,392,184 boxes, 6,800 ball skips, 296 s (certificates/n9_program2_search_2026-12-02.txt).
  Controls: no-ball run FAILS at the optimum; trace test (review2_d9.py): 240/240 real sets never dropped, 8 in-cut
  optimum copies end in a ball, 12 outside the cuts dropped by R2.
- Certificate re-check (recheck_certs_n9.py), independent of Steps 1 and 4 code: own Krawczyk test in search
  coordinates for each of the 20 images; EXACT inradius of the gradient simplex via a rigorously enclosed inverse
  (Neumann bound); all 20 stored radii PASS, each could be at least 3.4x larger
  (certificates/n9_cert_recheck_2026-12-02.txt).

## 7. Controls and what a reviewer should check
- Control A: with Dt = 2.55 the same search closes with ZERO ball skips (47.4M boxes): no 9 points have ratio <= 2.55.
- Control B: near two images with radius 0 the search FAILS (cannot discard the optimum); with the certified r it closes.
- Trusted components: mpmath interval arithmetic; IEEE-correct numpy +, -, *, sqrt, nextafter (x86-64); the programs'
  correctness (about 130 lines of search rules + 110 lines of local certificate + 100 lines Krawczyk).
- Weakest points for review: (i) code matches Section 5 exactly; (ii) the coordinate conventions in cert_images_n9.py
  equal those in verify_d9.py (labels [i0, j0] + x-sorted rest; u = (d, x2, y2, ..., x8, y8)); (iii) an independent
  re-implementation by another person, ideally in exact or a different interval library.
