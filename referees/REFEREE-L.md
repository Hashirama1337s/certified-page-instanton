# REFEREE-L: hostile referee on BAR-L / RESULT-L (PAGE boss B5b, the low cells)

Referee seat. NOT blind: I read RESULT-L and the B4 targets before writing my own code. Scripts and logs in referee/:
ref_struct.py (+ .log), ref_indep_10.py (my own certificate; logs ind_*.log), ref_teeth.py (ref_teeth_N2.log).
All Python under memcap (peak 0.82 GB). Each run took 1.5-2.5 min.

## In plain words
I found no error that breaks the proof. I derived the Riccati identity myself and it matches the seat's signs, jump terms
and count. I wrote my own certificate (my own Riccati solve, fit, Hardy part, interval arithmetic, positivity test and jump).
It independently certifies cell (1,0) at 0.1, cell (1/2,+1/2) at 0.3 and cell (0,0) at -1.65. When the threshold is pushed
past a true eigenvalue, it correctly reports one more direction. Two of the three "assumptions" can be closed with short
standard arguments given below. The fixes are wording plus one better citation.

## Sources
- Page, arXiv:0912.4922v1. OPENED (the lab's local text copy, sources/0912.4922v1.txt, p.5). The quote: "For S4, CP2, and
  CP2#CP2bar, n = 1 and so (psi,theta,phi) are Euler angles on S3 with the identification ... for all pairs of integers j,k
  either both even or both odd."
- Berger-Ebin, Lichnerowicz, Obata, Bochner, and the fact that a codimension-2 set has zero H^1 capacity: NOT OPENED. These are
  textbook facts, cited from memory. Before release, check them against Besse, *Einstein Manifolds*, ch. 1 and ch. 12.

## 1. Identity and counting bound (A6): CORRECT
- Take S Hermitian. Then p|Y'+SY/p|^2 = p|Y'|^2 + (Y*SY)' - Y*S'Y + Y*S^2Y/p.
- So on each piece, Q - mu0||Y||^2 = int [p|Y'+SY/p|^2 + Y*GY] - [Y*SY]. Here G = w(A-mu0) + S' - S^2/p.
- Summing over the pieces gives the interior terms +Y(c)*(S(c+)-S(c-))Y(c), which is J_c as stated, and the bolt terms
  Y*S(0)Y - Y*S(pi)Y.
- Count. Strict positivity G > 0 (the code certifies G/w - mu0 > 0 with eps = 0 and strict Cholesky) is enough by itself.
  Suppose N > sum k_c. Then some Y != 0 in the span of the eigenvectors with eigenvalue <= mu0 has Y(c) orthogonal to every
  nonpositive eigenspace of J_c. That forces 0 >= int Y*GY > 0, a contradiction. Unique continuation is not needed.
- The certified S is piecewise polynomial, so it has no poles. Every restart is a cut with an explicit jump.
  - ref_struct: every stored certificate tiles [0, pi/2] and [pi/2, pi] exactly, and the bolt ends are exactly 0 and pi.
  - Every interior cut has a listed jump. In particular, the two restarts of (0,0) at mu0 = 0 are the only cuts.
- I checked the Hardy cancellation by hand.
  - Given a1^2 = KU(1-x^2), W1_a = i ImW_a and S_H = -s x ImW b^2, the singular terms reduce to
    c1 ImW^2/(1-x^2) - c1 x^2 ImW^2/(1-x^2) = c1 ImW^2, which is bounded.
  - Every other term matches halfdata.Half.pieces term by term.
  - In the code, W1 = i*imw_expr holds exactly. ref_struct also confirms in exact sympy that the bolt charges are integers that
    do not depend on nu, and that the kernel sets equal the seat's float ones.
- Cosmetic fix: the comment in build.py writes the Riccati equation with the wrong sign (S' = V - mu'w - S^2/p). The code is
  right: S' = -(V - mu'w) + S^2/p, so G = (mu' - mu0)w. Construction only, no effect on the proof.

## 2. Code (A7): CORRECT
- The cover is complete. Leaves share their endpoints, the hull is taken by ball union, cos is monotone on [0, pi], and the
  x-balls are clipped to [-1, 1]. pi/2 and pi enter as Arb balls.
- The mean-value Chebyshev form is valid.
- Symmetrising to the Hermitian part is exactly right for a quadratic form.
- nu enters only through _coef_arb on the certified ball. The float nu is used only for integer signs and charges, and those
  are now checked exactly.
- The jump inertia test is rigorous: if U+*JU+ > 0 on a subspace of dimension d-k, then J has at most k eigenvalues <= 0.
- The S_H sign is chosen in floats. That is harmless, because any S is admissible and the same sign is used in G and in J.
- Teeth (ref_teeth N2): scaling the stored (1,0) M by 0.7 makes the seat's certifier FAIL on both halves. It does not pass
  vacuously.
- Units fix: mu0 is a binary float. The certified statements are therefore N(<= 0.299999999999999988898) = 0, and so on.
  - "No eigenvalue <= 0.3" overclaims by 1.1e-17.
  - Fix: state "no eigenvalue below 0.29", or pass mu0 as an exact rational.
  - The (0,0) bounds are unaffected (I checked the rounding direction of each one).

## 3. Independent spot check: CORRECT
My certificate (ref_indep_10.py) shares only cellop.py with the seat. REFEREE-T re-derived that file independently.

| run | result | expected |
|---|---|---|
| (1,0), mu' 0.17, mu0 0.1 | CERTIFIED count 0 (537+537 leaves; jump at pi/2 PD, min eig 0.234) | 0 (truth 0.2009) |
| (1,0), mu' 0.25, mu0 0.22 (teeth) | count <= 1, jump eig -0.385 | must rise to 1: it does |
| (1/2,+1/2), mu' 0.4, mu0 0.3 | CERTIFIED count 0 | 0 (truth 0.4577) |
| (0,0), mu' -1.636, mu0 -1.65 | CERTIFIED count 0 | 0 |
| (0,0), mu' -1.60, mu0 -1.62 (teeth) | count <= 1, jump eig -0.280 | 1 (truth -1.6299) |

- The controls are not trivially built in. The upper counts come from certified jump inertias, and the lower counts come
  from rigorous Rayleigh-Ritz (rr.py: K and M enclosed piecewise, margin about 3e-3 at b = -1.625). The two sides are
  independent, so a disagreement would expose a bug.
- What the controls cannot catch: a certifier that passes too easily, when the builder happens to produce the right number of
  jumps. The N2 null and my teeth runs cover that gap. Seal such a null next time.
- I did not replicate the (0,0) restart certificates at -0.35 and 0.

## 4. Assumptions A3-A5
- **A3 (cell content): CITED + STANDARD.**
  - Page p.5 (quoted above) gives orbits S3 = SU(2), so every j occurs (Peter-Weyl).
  - The q labels and the cell matrices were re-derived by REFEREE-T, which diagonalised q itself.
  - The low-cell list (0,0..+-2), (1/2,+-1/2..+-5/2), (1,0..+-3) is complete.
- **A4 (cell form): covered.**
  - The angular part A is REFEREE-T item 2, with omega(E0) = 0.
  - The radial weights follow from Page eq. 26: F a1 = K gives w = K b^2 sin chi, and |nabla_0 h|^2 = (U/K)|Y'|^2 gives
    p = U b^2 sin chi.
  - What remains is the Weitzenböck form of Delta_L. That is standard; write it up.
- **A5 (bolt condition): provable from A4, so it is not a separate assumption.**
  - A smooth eigentensor has finite Q. The singular term w|W1_a|^2/a1^2 is about ImW(e)^2 b^2/(U chi) near the bolt, so
    int |Y_a|^2/chi < infinity.
  - Also int |Y_a||Y_a'| <= (int |Y_a|^2/chi)^(1/2) (int chi|Y'|^2)^(1/2) < infinity, so |Y_a|^2 has a limit, and that limit
    must be 0.
  - So Y*SY tends to 0 at both bolts.
  - The Rayleigh-Ritz trial tensors need only finite energy plus boundedness. A codimension-2 set has zero capacity, which
    puts them in H^1.

## 5. Verdicts
- **(a) L1: CORRECT WITH FIXES.** The wording "<= 0.3" should become a float-safe bound, and (1/2,-1/2) is certified by the
  seat only. My (1/2,+1/2) run agrees.
- **(b) L2: CORRECT.** Reproduced independently at 0.1 (margin 0.07). The wording fix is the same as for L1.
- **(c) L3: CORRECT WITH FIXES.**
  - The counts check out: 0 below -1.65, at least 1 below -1.625, at most 1 at or below -0.35, at least 2 below -0.11, at most
    2 at or below 0.
  - The sentence "gauge eigenvalues >= lambda_1 - 2" needs lambda_1 to be the lowest nonzero invariant eigenvalue. REFEREE-T
    marked that NOT CHECKED.
  - Fix: use Lichnerowicz instead. Ric = g on a 4-manifold gives lambda >= 4/3, so the exact-gauge eigenvalues are >= -2/3,
    which is above -1.625. Then only the existence of lambda_1 in its enclosure is needed (plus Obata: Hess_0 u_1 != 0).
  - Also write (-1.65, -1.625), not [-1.65, -1.625).
- **(d) N_TT(Page) = 1: CORRECT WITH FIXES as a computer-assisted proof draft.**
  - The scoring matches the seal: BAR-L sealed 20:22:54Z (ledger id fc1fe80164), hashes verified, and verdict_L.py re-run
    gives the same output.
  - The L-null enclosure [-2, -2] is hard-coded, but it is justified by the exact symbolic eigenvector.

**Before "theorem (computer-assisted)" is honest:**
1. Write A3-A5 as above (short).
2. Apply the L3 Lichnerowicz fix.
3. Make the float-mu0 wording exact.
4. Open the cited textbook facts.
5. Get a blind replication of the (0,0) restart certificates (mu0 = -0.35 and 0).

## Blocks release
Nothing in the mathematics. The wording fixes in 5(a)-(c) and the unopened citations block the word "theorem".

## Single next strike
A blind seat certifies (0,0) at mu0 = 0 with restarts, from the written spec, and an exact-rational mu0 run replaces the
float thresholds in L1, L2 and L-ctrl.
