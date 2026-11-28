# RESULT-T: the high-spin tail of the Page instanton, certified (BAR-T, boss B5, proof track)

## In plain words
- Every U(2) cell with spin j >= 3/2 provably has **no** downhill direction (no negative TT eigenvalue of L = Delta_L - 2Lambda).
  For j >= 4 this comes from one closed-form inequality that grows like j^2. For j = 3/2 ... 4 it comes from a computer-checked
  interval certificate for each cell.
- Four low cells are **not** settled by this bound: (0,0) (it really has the one negative mode), (1/2, +-1/2) and (1, 0).
  B4 says all three of the last are positive (4.458, 4.458, 2.525). They still need their own certificate.
- Scalars: every scalar cell except (0,0) has eigenvalue >= 1.6. The bound is >= 1.0716 j(j+1) in every cell. For the two cells
  (1/2, +-1/2) it needed one sharpening step (a Legendre/Hardy inequality), which gives 2.2866. (0,0) uses BAR-C seat A's enclosure of lambda_1.
- Scorer (verdict_T.py, sealed): T-ctrl PASS, T-null PASS, T1 HOLDS (J0 = 2 as an int; the sharp value is 3/2), T2 HOLDS (J_S = 0).
- **Disclosure on T-null:** it passes the sealed rule, but the pass is vacuous (see Controls below). The sign-flip null is the one with teeth.

## The bound
- Weak form (v5 seat-A conventions, kappa = 0): Q(h) = int [ |nabla_0 h|^2 + sum_{i=1..3} |T_i h|^2 + <h, P h> ] dvol, with P = -2Rm on an Einstein metric.
- Drop |nabla_0 h|^2 >= 0. This is pointwise, with no integration by parts and no boundary term: the bolts are interior points
  of a closed manifold, and the trial and eigen-functions are smooth there.
- What is left is Q(h) >= int <h, A_cell(x) h> dvol, so every trace-free eigenvalue in the cell (TT included) is >= inf_x lambda_min(A_cell(x)).
- In the helicity basis (n+-, m+- of the 0-1 and 2-3 planes) with J_1 diagonal, k = q - s_tau:
  - T_1 = W1/a1 is exactly diagonal, with W1 = i(2q + nu_tau(x)) and nu_tau = -(g01 n01_tau + (a1 G_123 + 2) s_tau).
  - T_2 and T_3 carry the Casimir: 4(j(j+1) - k^2)/b^2, plus cross and connection terms that are a1 times rational functions of x.
  - Rm has every component rational in x, with denominator (1 - nu^2 x^2)^3, so no poles on [-1, 1] (sym.py).
- Certification (cert.py): for each cell, lam = (float minimum) - delta. Then M_lam(x) = D A D - lam D^2 > 0 is proved by interval
  Cholesky (python-flint Arb, 128 bits) on a cover of [-1, 1] by 96 pieces, bisected adaptively. Bolts are included.
  - D = 1 on the components that are regular at the bolt and a1 elsewhere. This makes every entry bounded up to x = +-1: the 1/a1 pieces
    cancel exactly, and (1 -+ x)/a1 = sqrt(1 -+ x)/sqrt(KU(1 +- x)) is enclosed by monotone endpoint evaluation.
  - nu is an Arb ball containing the true root of nu^4 + 4nu^3 - 6nu^2 + 12nu - 3 (nuball.py, radius 5e-26). So the statements are
    about the real Page metric, not the 20-digit decimal.
  - All 81 cells with j <= 4 certified at the first margin tried (delta = 1e-4 x max(1,|f|)). There were 0 failures (cert.log).

## T1: the tail proof (all j >= 4, all q)
- Use |u + v|^2 >= (1 - eps)|u|^2 + (1 - 1/eps)|v|^2 with eps = 1/2 on T_2 and T_3. Then:
  - Casimir: C - k^2 >= C - (|q| + 2)^2, using b^2 <= b_max^2 = K/nu (x = 0).
  - Connection terms: <= sigma23.
  - T_1 term: |W1| >= 2|q| - beta, and a1^2 = KU(1-x^2) <= K.
  - Curvature: P >= -p.
- Minimizing over real |q| gives, for every cell (j, q):
  - **mu_min(j, q) >= f_tail(j) = alpha j(j+1) - c0**
  - alpha = 2nu/K = 0.535788318094 (+-1e-13)
  - c0 = alpha gamma (2 + beta/2)^2/(gamma - alpha) + sigma23 + p = 8.69855067678 (+-3e-12), where gamma = 4/K.
- The constants are certified by interval Cholesky / Arb over all of [-1, 1]: beta <= 2.0002 (the true sup is 2, at the bolts),
  sigma23 <= 0.429503, p <= 2.656034 (= sup lambda_max(2Rm) on trace-free tensors).
- f_tail(4) = 2.0172 > 0 and f_tail increases in j, so every cell with j >= 4 is positive. The bound grows like 0.536 j^2.
  The pointwise cell bounds themselves grow faster: 15.84 at j = 4 against f_tail(4) = 2.02.
- The cells 3/2 <= j <= 7/2 come from the certified cell values in results/T.json. The minimum over q is 2.1637, 3.0398, 5.9646,
  8.3676 and 12.4352 for j = 3/2, 2, 5/2, 3, 7/2, all > 0. Together with the tail, this covers every j >= 3/2.

## T2: scalars
- Pointwise, the scalar cell is 1-dimensional: f_S = min_x [4q^2/a1^2 + 4(j(j+1) - q^2)/b^2] >= 4 nu j(j+1)/K = 1.07157663619 j(j+1).
  This is >= 2.1431 for every j >= 1.
- (1/2, +-1/2): the pointwise bound is only 1.53845 < 1.6. The sharpening keeps the radial term:
  - The weights are smooth: dvol = K b^2 dx and |u'|^2/F^2 = U(1-x^2)u'^2/K.
  - Use the Legendre inequality int[(1-x^2)u'^2 + l^2 u^2/(1-x^2)] >= l(l+1) int u^2 (ground state (1-x^2)^{l/2}; the boundary term
    vanishes because u^2/(1-x^2) is integrable).
  - With m1 = inf b^2 U >= 3.435393 and m2 = inf b^2/U >= 3.436486 (Arb), this gives
    lambda >= nu[4q^2 m2 + 2|q| sqrt(m1 m2) + 4K(j(j+1) - q^2)]/K^2 = **2.2866** >= 1.6. B4 has 2.4577.
- Every other cell already had f_S >= 2.14. (0,0): our bound is 0 (the constants), and lambda_1 is the BAR-C seat-A enclosure
  [1.88300372600133, 1.88300372601225]. So kappa = 1 is fixed for the penalty route, given BAR-C.

## Controls
- **T-ctrl (sealed):** f_tt <= B4 lowest_tt and f_s <= B4 lowest_scalar in all 81 cells, against both seats. There were 0 violations
  (verdict_T.py and my own replay in make_T.py).
- Instrument controls (check1.py):
  - frame data vs the copied geom.py: G to 4e-16, Rm to 4e-14
  - A_cell spectra vs an independent assembly from spec.py's own T_A, P and cell basis: rel diff 2e-15
  - the congruence form agrees with lambda_min(A) at interior and near-bolt points
  - the Arb balls contain the float values
- **T-null (sealed): curvature doubled.** The rule is met: the doubled bound is negative in the B4-positive cells (1/2, +-1/2)
  (-3.24) and (1, 0) (-2.98).
  - But the honest bound is already negative in exactly those cells. In every cell where the honest bound is > 0, the doubled bound
    stays > 0. It never exceeds a B4 eigenvalue.
  - Reason: -2Rm on trace-free tensors is not sign-definite, and the bound wastes the radial energy (1-6 units), which hides an error of this size.
  - So the sealed null did not demonstrate that T-ctrl can fail. I report null_caught = true because that is what the sealed rule says,
    and I flag it here for the referee.
- **Extra null (unsealed, labelled):** curvature sign flipped (+2Rm). This gives f(0,0) = -1.5830 > B4's -1.6299, so T-ctrl would fire.
  This is the null with teeth, and it shows T-ctrl can catch a wrong-sign curvature term.

## T3: the wasted gap per j (B4 lowest TT over q, against our certified min over q)
| j | B4 | bound | waste |
|---|---|---|---|
| 0 | -1.6299 | -2.6560 | 1.03 |
| 1/2 | 4.4583 | -1.3280 | 5.79 |
| 1 | 2.5251 | -0.3280 | 2.85 |
| 3/2 | 3.6191 | 2.1637 | 1.46 |
| 2 | 3.5909 | 3.0398 | 0.55 |
| 5/2 | 7.0481 | 5.9646 | 1.08 |
| 3 | 9.2612 | 8.3676 | 0.89 |

- j = 7/2 and 4: B4's JSON lists no TT below its cutoff. NOTES-A gives 13.755 and 17.046, so the waste is about 1.3 and 1.2.
- Where the bound is worst (j = 1/2, 1), the minimum sits at the bolt. There the regular (e = 0) components have no angular energy,
  so the dropped radial term is all that is missing.
- **Low cells still needing a certificate:** (0,0) (the negative mode itself: count = 1 needs its own certificate), (1/2, -1/2),
  (1/2, +1/2) and (1, 0).
  - For these three, a Hardy-type step will not help: the deficient components are regular at the bolt.
  - Suggested next step: a validated Rayleigh-Ritz upper bound plus a Lehmann/Temple-type lower bound on the cell ODE.

## Files
- seat/sym.py: exact frame data. seat/cellop.py: cell operator, float + Arb. seat/check1.py: controls. seat/cert.py: certification.
- seat/make_T.py writes results/T.json. seat/cert.log and seat/cert_out.json hold the raw results. seat/verdict_run.log holds the scorer output.
- Copies of geom.py, spec.py and nuball.py were made unedited (sha256 identical to the sources). seat/SHA256SUMS.txt lists the hashes.
- Run: 785 s, peak 4.0 GB under memcap 6. The probe was j <= 1/2 (cert_probe_j0.5.log).
