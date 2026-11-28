# REFEREE-M: hostile referee on RESULT-M ("two slips in HKSW's printed master equation")

Seat: referee B3c. I did not read v6_master/seat/ scripts. I read RESULT-M.md and BAR-M.md (so I saw the target numbers), the HKSW
TeX source (sources/hksw_tex/x/SpectrumPage.tex), and PRIOR-ART-B1.md. My own code is in v6_master/referee/: derive_R.py,
reduce_R.py, spec_R.py, solver_R.py, check_R.py, with logs reduce_R.log, spec_R.log, check_R.log and spec_R.json.
sha256 (first 16 hex): derive_R b19f93e29f596b4d, reduce_R b4e1b7b98db92a4c, spec_R 3c8200b8499feeeb, solver_R 4bdc235d6f8a175a,
check_R 37e87f23443490e5. Every run was under memcap 6 GB, peaking at 0.45 GB. The longest run took about 5 minutes.

## In plain words
I derived the equation again from scratch. I used plain coordinates and a different method from the seat's frame engine. I get
exactly the same corrected equation, and the same two slips in HKSW's print. I solved all four versions with my own solver, and
every number in the claim comes back to about 1e-12. HKSW's second listed eigenvalue comes back too. The solutions of the corrected
equation are true eigentensors of the full operator. The printed equation's solutions are not. Two parts of the claim are worded
too strongly. x = 0 is a singular point of the TRUE equation as well, so the F slip does not create it. And the idea that HKSW
introduced the F slip while copying Young is only one of at least two stories that fit the evidence.

## Source (OPENED: HKSW TeX source)
- l.585-595: (3.6) "D(x) = E^2/2 + 3E B'/(2B) - (B'/B)^2 + (2b+12cx^2)/W + 3E omega/2"; (3.9) "F(x) = 2x(3 + nu^2 + x^2)/(B W) [(-1+2nu^2-nu^4)/(3+6nu^2-nu^4)^2]".
- l.685: "...a somewhat different answer than that quoted by Young, who reported -5.75 < lambda~_0 < -5.74".
- l.696 (commented out): "Young says this means that h_00 ~ 1/(1+x) as x -> -1". l.726 (commented out): with h_00 = u/(1-x^2) they found
  "lambda~_0(N=300) ~ -6.67119 and lambda~_0(N=302) ~ -6.20132", i.e. no convergence.
- Young 1983 (PRD 28, 2436): NOT OPENED.

## 1. Slip (i) in F: CORRECT
reduce_R.log, sympy, exact, with nu kept symbolic (the quartic is not used):
F_true = A'/A - B'/B = 2x(1-nu^2)^2(3+nu^2x^2) / [(1-x^2)(1-nu^2x^2)(3-nu^2-nu^2(1+nu^2)x^2)].
F_printed/F_true = (3+nu^2+x^2)/(3+nu^2x^2), and F_corrected - F_true = 0. W_printed = A B and E_printed = W'/W, both exact.

## 2. Corrected C and D: CORRECT (independent derivation plus full-tensor check)
- The derivation is my own. It works in the coordinate basis (x, theta, psi, phi) with A(x) and B(x) left as generic functions.
  The Lichnerowicz form is L h = -nabla^2 h - 2 R_acbd h^cd. The tensor is h = p dx^2 + q sigma3^2 + r(dtheta^2 + sin^2 dphi^2).
- Positive control: Ric - g = 2e-41 at two points. Null: nu*1.01 gives 2e-3.
- Trace and div_x give r and q algebraically: no r' term appears, and L_xx has no q' or r'. Collecting the result gives an ODE for
  y = h_xx. In it, C = 2A'/A + B'/B - 2F'/F exactly. D is D_claim plus S mu/A, so lambda~ = S mu, consistent with (3.5).
  alpha drops out.
- With F_true, C_printed - C_mine = 0. D_printed - D_mine = -(3/2)E B'/B, and after the change 3/2 -> 3 the difference is 0.
  The printed C matching mine identically shows that HKSW's h_00 is the coordinate component h_xx.
- Full-tensor check (check_R.log). I built q and r from the both-fixed eigenfunction and tested the theta-theta and psi-psi
  eigen-equations, which the reduction never used. The relative residual is at most 1.7e-13 at 4 points. The same test on the
  printed-equation eigenfunction (the null) fails, with residuals 0.3 to 9. So every solution of the corrected ODE is a true
  TT eigentensor at mu = -1.629900917873. This matches the FEM value -1.62990091787 in v4_tension/referee/fem_out_1793974183.json.
- Fix (wording only): "exactly two slips" is the minimal-edit description, not a uniqueness statement. The D discrepancy
  (3/2)E B'/B = (3/2)(A'B'/(AB) + (B'/B)^2) could also be "repaired" in other terms. Say "two minimal one-symbol edits".

## 3. Four eigenvalues and lambda~_1: CORRECT
Method: Chebyshev-Gauss collocation (even N, so no node at x = 0 or +-1). y = (1-x^2)^s u with s the less singular bolt exponent,
taken from the variant's own indicial equation. Coefficients are evaluated at 50 digits. N = 24, 32, 40 and 48 agree to about
2e-12 (spec_R.log):

| variant | mine (N=32..48) | claimed | mu = lambda~/S |
|---|---|---|---|
| printed | -6.441420275798 | -6.44142027579817 (Table 2) | -1.989279305425 |
| printed, lambda~_1 | 12.732772250424 | 12.7327722504243 (Table 2) | |
| F fixed | -5.747354784568 | -5.747354784568 | -1.774933701630 |
| D fixed | -6.000970412012 | -6.00097041201 | -1.853256850501 |
| both | -5.277728869595 | -5.2777288695952 | -1.629900917873 |

Extra controls. Printed N = 3 gives 55.32810971116 against Table 2's 55.3281097111635. The printed odd levels (29.93611775 at
N = 48) creep slowly toward Table 2's 29.9361177572983, as expected from the non-analytic x^2.948 branch. Both-fixed odd levels
converge spectrally: 30.2680139237 / S = 9.3475555, the reference mu2.

## 4. Exponents: CORRECT WITH FIXES
Indicial exponents for y (spec_R.log, 1e-30 offsets, 50 digits):
- printed and D-fixed: bolts -0.862627774774, -1.892235478902 (= -p-, -p+); x = 0: 0, 2.948459500159.
- F-fixed and both-fixed: bolts -1, -2; x = 0: 0, 3.

So the F slip alone creates p+-, and the D change moves no exponent. **Wrong as worded:** "the extra singular point at x = 0".
F_true also vanishes at x = 0, so the true equation has C ~ -2/x and a regular singular point there with exponents 0 and 3. That
point is apparent (log-free): the odd levels converge spectrally in polynomials. Fix: "the F slip turns the true equation's
apparent singularity at x = 0 (exponents 0, 3) into a genuine branch point (exponents 0, 2.948)."

## 5. "Young had the D slip with a correct F; HKSW added the F slip when copying": PARTLY SUPPORTED; overclaimed as worded
Supported:
- HKSW's computation used the slipped F. The printed equation reproduces Table 2 to all 15 digits, and their (3.13) p+- follow
  only from that F. Their commented draft (l.726) also shows the ansatz u/(1-x^2) failing to converge, which happens with the
  slipped F and not with the true one.
- Young's working equation had integer bolt behaviour h_00 ~ 1/(1+x) (l.696/597), which needs the true F. That is independent
  evidence for "Young's F was correct".
- The F-fixed, D-slip value lands inside Young's 0.01-wide window. The variant came out of the derivation, not from fitting Young.
  It is one of two single-fix variants, so the chance of a coincidental hit is roughly 1-2% for a value spread over about 1.3 in
  lambda~. That is good evidence, not proof.

Not supported: who introduced the F slip. An alternative fits both published numbers equally well. Young's typeset paper may
carry the (3+nu^2+x^2) typo while his own computation used the right F, and HKSW then coded the printed text faithfully. Likewise,
the D slip may be in Young's computation, in his typesetting, or in both. Two further caveats: Young's lambda~ normalisation is
taken from HKSW's paraphrase, and a crude 1983 shoot of the correct equation landing near -5.747 is not excluded (only by the ~1%
coincidence argument). Fix: replace "evidently" and "HKSW added the F slip when they copied it" with "HKSW's computation used an
F with a one-symbol slip. Young's computation is consistent with the true F and a D slip (number match plus his stated 1/(1+x)
behaviour). Where the F slip entered (Young's typesetting or HKSW's transcription) is undetermined until Young 1983 is read."

## Bar scoring (spot check)
M3 is scored FAILED by its letter, and that is honest. M1 and M2 are consistent with my numbers. I did not check M4 (the Rayleigh
quotient -1.274).

## What blocks release
No numbers block release. Two wording fixes do: the x = 0 sentence (item 4), and the Young-vs-HKSW origin story (item 5), which
must be labelled inference with the alternative stated.

## Single next strike
Fetch Young 1983, Phys. Rev. D 28, 2436 (DOI presumably 10.1103/PhysRevD.28.2436, from the standard pattern, not checked against a registry), and read his printed F and D. That one page settles item 5.
