# REFEREE-T: hostile referee on BAR-T / RESULT-T (PAGE boss B5a, high-spin tail)

Referee: hostile-referee seat. Scripts: referee/ref_indep.py, referee/ref_tail_sound.py (log: referee/ref_tail_sound.log).
All Python ran under memcap 6 GB. Peak use was 0.45 GB, and each run took a few minutes.

## In plain words
I found no error in the proof. Dropping the radial energy is legitimate. I rebuilt the cell matrix from scratch with a different
connection, a different curvature route, a different tensor basis and a different spin representation, and it matches the seat's
matrix to 4e-13 in 12 cells, (4, +-6) included. The closed-form tail recomputes to the last digit, and the inequality chain holds
for every q, including the extreme ones. The certified bounds never exceed any of B4's computed eigenvalues. Two new nulls that
mimic real convention slips are caught by the soundness control, so the control does have teeth. What remains are labelling fixes,
not math fixes.

## Sources
- Page, "Some Gravitational Instantons", arXiv:0912.4922. OPENED (PDF text). Eq (12): "The Einstein metric may be obtained [7] from (6)
  by setting M = 0, ... and ν4 + 4ν3 −6ν2 + 12ν −3 = 0". Eq (13) gives U = 1 − 2ν² sin²χ/((3+ν²)(1−ν² cos²χ)), and eq (26) is the
  ω-form. geom.py, sym.py and nuball.py transcribe these exactly (x = cos χ). My own curvature gives Ric = g at the quartic root,
  and Ric − g = 8.5e-3 at ν×1.01 (null).

## Verdicts

**1. Dropping |∇₀h|², no boundary terms: CORRECT.**
- In the orthonormal frame, |∇h|² = Σ_A |∇_A h|² holds pointwise off the bolts. The radial and angular parts sit in different A slots,
  so there is no radial/angular cross term to bound.
- E_i = ξ_i/a_i contains no ∂_x, so T_i has no x-derivative. My independent connection gives ω(E₀) = 0 exactly, so ∇₀h = h'/F.
  Even without that, |∇₀h|² ≥ 0 is all the proof uses.
- ∫⟨Lh,h⟩ = ∫|∇h|² − 2⟨Rm h,h⟩ comes from integrating by parts on a closed manifold (smooth eigentensors). The bolts are a
  measure-zero set where only the frame is singular, so there is no boundary term. P = −2Rm + Ric∘ + ∘Ric − 2 = −2Rm, since Ric = g.
- The ε = 1/2 split is used only inside T₂, T₃ in the tail: |u+v|² ≥ ½|u|² − |v|². It is applied correctly (item 3).

**2. Angular matrix re-derived independently: CORRECT.**
- How I built it (ref_indep.py):
  - connection by solving dθ = −ω∧θ as a linear system (no Koszul formula)
  - curvature by Cartan's second structure equation, with a central difference at 50 digits (no symbolic derivative)
  - real Cartesian trace-free basis
  - ξ₁ → 2iJ_x, with J_z diagonal
  - each cell picked out by diagonalising my own q = −(i/2) Lie_{ξ₁}
- Controls: the S4 round form matches to 2e-29, Ric = g holds, the ν-null fires, and [A, Q] = 0.
- Result: across cells (3/2,±1/2), (2,0), (2,2), (4,±6), (4,0), (1/2,1/2), (1,0), (0,0), (7/2,11/2), (9/2,3/2) and 6 points
  (x up to 0.99991), the cell spectra agree with cellop.A_float to max relative difference 3.6e-13. The cell dimensions also agree
  (for example 8 for (3/2,1/2), 9 for (2,0), 1 for (4,6)).
- The seat's A is Hermitian to 4e-16. This matters because chol_pd reads only the lower triangle.
- Sample at x = −0.05: λ_min for (3/2,1/2) is 2.2310744312, for (2,0) it is 3.0425197265, and for (4,6) it is 138.2965667045,
  identical in both builds.

**3. Closed-form tail: CORRECT.**
- Recomputed at 40 digits from the certified β ≤ 2.000200002, σ₂₃ ≤ 0.429502765, p ≤ 2.656034217:
  - α = 2ν/K = 0.5357883180941
  - γ = 4/K = 3.803942882
  - c₀ = αγ(2+β/2)²/(γ−α) + σ + p = 8.698550677737
  - f_tail(4) = 2.017215684 (f_tail(7/2) = −0.26, so J_an = 4 is sharp for this bound)
- Checks on the derivation:
  - The minimisation of γ(t−β/2)₊² − α(t+2)² over real t ≥ 0 is right (γ > α).
  - The Casimir step is ordered correctly: first b² ≤ K/ν with a numerator C−k² ≥ 0, then |k| ≤ |q|+2.
  - The T₁ step uses a₁² ≤ K, because 0 < U ≤ 1.
- Because the bound holds for all real |q|, it covers the extreme q = ±(j+2) and half-integer j automatically.
- Numerical chain check for j = 4, 9/2, …, 7 and every q: the per-q bound never exceeds the pointwise cell minimum (smallest
  margin is 10.36, at (4,0)), and f_tail ≤ every per-q bound. No violations.

**4. Interval certification: CORRECT.**
- Coverage: the knots include 0 and ±1, and the pieces are contiguous on [−1,0] and [0,1], so both bolts are endpoints of the cover.
  Bisection either certifies every leaf or fails; there is no silent pass.
- The congruence D A D − λD² with D = diag(1 on the bolt kernel, a₁ elsewhere) is invertible for |x| < 1, so a positive-definite M
  means λ_min(A) > λ there. At x = ±1 itself M stays finite (measure zero).
- On the kernel rows, (W₁(x) − W₁(x_e))/a₁ = Y·√(1∓x)/√(KU(1±x)) is exact, and the square roots of the endpoints are enclosed
  monotonically.
- Rational-function balls cannot hide a pole: a pole would blow up the ball and make Cholesky fail.
- ν: the ball comes from rigorous rational bisection with an Arb sign test. Uniqueness in (0,1) is proved in nuball.py, and the
  radius 4.9e-26 is consistent.
- The hashes in seat/SHA256SUMS.txt all verify. Re-running verdict_T.py gives T-ctrl PASS, T-null PASS, T1 HOLDS, T2 HOLDS.
- Remaining gap: the diagonal form of T₁ is asserted in floats at grid points. In Arb it rests on the symbolic key set of G₁ plus
  the exact helicity algebra. That is sound, but the property is not checked inside the ball arithmetic itself (informational).

**5. Soundness and the null: CORRECT WITH FIXES.**
- Sharper control I added: compare against B4's κ = 0 Ritz values (every trace-free eigenvalue, available in all 81 cells; a Ritz
  value is an upper bound on a true eigenvalue). The sealed check used lowest_tt, which is missing in some cells.
  - Result: 0 violations.
  - Tightest cells: (1,0) with gap 0.529 (the bound −0.328 against the κ=0 gauge mode at ≈0.201), (2,0) with 0.551, and (3/2,±1/2)
    with 0.713.
  - The scalar f_s never exceeds lowest_scalar.
- Nulls with teeth (ref_tail_sound.py):
  - N1, the ρ_iΓ_i cross term dropped: the bound exceeds a B4 eigenvalue in 5 cells, e.g. (2,0) 4.286 > 3.591.
  - N2, the Casimir with the −k² forgotten: 38 cells, e.g. (2,0) 3.873 > 3.591.
  - N3, the seat's curvature-sign flip: 1 cell, (0,0) −1.583 > −1.630.
  - So the control catches realistic convention slips.
- Fixes:
  - (a) Keep the disclosure that the sealed doubled-curvature null was vacuous, and cite N1 and N2 as the demonstrated catches,
    labelled POST HOC (referee).
  - (b) Add the κ = 0 comparison to the next bar's control.

**6. Trace-free > 0 implies TT > 0: CORRECT.**
- On an Einstein metric, L maps TT to TT, so every TT eigentensor is a trace-free eigentensor.
- The cell bound inf_x λ_min(A) bounds the Rayleigh quotient over all trace-free tensors in the cell, so it bounds the TT ones too.
- L also commutes with SU(2) × U(1)_ψ, so eigentensors can be taken cell by cell.
- The pointwise bound uses no bolt regularity, so it holds on the larger space, which is safe.

**T2 scalar gap: CORRECT WITH FIXES.**
- The pointwise bound is 4ν j(j+1)/K. It is ≥ 2.143 for j ≥ 1, and the constant 4ν/K is Arb-enclosed.
- The Legendre step for (1/2,±1/2) checks out:
  - weights b²U(1−x²)u'² and 4q²b²/(U(1−x²))u²
  - l = 2|q|√(m₂/m₁) gives m₁ l(l+1) = 4q²m₂ + 2|q|√(m₁m₂)
  - the boundary term −l·x·u² vanishes because ∫u²/(1−x²) < ∞ forces u → 0 along a sequence at the ends
  - result 2.2866 ≤ B4's 2.4577
- Fixes:
  - (a) The Legendre sharpening was added after the pointwise value 1.538 < 1.6 had been seen, and it departs from the sealed
    "bounded pointwise in x" method. It is valid, but label it POST HOC (method) in RESULT-T.
  - (b) The (0,0) cell, and with it κ = 1, rests on BAR-C seat A's enclosure of λ₁. That enclosure must certify λ₁ as the first
    nonzero scalar eigenvalue in (0,0). I did NOT CHECK it here: state it as inherited.

**Scoring as sealed: CORRECT.**
- BAR-T was logged as sealed at 19:46Z and scored at 20:22Z (PAGE/LOG.md).
- J0 = 2 is an integer; the sharp value is 3/2, which is conservative and consistent with "J0 ≤ 8".
- T-null passes the letter of the sealed rule (vacuous, disclosed).

## Blocks release
- Nothing in the tail claim itself.
- The full statement "N_TT = 1" is NOT established. It still needs:
  - the cells (1/2,±1/2) and (1,0), where the bound is negative even though B4 has them positive
  - a certified count = 1 in (0,0)
  - the BAR-C λ₁ dependency
- Any write-up must keep the scope to "every cell with j ≥ 3/2".

## Single next strike
BAR-L: a validated Rayleigh–Ritz upper bound plus a Lehmann–Goerisch (or Temple) lower bound on the cell ODE for (1/2,±1/2), (1,0)
and (0,0). Use the κ = 0 Ritz comparison and nulls N1/N2 as sealed controls.
