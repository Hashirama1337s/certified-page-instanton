# RESULT-BL — blind second certificate for the low Page cells (BAR-L items L1, L2, L3, L-ctrl, L-null)

Seat BL, 2026-11-06. Scripts: `seat/`. Numbers: `results/BL.json` (plus one JSON per cell in `results/`).

## Disclosure first (brief hygiene, doctrine #19)
- My brief and BAR-L.md, which the brief named as my spec, state the targets: TT mode near -1.63 (-1.6299), gauge mode
  lambda_1 - 2 (near -0.1170), counts 2 / 1 / 0 / 0, S^2xS^2 at -2, and "prediction HOLDS". Seat B's NOTES-B.md (allowed
  lineage) prints -1.62990091787, -0.11699627, 1.8830037260 and 3.7909010. I tuned nothing to these numbers. Every count
  comes from a certificate, and every enclosure comes from a free Ritz/Lehmann computation.
- Forbidden paths: I never opened them. A directory listing of `v9_lowcells/` showed the file names (RESULT-L.md,
  REFEREE-L.md, seat/, ...) but I opened none of them. I opened only BAR-L.md there. From the allowed lineage I read
  seatB NOTES-B.md, geomB.py and the first 140 lines of femB.py, and I copied no code. The guard hook blocked one attempt
  to re-read the doctrine through the tool's own output cache under [a folder of the working machine; name removed]. Nothing was read.

## In plain words
I rebuilt the Page operator L = Delta_L - 2 on trace-free tensors from scratch, exactly, in coordinates. I then proved
the following with interval arithmetic:
- **Cell (0,0):** exactly **2** negative eigenvalues: **-1.62990091787298998(4)** and **-0.116996273994212987(5)**.
  The third is >= 2 (its Ritz value is 3.5787).
- **Scalar cell (0,0):** the first nonzero scalar eigenvalue is 1.88300372600578701(3), and the next is >= 2.5. The
  second trace-free eigenvalue equals lambda_1 - 2 to all 17 digits. With the standard TT/gauge split this gives
  **exactly 1 negative TT eigenvalue** in cell (0,0) (L3).
- **Cells (1/2, +1/2) and (1/2, -1/2):** no eigenvalue <= 0. lambda_1 >= **0.45770639469115975**, and lambda_1 =
  0.4577063946911(6) (L1).
- **Cell (1,0):** no eigenvalue <= 0. lambda_1 >= **0.20086620987239137**, and lambda_1 = 0.2008662098723915(8) (L2).
- **Control, S^2xS^2 cell j=0, same code:** exactly **1** negative eigenvalue, enclosed at exactly **-2**. lambda_2 >= 1.

Verdict on my side: L-ctrl, L-null, L1, L2 and L3 all come out as the bar predicted. The conclusion rests only on the
assumptions listed at the end. The TT/gauge relation and the cell decomposition are cited as standard, not proved here.

## Method (different from the first seat's shooter + argument principle)
1. **Operator, exact, coordinate basis** (`cellsym.py`, `cellbuild.py`). Coordinates (chi, psi, theta, phi), with
   theta handled through v = tan(theta/4) so that everything is rational. Christoffels and Riemann are computed on
   coordinate components. nabla h_lmn = d_l h_mn - Gam h - Gam h. Q(h) = int |nabla h|^2 - 2 <R_acbd h^cd, h^ab>, and
   the mass is int |h|^2. Coordinate tensors are evaluated on the dual frame only at the end. Orbit integrals are exact:
   each frame component is r(chi) d^j_{k'm'}(theta), checked, and int |d|^2 sin(theta) is done by exact Beta integrals.
   - Basis adapted to the bolts: nu_pm = dchi +- (i/2) rr sigma1, with rr = sqrt(G1/G0) = U sin(chi) (rational), plus
     sigma_pm and trace-free combinations.
   - Metric substitution uses exact flint rational functions in t = tan(chi/2) and nu. Coefficients are reduced modulo
     nu's irreducible quartic (`prep2.py`, `ratfun.py`). nu is enclosed rigorously (`nu.py`).
2. **A-priori spectral parameter = Legendre-Riccati (Jacobi / Morse-index) certificate** (`riccati.py`, `ric2.py`,
   `ric3.py`; derivation below). It shows lambda_{r+1} >= rho, where r counts the negative directions of the jumps of a
   Hermitian matrix S(chi). The construction is a float Riccati ODE with rank-one restarts at the poles, and a left run
   and a right run meet at a junction. The verification is rigorous in arb:
   - On interior panels, I check P > 0 and that the Riccati defect Sigma >= 0, using a degree-14 Taylor model at the
     panel midpoint plus a Cauchy tail. All denominators are certified zero-free on the disk.
   - Bolt end-panels use a structured S and a bolt-scaled Lipschitz check.
   - Jump inertias are exact.
3. **Enclosures = Rayleigh-Ritz (upper) + Lehmann-Maehly (lower)** (`lehmann.py`; derivation below). The trial
   functions are p_A(chi) T_k(cos chi) e_A, with p_A = sin(chi/2)^|n0| cos(chi/2)^|npi| (smooth tensors, so they lie in
   D(A)). The matrices <u,u>, <u,Au> and <Au,Au> are Gauss-Legendre quadratures enclosed in arb, with flint's rigorous
   nodes, a Bernstein-ellipse error bound, and analyticity and maxima certified by ball covering.
4. **S^2xS^2** (`s2s2_run.py`, `prep_s2s2.py`) goes through the same Riccati and Lehmann code:
   - u = tan(chi/4), with a basis adapted at chi = 0.
   - The far half is the mirror image under the isometry chi -> pi-chi, w1 -> w2, w2 -> -w1, w3 -> w3.
   - An exact basis-change matrix R joins the halves at the junction (u = 1/3 <-> u' = 1/2).
   - The trial function is the exact eigenfunction g1 - g2.

## Positive and negative controls
- Ric = g holds exactly (symbolic, mod the quartic) for Page in both engines, and also for S4, CP2 and S2xS2. S4
  satisfies R = (gg - gg)/3 exactly. As a null, Page with nu x 1.01 gives max|Ric - g| = 0.062.
- The fast theta-sampling builder and the full-cancellation builder give identical matrices for cell (0,0).
- Changing m' in cells (1/2,1/2) and (1,0) leaves the spectra identical (Schur check). The q = +1/2 and q = -1/2 cells
  give identical spectra.
- The trace-free lambda_2 equals scalar lambda_1 - 2 to 17 digits. These are two different operators built by the same
  engine.
- S^2xS^2: L F = -2 M F holds exactly. The other relative sign is not an eigenfunction (null fails as required).
- Riccati negative control: S built at mu' = 3 and verified at mu = 4 (above lambda_3) is **NOT certified**, as
  required.
- Riccati sharpness: at mu' = -1.64 the certificate gives r = 0, and at 2 and 3.62 it gives r = 2 and 3 (the Ritz
  counts). Within about 0.03 of an eigenvalue it can over-count by 1. That direction is conservative and was never used.

## Convergence (which digits I trust)
- Lehmann enclosures with N = 14, 16 and 18 Chebyshev modes per component, at 120 and 200 bits, agree to 16-17 digits.
  I report about 16 significant digits.
- The Riccati index for (0,0) is reproduced with a second parameter set (mu' 2.5 instead of 3, panel width 0.01, m = 10,
  Smax 5000, junction moved). Each positive cell also has an independent Riccati r = 0 certificate:
  lambda_1 >= 0.4 for (1/2), and lambda_1 >= 0.15 for (1,0).

## Surprises
- Joining the two halves symmetrically over-counts the index. A long left run with a short right run, plus large
  restarts (Smax around 3000), is sharp. The first-order (Lipschitz) panel check cannot follow S through a pole, but a
  Taylor model of the Riccati defect can (140 panels for cell (0,0)).
- In S^2xS^2 cell j=0, lambda_2 = 2 is highly degenerate (the float sweep jumps from r = 1 to r = 6 at mu' = 2). Not
  certified, not needed.
- Cells (1/2): lambda_2 = 0.5527 lies close to lambda_1 = 0.4577, so the margins are smaller than in the other cells.
  They are still certified.

## Assumptions (status)
1. Page metric, eqs. 12-13 (0912.4922, my transcription; Bianchi-IX form eq. 26), with Lambda = 1 and psi of period 4pi
   (S^3 orbits).
   - Ric = g: **proved here**, exactly.
   - Bolt smoothness at both ends (U(0) = U(pi) = 1): **proved here**.
   - The global identification: **cited** (Page p. 5).
2. nu enclosure and irreducibility of the quartic: **proved here**.
3. U(2) cell decomposition (Peter-Weyl, left-invariant frame) is complete and orthogonal, and L commutes with it:
   **standard, cited**. Cell content and the m'-independence: **derived** and checked.
4. Frame components are r(chi) x (one Wigner function): **standard**, and exactly checked at 3 theta points (full proof
   only for cell (0,0)).
5. Smooth classes at the bolts (F ~ chi^|n| x even): **derived**. Every Lehmann integrand is exactly analytic at both
   bolts, and the form and the operator agree to 5e-10 (no boundary terms). So the trial functions lie in D(A).
6. The self-adjoint realisation is the closure on smooth sections, with smooth cell tensors as a form core: **standard**.
   The Riccati boundary terms vanish on that core: **derived**.
7. Trace-free = TT plus gauge, L-invariant. Co-closed gauge modes are > 0. Exact gauge modes have eigenvalue
   lambda_f - 2, and Hess^0 f != 0 (Obata): **standard, cited, not opened** (Lichnerowicz; Besse ch. 12). This
   assumption is what turns "2 trace-free" into "1 TT".
8. S2xS2 metric (eq. 25 read as 1/2[dchi^2 + 16 sin^2(chi/2) w1^2 + 16 cos^2(chi/2) w2^2 + 16 w3^2]), the eigenfunction
   g1 - g2 and the mirror isometry: **derived**, and checked exactly.

## Appendix: derivations (the notes referenced as NOTES-BL in the code)

### A1. Riccati / Jacobi index certificate
Write the cell form as Q(F) = int U^* Kv U dchi with U = (F, F') and Kv = [[C, B^H], [B, P]], and the mass as
N = int F^* M F. For Hermitian S that is piecewise C^1, with jumps J_k = S(x_k-) - S(x_k+):

  int (F^* S F)' = int U^* [[S', S], [S, 0]] U   on each piece.

Hence

  Q - mu N = int U^* W U + sum_k F(x_k)^* J_k F(x_k) + [F^* S F] at the bolts,
  W = [[C - mu M - S', B^H - S], [B - S, P]].

- At the bolts F_A = 0 unless n_A = 0, and S_AB = O(s^2) on the n = 0 block, so the bolt terms vanish on the smooth core.
- If W >= 0 everywhere, then Q - mu N >= -(a form of rank r = sum neg(J_k)). By min-max, lambda_{r+1} >= mu.
- With P > 0, W >= 0 is equivalent to Sigma = C - mu M - S' - (B^H - S) P^{-1} (B - S) >= 0. When S solves the Riccati
  ODE at mu' > mu, Sigma = (mu' - mu) M exactly.

### A2. Lehmann-Maehly (operator-domain form)
Take u_i in D(A), with a0 = <Au,u>, a1 = <u,u>, a2 = <Au,Au>, and rho <= lambda_{m+1}, rho not an eigenvalue. Then
x^*(a0 - rho a1)x / x^*(a2 - 2 rho a0 + rho^2 a1)x is the Rayleigh quotient of (A - rho)^{-1} at w = (A - rho)u. That
operator's negative eigenvalues are 1/(lambda_k - rho) for lambda_k < rho. By min-max on the trial span,
kappa_i(matrix) >= 1/(lambda_{N+1-i} - rho), where N = #{lambda < rho} <= m. Therefore
lambda_{m+1-i} >= rho + 1/kappa_i for every kappa_i < 0. With one trial function this is Temple-Kato.

### A3. Smooth classes
Near a bolt the normal plane carries polar coordinates (r, alpha), with alpha = psi/2 on S^3 orbits and alpha = psi on
RP^3. The frame parts nu_pm ~ e^{-+i alpha} dz-type carry weight w = +-1. sigma_pm ~ e^{+-i psi} times smooth tangential
1-forms, and the Wigner factor carries e^{i k psi}. So the coefficient of each smooth basis element has angular
frequency n = 2q - w (S^3, chi = 0), 2q + w (chi = pi), or c_tan - w (RP^3). It is smooth iff it equals r^|n| times an
even function. The corrections from sqrt(G1)/r - 1 = O(r^2) only add terms that are already admissible.

### A4. S^2xS^2 eigenfunction
Take unit spheres, x = R v_-, y = R v_+, with v_pm = (+-sin(chi/2), 0, cos(chi/2)) and omega = R^{-1} dR. Then

  |dx|^2 + |dy|^2 = 1/2 dchi^2 + 2 cos^2(chi/2) omega1^2 + 2 omega2^2 + 2 sin^2(chi/2) omega3^2,

which is Page's eq. 25 with w1 = omega3/2, w2 = omega1/2, w3 = omega2/2. The parallel tensor is

  g1 - g2 = 2 sin(chi) omega1.omega3 - 2 omega2.dchi = 8 sin(chi) w1.w2 + 4 dchi.w3,

with the relative sign fixed by smoothness and by the exact check L F = -2 M F.
