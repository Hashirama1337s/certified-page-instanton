# The Page instanton has exactly one negative transverse-traceless mode

**Status: PROOF DRAFT (computer-assisted), refereed parts marked; whole document refereed (REFEREE-PROOF: no mathematical hole; credit fixes applied 2026-11-06).** Two independent computer-assisted certificates agree (v9 + blind v10); two hostile referees (REFEREE-L, REFEREE-PROOF) found no mathematical error; prior-art sweep DONE (claim OPEN). NOT RELEASED: publication needs the owner's explicit yes (publish-gate).
Authors: Moki & Julio (AI-assisted). PAGE raid, proof seat (v11_proof), 2026-11-06.

## Plain-words summary
The Page metric is an Einstein metric with positive cosmological constant on CP^2 # -CP^2 (two copies of the complex projective
plane glued with opposite orientations; Page 1978). Its "downhill directions" are the transverse-traceless (TT) metric perturbations
h with (Delta_L - 2 Lambda) h = mu h and mu < 0. Shi and Turiaci conjectured that there is exactly one; it fixes the phase of the
gravitational path integral on this saddle.

**Prior work (credit).** "At least one" is already PROVED: Hall-Haslhofer-Siepmann (arXiv 1111.4981, Thm 1.6), Biquard-Ozuch
(arXiv 2310.10109, Thm 7 and Example 9), and Nifa's rigorous TT eigenvalue bounds (Zenodo 22851442, Thm A; OPENED, v1_gate/src). "Exactly one" was found
NUMERICALLY by Young (1983) and Hennigar-Kunduri-Sievers-Wang (2412.19879) in the U(2)-invariant sector, and by Liu (Zenodo
23598158; publication_date 2026-05-23, record created 2026-10-23) in all torus sectors with |n_i| <= 3, who wrote that "the Page
saddle is real and positive, as conjectured". **What is new here is the rigorous UPPER bound** (no second negative mode in any
sector), and therefore the exact count, proved for all perturbations at once with the inequality checks done by a computer in
rigorous interval arithmetic. Liu names exactly this as open: "For b2+ = 1 the open mathematical statement is the upper bound
N <= b2-" (Zenodo 23598158, main p. 3); for Page b2- = 1. Li-Sun (arXiv 2610.10425v2, 2026-11-04) define the torus-invariant
index iota(g) and prove Page has no zero mode in that sector (Thm 7.4) but do not compute iota; our theorem implies iota(Page) = 1.
The idea: the metric has a U(2) symmetry, so every perturbation splits into "cells" labelled by two spins (j, q), each cell an ODE
system on an interval. For j >= 3/2 (infinitely many cells) one closed-form inequality shows there is nothing downhill. The 18 low
cells are checked one by one: 17 of them provably have nothing downhill, and cell (0,0) has exactly two negative trace-free modes.
One of them is a pure coordinate change (a gauge mode), recognised by a classical theorem of Lichnerowicz and Obata. That leaves
exactly one physical downhill direction, with mu/Lambda between -33/20 and -13/8 (the numerical value is -1.629900917873).

**Magic-trick line.** A 4-dimensional curved space has infinitely many ways to bend. We check all of them. A computer proves an
inequality on each of 18 small pieces, and a 1962 sphere theorem identifies one impostor. The count comes out exactly one.

## Theorem (computer-assisted)
*Independent confirmation (2026-11-06): a blind second certificate (v10_blindcert/RESULT-BL.md; different method: Lehmann-Maehly /
Temple-Kato lower bounds with a Legendre-Riccati index certificate; different code lineage: exact coordinate-basis operators) agrees on
every low cell: (0,0) exactly 2 trace-free negatives, TT mode in [-1.6299009178729902, -1.6299009178729897]; (1/2,+-1/2) lowest
>= 0.4577; (1,0) lowest >= 0.2008; control S^2xS^2 exactly 1 at -2.*

Let (M, g) be the Page metric on M = CP^2 # -CP^2, with Ric = Lambda g and Lambda > 0. Let L = Delta_L - 2 Lambda act on smooth
transverse-traceless symmetric 2-tensors (tr h = 0, delta h = 0). Then L has **exactly one** negative eigenvalue, counted with
multiplicity. It is simple, its eigentensor is U(2)-invariant, and mu_0/Lambda lies in (-33/20, -13/8).
**Corollary.** N_2 = 1 in the sense of Shi-Turiaci (their Delta_2 = Delta_L - 4Lambda/(D-2) on TT tensors, D = 4). This proves
their conjecture that "the Page geometry has a single negative mode" (2504.00900v3, Sec. 4.4.5). Inside their formalism, their eq.
(3.18) then gives a real, positive Z_Page. That consequence is theirs; we prove only the count.

Units: Lambda = 1 below. Every statement scales, since mu/Lambda is scale-invariant.

## 0. The object (Page 0912.4922 eqs. (12), (13), (19), (20), (26); OPENED, local copy sources/0912.4922v1.txt)
- With x = cos chi in [-1, 1], and with the left-invariant forms w_i of eq. (19) on SU(2), d w_i = eps_ijk w_j ^ w_k (eq. 20),
  eq. (26) reads g = F^2 dx^2 + a1^2 w1^2 + b^2 (w2^2 + w3^2), where
  - F^2 = K/(U(1 - x^2)), a1^2 = K U (1 - x^2), b^2 = K(1/nu - nu x^2), K = (3 + 3nu^2)/(3 + nu^2),
  - U = 1 - 2nu^2(1 - x^2)/((3 + nu^2)(1 - nu^2 x^2)),
  - nu is the root in (0, 1) of nu^4 + 4nu^3 - 6nu^2 + 12nu - 3 = 0.
- **nu (A1, PROVED).** q(nu) = nu^4 + 4nu^3 - 6nu^2 + 12nu - 3 has q'(nu) = 4nu^3 + 12(nu - 1/2)^2 + 9 > 0, so the root in (0,1) is
  unique. Exact rationals give q(28170155/10^8) < 0 < q(28170156/10^8) (seat/rq_x.py). All interval code uses an Arb ball of radius
  about 5e-26 around it (nuball.py), so every certified statement is about the true metric, not a decimal.
- **Einstein.** Ric = g holds exactly modulo the quartic (lab check v3_control/seatA c0a.py, with a perturbed-constant null). Page
  states it [eq. (12): "The Einstein metric may be obtained [7] from (6) by setting M = 0 ..."].
- **Global structure.** Page, p. 5: for CP^2 # -CP^2, (psi, theta, phi) are Euler angles on S^3, with the identification
  (psi + 2pi j, theta, phi + 2pi k) for j, k both even or both odd. So each level set {chi = c}, 0 < c < pi, is SU(2) itself.
  At chi = 0, pi, a1 vanishes (a regular polar axis, Page p. 5) and a2 = a3 = b stays positive: these are the two bolts, 2-spheres
  of self-intersection +1 and -1 (Page p. 4). Check: near chi = 0, U -> 1, so the distance is rho ~ sqrt(K) chi and a1 ~ sqrt(K) chi = rho.
  With w1 = (1/2)(d psi + ...) and psi of period 4pi at fixed (theta, phi), the angle alpha = psi/2 has period 2pi. So a1 w1 ~ rho d alpha
  is smooth polar form.
- Euler number 4 (Page's table, p. 3), against 2 for S^4. So (M, g) is not isometric to a round sphere. This is used in Lemma G.

## 1. Analytic inputs

### Lemma A2 (spectral setting). STANDARD, opened in a secondary source.
On a closed manifold, L is elliptic and formally self-adjoint on trace-free symmetric 2-tensors. It has discrete real spectrum,
finite multiplicities and smooth eigentensors, and min-max holds on the form domain H^1.
- Opened: Schwahn-Semmelmann, arXiv:2507.18463v3, Def. 2.19 and the text after it (p. 11-12): the Lichnerowicz Laplacian "is an
  elliptic differential operator, and hence has discrete spectrum with finite multiplicities".
- Not opened: the full elliptic-regularity statement. STANDARD, not opened: A. Besse, *Einstein Manifolds* (Springer 1987), Appendix.
- L is real. So its complex and real eigenvalue counts agree: each real eigenspace complexifies, and the dimension is preserved.

### Lemma A4a (Weitzenböck form). Cited; OPENED.
On symmetric 2-tensors, Delta_L h = nabla* nabla h + Ric o h + h o Ric - 2 R(h), with R(h)_ab = R_acbd h^cd. If Ric = Lambda g this is
Delta_L = nabla* nabla - 2R + 2Lambda, so
  **L = Delta_L - 2Lambda = nabla* nabla - 2R** (Lambda = 1), and <Lh, h>_{L^2} = ||nabla h||^2 - 2<R(h), h> for smooth h.
- Sources (OPENED):
  - Gibbons-Hartnoll, hep-th/0206202v2, eq. (11).
  - Schwahn-Semmelmann 2507.18463v3, Def. 2.19, where Delta_L = nabla* nabla + K(R) and "K(R) = 2E - 2R°" on Einstein metrics (PDF p. 13).
  - Shi-Turiaci 2504.00900v3, eq. (2.16): Delta_2 = Delta_L - 4Lambda/(D-2) = -nabla^2 - 2R on TT tensors.
- The task's form "Delta_L = nabla*nabla - 2Rm + 2Ric" is the same identity.
- The quadratic form comes from integrating by parts on a closed manifold, so there is no boundary term. The bolts are interior.

### Lemma A3 (orbit structure, cells, multiplicities). PROVED analytically here (given Page p. 5 and Peter-Weyl).
Let M° = M minus the two bolts, = (0, pi) x SU(2). It is open, dense and of full measure.
1. **Frame and coefficients.** The frame E0 = F^-1 d/dx, E_i = xi_i/a_i (xi_i dual to w_i) is orthonormal and global on M°. It is
   left-invariant along each orbit. Every L^2 trace-free tensor is determined by its 9 frame coefficients in the trace-free helicity
   basis E_tau (cellop.tensor_basis). These are functions on (0, pi) x SU(2), and
   ||h||^2 = int sum_tau |h_tau|^2 K b^2 dx w123 (dvol = F a1 b^2 dx w123 = K b^2 dx w123, since F a1 = K).
2. **Symmetry.** SU(2) acts isometrically by left translation. Since a2 = a3, the flow of d/dpsi = xi_1/2 (right translation by
   exp(t xi_1)) preserves w1 and rotates w2, w3, so it is also an isometry. Both actions commute with L.
3. **Peter-Weyl** (STANDARD, not opened: e.g. Bröcker-tom Dieck, *Representations of Compact Lie Groups*, GTM 98, Ch. III):
   L^2(SU(2)) = orthogonal sum over j in {0, 1/2, 1, ...} and m, k in {-j..j} of C D^j_{mk}.
   - Left translation acts on m.
   - The right-invariant derivations xi_i act on k by the right-regular representation (rho_i = 2i J_i, a convention checked in code).
   - Every half-integer j occurs, because the orbit is SU(2) itself and not a quotient (item 0).
4. **Cells.** By Schur, L acts on the SU(2)-isotypic component j as (identity on the m-label) tensor (an operator on the multiplicity
   space). So every eigenvalue found at one m occurs 2j+1 times.
   - The multiplicity space splits further by the eigenvalue q of -i Lie_{d/dpsi}. Lie_{xi_1} acts on the component index k and
     rotates (E2, E3) at rate 2, so q = k + s_tau. Here s_tau in {0, +-1, +-2} is the (2,3)-plane helicity of E_tau:
     3 types with s = 0, 2 + 2 with s = +-1, and 1 + 1 with s = +-2.
   - The cell (j, q) has coefficient vector Y(chi) = (c_{tau, k = q - s_tau}) over the types with |q - s_tau| <= j. Its dimension is
     d(j, q) <= 9. q runs over {-j-2, ..., j+2} in integer steps, so q is congruent to j mod 1.
   - The cell projections are averages over compact group actions, so they map smooth tensors to smooth tensors and commute with L.
5. **Low cells.**
   - j = 0: q in {0, +-1, +-2}
   - j = 1/2: q in {+-1/2, +-3/2, +-5/2}
   - j = 1: q in {0, +-1, +-2, +-3}
   - That is 18 cells. Every other cell has j >= 3/2.
6. **Counting.** N_TT(M) = sum over cells of (2j + 1) N_TT(j, q).

Independent checks (lab, refereed):
- The q-labels and cell matrices were re-derived by REFEREE-T. It used its own diagonalisation of q = -(i/2) Lie_{xi_1}, its own
  connection and its own basis, and found the same cell dimensions (e.g. 8 for (3/2, 1/2), 1 for (4, 6)).
- On S^4 the same bookkeeping reproduces the SO(5) multiplicities 35, 105, 220 exactly (v5 NOTES-A K1).

### Lemma A4 (the cell quadratic form). PROVED here (derivation). The matrix entries are computer algebra, independently re-derived.
For a smooth trace-free tensor in cell (j, q), with chi in (0, pi):
  Q(Y) := <Lh, h> = c_j int_0^pi [ p |Y'|^2 + w Y* A(x) Y ] dchi,  ||h||^2 = c_j int_0^pi w |Y|^2 dchi,
  where p = U b^2 sin chi, w = K b^2 sin chi, A = sum_{i=1..3} T_i* T_i - 2R, and c_j = vol(SU(2))/(2j+1) > 0.
Proof:
- |nabla h|^2 = sum_A |nabla_{E_A} h|^2 pointwise on M°.
- G_{0BD} = g(nabla_{E_0} E_D, E_B) = 0. By Koszul with [E0, E_i] = -(a_i'/(F a_i)) E_i, the i,j >= 1 entries are
  (1/2)(-c_i delta_ij + c_j delta_ij) = 0, and nabla_{E0} E0 = 0 because the x-lines are geodesics. REFEREE-T confirmed omega(E0) = 0
  independently. So (nabla_0 h)_BC = E0(h_BC), and with dx = -sin chi dchi:
  |dY/dx|^2/F^2 x K b^2 dx = U(1 - x^2)/K x |Y_chi|^2/sin^2 chi x K b^2 sin chi dchi = U b^2 sin chi |Y_chi|^2 dchi.
  This also follows from F a1 = K (eq. 26).
- For i >= 1, (nabla_{E_i} h)_BC = (rho_i h_BC)/a_i - G_iBD h_DC - G_iCD h_BD, and E_i has no d/dx component. This gives T_i (cellop.py).
- The D^j_{mk} are orthogonal on SU(2) with norm^2 vol/(2j+1). That gives c_j and the sum over components.
- T_1 = W1/a1 is exactly diagonal: W1 = i(2k + nu_tau(x)). The off-bolt rational structure is in sym.py.
- Every entry of A is rational in x with denominators that do not vanish on [-1, 1] (Rm has denominator (1 - nu^2 x^2)^3), apart
  from the explicit |W1|^2/a1^2 diagonal.
Status of A:
- The entries come from exact symbolic computation (sym.py, cellop.py).
- REFEREE-T item 2 rebuilt A by a different route: linear-system connection, Cartan curvature by 50-digit differences, a real
  Cartesian basis and its own spin representation. It matches to 3.6e-13 in 12 cells x 6 points. Refereed CORRECT.
- A float Galerkin on exactly this form reproduces both B4 seats' trace-free spectra in the four low cells to 1e-10 (v9 logs).

### Lemma A5 (bolt behaviour from finite energy). PROVED analytically here (REFEREE-L item 4, written out).
Let Y be the cell vector of a smooth (or merely finite-energy, bounded) trace-free tensor. At a bolt chi_e in {0, pi}, let
a be a component with W1_a(x_e) != 0, i.e. a not in the bolt kernel ker_e. Then |Y_a(chi)| -> 0 as chi -> chi_e. For every
Hermitian S = S_H + sin^2(chi) M with M bounded, Y* S Y -> 0 at both bolts.
Proof (at chi_e = 0; pi is the same):
- Finiteness. Q(Y) contains the nonnegative term int w |W1_a|^2 |Y_a|^2/a1^2 <= ||nabla h||^2 < infinity. Near 0, w ~ K b^2 chi,
  a1^2 ~ K chi^2 and |W1_a| >= c > 0, so int_0 |Y_a|^2/chi dchi < infinity. Also int_0 chi |Y_a'|^2 < infinity, because p ~ b^2 chi.
- Limit exists. Y is bounded: frame coefficients of a bounded tensor are L^2(SU(2))-projections onto D^j. By Cauchy-Schwarz,
  int_0 |d|Y_a|^2/dchi| <= 2 (int |Y_a|^2/chi)^{1/2} (int chi |Y_a'|^2)^{1/2} < infinity, so lim |Y_a|^2 exists.
- Limit is zero. A positive limit would make int |Y_a|^2/chi diverge.
- Boundary term.
  - S_H is diagonal and supported off ker_e, with entries -s_a x ImW_a b^2, which are bounded. So Y* S_H Y -> 0.
  - sin^2(chi) Y* M Y -> 0 because Y and M are bounded.
- Consequence: the endpoint terms of the Riccati identity (Lemma A6) vanish for eigentensors. This is the only endpoint input.
- The finer rule that a component vanishes like rho^{|Q_alpha - sigma_n|} (v5 NOTES-A Sec. 3) is used only to build good trial
  functions and certificates, never in the proof.

### Lemma H1 (trial tensors lie in the form domain). PROVED analytically here.
Let h be smooth on M°, bounded, with int_{M°} |nabla h|^2 < infinity. Then h is in H^1(M), its weak covariant derivative is the
classical one, and Q(h) = int |nabla h|^2 - 2<R(h), h>.
Proof:
- Let rho be the distance to a bolt Sigma (codimension 2). Put phi_eps = 0 for rho < eps^2, phi_eps = log(rho/eps^2)/log(1/eps) for
  eps^2 <= rho <= eps, and phi_eps = 1 for rho > eps.
- Then int |d phi_eps|^2 <= C int_{eps^2}^{eps} rho^{-2} rho d rho / log^2(1/eps) = C/log(1/eps) -> 0.
- phi_eps h is in H^1, with nabla(phi_eps h) = phi_eps nabla h + d phi_eps (x) h. The second term has L^2 norm
  <= sup|h| (int |d phi_eps|^2)^{1/2} -> 0. So phi_eps h -> h in H^1, and nabla h is the weak derivative.
- Used for the Rayleigh-Ritz trial tensors of Sec. 2 (components g_a(chi) x polynomial, with g_a = sin^2 chi/4 on the two W1 != 0
  components of cell (0,0)). They are bounded, and their energies are the finite numbers K_mm computed there.

### Lemma A6 (Riccati/Picone identity and jump count). PROVED (RESULT-L), refereed CORRECT (REFEREE-L item 1).
For Hermitian S, C^1 on the pieces of a partition of (0, pi) with cut points c:
  Q(Y) - mu0 ||Y||^2 = sum_pieces int [ p |Y' + S Y/p|^2 + Y* G Y ] + sum_c Y(c)* J_c Y(c),
  G = w(A - mu0) + S' - S^2/p,  J_c = S(c+) - S(c-),
- The bolt terms vanish by A5.
- If G > 0 on every piece and J_c has k_c eigenvalues <= 0, the cell has at most sum k_c eigenvalues <= mu0.
- Proof of the count:
  - If there were more, the span E of their eigentensors would contain Y != 0 with Y(c) orthogonal to the nonpositive eigenspace of
    every J_c. This is a codimension count.
  - For that Y the left side is <= 0, while the right side is >= int Y*GY > 0. Contradiction.

### Lemma G (gauge modes sit above -2Lambda/3). PROVED here from cited facts.
On a closed Einstein 4-manifold with Ric = Lambda g that is not isometric to the round S^4:
(G1) Trace-free tensors split as an L^2-orthogonal sum TT + delta*_0(Omega^1), where delta*_0 w = (sym nabla w)_0 is the conformal
Killing operator. Its adjoint is delta restricted to trace-free tensors, so TT = (Im delta*_0)^perp. Im delta*_0 is closed because
delta*_0 has injective symbol, so this is elliptic theory.
- OPENED: Schwahn-Semmelmann 2507.18463v3, eq. (2.2), "S^2(M) = L_X(M) g (+) ker delta", from elliptic theory. The trace-free version
  is the same argument with delta*_0.
- STANDARD, not opened: M. Berger and D. Ebin, "Some decompositions of the space of symmetric tensors on a Riemannian manifold",
  J. Differential Geom. 3 (1969) 379-392. Project Euclid returned no readable page.
(G2) On Einstein metrics Delta_L preserves trace (tr Delta_L h = Delta tr h) and intertwines delta and delta*:
Delta_L delta* = delta* Delta_H and delta Delta_L = Delta_H delta.
- OPENED: Schwahn-Semmelmann p. 12: "If g is Einstein, Delta_L also commutes with delta ... and its adjoint. In particular, it
  preserves the space ... of tt-tensors". The same page says Delta_L commutes with parallel bundle maps, for example the trace, and
  equals the Hodge Laplacian on forms, with K(R, TM) = Ric. That last fact is the Bochner formula Delta_H = nabla* nabla + Ric on 1-forms.
- From (G2), L delta*_0 = delta*_0 (Delta_H - 2) on 1-forms, using delta*_0 w = delta* w + (1/4)(delta w) g and Delta_L(f g) = (Delta f) g.
- Lab check on Page itself: L Hess_0 u = (lambda - 2) Hess_0 u to 1.2e-32 at 20 points, with a curvature-sign null at 1.02
  (v3 seatA c0b_num.py).
(G3) **Lichnerowicz-Obata.** A nonconstant eigenfunction Delta u = lambda u has lambda >= 4/3, and Hess_0 u = Hess u + (lambda u/4) g != 0.
- OPENED: M. Obata, J. Math. Soc. Japan 14 (1962) 333-340 (J-STAGE scan, refs/obata/).
  - Theorem 1 (p. 335): if Delta phi = n lambda' phi, then lambda' >= (R grad phi, grad phi)/((n-1)(grad phi, grad phi)).
    With R = Lambda = 1 and n = 4 this gives lambda = 4 lambda' >= 4/3.
  - Equality forces nabla^2 phi + lambda' phi g = 0, which is Hess_0 phi = 0. Theorem A (p. 334): a complete manifold carrying a
    nonconstant phi with nabla d phi = -c^2 phi g is isometric to a round sphere.
  - Page is not a round sphere (Euler number 4), so Hess_0 u != 0 and lambda > 4/3.
- Constants check: Lichnerowicz's bound n/(n-1) min Ric = 4Lambda/3 in 4D, so the exact-gauge level is lambda - 2Lambda > -2Lambda/3.
  The figure "-2/3 Lambda" in the brief is correct.
(G4) **Coclosed gauge is nonnegative.** For delta eta = 0:
  2||delta* eta||^2 = ||nabla eta||^2 + ||delta eta||^2 - <Ric eta, eta> = <Delta_H eta, eta> - 2||eta||^2.
- This uses int nabla_i eta_j nabla^j eta^i = int (div eta)^2 - int Ric(eta, eta) (Ricci identity) and Bochner.
- So Delta_H >= 2 on coclosed 1-forms, with equality exactly for Killing forms.
(G5) **Conclusion.**
- If h = delta*_0 w != 0 is an L-eigentensor with eigenvalue mu, choose w orthogonal to ker delta*_0. Delta_H preserves this finite-
  dimensional kernel, by (G2), and hence its complement.
- Then delta*_0 (Delta_H - 2 - mu) w = 0 forces (Delta_H - 2 - mu) w = 0. Split w = du + eta (b_1 = 0, since Ric > 0). Each nonzero part
  is a Delta_H-eigenform with eigenvalue 2 + mu:
  - for an exact part, mu = lambda - 2 > -2/3 by G3;
  - for a coclosed, non-Killing part, mu > 0 by G4.
- So **every gauge eigenvalue is > -2/3**.
- L preserves TT and Im delta*_0, by (G2), and is symmetric. So every eigenspace splits as (TT part) + (gauge part).
- Hence **every trace-free eigenvalue mu < -2/3 has an eigenspace contained in TT**.
- The projection of a smooth tensor stays smooth: w solves the elliptic equation delta delta*_0 w = delta h.

### Lemma S (an invariant gauge mode below 0). Re-derived here, exact arithmetic (seat/rq_x.py); the bound 4/3 < lambda_1 <= 1.89 Lambda is Hall-Murphy, arXiv 1206.5489, Thm 1.1 (OPENED by REFEREE-PROOF).
The trial function u = x = cos chi is U(2)-invariant, odd, and orthogonal to constants (the density K b^2 is even). Then
|grad x|^2 = 1/F^2 = U(1 - x^2)/K, and U b^2 = K[(1 - nu^2 x^2)/nu - 2nu(1 - x^2)/(3 + nu^2)] is a polynomial. So
  RQ(x) = int U(1-x^2) b^2 dx / int x^2 K b^2 dx = **2(nu^4 + 6nu^2 - 15) / (3(nu^2 + 1)(3nu^2 - 5))**.
- The closed form comes from sympy integration and agrees with the hand formula exactly.
- Exact rational bounds give RQ(x) in [1.8830190975, 1.8830192523]. In Arb it is 1.883019172698916993094627 +- 1.2e-25.
- Min-max in the invariant sector, orthogonal to constants, therefore gives an invariant eigenfunction u_1 with
  4/3 < lambda_1 <= RQ(x) < 1.88302 < 2.
- Hess_0 u_1 != 0 (by G3) is a U(2)-invariant, so cell (0,0), trace-free L-eigentensor. Its eigenvalue lambda_1 - 2 lies in (-2/3, 0).
Controls:
- RQ(x) exceeds BAR-C's certified lambda_1 upper end 1.88300372601 by 1.5e-5, as min-max requires. x is very close to the eigenfunction.
- Dropping b^2 from the density (a wrong-measure null) moves RQ to 1.8226.
- **This replaces the inherited BAR-C enclosure (old input A10). The proof no longer needs it.**

## 2. Computer-assisted inputs, re-run with exact rational thresholds (this seat)
- Code: copies of v9_lowcells/seat/ in v11_proof/seat/. The originals are untouched, and the sha256 of the copies equals the originals
  (checked).
- The only change, in cert_exact.py: the threshold mu0 is an Arb ball built from an exact fmpq (radius <= 3e-34) instead of the binary
  float stored in the certificate. A positive interval Cholesky of G/w - mu0_ball proves G > 0 for every point of the ball, including
  the exact rational.
- rr_exact.py does the same for the Rayleigh-Ritz thresholds.
- Logs: seat/logs_v11/run_all_exact.log; per-run *_exact_*_cert.{log,json}, rr_exact.json. Hashes: seat/SHA256SUMS-v11.txt.
- Every Python run was under memcap 6 GB. Peak use was 0.83 GB and the total time was about 8 min.

| Item | Cell | Certified statement (exact) | Evidence |
|---|---|---|---|
| L1 | (1/2, +1/2) | no trace-free eigenvalue <= **3/10** | G/w > 3/10 on 284 + 284 leaves; jump at pi/2 PD (min float eig 0.547) |
| L1 | (1/2, -1/2) | no trace-free eigenvalue <= **3/10** | same |
| L2 | (1, 0) | no trace-free eigenvalue <= **1/10** | 388 + 388 leaves; jump PD (0.234) |
| ctrl-a | (0, 0) | N(<= **-33/20**) = 0 | 1561 + 1561 leaves; jump PD (0.056) |
| ctrl-b | (0, 0) | N(<= **-7/20**) <= 1 | 3994 + 3994 leaves; jump: 1 negative direction |
| ctrl-c | (0, 0) | N(<= **0**) <= 2 | 4 pieces; two restart jumps of 1 negative direction each; jump at pi/2 PD |
| RR-1 | (0, 0) | N(< **-13/8**) >= 1 | 1 trial tensor, K - bM < 0 certified (8000 pieces) |
| RR-2 | (0, 0) | N(< **-11/100**) >= 2 (also at -1/10) | 2 trial tensors, certified |

- The thresholds 3/10, 1/10, -33/20, -7/20, 0, -13/8, -11/100 are now exact. That closes REFEREE-L's units fix: the old runs proved
  N(<= 0.29999999999999998890) = 0, and so on.
- **Teeth, same code.** These are instrument nulls that show the threshold really enters the code.
  - (1/2, +1/2) at 1/2, above the true lowest 0.4577: NOT CERTIFIED.
  - (1, 0) at 1/4, above the true 0.2009: NOT CERTIFIED.
  - RR at b = -163/100, below the true -1.62990: NOT CERTIFIED, as it must be.
  - These nulls fail at the first leaf. They show that the threshold enters, not that the certifier is tight. Tightness and the
    "scaled M" null are REFEREE-L item 2 and its own independent certificate.
- The (0,0) certificate data (S pieces, restarts, jumps) and the Arb machinery were refereed CORRECT in REFEREE-L items 1-2 and
  spot-checked by the referee's own certificate. Only the threshold representation is new here.
- **BAR-T (v8_tail), refereed CORRECT in REFEREE-T.** Every cell with j >= 3/2 (all q) has L > 0 on trace-free tensors.
  - For j >= 4 this is the closed form f(j) = 0.5357883 j(j+1) - 8.6985507 > 0.
  - For j = 3/2 .. 7/2 it is Arb cell certificates, with minima 2.1637, 3.0398, 5.9646, 8.3676 and 12.4352.
  - The other low cells are certified pointwise with positive bounds: (0, +-1) 1.770, (0, +-2) 13.90, (1/2, +-3/2) 7.080,
    (1/2, +-5/2) 22.39, (1, +-1) 3.485, (1, +-2) 14.18, (1, +-3) 32.88 (results/T.json).
  - Only the sign of these bounds is used, so their binary-float thresholds are harmless.

## 3. Proof of the theorem
1. By A3, N_TT(M) = sum over (j, q) of (2j + 1) N_TT(j, q). A TT eigentensor is a trace-free eigentensor, so N_TT(j, q) <= N_TF(j, q, < 0).
2. j >= 3/2, and the 14 low cells (0, +-1), (0, +-2), (1/2, +-3/2), (1/2, +-5/2), (1, +-1), (1, +-2), (1, +-3): N_TF(< 0) = 0 by BAR-T.
3. (1/2, +-1/2): N_TF(<= 3/10) = 0 (L1). (1, 0): N_TF(<= 1/10) = 0 (L2).
4. (0, 0): combine ctrl-a/b/c with RR-1/2.
   - There are exactly two trace-free eigenvalues <= 0, counted with multiplicity: mu_a in (-33/20, -13/8) and mu_b in (-7/20, -11/100).
   - Both are simple.
5. **mu_a is TT.** mu_a < -13/8 < -2/3, so its eigenspace lies in TT (Lemma G5).
6. **mu_b is not TT.** By Lemma S, Hess_0 u_1 is a nonzero trace-free (0,0) eigentensor with eigenvalue lambda_1 - 2 in (-2/3, 0).
   - The negative trace-free eigenvalues of (0,0) are only mu_a and mu_b, and lambda_1 - 2 > -2/3 > mu_a, so lambda_1 - 2 = mu_b.
   - mu_b is simple, so its eigenspace is spanned by Hess_0 u_1, which is in Im delta*_0. That space is L^2-orthogonal to TT (G1),
     so it contains no TT tensor.
   - Hence N_TT(0,0) = 1.
7. Sum: N_TT(M) = (2 x 0 + 1) x 1 = 1. The eigentensor is U(2)-invariant and mu_0 is in (-33/20, -13/8).

Consistency, not used in the proof:
- mu_0 = -1.629900917873 (three independent numerical methods; BAR-C certified [-1.629900917897, -1.629900917866]).
- mu_b = lambda_1 - 2 = -0.116996274.
- Liu (Zenodo 23598158) finds N = 1 numerically.
- Biquard-Ozuch and Hall-Haslhofer-Siepmann prove N >= 1. Our ctrl-a/RR-1 reproduces this lower bound independently.

## 4. Ingredient ledger
| # | Ingredient | Status |
|---|---|---|
| A1 | nu certified root; uniqueness in (0,1) | PROVED (exact rationals + Arb ball) |
| A2 | ellipticity, discrete spectrum, smooth eigentensors, min-max | STANDARD cited; opened in Schwahn-Semmelmann Def. 2.19; Besse appendix not opened |
| A3 | orbit structure, (j,q) cells, multiplicity 2j+1, low-cell list complete | PROVED analytically here (Page p. 5 opened; Peter-Weyl STANDARD, not opened); cell labels re-derived by REFEREE-T |
| A4a | Weitzenböck L = nabla*nabla - 2R | STANDARD cited, OPENED (GH (11); SS Def. 2.19, p. 12; ST (2.16)) |
| A4 | cell form Q = int[p|Y'|^2 + wY*AY], p = U b^2 sin chi, w = K b^2 sin chi | PROVED analytically here; entries of A computer algebra, independently re-derived (REFEREE-T, refereed CORRECT) |
| A5 | bolt components with W1 != 0 vanish; Riccati end terms vanish | PROVED analytically here (from finite energy) |
| H1 | finite-energy bounded trial tensors are in H^1 | PROVED analytically here (log cutoff) |
| A6 | Riccati identity + jump count | PROVED (RESULT-L), refereed CORRECT |
| A7 | interval certificates L1, L2, ctrl-a/b/c | PROVED computer-assisted; machinery refereed CORRECT (REFEREE-L items 1-2); L1, L2, ctrl-a independently re-certified by REFEREE-L; ctrl-b/c NOT independently replicated (blind certificate v10 pending); re-run here with exact rationals: all CERTIFIED |
| A8 | Rayleigh-Ritz lower counts RR-1/2 | PROVED computer-assisted (refereed as part of the controls); re-run here with exact rationals: CERTIFIED |
| T | BAR-T: all j >= 3/2 and the 14 other low cells positive | PROVED computer-assisted, refereed CORRECT (REFEREE-T) |
| G1 | TT (+) Im delta*_0 orthogonal decomposition | STANDARD cited; analog OPENED (SS eq. 2.2); Berger-Ebin 1969 not opened |
| G2 | Delta_L intertwines delta, delta* and trace on Einstein; Bochner | STANDARD cited, OPENED (SS p. 12); lab numerical check on Page for the exact part |
| G3 | Lichnerowicz lambda_1 >= 4Lambda/3; Obata rigidity | STANDARD cited, OPENED (Obata 1962 Thm 1, Thm A) |
| G4-G5 | coclosed gauge >= 0; gauge eigenvalues > -2Lambda/3; eigenspaces below -2/3 are TT | PROVED analytically here |
| S | invariant gauge mode with lambda_1 - 2 in (-2/3, 0) (RQ(x) closed form) | PROVED here, exact arithmetic |
| -- | old A10 (BAR-C lambda_1 enclosure) | NO LONGER USED |
| -- | ASSUMED | nothing beyond the STANDARD-not-opened items (Peter-Weyl; Besse elliptic appendix; Berger-Ebin original) |

## 5. Citations: what was opened
OPENED this session (copies in v11_proof/refs/ or sources/):
- Page, arXiv:0912.4922v1: eqs. (12), (13), (19), (20), (26), p. 3 table, p. 4-5. Local copy.
- Shi-Turiaci, arXiv:2504.00900v3 (refs/st/):
  - eq. (2.16), p. 7;
  - eq. (3.18) and its hypothesis "for a generic Einstein space that is connected and M != S^D", Sec. 3.4 (PDF p. 15);
  - the conjecture "it is reasonable to conjecture that the Page geometry has a single negative mode", Sec. 4.4.5, eq. (4.76)
    area, PDF p. 32.
- Gibbons-Hartnoll, arXiv:hep-th/0206202v2 (refs/gh/): eq. (11), Lichnerowicz operator.
- Schwahn-Semmelmann, arXiv:2507.18463v3 (refs/ss/): eq. (2.2), Thm 2.4, Def. 2.18-2.19 and the paragraph after it (PDF p. 12), K(R) = 2E - 2R° (PDF p. 13).
- Obata, J. Math. Soc. Japan 14 (1962) 333-340, doi:10.2969/jmsj/01430333 (J-STAGE scan, refs/obata/): Theorem A (p. 334),
  Theorem 1 with (1.5)-(1.6) (p. 335).
- Johansson, "Arb: efficient arbitrary-precision midpoint-radius interval arithmetic", arXiv:1611.02831 (abstract page). The
  certificates use python-flint's Arb.
STANDARD, not opened:
- Peter-Weyl for SU(2): Bröcker-tom Dieck, GTM 98, Ch. III.
- Elliptic regularity and spectral theory on closed manifolds: Besse, *Einstein Manifolds* (1987), Appendix.
- Berger-Ebin, J. Differential Geom. 3 (1969) 379-392.
- Lichnerowicz's original eigenvalue bound: *Géométrie des groupes de transformations*, Dunod 1958. Its content is contained in
  Obata Thm 1, which was opened.
- Page's original paper, Phys. Lett. B 79 (1978) 235. The metric is used from 0912.4922, which was opened.
Cited as prior or lab context, opened by earlier gates (B1 LEAD-VERIFY, LOG):
- Liu, Zenodo 23598158;
- Biquard-Ozuch 2310.10109, Thm 7 / Ex. 9;
- Hall-Haslhofer-Siepmann 1111.4981, Thm 1.6;
- Hennigar-Kunduri-Sievers-Wang 2412.19879.

## 6. What a skeptic should check
1. **The cell matrix A (A4).**
   - This is the largest computer-algebra object. It was re-derived once independently (REFEREE-T).
   - REFEREE-T noted that T_1's exact diagonality is asserted symbolically and checked in floats, but not inside the ball arithmetic.
   - A second check from a different formalism (e.g. Lichnerowicz on the full 4D tensor by an independent CAS) would close the gap.
2. **The (0,0) restart certificates at -7/20 and 0** (ctrl-b, ctrl-c).
   - These are the only certificates that use conjugate-point restarts. REFEREE-L did not replicate them.
   - The blind second implementation in v10_blindcert/ is **PENDING** (results/ empty at the time of writing). Until it returns, steps
     4-6 of Sec. 3 rest on one implementation, plus the referee's partial spot-check at -33/20.
3. **A5 in the code.**
   - The certificate's S_H acts only off the bolt kernel, and the kernel and charges are exact integers (REFEREE-L ref_struct.py).
   - Check that no certificate puts a nonzero S on a kernel component at a bolt end: S = S_H + sin^2 M guarantees this.
4. **Gauge argument (Lemma G).** The constants are -2Lambda/3 (Lichnerowicz-Obata, n = 4) and 0 (coclosed). They come from cited,
   opened statements plus two short computations written above. The decomposition G1 was opened only in a survey's L_X g form; the
   trace-free version is our one-line adaptation.
5. **Lemma S.** RQ(x) = 2(nu^4 + 6nu^2 - 15)/(3(nu^2 + 1)(3nu^2 - 5)) can be checked by hand from eq. (26). It is about 1.88302,
   safely below 2.
6. **Documentation discrepancy, harmless.** RESULT-L's table quotes "1100 leaves per half" (L1) and "715" (L2). Those numbers are from
   an earlier run (v9 logs/certs1.log). The final certificates use 284 and 388 leaves, as reproduced here.
7. **Thresholds of BAR-T.** BAR-T's per-cell bounds are float-derived lambdas, certified as "> lambda". Only their positivity is used.
8. **Not claimed.**
   - Anything about Young's or HKSW's equations.
   - The phase of Z_Page beyond quoting Shi-Turiaci's formula.
   - Any Lambda > 0 metric other than Page.

## 7. Files
- v11_proof/seat/:
  - cert_exact.py (threshold-exact certifier, derived from cert_run.py by a 6-line diff)
  - rr_exact.py
  - rq_x.py (Lemma S)
  - run_all_exact.sh
  - logs_v11/
  - SHA256SUMS-v11.txt
  - unedited copies of the v9 seat (cellop.py, cert_core.py, halfdata.py, nuball.py, rr.py, sym.pkl, S_*.pkl, ...)
- v11_proof/refs/: st/ (Shi-Turiaci), gh/ (Gibbons-Hartnoll), ss/ (Schwahn-Semmelmann), obata/ (Obata 1962 scan + page renders).
