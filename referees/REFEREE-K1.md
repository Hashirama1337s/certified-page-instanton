# REFEREE-K1: hostile referee of PROOF-K (T1)

Referee seat, 2026-11-07. Read before forming a verdict: PROOF-K.md only. The author's proofK/ code was **not** imported or read.
Referee scripts: `v14_hidden/refereeK1/` (rk1.py 6c36822a..., rk1_lam.py 6d433145..., rk1_ctrl.py 50c5bd31..., rk1_neutral.py
fd27ae37..., rk1_weyl.py c375b911...). Every run went through memcap; the peak was 0.06 GB.

## In plain words

I re-derived every line of the proof by hand and found no error in the mathematics. Signs, factors of 2 and normalisations all
check out, including the two places the author flagged (the Schouten step and the epsilon relabelling). Then I built my own
code and tested the theorem on a family the author never used. These are Kasner and Kasner-(A)dS metrics: algebraically
general (Petrov type I), and in Lorentzian, Riemannian and neutral signature. I used a tilted pair of commuting symmetries,
which makes the twist kappa nonzero (-8/7), something none of the author's metrics had. The theorem holds to 1e-49 by two
independent operator routes, and every control fails as it should. What needs fixing is scope and wording: "pure gauge" is
only local, there are two connectedness caveats, the 2,2,8 "eigenvalues" depend on the quotient chosen, and Lemma 2 is classical.

## Verdicts

**Lemma 1 (D1-D3): CORRECT.** I redid (D1) by a different route: I contracted with eps^{eabf} using
eps^{abef}eps_{abcd} = s*2!*delta^{ef}_{cd}, where s = sign det g. That gives (d*F)_eab = eps_eabd nabla_c F^cd, with s cancelling. So the
result is signature-free and equals the author's eps_abed form, since a cyclic 3-permutation is even. With nabla_c dW^cd = -2 Lambda W^d,
this gives d omega = 2 Lambda theta. Checking (D2): the relabelling eps_abcd = eps_cbda is a 3-cycle, so it is even. Directly,
eps_cbad = -eps_abcd, which gives -eps_abcd V^c P^{ad} = +omega_VW, and the other term is -omega_WV. Also delta omega = +sigma
(the first Bianchi identity kills the curvature term). (S1) and (S2) are consistent with the stated Riemann convention, re-derived from
the Killing commutator. Numerical check: d alpha - 6 Lambda theta = 2e-50 against |d alpha| = 3.4 on Kasner-dS (log_ctrl_curl.txt).

**Lemma 2 (kappa constant, tr S' = 3 kappa): CORRECT WITH FIXES.** The algebra is right, and kappa = -8/7 is constant at three times
on all seven runs. Fixes:
- (a) kappa is only *locally* constant. "kappa = 0 whenever the torus has a fixed axis" needs M connected. Say so in Lemma 2 and
  Section 4. The same goes for "a Killing field vanishes iff V and P vanish at one point".
- (b) Prior art. kappa is the classical **twist scalar**. OPENED: Calderbank-Pedersen, arXiv math/0105263, Sec. 3:
  "two linearly independent Killing vector fields K, K~ are (codimension 2-) surface-orthogonal if and only if (*DgK)(K,K~) and
  (*DgK~)(K,K~) are both zero. In four dimensions, these are both scalars, the twist scalars". After Lemma 3.1:
  "In the zero scalar curvature case, the twist scalars are constant, but they need not vanish."
  SNIPPET only (search result, not opened): arXiv 1012.5931, "the vacuum Einstein equations imply that the twists are constant".
  Lemma 2 must be labelled classical (Lambda = 0) or STANDARD, not new.
- (c) Kasner-dS shows kappa != 0 at Lambda != 0. So the Lambda != 0 Einstein case does not force orthogonal transitivity. The draft
  never claims it does, but should not imply kappa = 0 is generic.

**Lemma 3 (Leibniz formula): CORRECT.** Re-derived step by step. R_acbd U^c = nabla_a P_db follows from (S1) and pair symmetry. The
sP + Ps term is antisymmetric. {dw, P} is symmetric. -2 sym nabla Y = -L_Y g. No factor-2 slip.

**Lemma 4 (I), (Z): CORRECT.** Checked {u^v, Y} = 2(u.i_vY - v.i_uY) by expansion. (F1) normalisation is checked on
J = e01 + e23: J^2 = -1 and <J,J> = 4, so -(1/2)<X,X> g = -2g. The mixed terms cancel in (I), so (F2) is not even needed
there. (Z) works through Q^A P^A = -(1/4)<P,Q> g, so nabla_{omega_BA}A = -(1/4) sigma_AA B. The transfer argument is valid: both
identities are linear in eps, the frame orientation sign is irrelevant, positive-definite g is an open set in Sym(4), and C is
rational in g. Nit: say explicitly that A, B are taken with fixed index positions and P^A, P^B are lowered.

**Theorem (div K = 0, Delta_L K = 8 Lambda K, any signature, any sign of Lambda): CORRECT WITH FIXES.**
- Hand check: I recomputed div S' = -Z' and the Lambda bookkeeping (8 omega_AB - 10 omega_BA, then 6 Lambda[...] + L_{Z'}g = -6 Lambda kappa g),
  ending at 8 Lambda K.
- Independent test (my engine). Metric: Bianchi I with p = (-2/7, 3/7, 6/7), A = d_x + d_z/2, B = (2/5)d_x + d_y + (1/3)d_z. Two operator
  routes: (i) -box K - 2 Rcirc K - 6 Lambda K, and (ii) the first variation of Ric(g + eps K) minus 4 Lambda K, which uses no
  Rcirc convention at all.

| metric | sig | Lambda | kappa | E_box | E_lin | div K | 3 Lambda control |
|---|---|---|---|---|---|---|---|
| Kasner | L, R, neutral | 0 | -8/7 (sign by orientation) | 0 exact | 0 exact | 0 exact | n/a |
| Kasner-dS | Lorentzian | 1/3 | -8/7 | <=9e-49 | <=7e-49 | <=2e-50 | 1.6-5.1 (fires) |
| Kasner-AdS (sinh) | Riemannian | -1/3 | 8/7 | <=9e-49 | <=7e-49 | <=1e-50 | fires |
| Kasner-S (sin) | Riemannian | 1/3 | 8/7 | <=3e-49 | <=2e-49 | <=6e-51 | fires |
| Kasner-AdS (sin) | Lorentzian | -1/3 | -8/7 | <=3e-49 | <=2e-49 | <=5e-51 | fires |
| Kasner-dS | neutral | 1/3 | -8/7 | <=4e-49 | <=3e-49 | <=2e-50 | fires |

  Type I is confirmed: the electric Weyl eigenvalues are distinct (0.217, -0.145, -0.072 on Kasner; 0.197, -0.096, -0.101 on
  Kasner-dS), and the magnetic part vanishes by the reflection isometries.
  Controls all fire:
  - Coefficient -2 -> -1 gives E_box = 1.59. Note that div stays 0, so divergence alone is a weak test.
  - The non-commuting pair (d_x, rotation) on LRS Kasner-dS gives E_box = 3.5 and div = 3.0. The commuting pair (d_z, rotation)
    passes at 2e-49.
  - A non-Einstein exponent gives E = 0.17.
  - Dropping the kappa term in the gauge formula fails in 10 components.
- Fixes:
  - (a) "No curvature beyond Ricci enters / the Weyl tensor never appears" overstates it. The full Riemann tensor enters through
    (S1) and the first Bianchi identity and is then eliminated. Write "Weyl never has to be computed".
  - (b) K flips sign with orientation, so on a non-orientable M it is defined only locally (up to sign). Add "oriented, or locally".
  - (c) The scorecard says [A,B] = 0 is used "in 4 places", but the text lists 3. Make them agree.
  - (d) The use of commutation is correct: Route L needs [A,B] = 0 on an open set, through L_U omega = 0, not its value at a point
    (C1 alone is insufficient, as Route R itself shows).
  - The proof is entirely local, with no boundary terms.

**Section 3 (3x3 matrix, eigenvalues 2, 2, 8): CORRECT WITH FIXES.** I recomputed the matrix:
e1 -> 4e1 - 4e2 + 2e3, e2 -> -2e1 + 6e2 - 2e3, e3 -> 2e3. The eigenvalues are 2, 2, 8, with eigenvectors e1 + e2, e3 and
(1, -2, 1) = S'. **But** e1 + e2 and e3 are themselves locally gauge (this is the author's own observation). In the true
quotient by all gauge tensors they are zero, and span{e1, e2, e3}/gauge is one-dimensional with eigenvalue 8. "2, 2" are
eigenvalues of a bookkeeping quotient: only the explicit L_{nabla_w U}g and sigma terms are dropped. Fix: say so. Do not call it
"Delta_L mod gauge has eigenvalues 2, 2, 8". The Schwahn-Semmelmann citation was not re-opened by the author, and not by me either.

**Section 4, gauge at Lambda = 0: CORRECT WITH FIXES (scope).** On Kasner with kappa != 0, I verified exactly that
K = L_X g - (3 kappa/4) g with X = phi A + psi B. But alpha and beta have constant components along the Killing directions:
alpha = (0, -15/7, 8/21, -2/7) and beta = (0, 0, -8/7, 0). So phi and psi are *linear in x, y, z*. On a compact quotient (Kasner on T^3,
or any metric with periodic Killing orbits) X is not single-valued, and K is a moduli-type deformation, not a global gauge mode. In
general the obstruction is alpha(B) = (*dB)(A,B) (the second twist scalar), alpha(A) = 2 kappa, beta(B) = kappa, plus H^1 of the
orbit space. Fix: "locally pure gauge". "Generalises RESULT-K to every Ricci-flat 4-metric" also becomes local. In the
Lambda != 0 line, X_Lambda = -(1/4) phi_+ A + (1/2) psi B is wrong by a factor of 2 under the draft's own definition
d psi = omega_AA/2. It must be + psi B, or else redefine d psi = omega_AA. Checks: d alpha = 6 Lambda theta (verified), and
the (3/2) A.nu decomposition and d nu = 4 Lambda theta (hand-verified).

**Prior art for T1 itself: NOT CHECKED by me.** I ran no new search for the identity. PRIOR-ART-S6 (OPEN at its search floor) stands
untested by this seat. The Zenodo query and a Lemma-3 search ("Lichnerowicz Laplacian" "Killing" product formula) are still owed (doctrine 9).

## What blocks release

No mathematical blocker. Before release:
1. Apply the scope fixes: "locally pure gauge", connectedness, orientation, and Section 3 wording.
2. Fix the X_Lambda factor of 2.
3. Label Lemma 2 as the classical twist-scalar constancy, with the Calderbank-Pedersen citation.
4. Finish a prior-art gate on T1 and Lemma 3 that includes Zenodo.

## Single next strike

Run the prior-art gate on the T1 identity (arXiv, Zenodo, and the citers of 2507.18463 and of Calderbank-Pedersen), searching by
mechanism ("cubic in Killing fields" TT eigentensor, "Lichnerowicz" "commuting Killing" "twist"). The proof is sound; whether it is
new is now the only open question.
