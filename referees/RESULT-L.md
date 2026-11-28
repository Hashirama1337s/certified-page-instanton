# RESULT-L: the last three cells of the Page instanton, certified (BAR-L, boss B5b, proof track)

## In plain words
- **Cells (1/2, +1/2) and (1/2, -1/2): no downhill direction.** Every trace-free eigenvalue of L = Delta_L - 2Lambda in these
  cells is provably above 0.3 (the true lowest is 0.4577, a gauge mode; the lowest TT mode is 4.458).
- **Cell (1, 0): no downhill direction.** Every trace-free eigenvalue is provably above 0.1 (true lowest 0.2009, gauge; TT 2.525).
- **Cell (0, 0): exactly one downhill TT direction.** On trace-free tensors the cell has exactly two negative eigenvalues,
  one in [-1.65, -1.625) and one in (-0.35, -0.11). The second is the known gauge mode Hess_0 u_1 (at lambda_1 - 2 = -0.116996...),
  which is not TT. So the TT count is exactly 1, with mu_0 in [-1.65, -1.625) (BAR-C's tight value -1.6299009179 is inside).
- **Controls passed through the same code:** (0,0) trace-free gives exactly 2; S^2 x S^2 (cell j = 0) gives exactly 1, at -2.
- **Assembled with BAR-T:** N_TT(Page) = 1. This is a computer-assisted proof **modulo three lab-derived inputs that are
  not yet refereed proofs** (the cell bookkeeping, the cell form of the operator, the bolt-charge rule; items A3-A5 below).
  Nothing here has been refereed.

Sealed scorer (verdict_L.py, output in seat/logs/verdict_run.log): L-ctrl PASS, L-null PASS, L1 HOLDS, L2 HOLDS, L3 HOLDS,
L4 12 assumptions listed.

## Method (chosen because it is the cheapest thing that certifies)
Neither of the two suggested routes was needed in full. I used a **two-sided matrix Riccati (Picone) certificate**, which turns
"no eigenvalue below mu0" into a pointwise matrix inequality that the BAR-T interval-Cholesky machinery already proves.

- Cell form (chi in (0, pi), x = cos chi; chi = 0 is the bolt x = +1):
  Q(Y) = int [p |Y'|^2 + w Y* A Y] dchi, ||Y||^2 = int w |Y|^2, with p = U b^2 sin chi, w = K b^2 sin chi, A = BAR-T's cell
  matrix (cellop.py, copied unedited). A float Galerkin on exactly this form reproduces both B4 seats' trace-free spectra in all
  four cells to 1e-10 (logs/t_gal.log vs logs/ref_spec.log).
- Identity (for any Hermitian S, C^1 on pieces):
  Q(Y) - mu0 ||Y||^2 = sum over pieces of int [p |Y' + S Y/p|^2 + Y* G Y] + sum over cut points c of Y(c)* J_c Y(c),
  with G = w(A - mu0) + S' - S^2/p and J_c = S(c+) - S(c-).
  If G >= 0 everywhere, the cell has at most sum_c (number of eigenvalues of J_c that are <= 0) eigenvalues <= mu0.
- Construction (float, not part of the proof): S solves the Riccati equation at a slightly larger mu' from each bolt
  (bolt-regular solution family), one polynomial piece per half, cut at chi = pi/2. Where the family passes a conjugate point
  (cell (0,0) above -0.117), it is restarted with a rank-one jump (one negative direction each).
- Bolt singularities: S = S_H + sin^2(chi) M(chi), where S_H = -diag(s_a x ImW1_a b^2) is an explicit "Hardy part" on the
  components with W1(bolt) != 0. With it every 1/(1 -+ x) term cancels in closed form, so G/w is a bounded matrix up to and
  including the bolts. M is a Chebyshev polynomial (degree 24-30) fitted to the Riccati solution.
- Proof (cert_core.py, cert_run.py): G/w - mu0 > 0 by interval Cholesky (Arb, 128 bit) on an adaptive cover of each half,
  bolts included; nu is the certified ball. Each jump: interval Cholesky of U+* J U+ on a float subspace U+ certifies
  "at most k eigenvalues <= 0".
- Lower counts (needed only for the controls): rigorous Rayleigh-Ritz in the same cell form (rr.py), H^1 trial tensors from
  the Galerkin, integrals enclosed piecewise (8000 pieces).

## Controls (run first, same code)
| Item | Certified | Verdict |
|---|---|---|
| L-ctrl (0,0) trace-free | N(<= -1.65) = 0; N(< -1.625) >= 1; N(<= -0.35) <= 1; N(< -0.11) >= 2; N(<= 0) <= 2. So exactly 2 below 0, one in [-1.65, -1.625) (B4: -1.629900917873), one in (-0.35, -0.11) (B4: -0.116996273994) | PASS |
| L-null S^2xS^2 j = 0 (all 9 trace-free components) | N(<= 1) <= 1 (same builder + certifier; jump at pi/2 has exactly one negative direction); eigenvalue -2 exact: the constant frame vector Y0 = E4' - E7' (h = g1 - g2, parallel) satisfies A(theta) Y0 = -2 Y0 symbolically and lies in both bolt kernels. So exactly 1 below 0, at -2 | PASS |

- S^2 x S^2 used its own symbolic data provider (s2s2.py: same frame/Koszul/curvature formulas as sym.py, collapsing a1 at
  x = +1 and a2 at x = -1, a separate helicity basis per half, change of basis at pi/2); the Riccati builder, the Arb certifier
  and the jump-inertia test are the same code. Its symbolic data were Pythagorean-reduced (s2_clean.py) and checked equal to the
  raw derivation to 4e-134 at random points. Its bolt exponents are |W|/2 (kappa = 1, as in v5), not |W| (kappa = 1/2 for Page).
- Disclosure: the restart rule matters for tightness, not for validity. With restarts triggered at |S| > 40 (too low for
  S^2 x S^2, whose S_H alone is 32 at the bolts) the certifier returned the valid but loose bound N(<= 1) <= 2; restarting only
  at true poles (|S| > 2000) gives the tight bound 1 (logs/s2_run_final.out). All Page runs used the default and were tight.

- The (0,0) count at mu0 = 0 really uses two restarts (each a rank-one jump with one negative direction) and a positive-definite
  jump at pi/2: the certifier cannot get below 2, as it must not.
- Instrument checks: G/w from the cancelled formula against G computed directly from its definition with finite differences
  (chk_ghat.py): relative error < 1e-8 away from the bolts, 1e-5 at chi = 0.002 where |A| ~ 1e6 (cancellation); Arb versus float
  7e-15. Mean-value Chebyshev evaluation against direct recurrence and float: 0 inconsistencies (chk_mdm.py).

## L1, L2, L3
| Item | Cell | Certified statement | Margin to truth | Cover |
|---|---|---|---|---|
| L1 | (1/2, +1/2) | no trace-free eigenvalue <= 0.3 | lowest 0.4577 | 1100 leaves per half, jump at pi/2 PD (min eig 0.55) |
| L1 | (1/2, -1/2) | no trace-free eigenvalue <= 0.3 | lowest 0.4577 | same |
| L2 | (1, 0) | no trace-free eigenvalue <= 0.1 | lowest 0.2009 | 715 leaves per half, jump PD (min eig 0.23) |
| L3 | (0, 0) | exactly one TT eigenvalue < 0, in [-1.65, -1.625) | B4/BAR-C -1.6299009179 | from L-ctrl + gauge argument |

- L1/L2 bound TT counts trivially: TT eigentensors are trace-free eigentensors.
- L3 gauge argument: the (0,0) eigenvalue in (-0.35, -0.11) is simple; Hess_0 u_1 is a nonzero trace-free eigentensor of this cell
  with eigenvalue lambda_1 - 2 in [-0.11699627399867, -0.11699627398775] (BAR-C), inside that interval, so it spans that
  eigenspace: not TT. The eigentensor in [-1.65, -1.625) splits into TT + gauge parts with the same eigenvalue (L preserves the
  splitting on Einstein metrics); gauge eigenvalues in cell (0,0) are >= lambda_1 - 2 > -0.12 (Hess_0 part) or >= 0 (coclosed
  part), so the gauge part is 0 and it is TT.

## L4: the assembled statement
**N_TT(Page) = 1**: L = Delta_L - 2Lambda on transverse traceless tensors of the Page instanton has exactly one negative
eigenvalue, counted with multiplicity; it lies in cell (0,0) (multiplicity 2*0+1 = 1) with mu/Lambda in [-1.65, -1.625).

Ingredients:
1. Cells j >= 3/2 (all q), and the low cells (0, +-1), (0, +-2), (1/2, +-3/2), (1/2, +-5/2), (1, +-1), (1, +-2), (1, +-3): no
   trace-free eigenvalue < 0. PROVED in BAR-T (v8_tail, interval certificate; not refereed).
2. Cells (1/2, +-1/2): none <= 0.3. PROVED here (L1).
3. Cell (1, 0): none <= 0.1. PROVED here (L2).
4. Cell (0, 0): exactly one TT eigenvalue < 0. PROVED here (L-ctrl counts + RR) given A9, A10.
5. Sum with multiplicities 2j+1: 1.

Every analytic input, marked (also in results/L.json "assumptions"):
- A1 PROVED (nuball.py): nu is the certified root; all statements are about the true Page metric.
- A2 STANDARD: L on trace-free tensors of a closed Einstein manifold is elliptic and self-adjoint, discrete spectrum, smooth
  eigentensors, min-max on the H^1 form domain.
- A3 STANDARD + **ASSUMED**: U(2) acts isometrically, so the spectrum is the union of cell spectra with multiplicity 2j+1
  (Peter-Weyl). The global orbit identification (orbits = SU(2), all half-integer j, q = k + s_tau) is lab-derived
  (v5 NOTES-A section 2), not refereed: ASSUMED.
- A4 **ASSUMED** (lab-derived, numerically cross-checked): the cell form Q(Y) = int [p|Y'|^2 + w Y* A Y] with A from cellop.py.
- A5 **ASSUMED** (lab-derived), then PROVED here: components with W1(bolt) != 0 have nonzero polar-angle charge (v5 section 3 rule;
  exponents agree with v5), so for smooth tensors they vanish at that bolt; all components are bounded. This is the only endpoint
  input (it kills the boundary terms of the Riccati identity).
- A6 PROVED here: the Riccati identity and the jump-count bound (algebra, integration by parts on pieces, codimension count,
  uniqueness for Y' = -SY/p).
- A7 PROVED here (computer-assisted): the interval Cholesky covers and jump inertias. Arb is STANDARD (Johansson 2017).
- A8 PROVED here (computer-assisted): Rayleigh-Ritz lower counts for cell (0,0).
- A9 STANDARD (only in L3): TT + Im(delta*_0) splitting (Berger-Ebin), L preserves it on Einstein metrics (Lichnerowicz),
  L Hess_0 u = (lambda - 2) Hess_0 u, Delta_H >= 2Lambda on coclosed 1-forms (Bochner). Citations given from memory; not
  re-opened this session.
- A10 PROVED in BAR-C (v3 seat A, certified, not refereed): lambda_1 enclosure.
- A11 PROVED in BAR-T (see ingredient 1); it rests on the same A2-A4.
- A12 STANDARD: complex and real counts agree (L is real).

What stands between this and a theorem: (i) A3, A4 and A5 written up as proofs (they are derivations in lab notes plus strong
numerical agreement, not refereed arguments); (ii) a hostile referee of BAR-T and of this certificate (code + identity);
(iii) a blind second implementation of the low-cell certificate (doctrine 31).

## Files (seat/)
- fl.py (float cell form + Galerkin), ric.py, build.py (Riccati construction), halfdata.py (cancelled per-half pieces),
  cert_core.py (Arb certifier), cert_run.py (driver), rr.py (rigorous Rayleigh-Ritz), s2s2.py + s2_run.py (null),
  chk_ghat.py, chk_mdm.py (instrument checks), make_L.py (writes results/L.json), assumptions.json.
- Copied unedited: cellop.py, sym.py, sym.pkl, nuball.py (v8_tail), geom.py, spec.py (v5 seat A, via v8_tail).
- Certificates: S_<j>_<q>_<mu0>.pkl (polynomial data), *_cert.json / *_cert.log (verdicts); logs/certs_final.log, logs/rr.log.
