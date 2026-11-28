# REFEREE-P2: second hostile referee of PROOF-P (independent engine; REFEREE-P1 and refereeP1/ not read)

Engine: `refereeP2/eng.py` (my own truncated Taylor jets at a point: exact rationals, or 60-digit mpmath for Page). No code from
proofP/, seatU/, seatP/. Every run under memcap (peak 0.10 GB). Einstein and Killing residuals measured in-run (exact 0 on all
rational metrics, about 1e-60 on Page). Hashes: `refereeP2/SHA256SUMS.txt`. Logs/JSON: `refereeP2/t_*.{log,json}`.

## In plain words

I tried hard to break Theorem C and could not. It holds exactly, with zero residual in exact arithmetic, on 12 Einstein
metrics, using generic, mixed, degenerate, nilpotent and solvable symmetry triples. But Lemma B is weaker than it reads.
beta(U,V) is exactly a coordinate change: beta = -(1/4) L_{alpha(U,V)} g, on every metric I tested. So the "correction" in
Theorem C only fixes the gauge. The new mode is tf H up to a coordinate change. On Page, the corrected tensors built from all
u(2) triples span exactly 16 dimensions, which is the whole 8 Lambda count. That contradicts RESULT-S6/S7's statement that the
partner modes are not built from Killing fields. At Lambda = 0 the su(2) quintuplet is really not gauge (flat and
Eguchi-Hanson). On flat space, though, it is just the classical constant self-dual-Weyl tidal mode, so it is not "new physics".

## Verdicts

**Theorem A' (any triple): CORRECT.** (Delta_L - 8L) tf H + 2 Phi_beta = 0 and div tf H = Phi_alpha/4. Both are exactly 0 on every
triple below. The "drop Phi" control fires (for example 2.3e2 on S^4).

**Theorem C (every triple, L != 0): CORRECT, WITH A FIX TO THE FRAMING.** Exact 0 for Delta_L Hhat - 8L Hhat, div Hhat and tr Hhat on:
S^4, H^4 (generic so(5)/so(4,1) triples, all 10 Killing fields); dS_4 and AdS_4 (Lorentzian, generic triples incl. special
conformal); CP^2 (generic su(3) triple, su(2), irreducible so(3), u(2) triple, repeated field); S^2xS^2 (generic, mixed,
single-factor); H^2xH^2 (aff(1)+R, non-semisimple); CH^2 Siegel domain (Heisenberg = nilpotent, plus solvable Dil/Rot
triples); Kerr-de Sitter (M=1, a=1/2, L=3/100; all triples degenerate); the rational biaxial member (s=1, d1=0); and Page (24
u(2) triples, 1e-60). Two points per metric. Logs: `t_max_*.log`, `t_curved_*.log`, `t_page_*.log`.
- Fix: since Phi_beta = -(1/4) L_{Phi_alpha} g (below), **Hhat = tf H + (1/(8L)) L_{Phi_alpha} g**. Theorem C is Theorem A' plus a TT
  gauge choice. State that, and drop the wording "Phi itself is fixable" as if it were a new structure. The 8L-vs-4L
  "triangular system" of Sec 5 is the physical sector against the gauge sector.
- Fix (Lambda = 0 sentence): "Phi_beta is TT with Delta_L Phi_beta = 0" is true but pure gauge. The same holds for the Claim B
  Lambda = 0 remark ("-c beta(xi,Z0) TT"). On Eguchi-Hanson, beta(xi,Z1) has norm 0.38 and equals -(1/4) L_alpha g exactly
  (`t_ehbeta.py`).

**Lemma B: CORRECT AS STATED; THE READING IS WEAKER/CLASSICAL.** Delta_L beta = 4L beta and div beta = (L/2) alpha are exact everywhere
(5L control fires). In every case zeta := beta + (1/4) L_{alpha#} g = 0 to all jet orders. That covers 12 metrics, including the
non-conformally-flat CP^2, S^2xS^2, CH^2, Kerr-dS, biaxial, Page and Eguchi-Hanson, in both signatures.
- Hand sketch (mine): L_alpha g = 2 sym nabla alpha = -4 beta + [curvature term]. The constant-curvature part of the curvature
  term is eps_abpc U^a V^p, which is antisymmetric in (b,c), so it drops. The Weyl part vanishes by machine. I did not prove
  this by hand.
- Also alpha = -*d(U^b wedge V^b) (Riemannian), so alpha is coclosed. (D3) gives Delta_H alpha = 4L alpha, and
  Delta_L L_X g = L_{Delta_H X} g (STANDARD, not opened) gives 4L at once.
- **beta is never TT unless it vanishes. It has no TT part.** U = V gives beta = 0 identically (Lemma Q).
- Boucetta (OPENED, arXiv 0704.1363, Thm 4.1, p.16) gives the eigenvalue "((k + p)(n + p + k − 2q − 1) + 2q(q − 1))" on the
  unit S^n ("r(X) = (n − 1)X", p.12). Take p=2, n=4.
  - 4L = 12 occurs only at q=1, k=1. The q=1 summand is built with delta* of 1-forms (Thm 4.1 item 2, "δ*(p−q)"), i.e. L_X g.
    So it is the gauge sector, and there is no TT eigentensor at 12.
  - 8L = 24 occurs only at q=2, k=3 (TT).
  - The identification of q=1 with "L_X g" is INFERRED from that formula.
- Fix: restate Lemma B as "beta(U,V) = -(1/4) L_{alpha(U,V)} g; the eigenvalue is that of alpha". Drop G6's novelty worry for
  Lemma B. It is a gauge identity.

**G3 (when Hhat == 0): PARTLY CHARACTERISED (machine, exact).** Hhat vanishes identically in these cases:
- (a) K1 is parallel to K2 (Kerr-dS (dt;dph,dph)).
- (b) The cyclic sum over any three fields.
- (c) All three fields are tangent to one 2-D factor of a product: omega = 0, so H = 0 (S^2xS^2 (R1;Ta1,Tb1)).
- (d) **Nontrivially, tf H != 0 but Hhat = 0.**
  - H^2xH^2 (P2;P1,D1): central Z with [K1,K2] = K1 on the other factor. Here tf H = Phi_beta/(2L), which is pure gauge.
  - On U(2) biaxial: sum_a Hhat(Z_a;xi,Z_a) = 0 (spin 0), and Hhat(Z1;Z1,Z3) + Hhat(Z2;Z2,Z3) = 4 Hhat(xi;xi,Z3) (spin-1 triplet,
    `t_null.py`, exact). The coefficient 4 was seen on the rational member only.
- So "nonzero wherever tested" does not cover the gauge-equivalent tf H. Non-vanishing needs a real lemma.

**Count on Page (item 5): ANSWERED, 16 of 16.** rank span{Hhat(e_i;e_j,e_k)}, u(2) = {xi, Z1, Z2, Z3}, 24 tensors, 2-point jets:
- Page (60 digits): 16. Singular values go down to 0.283, then jump to 5.4e-60.
- Rational member: exactly 16. The kernel is the 4 cyclic relations plus the 2 relations in (d) (spin 0 + one spin-1 triplet).
  This is 20 patterns = 3 x spin-1 + 2 x spin-2 + spin-0, minus 4 dimensions.
- tf H alone: rank 19 (extra gauge directions).
- These are global smooth TT 8L tensors on compact Page, so they lie in the 8L eigenspace. Seat A counted that eigenspace at 16
  (numerical Galerkin, RESULT-S6). So **u(2) Hhat spans all 16 Page modes, partners included** (conditional on that count).
- **This contradicts RESULT-S6 ("not built from the Killing fields in any way I tested, up to degree 6") and RESULT-S7 S7b
  ("P1 NOT in Killing-only span").** Those lines need a correction annotation. Likely cause: their grammar lacked the
  beta = tf{*dU,dV} block or the TT gauge. Not checked.

**Claim A at L = 0 (flat): CORRECT ON THE FACT, OVERCLAIMED IN READING.** S^{fg} is TT with Delta_L = 0. Its linearised Riemann is
nonzero and constant, max component 4.5 and 6 with my normalisation, c = -2. The jet gauge test is inconsistent (rank 50 -> 51).
- Controls: L_Y g + 2g is consistent; K(xi;Z0) is gauge, as PROOF-K says; a random h is inconsistent.
- New finding: all five delta R are **self-dual** (ASD residual 9-12, SD residual 0), Ricci-flat, and of rank 5. So on R^4 the
  quintuplet is exactly the 5-dim space of constant self-dual Weyl tidal modes (h ~ W x x), modulo gauge. These are classical,
  quadratically growing solutions.
- Fix: delete "genuinely new physics-type objects even when Lambda = 0".

**L = 0 curved (G4), Eguchi-Hanson: S^{fg} NOT GAUGE (machine, exact).** EH a=1, Euler form, Ricci = 0 exact, c = -1. S^{fg} is TT
with Delta_L S = 0 (exact, 2 points).
- The order-1 jet gauge test (unknowns: X to 2nd order, plus c) is inconsistent at both points (57 -> 58).
- Controls in the same batch: L_Y g + 2g consistent (57/57); K(xi;Z0) consistent (gauge); random h inconsistent.
- Not one of EH's 3 L^2 zero modes: the S^{fg} span is a spin-2 su(2) irrep (5-dim) and cannot sit inside a 3-dim invariant
  space (rep-theory argument, INFERRED). So it is a non-normalisable zero mode.
- Instrument note: my first EH run had a jet-order bug in my linearised Riemann (the control fired, 57 -> 58). It was fixed and
  re-run. The old log is renamed SUPERSEDED_*. The flat rerun after the fix is in `t_lam0_flat_fixed.log`.

**Claim A (L != 0), Claim B, Lemma 1': NOT INDEPENDENTLY RE-CHECKED beyond Theorem C.** Theorem C covers (xi;Z1,Z2) and the su(2)
triples on CP^2/biaxial/Page; Phi = 0 for su(2) and Heisenberg triples is exact. Sealed bars: PROOF-P scores no BAR item, so N/A.

**Prior art: SNIPPET only.** Sumitomo-Tandai (Osaka J. Math. 20, 1983) "studies the Lichnerowicz operator on the standard sphere
restricted to ... symmetric tensor fields generated by Killing vector fields" (search snippet,
ir.library.osaka-u.ac.jp/repo/ouka/all/8429/ojm20_01_07.pdf, not opened). That is relevant to S^4 novelty. Zenodo not queried.

## Release blockers
1. Restate Lemma B and Theorem C as gauge statements (Hhat = tf H + L_{Phi_alpha} g/(8L)).
2. Correct RESULT-S6/S7: all 16 Page modes are u(2)-Killing-built.
3. Remove the "new physics at L = 0" sentence (flat = constant SD Weyl).
4. Open Sumitomo-Tandai and run the Zenodo gate.

**Single next strike:** prove zeta = beta + (1/4) L_alpha g = 0 by hand (the Weyl term). Then prove the rank-16 claim on Page
symbolically: span{Hhat over u(2)} = 8L eigenspace, cell by cell against closed_PAGE_{1,2}_*.pkl.
