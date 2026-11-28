# REFEREE-P1: hostile referee of PROOF-P (su(2) partner modes, Theorem C)

Referee seat, 2026-11-07. Object: `v15_partners/PROOF-P.md` (OPENED, all 461 lines). Background OPENED: DOCTRINE.md (all),
BAR-P1, BAR-P3, SCOPE, REFEREE-K2 lines 55-60. Independent code: `v15_partners/refereeP1/` (`jet.py`, `metrics.py`,
`run_tests.py`, `bookkeeping.py`; hashes `SHA256SUMS.txt`; logs `log_<geom>.txt`, results `res_<geom>.json`). Nothing was
imported from proofP/ or seatU/. I read proofP/c_geom.py lines 478-505 only after my verdicts, to match one normalisation.
Every run went through memcap (peak 0.06 GB). All arithmetic is exact rational (truncated Taylor jets of order 3 at a rational
point): "0" in this report means exactly zero, not a small number.

## In plain words
The main results hold up. I redid the hand algebra and wrote my own engine, and on five spaces the author never used, every
identity came out exactly zero: complex projective plane with random symmetry triples, hyperbolic 4-space and anti-de Sitter
with triples that do not form a semisimple algebra, Kerr-de Sitter, and flat space. The tests can fail: a fake symmetry, a wrong
coefficient, or a dropped correction term each gives a clearly nonzero residual. What needs fixing is wording: "mode" should be
"eigentensor, possibly zero" until the non-vanishing gap is closed; one plain-words sentence about Lambda = 0 claims too much;
and no novelty word should appear until the prior-art gate for Lemma B and Theorem C has been run.

## Independent tests (all exact; controls in brackets must be nonzero)
| metric (sig, Lambda) | Lemma 1' D1'/D2/D3 | Lemma B eig, div [5 Lambda] | Thm A' eig, div [drop Phi] | Thm C eig/div/tr [1/(4 Lambda)] | other |
|---|---|---|---|---|---|
| CP^2 Fubini-Study (++++, 6), 3 generic su(3) triples, 2 pairs | 0 [no *dY: 16-35] | 0, 0 [34-39] | 0, 0 [105-233] | 0 [52-116]; abs. Hhat 7-29 | Claim A: block su(2) (c=2) and real so(3) (c=1): 0; Claim B (below) |
| H^4 (++++, -3), (D;T0,T1), (T0;D,T1) solvable, (D;T0,C0), (M01;T0,C1), 3 generic | 0 | 0, 0 | 0, 0 [0.4-475] | 0 [0.2-238] | Claim A, rotation so(3): 0 [spin-1: 1.24] |
| AdS_4 Poincare (-+++, -3), same triples | 0 | 0, 0 | 0, 0 | 0 | |
| Kerr-dS (M=1, a=1/2, Lambda=3/100), (dt;dt,dphi), (dphi;dt,dphi) | 0 | 0, 0 [0.008] | 0 (Phi=0) | 0 | degenerate control; this is PROOF-K on Kerr-dS |
| flat R^4 (0), generic iso(4) triples | 0 | 0, 0 | 0, 0 [16-203] | Delta_L Phi_beta = 0, div = 0 | left su(2): S TT, harmonic; linearised Riemann of S 4.5-6, of K(Li;Ri) 0 |
| null: H^4 with a NON-Killing field x0^2 d1 | - | 0.89 | 1.95 | - | the instrument fires |

Claim B on CP^2 (c = 2, Lambda = 6): P1 with coefficient c/(2 Lambda) = 1/6: eigen, div, trace all 0, abs. P1 = 0.128. With the fixed
coefficient -1: eigen 78, div 14.5. With no quadratic term: 11.2. The literal first sum equals tf H(xi;Z1,Z2): difference 0.

## Verdicts

**Lemma 1': CORRECT.** I redid every step by hand. (D1'): d omega = L_V G - i_V dG, L_V *dW = *d[V,W]-flat, and
dG = d*dW = *delta dW = -2 Lambda eps_eabd W^d. The move eps_eabd -> eps_abed is a 3-cycle (even), so the sign is right (gap G1
closed for D1'). (Tr), (L) and (D3) also check: delta *dY = 0 because dY is closed. Machine: exact 0 on 5 metrics for
non-commuting pairs (abs. [U,V] up to 12); the control without *dY gives 1.2-35.

**Theorem A': CORRECT.** By hand: the E4 bracket sum gives exactly -2 Phi_beta (this needs beta antisymmetric, which is Lemma Q).
In the divergence, the eleven terms reduce as claimed: the (K2;K1,Z) and (K1;K2,Z) terms cancel two pairs and leave
-2 omega_{[K1,K2]Z}, so 4 div tf H = Phi_alpha (gap G1 closed). The E2 table checks out. Machine: exact on solvable, generic and
Lorentzian triples.

**Claim A: CORRECT.** The Phi contraction gives 3c(delta_xb g_a - delta_xa g_b). Summing against eps_fab gives
6c eps_fag g_a, which is antisymmetric in (f,g) because eps_fag = -eps_gaf. So the symmetric part is free of Phi. I checked the
decomposition P = M/4 + delta N/2 by hand and exactly (`bookkeeping.py`). Machine: four su(2)s with c = 2, 1, 1, -2, on CP^2, H^4
and flat space; none of these is an author metric. Fix (wording): drop "c = 0 gives back the abelian case". At c = 0 the algebra
is not su(2).

**Lemma B: CORRECT WITH FIXES.**
- I redid the (B2) proof line by line, including the step where the derivative of Y commutes with X. It is right.
- The (B1) identity Rcirc(XY) = R(X)Y + XR(Y) - Lambda XY checks on the R_0 part.
- The Schur dimension is right: Hom_SO(3)(2 x 1, 1) is 1-dimensional, and Lambda^2 T = (1,0)+(0,1) has no (1,1) component.
- The machine tests include metrics with nonzero Weyl curvature (CP^2, one chirality; Kerr-dS, Lorentzian).
- Fix 1: the any-signature transfer must say that both sides are linear in s = sqrt|det g|. Otherwise s^2 = +-det g breaks the
  polynomial argument. Here no s^2 ever appears, so the transfer is valid.
- Fix 2: state plainly that beta is trace-free but NOT divergence-free. It is not a mode by itself. This matters on S^4, where
  4 Lambda is not a TT eigenvalue.
- Fix 3: the k = 1 constant rests on one hand example plus machine checks. That is acceptable, but label it that way.

**Theorem C: CORRECT WITH FIXES.** The assembly is right: -2 Phi + (1/(2 Lambda))(4 Lambda Phi) = 0, and
Phi_alpha/4 - (1/(2 Lambda))(Lambda/2) Phi_alpha = 0. Dimensions check: Phi_beta carries two more derivatives than H, and
1/Lambda carries length squared. In the commuting limit it reduces to PROOF-K. Machine: exact on CP^2 (su(3)), on non-semisimple
H^4 and AdS_4 triples, and in Lorentzian signature. Fix: replace "is an exact TT 8 Lambda mode for EVERY Killing triple" with
"is TT and satisfies Delta_L = 8 Lambda (it may vanish; G3)". A corollary worth stating: on a closed Einstein manifold where
8 Lambda is not a TT eigenvalue, every Hhat vanishes identically.

**Claim B: CORRECT.** P1 = Hhat(xi;Z1,Z2). The coefficient is c/(2 Lambda), confirmed at (c, Lambda) = (2, 6), and the fixed -1
fails there. The scaling check is consistent (Z -> lambda Z sends c -> lambda c). Fix: log this as a narrow correction (doctrine
74) of the earlier P1 formula wherever it is quoted with the coefficient -1.

**27-tensor bookkeeping: CORRECT.** Exact: 4 + F has eigenvalues {4: 8, 1: 19}, i.e. Delta_L/Lambda in {8: 8, 2: 19}, and
(B-4)(B-1) = 0, so the matrix is diagonalisable. The 8-eigenspace is exactly the H-span (rank 8), F kills H, and the cyclic sum is
0. The triangular H/beta picture is right as an operator statement. "Every other direction is gauge" is interpretation, not
proof. Keep it labelled EXPLAINED.

**Lambda = 0 gauge (flat R^4): CORRECT. Plain-words sentence: WRONG (overclaim).** My linearised Riemann of S^{fg} is 4.5-6. The
author's 36 is the same quantity for M^{fg} + M^{gf} = 8 S. The K control gives 0. But "genuinely new physics-type objects even
when Lambda = 0" does not follow: on flat R^4 these are cubic polynomial TT harmonic tensors, and such tensors are plentiful.
Fix: "on flat R^4 the quintuplet is not locally a coordinate change (its linearised curvature is nonzero)", and nothing more.

**"1/2 is the only value": CORRECT WITH FIXES.** Uniqueness rests on the exploration scripts (explore2), not on a hand proof.
Say so.

**Non-vanishing (G3), curved Ricci-flat gauge (G4): NOT CHECKED (open, as the author says).**

**Prior art (G6): NOT CHECKED beyond one search.** One web search (SNIPPET level, no relevant hit) does not count as a gate.
Lemma B could be classical. No Zenodo query was run.

## What blocks release
The mathematics does not block it. Three things do:
1. The wording fixes above: "mode" -> "eigentensor, possibly zero"; the Lambda = 0 overclaim; c = 0.
2. The prior-art gate for Lemma B and Theorem C, under all their names (doctrine 9, 11, 102). Until it is done, no "new" or
   "first".
3. Doctrine 31: Theorem C and Lemma B now have a blind second implementation (this one). Record it in the ledger.

## Single next strike
Run the prior-art gate on Lemma B (search arXiv and Zenodo by mechanism: "Lichnerowicz Laplacian" with "Killing 2-form",
"self-dual x anti-self-dual", "symmetric product of Killing forms", "4 Lambda", "conformal Killing-Yano"). Plant PROOF-K's
published-K analogue in the batch as the positive control. Then attack G3 by evaluating Hhat in closed form at one point of S^4
for a generic so(5) triple, to show it is not identically zero.

Sources: web search SNIPPET only, no relevant hit (https://arxiv.org/pdf/2507.18463, https://arxiv.org/pdf/2304.10607
returned as general background; not opened).
