> Saved by the lead from the hand-back (seat c3875a2e, 2026-11-28). The text below is the seat's report verbatim.

# BLIND-SAT-1 hand-back (condensed by the lead from the seat's message; save-report could not find the seat transcript; full data in <LAB>/seats/blind-1/, SHA256SUMS.txt)

Independence: no fenced path opened; read v14_hidden PROOF-H, PROOF-H-FIXES, PROOF-K l.1-80 for definitions only (disclosed: FIXES item 5 multiplicity >= n-2, gap 7 level n-1; no d_TT or r values).

Method: embedded coordinates (spheres in R^{N+1}, Killing x->Ax; CP^2 as rank-1 projectors in Herm(3), Killing X->[A,X]); Gauss-formula covariant derivatives via torch autodiff; d_TT from kernel of [Delta_L - mu; div; tr] on monomial trial fields per torus-weight block; r = rank of H values over d_TT+40 random (isometry, torus basis, Z) instances. No Lie jets, branching, Freudenthal or prime fields.

| space | Lambda | mu | d_TT | r |
|---|---|---|---|---|
| S^4 | 3 | 24 | 105 | 105 |
| S^5 | 4 | 40 | 729 | 729 |
| CP^2 | 3 | 24 | 70 | 70 |
| S^2xS^2 | 1 | 8 | 90 | 30 |
| S^2xS^3 | 1 | 10 | 315 | 135 |
| S^3xS^3 | 1 | 12 | 1102 | 540 |

Containment residual 2.4e-15..4.0e-15; rank[eigenbasis|H] = d_TT. SV gaps 10-13 orders. Convergence across degrees/seeds (S^3xS^3 d=3 truncated 1052, d=4 and (5,4) 1102).
Positive controls (opened): Volkov-Wipf hep-th/0003081 S^2xS^2 spectrum (4->9, 6->10, 8->90, 12->139) and S^4 TT degeneracies (16->35, 24->105, 34->220). Geometry: Lambda to 1e-14. H(A) = K(A;B) to 1e-16.
Negative controls fire: cB=1.1 resid 0.021-0.037; K constant -2.2 resid 0.043-0.19 (vs 2.3e-15); non-commuting 0.25-0.70; off-spectrum mu -> 0.

EXPLORATORY (unsealed): S^2xS^2, all pointwise tensors from k, nabla k, omega1, omega2, Pi1, Pi2 at Killing degree <= 3: H family 30; commuting pairs 60; arbitrary pairs 60; everything combined 60 of 90 (two seeds); leftover 30 separated (cos 0.987). Degree > 3 not tried. [TENSION with lane + referee post hoc 90 via T_oo/T_ee.]

Curiosities (UNTESTED): r/d_TT = 1/3, 3/7, 540/1102 on products; S^3xS^3 10Lambda TT level also 540 (degree-3 run).
Instrument bug found/fixed: relative threshold gave spurious kernel 100 on S^4; absolute threshold fixed (dbg1-4.py).
Hygiene: longest run 7.5 min; peak 5.8 GB under 8 GB memcap. Key hashes: blind_result.json c59dd708c58e9f32..., summary.json 88b1d2ca7c87b157...
