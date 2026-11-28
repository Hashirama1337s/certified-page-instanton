# BAR-D1 — do CLW's downhill modes leave the extreme self-dual Weyl component untouched? (sealed before any run)

## In plain words
Four certified-engine bars (E1-E4) and the certified-metric bar (A1) did not close: all hit one missing primitive (certified 2D
spectral lower bounds at degenerate rods). Smarter route: a structural one that needs no certified metric. Andersson-Araneda-Dahl
(arXiv 2410.21210, Thm 1.5 + Lemma 2.6, OPENED) prove that on a compact Einstein-Hermitian non-Kahler 4-manifold (CP^2-bar,
Page, CLW) the Teukolsky operator for the linearised extreme self-dual Weyl scalar psi_0 is positive definite, so every
linearised EINSTEIN perturbation has psi_0 = 0 (int Psi_2^{-4/3} (|C psi|^2 + 18 Psi_2 |psi|^2) = 0, Psi_2 > 0). Their Prop 3.3:
the Biquard-Ozuch destabilising tensors have linearised W+ = 0 entirely. Our conjecture (not in their paper): for a TT eigentensor
L h = mu h, psi_0(h) obeys the same identity with a mu-dependent shift, so below a threshold (including all mu < 0) psi_0 = 0
is FORCED. If so, negative modes live in {psi_0 = 0}, the first step of an analytic proof that N = b2^- on every
conformally-Kahler Einstein 4-manifold (Page N=1, CLW N=2 numerically). Page cannot test this (its U(2) kills spin-weight-2
quantities); CLW is the first real test. psi_0 = W'(h)(sigma, sigma) with sigma the weight-2 null self-dual form of the Hermitian
structure (Kahler form omega of g_K is self-dual for g; Lambda+ = <omega> + Lambda^{2,0}); on the type-D background it is
invariant under diffeomorphisms and frame rotations to first order.

## Items (scored by the lead from seatD/D1.json; FAILED otherwise)
- **D-ctrl (gauge invariance):** psi_0(L_X g) relative to || nabla nabla (L_X g) || < 1e-5 for three random smooth torus-invariant X
  on seat W's M = 30 CLW metric. And on S^2 x S^2 / CP^2 code-path checks as the seat chooses. If not: VOID.
- **D-null (map not trivial):** for the invariant-sector TT eigentensor at Delta_L / Lambda = 4.4279, ||psi_0|| / ||nabla nabla h||
  > 1e-2. If psi_0 is ~0 on every invariant TT eigentensor computed (the first 6 above the negatives): VOID (no content).
- **D1 (the prediction):** both negative TT eigentensors (Delta_L / Lambda = -0.1241, 0.4070) have ||psi_0|| / ||nabla nabla h||
  < 1e-4 (numerical floor; report it). FAILED if either ratio > 1e-2. Between 1e-4 and 1e-2: FAILED (not clean).
- **D2 (descriptive):** psi_0 ratios for the 8 Lambda K-modes and the next 6 TT eigentensors; full linearised W+ (all five
  spin-weight components psi_0..psi_4) of the two negative modes: is W+' = 0 entirely (as for Biquard-Ozuch tensors) or only
  psi_0 = psi_4 = 0?
- **D3 (theory, descriptive, unsealed numbers):** derive the Teukolsky identity for eigentensors (form of the mu shift, threshold mu*)
  and check it numerically on one positive mode.

## Output
seatD/D1.json: {"D_ctrl": {"ratios": [f, f, f]}, "D_null": {"ratio": f}, "D1": {"ratios": [f, f], "floor": f},
"D2": {...}, "D3": {...}}
