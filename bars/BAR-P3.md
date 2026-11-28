# BAR-P3 — is the pure-su(2) partner formula a general identity? (sealed before any run)

## In plain words
BAR-P2 HOLD: the Page partners are built from twist forms of non-commuting su(2) Killing pairs (seatP/P2.json; formulas in the
lead's settle note, ledger 835f2d6433). P2 uses ONLY an su(2) of Killing fields (no central xi). If, like K, it is a general
identity, it must be a TT eigentensor with Delta_L = 8 Lambda on EVERY Einstein 4-manifold carrying an isometric su(2) with
3-dimensional orbits, not only on the U(2)-invariant family where it was found.

## Formula (fixed; reference: v15_partners/seatP/p5_dict.py, p7_family.py and the conventions of v7_symmetry/seat/cand.py)
P2(Z) = Σ_{(f,g)=(0,1),(1,0)} Σ_{b,c} ε_{fbc} [ tf(Z_g ⊙ i_{Z_b} *dZ_c) − ½ tf(Z_b ⊙ i_{Z_g} *dZ_c) ],
with Z_a an su(2) basis of Killing fields, [Z_a, Z_b] = ±ε_abc Z_c in the convention of cand.py (state it), ε_012 = +1.
Also test the su(2)-covariant completion (all ordered (f,g), f != g, and the symmetric-traceless family in (f,g)).

## Items (scored by the lead from seatU/P3.json; FAILED otherwise)
- **P3-ctrl:** on a biaxial family member (s, d1) = (3/7, -5/11), the new seat's own code reproduces P2 as a TT 8 Lambda eigentensor
  (relative residual < 1e-30 at 40 digits, 3 points).
- **P3-null:** with the su(2) structure-constant sign flipped (ε -> -ε inside the formula only), or the ½ replaced by 1, the
  residual is > 1e-3 on the same member.
- **P3a:** S^2 x S^2 (equal radii, Einstein) with the DIAGONAL SO(3) (3-dim generic orbits): P2 is TT with Delta_L = 8 Lambda,
  residual < 1e-30 at 3 generic points, and nonzero. Prediction: HOLDS.
- **P3b:** round S^4 with the IRREDUCIBLE SO(3) (acting on R^5 as the spin-2 rep): same test. Prediction: HOLDS.
- **P3c:** a local TRIAXIAL Bianchi IX Einstein metric with Lambda != 0 (no extra symmetry; constructed as a power series in the
  transverse coordinate from generic initial data satisfying the constraints, Einstein residual verified to the series order):
  same test at 3 points. Prediction: HOLDS.
- **P3-x (descriptive):** does the P1 formula (needs a central xi) have an analogue without xi on these metrics? Does any 5D or
  higher analogue with an su(2) appear (exploration, unsealed)?

## Output
seatU/P3.json: {"ctrl": f, "null": {"eps_flip": f, "half_to_one": f}, "P3a": {"resid": f, "norm": f}, "P3b": {...},
"P3c": {...}, "x": {...}}
