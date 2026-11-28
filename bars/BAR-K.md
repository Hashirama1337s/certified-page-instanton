# BAR-K — is K(A;B) new, or a known perturbation in disguise? (sealed before any run)

## In plain words
K(A;B) (RESULT-S6) is a cubic tensor built from two commuting Killing fields that is TT with Delta_L K = 8 Lambda K on every
Einstein metric tested. At Lambda = 0 that reads Delta_L K = 0 with K TT: a linearised vacuum solution. On Kerr, the known stationary
linearised solutions are the parameter changes delta M and delta a (plus gauge). If K is just one of those in TT gauge, then at
Lambda = 0 it is folklore, and only the Lambda != 0 statement can be new. This bar tests where the novelty could break.

## Items (scored by the lead)
- **K0 (nonzero):** K(A;B) is not identically zero on every metric where it was claimed (Page cells (1,0) and (2,0); the biaxial
  Bianchi IX family at two rational members; Euclidean Schwarzschild-de Sitter; S^4; CP^2; S^2 x S^2). Report its norm. FAILED if it
  vanishes anywhere it was counted.
- **K1 (Kerr, Lambda = 0, Lorentzian, A = d_t, B = d_phi):** compute K; verify TT and Delta_L K = 0 exactly (symbolic in M, a).
  Control: the same code on Schwarzschild (a = 0).
- **K2 (the identification, decisive):** decide whether K = c1 dg/dM + c2 dg/da + L_X g for constants c1, c2 and some vector field X
  (solve exactly; equivalently compare the linearised Weyl / Aksteiner-Bäckdahl-type gauge invariants of K with those of dg/dM and
  dg/da). Prediction: **K is NOT pure parameter change plus gauge** (FAILED if it is: then the Lambda = 0 case is linearised Kerr).
  If K is pure gauge, record that separately.
- **K3 (Kerr-de Sitter, Lambda != 0):** redo the S6 seat's Kerr-dS check that hit the 3 GB cap: K is TT with Delta_L K = 8 Lambda K
  exactly. Prediction: HOLDS.
- **K4 (descriptive):** the physical reading at Lambda > 0 (Delta_L - 2 Lambda = 6 Lambda: the shift-symmetric spin-2 point of
  Bonifacio-Hinterbichler-Joyce-Rosen 1812.08167, per PRIOR-ART-S6), with the Lorentzian meaning on Kerr-dS.
