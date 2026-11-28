# TARGETS-C — hidden comparator values for BAR-C (seats may NOT read this file; fenced)

All values in units of Lambda (eigenvalues of the operator as defined in BAR-C), copied from PRIOR-ART-B1.md (gate seat; lead
verified the conversion lambda = Lambda * lambda~ / (3(1+nu^2)) and the matching ST eq. 4.75 values there).

- **T-C1 (scalar control):** first nonconstant U(2)-invariant scalar eigenvalue = 1.883003726 (J. Phys. A 58 (2025) 405204 Table 1,
  Lambda = 1; Hall-Murphy Rayleigh-Ritz 1.8830). Tolerance: the certified enclosure must contain [1.8830037255, 1.8830037265].
  Null N1 value (sqrt weight, arXiv v1 Table 1): 1.85251690621979; N1 PASSES if the null run returns |value - 1.8525169062| < 1e-6
  AND that value is outside the C1 enclosure.
- **T-C3 (tension):**
  - H (Hennigar-Kunduri-Sievers-Wang 2412.19879): mu_0/Lambda = -1.98928 (from lambda~0 = -6.44142027579817 / (3(1+nu^2));
    full: -6.44142027579817 / 3.238067... computed in the scorer from nu exactly).
  - Y (Young 1983, PRD 28, 2436): mu_0/Lambda in [-1.776, -1.773] (from -5.75 < lambda~0 < -5.74 / (3(1+nu^2))).
  - Verdict rule: H if |ours - H| / |H| < 1e-6 (H recomputed in the scorer from -6.44142027579817 and nu); Y if our enclosure lies
    inside Young's interval computed in the scorer from (-5.75, -5.74); else SLIP-<f> if, for some factor f in the list below,
    ours * f or ours / f lands within 1e-4 relative of H or inside Y; else NEITHER.
  - Factor list F (written before any run; no factor was tested against the values): 1+nu^2, 3+nu^2, 3+6nu^2-nu^4, 1-nu^2,
    3(1+nu^2), S*Lambda = 3(1+nu^2), 4 alpha^2 with alpha = 1/(2(3+nu^2)), 2, 3, 4, and all products and ratios of two elements of F.
    The scorer enumerates them.
