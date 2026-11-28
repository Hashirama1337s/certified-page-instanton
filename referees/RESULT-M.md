> **Lead annotation 2026-11-06:** read with LEAD-NOTES-M.md and REFEREE-M.md. The maths below is refereed CORRECT. But lines 18-19 ("That is Young's 1983 number ... evidently ... HKSW added the F slip") are INFERENCE: who introduced which slip is UNDETERMINED until Young 1983 is read. An equally good story: Young's printed text carried the F typo and HKSW coded it faithfully.

# RESULT-M — the correct master equation for the U(2)-invariant TT cell, and where Young / HKSW go wrong

Seat: BAR-M builder (cross-check seat, not blind: I read NOTES-A, NOTES-B, NOTES-Y, REFEREE-B3, the FEM/out spectra and the
HKSW TeX). Fenced paths (v5_allsectors/seatB/, results/N_B.json) not opened. Every Python run under memcap 8 GB; the longest
single run (m4_M.py) took roughly 10-15 minutes, one job at a time. Scripts and logs: v6_master/seat/ (sha256 list at the end).

## In plain words
1. Young's idea is right: the TT problem in this cell really does collapse to ONE second-order equation for one component,
   h_xx, with the eigenvalue appearing only as "-lambda~/A times h_xx". No approximation is needed. The reason is simple: the
   transverse condition fixes the sphere component c from h_xx and its first derivative, and the xx-row of the operator never
   differentiates the other components.
2. Our own derivation of that equation reproduces our known spectrum (-1.629900917873, 3.790901019650, 9.347555529177,
   16.755354333442, 26.013740375056) to about 1e-12. Its exponents at both bolts and at the equator x = 0 are whole numbers.
3. HKSW's printed equation (3.4)-(3.10) differs from the correct one by exactly two slips:
   - (3.9): the factor (3 + nu^2 + x^2) must be (3 + nu^2 x^2). This one-symbol slip is what creates the strange
     exponents p- = 0.8626 and p+ = 1.8922 at the bolts and 2.948 at x = 0. With it fixed they become 1, 2 and 3.
   - (3.6): in D the term 3 E B'/(2B) must be 3 E B'/B.
4. Fixing only the first slip gives lambda~0 = -5.747354784568. That is Young's 1983 number (-5.75 < lambda~0 < -5.74).
   So Young's own equation evidently had the correct F but the D slip, and HKSW added the F slip when they copied it.
   Keeping both slips gives -6.441420275798, which is HKSW's Table 2 value to every printed digit. Fixing both gives our
   -5.277728869595 (= -1.629900917873 Lambda).
5. Scored against the bar as written: M3 predicted that ONE term would carry the whole gap. It takes two, so M3 is FAILED
   by its letter. The full difference is still located exactly: two terms, each of which accounts for one published number.

## M1 (positive control): HOLDS
Reduction (exact, smallest possible: one ODE). In HKSW's chart (TeX l.233: g = S[dx^2/A + alpha^2 A sig3^2 + B(sig1^2+sig2^2)],
A, B of (2.2), S = 3(1+nu^2), Lambda = 1), with h = a e0e0 + c(e1e1+e2e2) + b e3e3 in the orthonormal frame and h_xx = (S/A) a:

    y = h_xx :   y'' + C y' + D y = -(lambda~/A) y,    lambda~ = S mu
    C = 2A'/A + B'/B - 2F'/F
    D = 2(A'/A)' - (B'/B)^2 - 2(A'/A + E) F'/F
    F = A'/A - B'/B,   E = (AB)'/(AB)
    and the rest of the tensor is fixed by  c = -(a' + E a)/F,  b = -a - 2c.

Equivalent form for the frame component a: a'' + (B'/B - 2F'/F) a' + [(A'/A)' - (B'/B)^2 - E(2F'/F + A'/A)] a = -(lambda~/A) a.

Derivation (generic_M.py, verify_M.py; geom.py = seat A's controlled frame engine, copied byte-identical):
- (div h)_0 = a' + (2C'/C + B'/B)_g a - 2(C'/C)_g c - (B'/B)_g b (geom functions; log: generic_M.log). It contains a' but no b', c'.
  With b = -a - 2c and the HKSW frame functions (Ag^2 = S/A, Bg^2 = 4 S alpha^2 A, Cg^2 = 4 S B) it reads a' + E a + F c = 0.
- (L h)_00 contains a'', a', a, b, c and no derivative of b or c (generic_M.log, "L00 contains b',c',b'',c'': all False").
- Insert c and b into (L h)_00 = mu a: one ODE for a, with mu only in the term mu (S/A) a. Change unknown to y = (S/A) a.
- verify_M.log: c(a,a') = -(a'+Ea)/F TRUE; mu-term coefficient S/AH; C_ours - closed form = 0; D_ours - closed form = 0
  (sympy, with A(x), B(x) left as GENERIC functions, so these identities are pure algebra).
- Why this one ODE is exact (not a necessary condition only): the local TT eigen-solutions in the even diagonal cell form a
  2-dimensional space (trace-free system: 4 dimensions; TT costs 2 conditions because div h obeys a 2nd-order ODE, NOTES-A §8).
  The map h -> a is injective on it (a = 0 forces c = 0 through div, then b = 0) and lands in the 2-dimensional solution space of
  the a-ODE. So it is a bijection: every solution of the ODE is the a-component of a TT eigentensor, and conversely
  (away from x = 0 and the bolts, where F or A vanish; see M2 for those points).
- Note on NOTES-A §9.4 (Kol-type field not Sturm-Liouville, mu-dependent coefficients): that statement is about a gauge-invariant
  combination. For the gauge-fixed component h_xx the coefficients are exactly mu-independent. So Young's mu-independent FORM is
  exact, and the question "what approximation is it?" does not arise; the errors are coefficient slips (M3).

Numerics (run_M.py, spectrum_M.py; log run_M.log, run_M.json). Chebyshev collocation of the analytic branch. Rows at all nodes;
odd N or the even basis T_0, T_2, ... so that no node sits on x = 0, where the cleared leading coefficient vanishes.

| level | reference (FEM / seat B / v5 seat A) | ours, a-eq, both parities, N = 49 (double) | ours, even basis, mpmath dps 30, M = 25 and 30 (identical) |
|---|---|---|---|
| mu0 | -1.629900917873 | -1.629900917873 | -1.62990091787299 |
| mu1 | 3.790901019650 | 3.790901019650 | 3.7909010196504818 |
| mu2 | 9.347555529177 | 9.347555529177 | (odd level) |
| mu3 | 16.755354333442 | 16.755354333442 | 16.755354333442263 |
| mu4 | 26.013740375056 | 26.013740375056 | (odd level) |
| next | 37.12313472779 (v5 seat A ev_k0/k1) | 37.123134727785 | 37.123134727784684 |

Reference digits: seat B 30-digit Galerkin gives -1.629900917872989976 and 3.7909010196504817944 (NOTES-B). Ours agrees with these
to better than 1e-15. The other three levels agree with the FEM/v5 values to their own spread (about 3e-11). No extra levels
appear: the gauge values -0.11699627399 and 3.5787435822 (lambda_s - 2) and the h01 level 3.66484403763 are absent, as they should be.
Bar: five values to 1e-9. **M1 HOLDS.**

## M2 (exponents): HOLDS
Indicial residues: run_M.py exponents(); mpmath dps 90, evaluated at x0 + 1e-40; values rounded only when within 1e-30 of an integer.

| equation | x = -1 | x = +1 | x = 0 |
|---|---|---|---|
| ours, frame a | 0, -1 | 0, -1 | 0, 3 |
| ours, y = h_xx | -1, -2 | -1, -2 | 0, 3 |
| HKSW printed | -0.862627774774182717, -1.8922354789015578 | same | 0, 2.94845950015916841 |

Derivation (closed form): near a bolt t = 1 +- x -> 0 we have A'/A ~ 1/t, F ~ 1/t, F'/F ~ -1/t, B regular. So for a:
C ~ 2/t and D ~ 0/t^2, giving s(s-1) + 2s = 0, s = 0 or -1. For y: C ~ 4/t and D ~ 2/t^2, giving (s+1)(s+2) = 0.
At x = 0, F = 2(1-nu^2)^2 x (3 + nu^2 x^2)/[(1-nu^2x^2)(3-nu^2-nu^2(1+nu^2)x^2)(1-x^2)] (verify_M.log). So F'/F ~ 1/x and
C ~ -2/x, D regular, giving exponents 0 and 3.
Smooth tensor = exponent 0 for a (equivalently h_xx ~ 1/(1+x), the integer exponent -1). The other branch, a ~ 1/t, has
infinite L2 norm (integral of t^-2 dt). Both branches at x = 0 are analytic: even solutions start at x^0 and odd ones at x^3, so
that c = -(a'+Ea)/F stays regular. Log-freeness at the two integer resonances (bolt difference 1, x = 0 difference 3) is supported
numerically: the both-parity collocation converges fast; the six lowest lambda~ (up to 120) agree to 2e-11 between N = 41 and 49 (a check, not a
proof). Seat A proved log-freeness at the bolt for the equivalent 2x2 system (NOTES-A §8, it needs the quartic).
**M2 HOLDS** (integers).

## M3 (location): FAILED as worded (two terms, not one); full difference located exactly
Common normalisation: unknown y = h_xx (HKSW's h_00 in their chart x, the NOTES-Y reading), same A, B, W, E, and lambda~ = S mu as
in (3.5). Two checks show this is HKSW's unknown. First, with F corrected, C_printed equals C_ours identically (verify_M.log).
Second, any other unknown y -> f y would shift C by 2f'/f.

Identities used (verify_M.log, exact): W = c x^4 + b x^2 + d = A B (no quartic needed), so E = W'/W and (2b + 12 c x^2)/W = W''/W.
For any A, B: omega F = -2F' - (A'/A + 3B'/B) F, with omega from (3.10) and F = A'/A - B'/B.

Term-by-term:
- **F (3.9):** F_printed / F_true = (3 + nu^2 + x^2)/(3 + nu^2 x^2) exactly. With the fix, F_printed = A'/A - B'/B identically.
  This factor is not 1 at x = 0 (it is 1 + nu^2/3) or at the bolts (it is (4+nu^2)/(3+nu^2)). It shifts the residues of omega and
  so it produces the irrational exponents p+- of (3.13) and 2.948 at x = 0. Check: x C -> -6/(3+nu^2) = -1.94845950016 at
  x = 0 (NOTES-Y), and the exponents of the F-fixed equation are integers (table above).
- **C (3.6):** C_printed(F_true) - C_ours = 0 exactly.
- **D (3.6):** D_printed(F_true) - D_ours = -(3/2) E B'/B exactly (verify_M.log, line "(2) D_pr(F_true) - D_ours"). So the
  printed term 3 E B'/(2B) should read 3 E B'/B, and no other term of D differs.
- Without the F fix the C and D differences are larger: Delta C = omega_pr - omega_true and Delta D = (3/2) E (omega_pr -
  omega_true) - (3/2) E B'/B, with omega_pr = omega_true (3 + nu^2 x^2)/(3 + nu^2 + x^2). All of it traces back to the two slips.

Eigenvalues (even sector, mpmath dps 30, M = 25 and 30 identical; run_M.log):

| equation | lambda~0 | mu0 = lambda~0/S | lambda~ next even | matches |
|---|---|---|---|---|
| HKSW as printed | -6.4414202757981734711 | -1.9892793054248543 | 12.732772250424304576 | HKSW Table 2: -6.44142027579817, 12.7327722504243 (all digits) |
| printed, D fixed only | -6.0009704120115951007 | -1.8532568505013915 | 11.846318065651925444 | nothing published |
| printed, F fixed only | -5.747354784568241678 | -1.7749337016298661 | 13.174904280200845624 | Young 1983: -5.75 < lambda~0 < -5.74 (via HKSW) |
| printed, F and D fixed | -5.2777288695952452831 | -1.62990091787299 | 12.27519264133973113 | our spectrum (M1) |
| ours (derived) | -5.2777288695952452831 | -1.62990091787299 | 12.27519264133973113 | FEM / seat A / seat B |

The PRINTED row reproduces HKSW Table 2 with the same collocation that solves our equation. That is the instrument control.
Neither single fix reaches -5.27773, so the bar's single-term prediction **FAILS**.
The located difference is two terms, and they are independent. The F slip moves -5.747 to -6.441 (HKSW vs Young). The D slip
moves -5.278 to -5.747 (Young vs the truth).
Reading (an inference, Young 1983 not opened): Young's equation as he solved it had the correct F and the D slip. HKSW's
transcription added the F slip. The F slip is in their code too, not only in the print: their (3.13) p+- and their Table 2 both
follow from it. HKSW's (3.16) Robin sign misprint (NOTES-Y) is a third, separate slip with no effect on their numbers.
Possible origin of the D slip: the coefficient of E B'/B in D_true, written in HKSW's building blocks, is 3 = 2 x (3/2). A
dropped factor 2 is the simplest reading, but I cannot check it without Young's text.

## M4 (descriptive): HKSW's p- branch is not a branch of the true operator
- The true operator's local solutions at a bolt have exponents a ~ t^0 (smooth) or t^-1 (not L2), i.e. h_xx ~ t^-1 or t^-2.
  There is no t^-0.8626 branch at all: p- = 0.8626 exists only because of the F slip.
- HKSW's eigenfunction still defines a TT tensor of the true geometry through the exact map c = -(a'+Ea)/F, b = -a - 2c. The map
  only uses the divergence and trace conditions, so the tensor is TT by construction. Near the bolt,
  a = (A/S) h_00 ~ t^0.137372, c ~ t^0.137, and |e0 a|^2 vol ~ t^-0.725. So it has finite L2 norm and finite energy, but it is not
  C^1 at the bolts (non-smooth). It is NOT an eigentensor of the true operator, because it does not satisfy our ODE.
- Its Rayleigh quotient under the true L is -1.274 (m4_M.py). By min-max it must be >= mu0 = -1.62990, and it is. It is far
  above HKSW's -1.98928. So the finite-energy, non-smooth tensor HKSW computed does not bring the true spectrum down to -1.989.
  It is simply a worse trial tensor than the smooth eigentensor.

| trial tensor h[a] (TT by construction) | its eigenvalue in its own ODE (mu) | true-operator Rayleigh quotient | bolt behaviour of a |
|---|---|---|---|
| control: our eigenfunction | -1.62990091787299 | -1.62990091787299 (control HOLDS; pointwise num/den = mu0 at x = -0.9, -0.3, 0.05) | t^0 (smooth) |
| HKSW printed eigenfunction (p- branch) | -1.98927930542 | -1.274 | t^0.1373722 (finite L2 norm 2.271, finite radial energy 0.0446; not C^1) |
| Young-form eigenfunction (F fixed, D slip kept) | -1.7749337016 | -1.6027 | t^0 |

Method: even-basis collocation eigenvector (M = 25, mpmath), Lh = h[a_L] with a_L = (Lh)_00 from the exact reduction (Lh is TT
because div L = L_1 div on an Einstein metric). Integration by Gauss-Legendre at 60 digits, with x = -1 + s^4 near the bolt.
The control is exact to the digits shown. For the HKSW row the integrand behaves like s^0.1 after the substitution, so I quote
only 4 digits; quadrature error was not separately bounded. The boundary flux of the form, ~ t^(2(1-p-)) -> 0, vanishes, so
<h, Lh> is the energy form.
Answer to M4: there is no finite-energy non-smooth TT eigentensor of the true operator in this cell. Its bolt exponents are 0
(smooth) and -1 (not L2) only. HKSW's p- function is a finite-energy, non-smooth TT tensor, but it is not an eigentensor:
its quotient is -1.274.

## What this means
- For HKSW (2412.19879): their -6.44142 (= -1.98928 Lambda) is the exact lowest eigenvalue of an equation with two coefficient
  slips, one of them their own transcription slip. It is not an eigenvalue of Delta_L - 2Lambda on invariant TT tensors.
  The correct value in their units is lambda~0 = -5.2777288695952 (mu0 = -1.629900917873 Lambda). Their bolt analysis
  (3.11)-(3.14) (p+-, the L2 discussion, the Robin data) is an artefact of the F slip. With the correct F the exponents are 1 and 2,
  and the smooth branch is h_00 ~ 1/(1+x), exactly the borderline that Young's normalizability statement (TeX l.596-600) names.
- For Young (1983): his range -5.75 < lambda~0 < -5.74 is reproduced to the digit by the equation with correct F and the D slip.
  This strongly suggests his equation carried the D slip (inference; his paper is not opened here). His sign conclusion (one
  negative mode in this cell) survives. His value is off by 0.47 in lambda~, i.e. -1.7749 instead of -1.6299 Lambda.
- Shi-Turiaci's quoted lambda1 ~ -5.97/R^2 (= -1.99 Lambda, REFEREE-B3) inherits HKSW's number.

## Files (v6_master/seat/)
geom.py (copy of v3_control/seatA/geom.py, sha256 e8f2d8ae...), generic_M.py (+logs/generic_M.log, .pkl), verify_M.py
(+logs/verify_M.log), spectrum_M.py, run_M.py (+logs/run_M.log, run_M.json), m4_M.py (+logs/m4_M.log).
SUPERSEDED, no output used: derive_M.py (+ partial logs/derive_M.log) and compare_M.py. The explicit-sqrt symbolic route was too
slow and was stopped by me (own PID). It was replaced by the generic-function route of verify_M.py. compare_M.py was never run.
sha256 (first 16 hex): generic_M.py add9a3cb003efeb1, verify_M.py b1517b4372a234f7, spectrum_M.py 9e1d135f7d410bc6,
run_M.py d2aab8dde5dd1912, m4_M.py 95aba984a3dadedd, geom.py e8f2d8ae4b9d5749.

## Status and caveats
- Exact symbolic: the reduction and its closed form, and the term-by-term differences (sympy, generic A and B). The
  bijection argument is a short proof sketch (dimension count), not refereed.
- Validated numerics: eigenvalues (collocation, convergent across N and precisions, matching three independent earlier
  methods). They are not interval-certified here; seat A's enclosure [-1.629900917897, -1.629900917866] contains our mu0.
- Inference, not verified: that Young's own printed equation has the D slip and a correct F. Young 1983 (PRD 28, 2436) was not
  opened. The evidence is that the F-fixed, D-slip equation reproduces his quoted range to the digit. [name removed] can fetch the PDF to
  settle it by reading his C and D.
- M3 is FAILED by the bar's letter (a single-term change was predicted; two are needed). The lead scores it.
