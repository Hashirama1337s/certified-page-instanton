> Saved by the lead from the hand-back (seat e416391d, 2026-11-28). The text below is the seat's report verbatim.

RELEASE REFEREE round 1, certified-page-instanton (seat referee-2). No report file written (hand-back only). Nothing in the staged repo or lab files was edited. Every Python run under memcap 8 (peak 0.93 GB). No run over 10 min, so tricks check not needed.

## In plain words
Theorem 1 holds up: the count logic is complete, the fresh-copy replay of the blind certificate passes, and my own independent computation reproduces the gauge eigenvalue to 18 digits. I read the blind code and found one real instrument bug: the quadrature error bound is too small by a factor 9. Re-running with the corrected constant gives identical 18-digit balls, so the printed window stands, but the code and its docstring must be fixed. The rest is wording: stale lines in the lab proof note, three README sentences wider than the evidence, and an unsourced step in the Li-Sun corollary that a two-line argument removes.

**Release verdict: READY AFTER FIXES.** No mathematical blocker.

## Verdicts

| # | Item | Verdict |
|---|---|---|
| 1 | Theorem 1 and proof chain | CORRECT WITH FIXES (lab note only) |
| 2 | Blind certificate code | CORRECT WITH FIXES |
| 3 | Lean statement match | CORRECT |
| 4 | iota(Page) = 1 corollary | CORRECT WITH FIXES |
| 5 | HKSW wording, Goncalves framing, credits | CORRECT WITH FIXES |
| 6 | Hidden-symmetry part | CORRECT WITH FIXES |
| 7 | Numbers | CORRECT WITH FIXES |
| 8 | Retained pickle | make it opt-in |
| 9 | Plain-words README | CORRECT WITH FIXES |

### 1. Theorem 1: CORRECT WITH FIXES
REFEREE-PROOF's conditional verdict is re-confirmed; its three conditions are met.
- **Blind certificate back:** cell (0,0) has exactly 2 trace-free negatives with lambda_3 >= 2, which replicates ctrl-b and ctrl-c by another method.
- **Credit fixes:** applied in paper.md and the README.
- **Fresh gate:** PRIOR-ART-RELEASE.md, and `lab.py searchcheck QUERIES.log` prints "search floor OK".
- **Counts:** 5+6+7 = 18, 68 and 81 recomputed.
- **Five (0,0) counts:** they force mu_a and mu_b simple, with no eigenvalue hiding on a threshold edge.
- **Lemma G constants:** 4/3 - 2 = -2/3 checked.
- **Lemma S:** closed form 1.883019172698916993094627, equal to my direct quadrature.
- **RR lower counts:** negative-definite K - bM on 1 and 2 trial tensors gives min-max counts; the -163/100 control is refused.
- **Not re-derived this round:** the tail constant alpha = 2nu/K (REFEREE-T), and the "M scaled by 0.7" mutation.

Fixes, all in proofs/PROOF-PAGE.md. It is shipped as a lab note, so either edit it or list these in paper.md:291-293 and PATCHES.md.
- l.3: "Status: PROOF DRAFT" contradicts the README's "PROVED", and paper.md:292 says the header was updated.
- l.22: "For j >= 3/2 ... one closed-form inequality" is wrong. New text: "for j >= 4 one closed-form inequality; j = 3/2..7/2 cell by cell".
- l.263: "fail at the first leaf" is REFEREE-PROOF fix 3(b), never applied.
- l.306 (row A7): "blind certificate v10 pending" is stale.
- l.349-352: PENDING; this one is already disclosed.

### 2. Blind certificate: CORRECT WITH FIXES
Fresh-copy replay (`python tools/replay.py blind`, default JSON mode): `[replay] blind: PASS`, exit 0. TT enclosure [-1.6299009178729902, -1.6299009178729897], identical to the shipped one.

What I read and found sound:
- **Lehmann-Maehly:** kappa ordering, positive-definite denominator and index bookkeeping (rho <= lambda_{r+1} with r trial vectors).
- **Riccati index:** Taylor model plus Cauchy tail, jump signs for both run directions, junction inertia by congruence with Gershgorin, and the structure of the bolt end panels.
- **Rounding:** `make_json.py` steps one ulp outward, which covers the nearest-rounding in `cert_cell.py`.

Defects:
- **(a) Bug, code/blind/lehmann.py:142.** `rhoE ** (-2 * nq)` should be `rhoE ** (-2 * (nq - 1))`; fix the docstring too. The theorem is for an (n+1)-point rule, so 40 nodes give rho^-78, not rho^-80. The error bound is under-stated by 9. My patched re-run of c00 gives the same balls: lower `[-1.62990091787298998 +/- 3.54e-18]`, upper `[-1.62990091787298998 +/- 4.09e-18]` at N=18. Harmless for every printed digit.
- **(b) code/blind/ric3.py:182.** `okS = float(sig.lower()) > poly + tail` has no rounding slack. Measured minimum relative margin over 505 Taylor panels in four cells: 0.0159. Add a factor (1+1e-9).
- **(c) Per-cell JSON floats.** `cert_cell.py` writes `float(lo), float(hi)` rounded to nearest, so cell_*.json and the replay lines show "enclosure [-1.62990091787299, -1.62990091787299]", a point that does not contain the value. Only BL.json is outward. Apply nextafter at the source or relabel.
- **(d) Coverage.** That the panels cover (0, pi) follows from the float construction and is not asserted in the verifier. Add an assert.
- **(e) S^2xS^2 control.** It feeds Lehmann a0 = -2, a1 = 1, a2 = 4 by hand, so it exercises the Riccati and junction code, not the quadrature assembly. Change paper.md:266 "same code" to "same index-certificate code". The real controls of the assembly are the scalar zero mode, enclosed in [-2.2e-25, 3.3e-27], and gauge = scalar - 2.
- **(f) Missing written step.** The lower bounds need the trial tensors in the operator domain. RESULT-BL derives this in its Appendix A3, unrefereed. Add a short lemma beside H1 (bounded, finite energy, Lu in L^2, log cutoff).
- **(g) Disclosure.** The blind seat read an earlier numerical seat's notes and geometry file (RESULT-BL l.11-12). Add one clause at paper.md:253 and README.md:19.

Independent check, my own code (odd-monomial Galerkin, exact integrals): scalar lambda_1 = 1.883003726005787012891, so lambda_1 - 2 = -0.11699627399421298711. This matches the blind tensor cell's second eigenvalue. My first run dropped a factor K in the mass weight; fixed and disclosed.

After the fixes, README.md:110 and paper.md:282 ("no referee seat has read") become "read by one referee seat; one error-constant fix".

### 3. Lean: CORRECT
- Ledger a194e46997: pass true, sha256 eca07ddb9f31b5bd... equal to the staged file, 12 theorems, standard axioms.
- Ledger 578bbc3442: FAIL at the final nlinarith ("linarith failed"), so it fails on the false step, not on syntax; sha equals the staged teeth file.
- All 12 statements say what the Section 4.5 table says.
- Nothing is claimed Lean-checked that is not.
- `page_count` and `page_gauge_window` are trivial but described accurately.
- Update paper.md:316-317 and README.md:111 from "one seat only" to two.

### 4. iota(Page) = 1: CORRECT WITH FIXES
The reading of the definition matches the source, and -2.4448514 = 1.5 x mu_0 matches Liu's table.

The unsourced maximal-torus step is unnecessary. Replace README.md:92 (the parenthetical) and paper.md:350-352 with: "the negative eigenvalue is simple and L commutes with isometries, so the identity component of the isometry group acts on the real eigenline by a continuous character to {+1, -1}, hence trivially; the mode is invariant under every isometric torus action."

PAGE-L3 wording is fair. Its ledger numbers match: lambda_2 >= 3.28661, enclosure [-1.69206, -1.62990089].

### 5. Credits: CORRECT WITH FIXES
- All opened quotes match (list under Sources).
- README.md:97 "Their computation used the first slip" should read "used the equation as printed, with both slips". Same at paper.md:404.
- Goncalves framing is fair.
- Not re-opened this round: HHS, Biquard-Ozuch, Anninos et al.

### 6. Hidden symmetry: CORRECT WITH FIXES
- PROOF-SAT-FIXES is faithful to REFEREE-SAT-1 on all 9 items.
- Status words are visible: G1 unrefereed, the 16 a numerical count, 90-vs-60 unresolved.
- Level dimensions checked by formula: S^4 k=3 gives 105, S^5 k=4 gives 729.
- The mathematics of Section 7.1 is NOT CHECKED this round.

Curiosity (UNTESTED) on 90-vs-60. paper.md:505-507 offers "height functions, a derivative-level ingredient" as a class difference. But mu_A = <nabla A, w1> and both families are cubic and pointwise in k, nabla k and the area forms, which is the blind seat's own stated class. So the class explanation is not supported, and an enumeration gap in the blind build is more likely. Fix: drop that parenthetical. Test: rank of [blind 60-span | T_oo samples].

### 7. Numbers: CORRECT WITH FIXES
- `check_numbers.py`: ALL OK (53 rows).
- I recomputed more than 30 values with my own code: nu bracket; alpha = 0.53578831809409964; f(4) = 2.017215683; f(7/2) = -0.2598846685; tail minima 2.16372, 3.03979, 5.96464, 8.36764, 12.43517; 1.76983; the four master conversions; leaves 284 / 388 / 1561 / 3994.
- paper.md rounds safely.
- PROOF-PAGE.md:270-271 rounds lower bounds up: 1.770, 13.90, 22.39, 3.485, 14.18, 32.88. PATCHES.md:79 discloses only 3.0398 and 12.4352; add these six.
- code/tail/cert.py:183: the shipped `alpha_lower` 0.5357883180940997 is above the true alpha (rounded to nearest). The printed 0.535788318 is safe. Use nextafter.

### 8. Pickle: make it opt-in
- Add a flag such as `--with-s2s2-control`. By default, assemble from the shipped s2s2_control.json and print "control not re-run".
- Reason: the control touches no Page claim and does not test the quadrature (2e).
- Also state plainly in code/README.md and README.md:116 that code/lowcells/cellop.py:23 and code/tail/cellop.py:23 call Python `eval` on the sym.json strings. The JSON route is inspectable, not sandboxed; "sympy's parser" undersells this.

### 9. README: CORRECT WITH FIXES
- l.28: "is now a theorem, not a numerical observation in one symmetry sector" should read "now has a computer-assisted proof (not peer reviewed)". Liu's numerics covered all torus sectors.
- l.59: "Every one of these steps has a control that must fail" should read "Each computer-checked step". Steps 1 and 5 are analytic, and the tail's sealed null was vacuous.
- l.75 and paper.md:512: "Every test was written and hashed before its run" contradicts the P1 and L3 disclosures. Write "all but two, noted below".

## Sources (all OPENED)
- Trefethen, SIAM Review 50 (2008), Thm 4.5 eq. (4.14): "|I - I_n| <= 64M / (15(1 - rho^-2) rho^(2n+2))", for "(n+1)-point quadrature rules" (p.1).
- Li-Sun 2610.10425, txt l.2831-2835: "Let L_g be the restriction of P_g to invariant transverse-traceless tensors ... the number of its negative eigenvalues, counted with multiplicity"; l.8529, Q10.1.
- Broder-Lafuente 2610.18219, Thm 3.6, l.1278.
- Ozuch 2610.08052, Prop 6.3, l.4347.
- Kim-Ozuch 2611.00139, l.40.
- Liu, Zenodo 23598158, main l.298-299 "the open mathematical statement is the upper bound"; l.183-187 "wrong power of B(x)", "We have not repeated the tensor computation"; supplement l.287 "-2.4448514".
- HKSW TeX source: l.589-592 (the 3EB'/(2B) term and the (3+nu^2+x^2) factor), l.634, l.687 "-5.75 < lambda~_0 < -5.74".
- Hall-Murphy 1206.5489, Thm 1.1.
- Shi-Turiaci 2504.00900, eq. (3.18) p.15 and the conjecture p.32.

## Blocks release
1. The lehmann.py:142 exponent, with the certificate re-run and BL.json regenerated (expected unchanged).
2. Wording fixes at README l.28, 59, 75, 92, 97, 110.
3. PROOF-PAGE stale lines, edited or listed.
4. The operator-domain lemma (2f).

## Single next strike
Apply fix 2(a) and re-run `replay.py blind`; in the same pass add the ric3 slack and the coverage assert.

## Files
All in <LAB>/seats/referee-2/
- replay_blind.out
- patched/c00_patched.out
- patched/seat/marg_run.py
- numcheck_ref.py
- numcheck_ref.out
- misc2.py
- insp1.py
- pdftxt.py