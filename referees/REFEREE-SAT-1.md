> Saved by the lead from the hand-back (seat 0503b136, 2026-11-28). The text below is the seat's report verbatim.

# REFEREE-1 report: PROOF-SAT (v18_saturation), round 1 (hand-back text; save-report could not find the seat transcript)

Seat wrote only in <LAB>/seats/referee-1/. Nothing in lab files edited; nothing sealed/settled.

## In plain words
The mathematics holds: no error in Lemma N, Theorems 1, 2, 2' or Proposition 3. Own float code from PROOF-H's text in a different formulation reproduces 105, 30, 135 and 540, "triples add nothing", the sign table, and the post hoc 90. Two fixes before the status word moves: Proposition 3's "any Killing formula" only true once the class of constructions is written down (factor area forms are outside it, which is why they reach the missing 60); and the refined conjecture ("Killing fields + parallel forms span the level") is false on S^3xS^3 and, where true, probably follows from homogeneity alone. Rest: small citation/wording fixes.

## Verdicts
| # | claim | verdict |
|---|---|---|
| 1 | Lemma N | CORRECT |
| 2 | Theorem 1 (S^4, S^5, CP^2) | CORRECT WITH FIXES (citation) |
| 3 | Theorem 2 (30/90, 135/315, 540/1102) | CORRECT |
| 4 | Theorem 2' | CORRECT WITH FIXES (one missing line) |
| 5 | Normalisation and m_TT formula | CORRECT WITH FIXES (source opened; m_TT formula not found in a source) |
| 6 | Proposition 3 | CORRECT WITH FIXES (define the class; wording on S^3xS^3) |
| 7 | Lean match | CORRECT WITH FIXES (kernel not re-run by seat; stale docstrings) |
| 8 | POST HOC 90 and refined conjecture | 90: CORRECT (replicated, unsealed). Conjecture as worded: WRONG on S^3xS^3, near-empty elsewhere |

## Sources
- OPENED arXiv 2012.07328 Semmelmann-Weingart "Stability of Compact Symmetric Spaces" Sec 2: before eq. (12) "the Lichnerowicz Laplacian Delta_L ... agrees on every symmetric space M with the Casimir operator of G"; Remark 2.3 "Cas_g = 2 scal/m id_g provided ..." => Delta_L/Lambda = 2 Cas/Cas(adjoint).
- OPENED src/hep-th_0003081.txt l.1424, l.1494-1495 Volkov-Wipf (4.14),(4.22): d = 9(2j1+1) => multiplicity 3.
- OPENED src/0906.3845.txt l.1121-1131: "(l,2,0,...) ... multiplicity is one."
- OPENED src/hep-th_0205062.txt Table 2 l.4281-4292 degeneracy (d=4,l=3 gives 105).
- m_TT formula: STANDARD, re-derived from York splitting; not found in opened source.

## Fixes per claim
1. Lemma N CORRECT; antipodal signs (-,-) for H and H-hat on S^2xS^2 numerically.
2. Theorem 1: Remark cites PROOF-H.md:246 for "H(Z)=0 on dependent tuples" but that line says "may vanish"; cite alternation (PROOF-H.md:60-65). Post hoc max|S| 1.5e-15 / 3.5e-15 / 2.1e-15 on S^2xS^4, S^2xS^2xS^2, S^6. S^4 float rank 105 (next sv 3.8e-16). S^5 729 and CP^2 70 not recomputed.
3. Theorem 2 CORRECT: equivariant multilinear map, spin-0 gives 2(m-1) != 2n, spin 2 gives 2n; zero-weight line right. Float SVD ranks: S^2xS^2 30 (next 7.4e-16), single 15; S^2xS^3 135 (next 5.9e-16); S^3xS^3 540 (next 4.7e-16). Sealed set exhaustive among sphere products with torus rank n-2.
4. Theorem 2': add line tf{*F,G} = 2(F+G- - F-G+), antisymmetric in F<->G (else count runs in g(x)g(x)g with (2,1) three times). Triples rank 30; H+H-hat 30; flipped bracket sign -> divergence 9.5.
5. Replace "STANDARD, not opened" for Casimir by Semmelmann-Weingart quotes; keep m_TT as STANDARD/derived. Finite-difference check: |Delta_L h - 8h| <= 2.1e-5, divergence <= 1.8e-5.
6. Prop 3: sign table verified (H (-,-), T_oo (-,+), T_ee (+,-)). (a) define the class T = F(K_1..K_N, g, eps), isometry-natural, homogeneous in eps; factor area/volume forms and factor metrics NOT in it. (b) on S^3xS^3 each 128-piece is odd under BOTH factor antipodal maps. (c) strengthening (referee's argument): each c is central in the identity component, fixes every Killing field AND every parallel tensor, so the 512 are out of reach even with parallel forms.
7. Lean: statements match Sec 2; ledger b37adc2a24 pass, sha acb2a603bbdccfe1 equals file, axioms propext/Classical.choice/Quot.sound; teeth 8f0833587e fails correctly. Kernel NOT re-run (no lake on seat path). Docstrings say "SatCasimir". Teeth only CP^2.
8. POST HOC 90 replicated: T_oo 30; T_ee 30; H+T_oo 60; H+T_oo+T_ee 90; +H-hat 90. Null c5=0.9 gives rank 96, trace 0.44, div 0.37. mu convention: needs mu = a.x, state it.

## BAR scoring
Scored as sealed; N1 FAILED stays; N1b sealed before main run. Instrument hashes match. Fix: PROOF-SAT header should say settled FAILED on N1.

## Refined conjecture
"Killing + parallel tensors span E" false on S^3xS^3 (bound 1102 - 512 = 590). UNTESTED sketch: on homogeneous spaces span = E^Gamma at every level, so tests little. Content-bearing version: a fixed universal formula in Killing fields + parallel 2-form (Kahler form) that is TT at 2n Lambda on EVERY Einstein manifold carrying them. Predictions if sealed: S^2xS^2 90, S^2xS^3 315, S^3xS^3 590.

## Blocks release
1. Prop 3 class definition + scorecard wording. 2. beta-antisymmetry line. 3. PROOF-SAT header FAILED on N1. 4. Lean kernel re-run by a seat with lake. 5. Post hoc 90 needs its own bar.

## Single next strike
Seal S^2xS^3 test (T_oo/T_ee-type with w(S^2), vol(S^3) -> 315?) and whether the same formulas stay TT at 8 Lambda on a non-product Kahler-Einstein 4-manifold.

## Files (<LAB>/seats/referee-1/)
ref_span.py ebbbca413d58296a; ref_s2s2.py da0aa2b740295c68; ref_outside.py 050c1ccffca8d52b; ref_span_s2s2.json 4283c81f8459fefc; ref_span_s2s3.json 528d6711df88262e; ref_span_s3s3.json 02685cd015253015; ref_span_s4.json 3d543f53540ca8ee; ref_s2s2.json e850533422f08299; ref_s2s2.out 8d1efe474f56ba78; ref_outside.json 1c715a80186d3e7c; src_dl/2012.07328.pdf 141b77be8c8c7c0e. All Python under memcap 8 (peak 0.41 GB).
