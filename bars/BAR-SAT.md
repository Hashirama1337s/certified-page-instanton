# BAR-SAT - Killing saturation: is the whole 2n Lambda TT level spanned by Killing-built tensors? (sealed before any run on the objects)

## In plain words
A bell has a few tones you can predict from its symmetry alone. We proved such tones exist at the pitch 2n Lambda (the
tensors H(Z) built from n-2 commuting symmetries, and in 4D the tensors H-hat built from any three symmetries). Conjecture 3
of 2026-11-27 says that at this pitch there is nothing else. This bar tests that on six exactly solvable spaces by
counting two things separately: (a) ALL modes at the pitch, by representation theory, with no reference to our formula;
(b) how many independent modes our formulas actually make, by exact arithmetic.
My prediction, written here before any of these counts is run: the conjecture is TRUE on S^4, S^5 and CP^2 and FALSE on
every product of spheres (S^2xS^2, S^2xS^3, S^3xS^3), where the formulas reach exactly one copy of each symmetry type
while the level holds two or three copies, plus (for S^3xS^3) types no symmetry formula can reach.

## Objects and fixed inputs
- Objects: round S^4, S^5; CP^2 (Fubini-Study); products S^2xS^2, S^2xS^3, S^3xS^3 with one common Einstein constant.
- Level: Delta_L = 2n Lambda on TT tensors, n = dim M (8, 10, 8, 8, 10, 12 in units of Lambda).
- Killing-built families: H(Z) for every commuting (n-2)-tuple (all are conjugate to one maximal torus on these objects);
  in n = 4 also H-hat(Z;K1,K2) over all Killing triples, and the two families together.
- Instruments (hashed with this bar; no edits after sealing): `level_dim.py` (count a), `span_rank.py` (count b),
  scorer `verdict_sat.py`. Primes 67108859 and 67108837; seeds 11 and 23 (+100 for the combined run); Lambda = 1 for the
  ranks; exact checks at Lambda = 1 and 3/7. Fields and columns per rank matrix: more than 1.2 x (level dimension) + 24
  (run 0) and 25% more (run 1).
- What a rank means: the prime-field rank of a matrix that is the reduction of a rational matrix, so it is a rigorous
  LOWER bound on the dimension of the span. "Rank = r" in an item means: both runs return exactly r. Where r is below the
  level dimension, the matching UPPER bound is a hand argument (zero-weight line + Schur), to be written in PROOF-SAT.md;
  the test of it here is that two runs with more than enough fields and points do not exceed r.

## Items (scored by `verdict_sat.py`; every comparator is printed here; an item is FAILED on any mismatch)

Controls (the instruments must work; not predictions)
- **C-L:** `level_dim.py --controls`: the engine equals the closed S^n multiplicity formula
  (n+1)(n-2)(k+n)(k-1)(2k+n-1)(k+n-3)! / (2 (n-1)! (k+1)!) at n = 4, 5 and k = 2, 3, 4, 5 (8 of 8); toy S^3 level
  6 Lambda = 10; S^2 has no TT tensors at any level up to 30.
- **C-S:** `span_rank.py --controls`: on S^3 (toy) and all six objects, at Lambda = 1 and 3/7: every H(K_l) is nonzero,
  trace-free, divergence-free, and an exact Casimir eigentensor at 2n Lambda; the check at (2n-1) Lambda is false; the slow
  independent coding of the definition (PROOF-H.md:65) equals the fast rewriting (0.1) (n = 3, 4, 5); toy S^3 rank = 10 in
  both runs.
- **C-D:** the level dimensions of S^4, CP^2, S^2xS^2 equal the data in hand: 105, 70, 90.
- **INSTR:** the four result files carry the sha256 of the instruments as they are when scored.

Nulls (each must FAIL its check where the honest input PASSES)
- **N1 (wrong hypothesis):** with the last torus generator replaced by a conjugate that does not commute with the first,
  the 2n Lambda eigen-check is false on all six objects at both Lambda; the honest tuple passes (strict catch).
- **N2 (one perturbed constant):** S^2xS^2 with the second factor's metric multiplied by 3/2 (not Einstein): the check
  "Casimir = 8 Lambda_1" is false at both Lambda; the Einstein product passes.
- **N3 (wrong sign):** in H-hat, the Killing-field bracket sign -1 ([X*,Y*] = -[X,Y]*) passes the eigen and divergence
  checks and the sign +1 does not, on S^4, CP^2, S^2xS^2 at both Lambda (`passing_signs == [-1]`).
- **N4 (dropped generator):** on S^2xS^2, using only H(K_1) (fields of the second torus generator dropped) the rank is 15,
  against 30 with both.
- **N5 (adjacent level):** for each object the H rank differs from the dimension of the nearest TT level below and above
  2n Lambda (as found by `level_dim.py`).

Predictions (integers; "NEW" = not implied by a proved theorem of ours plus classical sphere harmonics)
| item | object | level dim (pieces: dim x multiplicity) | rank H | rank single generator H(K_1) | rank T, rank H+T (n = 4) | saturated? | content |
|---|---|---|---|---|---|---|---|
| P1 | S^4 | 105 (105 x 1) | 105 | 105 | 105, 105 | yes | not new (one irreducible so(5) module) |
| P2 | S^5 | 729 (729 x 1) | 729 | 729 | - | yes | not new (one irreducible so(6) module) |
| P3 | CP^2 | 70 (35 x 1, 35 x 1) | 70 | 70 | 70, 70 | yes | NEW |
| P4 | S^2xS^2 | 90 (15 x 3, 15 x 3) | 30 | 15 | 30, 30 | NO | NEW |
| P5 | S^2xS^3 | 315 (45 x 3, 45 x 2, 45 x 2) | 135 | 45 | - | NO | NEW |
| P6 | S^3xS^3 | 1102 (25 x 1 twice, 128 x 1 four times, 135 x 1 four times) | 540 | 270 | - | NO | NEW |
- **P1-P6** each hold only if every integer in the row is returned (level, pieces as a multiset, rank H in both runs, single
  generator, and for n = 4 rank T and rank H+T in both runs), and "rank H = level dim" is true exactly where the row says yes.
- **P7 (NEW):** on the squashed S^2xS^2 of N2 (metric scales q1, q2), H(K_1) and H(K_2) are still trace-free, divergence-free
  Casimir eigentensors, with eigenvalues 6/q1 + 2/q2 and 2/q1 + 6/q2 (at both Lambda).

Headline reading: P1-P6 all holding means conjecture 3 as stated (hypothesis: T^(n-2) in the isometry group) is REFUTED by
S^2xS^2, S^2xS^3, S^3xS^3 and CONFIRMED on S^4, S^5, CP^2. If a "NO" row returns rank = level, my deficit argument is wrong
and the conjecture survives there: FAILED for that row.

## Descriptive only (reported, not scored)
- Level dimensions of S^6 at 12 Lambda (closed formula gives 4312) and S^2xS^2xS^2 at 12 Lambda. Both have torus rank
  3 < n-2 = 4, so H(Z) is identically zero there (PROOF-H.md:246); conjecture 3's "S^6: 4312" is outside its own hypothesis.
- Page: Killing-built rank 16 (exact; release/paper.md:180-191) of a level of 16 (numerical count); CLW: 2 of 2 in the
  scanned window (ledger e79977bd8d, numerical). Neither is recomputed here.
- The adjacent TT levels, the irreducible pieces, wall times, matrix sizes.

## Disclosed before sealing (doctrine #127: what was already computed or known about the targets)
- Level dimensions 105 (S^4), 70 (CP^2), 90 (S^2xS^2): numerics of 2026-11-06 (WAYPOINTS.md:17), hence item C-D is a control.
- S^n multiplicity formula values 105, 729, 4312: CONJECTURES.md:104, misc_checks.py:29-35 (run 11-27).
- Span ranks on S^4, CP^2, S^2xS^2: never computed ("not computed", v7_symmetry/RESULT-S7.md:141-143). Earlier seats only
  checked eigen-equations there (PROOF-H C2 rows s2xs3, s3xs3; PROOF-P s4full, s2s2full; REFEREE-H2 S^5).
- Run by me before sealing: ONLY the toy S^3 (n = 3) through both instruments (level 10; rank 10, 10, 10; all exact checks
  true). No level or rank of any of the six objects, and no control on them, was run before this seal.
- Also run before sealing: a crash-only smoke test (`span_rank.py --smoke`, and constructing the six `level_dim` factors),
  which prints array shapes and weight counts only: no value, rank, level dimension or check result of any object.
- The predictions in the table come from hand reasoning written in DESIGN-SAT.md (mock values section), not from a run.

## Seal fields
formula_ref: <LAB>/vectors/v14_hidden/PROOF-H.md:59-71, <LAB>/vectors/v15_partners/PROOF-P.md:60-75, <LAB>/vectors/v15_partners/PROOF-P.md:306-310, <LIVE>/CONJECTURES-2026-11-27/CONJECTURES.md:100-104
calibrated_on: none - every target is an exact integer or a boolean; there is no threshold to calibrate
depends_on: e79977bd8d, 835f2d6433, 398e1c36a9
null_not_symmetry: N1 breaks [K_i,K_j] = 0, the one hypothesis the proof uses through Lemma 0, so the eigen-identity acquires bracket terms; N2 changes the ratio of the two factor metrics, which changes Ric (no common Lambda) and the Casimir weights 1/q_i; N3 changes the sign of a term (Phi) that enters H-hat additively next to tf H, not as an overall factor; N4 removes fields, which lowers a rank from 30 to 15; N5 compares with a different eigenspace. None is a relabelling, an overall factor or a gauge move.
target_form: exact integers as printed in the table (ranks: equal in both runs; level dimensions: exact), booleans for the checks
parameters: Lambda = 1, 3/7; primes = 67108859, 67108837; seeds = 11, 23; sample factor = 1.2, 1.5; squash ratio = 3/2 fixed - one non-Einstein ratio is enough for a null
instruments: <LAB>/vectors/v18_saturation/level_dim.py, <LAB>/vectors/v18_saturation/span_rank.py
tolerances: none - exact arithmetic (integers, rationals, prime fields); no stopping rule
ceiling: rank = level dimension is the best possible value (the span lies inside the level); predicted reached on S^4, S^5, CP^2; predicted distance from it on the products: 60 of 90, 180 of 315, 562 of 1102 missing
toy_model: round S^3 (n = 3, outside the claim): level 6 Lambda = (2,0)+(0,2) has dimension 10 by hand; level_dim.py --toy gives 10 and span_rank.py --toy gives rank 10 with all exact checks true (run before sealing)

## Run plan (all under memcap 8; none projected over 10 minutes; tricks checked: none fit - only T8 matched)
1. `level_dim.py --controls`, `span_rank.py --controls`; `lab.py go`.
2. `level_dim.py --main`, `span_rank.py --main`.
3. `verdict_sat.py`; `lab.py settle`.
Kill condition: any control false -> stop, do not run --main, report.
