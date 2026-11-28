# BAR-SAT-amend1 - null N1 was vacuous on products; replacement null N1b (amends seal 3f5f227ff8; sealed before N1b is run and before any --main run)

## In plain words
Lead bar error, found from the controls output and before any level or rank of the six objects was computed.
The sealed null N1 "replace the last torus generator by a conjugate that does not commute with the first" cannot do what
it says on a product: the first and last generators live in different factors, and fields of different factors always
commute. On S^2xS^2 the "bad" pair is therefore an honest commuting pair and the eigen-check correctly passes
(`null_casimir_2nLambda: true`); on S^2xS^3 and S^3xS^3 the eigen-check does fail (the moved generator no longer commutes
with its own factor's partner), but my flag `tuple_commutes` only compared first with last and reads true.
So N1 will score FAILED as sealed. It stays FAILED: the sealed scorer is not touched. This is my error, not a finding.

## What was already seen when this amendment was written (disclosure)
`level_dim.py --controls` (all true) and `span_rank.py --controls` (all positive checks true on all seven spaces at both
Lambda; N2, N3 and P7 inputs as predicted; N1 as described above). Not yet run: `level_dim.py --main`,
`span_rank.py --main`, `null_n1b.py`.

## Item added
- **N1b (wrong hypothesis, corrected):** runner `null_n1b.py` (imports the sealed `span_rank.py` unchanged). On each of the
  six objects, at Lambda = 1 and 3/7: the last generator K_m is replaced by Ad(h2)(K_1 + K_m), h2 a second random group
  element. Required: (a) the honest tuple passes the 2n Lambda Casimir check; (b) the bad tuple does NOT commute (not all
  pairwise brackets vanish); (c) the bad tuple does NOT pass the check for all of H(K_1..K_m)
  (`null_casimir_2nLambda_all` false). N1b = HOLD iff (a), (b), (c) on all 12 cases; FAILED otherwise.
  Written to `null_n1b.json` key `N1b`.

## Decision (doctrine #95)
The sealed kill condition says "any control false -> stop". The instrument controls C-L and C-S are all true; the only
unexpected output is N1 on S^2xS^2, and its cause is fully understood (the tuple commutes, so the theorem applies). I
proceed to --main after sealing this file, and record N1 = FAILED (lead bar error) in the settle line with a slip note.

## Seal fields
formula_ref: <LAB>/vectors/v14_hidden/PROOF-H.md:93-100
calibrated_on: none - booleans only
depends_on: 3f5f227ff8
null_not_symmetry: N1b puts a component Ad(h2) K_1 into the last generator; within one simple factor two generic conjugates do not commute, so Lemma 0 (PROOF-H.md:93-100), the only place commutation enters, fails; this changes the identity by bracket terms, it is not a relabelling or an overall factor
target_form: booleans: honest true, all-pairs-commute false, null eigen-check false, on 12 of 12 cases
parameters: Lambda = 1, 3/7; prime = 67108859; seed = 5 fixed - one seed is enough for a null with an exact outcome
instruments: <LAB>/vectors/v18_saturation/null_n1b.py, <LAB>/vectors/v18_saturation/span_rank.py
tolerances: none - exact arithmetic
ceiling: n/a - a null; best outcome is 12 of 12 strict catches
toy_model: same as the parent (round S^3 through span_rank.py, rank 10)
