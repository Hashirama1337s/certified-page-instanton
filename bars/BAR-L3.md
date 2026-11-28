# BAR-L3 — certified index 1 on Page's torus-invariant trace-free sector by the 2D projection method (sealed before any new run)

## In plain words
BAR-L2 (HOLD, 46d67dd2b9; REFEREE-L2 + fixes in seatL/NOTES-L3.md) certified class (-,+). Seat L's descriptive runs also certified
the other three mirror classes, i.e. exactly one negative eigenvalue of F_kappa on Page's torus-invariant trace-free sector, by a
method independent of the U(2) 1D route of the original theorem. This bar seals that statement with a strict-catch null.

## Items (scored by the lead from team2/seatL/L3.json; FAILED otherwise; "not closed" = FAILED)
- **L3-ctrl:** the scalar control runs through tcert.gamma_check (ctrl3.py path) and its certified enclosure contains the certified
  scalar value (target_form below).
- **L3-null (strict catch):** multiply ONE bounded connection coefficient inside delta by 1.01 (finite, structured perturbation;
  the seat names which). The pipeline must either refuse with a structure flag (off-structure pieces > 1e-20) or produce an
  enclosure for class (-,+) that excludes the true value; it must NOT certify the unperturbed value.
- **L3 (decisive):** certified, at kappa = sqrt 2 AND kappa = e: classes (-,+), (+,-), (-,-) have certified lambda_1 > 0; class
  (+,+) has a certified enclosure of lambda_1 < 0 containing the theorem value and a certified lambda_2 > 0. Hence certified index 1.
- **L3-x:** run times, certified margins, and the corrected certify_cmp2.py used throughout.

formula_ref: <LAB>/team2/seatL/NOTES-L.md:30, <LAB>/team2/seatL/NOTES-L3.md:1
calibrated_on: 46d67dd2b9
depends_on: 46d67dd2b9, 2ca00965fb
null_not_symmetry: scaling one connection coefficient by 1.01 changes the operator (not a gauge, relabelling or overall factor), so a pipeline that still certified the unperturbed value would be blind to the operator.
target_form: class (+,+) lambda_1 enclosure must contain mu_0/Lambda in [-1.6299009178729902, -1.6299009178729897] (Boss 1 theorem, v11_proof/PROOF-PAGE.md); scalar control must contain [1.8830037260057868, 1.8830037260057872]; all other items are sign statements with lower bounds rounded downward.
parameters: kappa = sqrt 2, e (both scored); truncation cut = 200, 300 (both reported)

## Output
team2/seatL/L3.json: {"ctrl": {...}, "null": {"coefficient": str, "result": str}, "L3": {"kappa": {"class": {"lower": f, "upper": f,
"certified": bool}}, "index": int}, "x": {...}}
