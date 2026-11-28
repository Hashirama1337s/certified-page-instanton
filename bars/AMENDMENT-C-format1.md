# AMENDMENT-C-format1: format adapter for seat A's C1 field (POST-RESULT, format only)

Written 2026-11-06 AFTER seat A delivered results/seatA.json and after verdict_C.py crashed while parsing it. The lead has
seen seat A's numbers. This amendment changes no threshold, no target and no item. It only converts a field's FORMAT.

- **Problem:** BAR-C/verdict_C.py expects `c1` = [lo, hi] (numbers or plain decimal strings). Seat A wrote two arb ball strings,
  "[1.88300372600133414380252361298 +/- 3.93e-30]" and "[1.88300372601224808022379875183 +/- 1.06e-30]", which mpmath cannot parse.
- **Fix (mechanical, outward only):** results/seatA.raw.json keeps seat A's file byte for byte. normalize_seatA.py writes
  results/seatA.json, identical except that `c1` = the exact dyadic end points seat A printed in its own `notes`
  ("517596122971/274877906944 .. 258798061487/137438953472", stated outward-safe). The script asserts that each dyadic end point
  lies OUTSIDE or on the matching ball (lo <= ball1 lower edge, hi >= ball2 upper edge), so the interval can only widen, and it
  refuses otherwise. No other field changes (the script asserts this too).
- **Effect on scoring:** a wider C1 interval can only make C1 easier to contain a target and harder to meet the width bar
  (< 1e-8). Disclosed here; the verdict is reported with this amendment named.
