# AMENDMENT-C-format2: corrects format1's consistency check (POST-RESULT, format only)

format1's adapter refused to run: its check required each dyadic end point to lie outside or on the matching arb ball. That was
the wrong test. Seat A's certificate is the pair of exact dyadic numbers (seat notes: "lo has count 0, hi count 1", so the
eigenvalue lies between them). The two arb balls are seat A's decimal renderings of those dyadics, each with a printing radius
of about 1e-30. A rendering ball contains its number, so the dyadic sits inside the ball, not outside it.

- **Fix:** normalize_seatA2.py checks that each dyadic lies INSIDE its ball (proving the ball renders that dyadic), then writes
  results/seatA.json with c1 = the two dyadics. seatA.raw.json stays as delivered (sealed under PAGE-B3-C-amend1-raw).
- **Effect:** relative to the balls, the interval is narrower by at most ~4e-30 at each end. That is 20 orders of magnitude below
  every C1 threshold (target tolerance 5e-10, width bar 1e-8), so no verdict can depend on it. Disclosed.
- Nothing else changes. format1 stays on file (sealed) as a failed adapter.
