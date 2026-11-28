# BAR-D1b — is psi_0 of CLW's negative modes zero, or just small? (sealed before any new run)

## In plain words
BAR-D1 scored FAILED (not clean): psi_0 ratios 2.53e-4 and 2.83e-4 for the two negative TT modes, inside the (1e-4, 1e-2) band,
while the measured discretisation floor (N10 vs N12 difference) was ~4e-4, the values fell with N (6.6e-4 -> 3.8e-4 -> 2.5e-4),
and the fields were noise-like across resolutions (correlation 0.2-0.3, vs 0.9999 for positive modes). This bar asks the sharper
question with a better instrument: does psi_0 of the negative modes keep falling to zero with resolution, while psi_0 of positive
modes converges to a nonzero limit?

## Instrument changes (fixed here)
Derivatives of h from the spectral representation itself (differentiate seat W's nodal/Chebyshev basis exactly, no finite
differences), resolutions N = 8, 10, 12, 14 (N = 14 allowed with memcap 12 GB; reason: N=12 peaked at 5 GB). Same psi_0
definition, frame, norms and integration domain as BAR-D1 (seatD/dcore.py), plus the restricted domain s,t > 0.3.

## Items (scored by the lead from seatD/D1b.json; FAILED otherwise)
- **D1b-ctrl:** the spectral-derivative psi_0 of gauge tensors L_X g (three random X, as BAR-D1) < 1e-8 relative; and the
  spectral psi_0 of the 4.4279 mode agrees with BAR-D1's 0.01315 to 5 percent.
- **D1b-null (resolved positive modes stay put):** for the 4.4279 and 5.1644 modes, psi_0 ratios at N = 12 and 14 agree to
  10 percent (converged nonzero limits).
- **D1b (prediction):** for both negative modes, psi_0 ratio at the finest N is < 5e-5 AND it decreases monotonically over the
  last three resolutions AND it stays within a factor 3 of the Lichnerowicz eigen-residual at each N (psi_0 tracks the
  discretisation error, not a limit). FAILED if the finest ratio is > 1e-4 or the sequence flattens (last two within 20 percent).
- **D1b-x (descriptive):** the same for psi_1..psi_3 in TT gauge; and the spin-0 component of the 8 Lambda K-modes (BAR-D1 found it
  exactly 0) at the finer resolutions.

## Output
seatD/D1b.json: {"ctrl": {"gauge": [f,f,f], "m4428": f}, "null": {"m4428": {"12": f, "14": f}, "m5164": {...}},
"D1b": {"neg1": {"N": {...}, "resid": {...}}, "neg2": {...}}, "x": {...}}
