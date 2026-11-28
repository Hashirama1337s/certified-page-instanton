#!/bin/bash
# controls for the Riccati index certificate on Page cell (0,0) trace-free (Galerkin: -1.630, -0.117, 3.5787, 3.6648, ...)
cd <LAB>/vectors/v10_blindcert/seat
R="python <MEMCAP> 4 python -u ric3.py cells/prep_u1_j0_q0_m0_Page.pkl"
echo "== target: mu=2 mu'=3 (expect r=2)"; timeout 900 $R 2.0 3.0 | grep -E "CERTIFIED|restarts left"
echo "== sharpness: mu=3.5 mu'=3.55 (expect r=2)"; timeout 900 $R 3.5 3.55 | grep -E "CERTIFIED|restarts left"
echo "== sharpness: mu=3.6 mu'=3.62 (expect r=3)"; timeout 900 $R 3.6 3.62 | grep -E "CERTIFIED|restarts left"
echo "== sharpness: mu=-1.65 mu'=-1.64 (expect r=0)"; timeout 900 $R -1.65 -1.64 | grep -E "CERTIFIED|restarts left"
echo "== sharpness: mu=-0.13 mu'=-0.12 (expect r=1)"; timeout 900 $R -0.13 -0.12 | grep -E "CERTIFIED|restarts left"
echo "== NEGATIVE control: S built at mu'=3, verified at mu=4 > lambda_3 (must NOT certify)"; timeout 900 $R 4.0 3.0 | grep -E "CERTIFIED|restarts left"
echo CTL DONE
