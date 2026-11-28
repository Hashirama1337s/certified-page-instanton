#!/bin/sh
# v11 exact-threshold re-run (copies of v9 seat code; originals untouched)
M="python <MEMCAP> 6 python"
cd <LAB>/vectors/v11_proof/seat
$M cert_exact.py S_0.5_0.5_0.3.pkl 3/10
$M cert_exact.py S_0.5_-0.5_0.3.pkl 3/10
$M cert_exact.py S_1_0_0.1.pkl 1/10
$M cert_exact.py S_0_0_-1.65.pkl -33/20
$M cert_exact.py S_0_0_-0.35.pkl -7/20
$M cert_exact.py S_0_0_0.pkl 0/1
echo "=== TEETH (must NOT certify: threshold above a true eigenvalue) ==="
$M cert_exact.py S_0.5_0.5_0.3.pkl 1/2
$M cert_exact.py S_1_0_0.1.pkl 1/4
$M rr_exact.py
echo ALLDONE
