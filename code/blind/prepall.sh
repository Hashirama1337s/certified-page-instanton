#!/bin/bash
cd <LAB>/vectors/v10_blindcert/seat
for c in u1_j0_q0_m0 u1_j0_q0_m0_s u1_j1_2_q1_2_m1_2 u1_j1_2_qm1_2_m1_2 u1_j1_q0_m1 u1_j1_2_q1_2_mm1_2 u1_j1_q0_m0; do
  timeout 1500 python <MEMCAP> 4 python -u prep2.py $c Page
done
echo PREPALL DONE
