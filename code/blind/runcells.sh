#!/bin/bash
cd <LAB>/vectors/v10_blindcert/seat
C="python <MEMCAP> 4 python -u cert_cell.py"
timeout 1700 $C c00_tracefree cells/prep_u1_j0_q0_m0_Page.pkl 18 2.0 3.0 -1.65 -1.64
timeout 1700 $C c00_scalar cells/prep_u1_j0_q0_m0_s_Page.pkl 18 2.5 4.0
timeout 1700 $C c_half_plus cells/prep_u1_j1_2_q1_2_m1_2_Page.pkl 18 0.9 1.05 0.4 0.43
timeout 1700 $C c_half_minus cells/prep_u1_j1_2_qm1_2_m1_2_Page.pkl 18 0.9 1.05 0.4 0.43
timeout 1700 $C c_10 cells/prep_u1_j1_q0_m1_Page.pkl 18 1.0 1.6 0.15 0.18
echo RUNCELLS DONE
