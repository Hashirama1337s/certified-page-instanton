#!/bin/bash
cd <LAB>/vectors/v10_blindcert/seat
M="python <MEMCAP> 6 python -u cellbuild.py"
timeout 1700 $M u1 0 0 d s
timeout 1700 $M u1 1/2 1/2
timeout 1700 $M u1 1/2 -1/2
timeout 1700 $M u1 1 0
timeout 1700 $M tri 0 x
echo BATCH1 DONE
