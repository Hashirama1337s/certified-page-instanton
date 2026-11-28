#!/bin/bash
cd <LAB>/vectors/v10_blindcert/seat
M="python <MEMCAP> 6 python -u cellbuild.py"
timeout 1750 $M u1 1 0
echo BATCHB DONE
