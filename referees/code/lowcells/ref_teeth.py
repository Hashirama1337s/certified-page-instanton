# REFEREE-L null with teeth for the SEAT's certifier (cert_core.cert_piece), run on the stored (1,0) certificate:
#   N1: the stored S unchanged at mu0 = 0.1        -> must be PD (reproduces the seat).
#   N2: M scaled by 0.7 (a wrong S)                 -> must FAIL somewhere (G no longer >= 0.1).
import sys, os, pickle, time
import numpy as np
SEAT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'seat')
sys.path.insert(0, SEAT); os.chdir(SEAT)
from flint import arb
from halfdata import Half
from cert_core import ArbPiece, cert_piece, PI
D = pickle.load(open('S_1_0_0.1.pkl', 'rb'))
which = sys.argv[1]
T0 = time.time()
for end in (0, 1):
    e = 1 if end == 0 else -1
    half = Half(D['j'], D['q'], e)
    (lo, hi, coef), = D['halves'][end]
    if which == 'N2':
        coef = np.round(coef*0.7*2**40)/2**40
    ap = ArbPiece(coef, arb(float(lo)), arb(float(hi)))
    lob = arb(0) if lo < 1e-15 else PI/2
    hib = PI/2 if abs(hi - np.pi/2) < 1e-12 else PI
    ok, leaves, info = cert_piece(half, ap, lob, hib, D['mu0'], 0.0, depth=20)
    print(which, 'end', end, 'PD' if ok else 'FAILED', 'leaves', leaves, 'info', info, '%.0fs' % (time.time() - T0), flush=True)
