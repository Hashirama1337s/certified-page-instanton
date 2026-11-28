# Instrument check: mean-value Chebyshev evaluation (MdM) vs direct recurrence (MdM_direct) vs float, on balls.
import pickle, numpy as np
from flint import arb, fmpq
from build import Piece
from halfdata import Half
from cert_core import ArbPiece
D = pickle.load(open('S_0_0_-0.35.pkl', 'rb'))
lo, hi, coef = D['halves'][0][0]
ap = ArbPiece(coef, arb(lo), arb(hi)); p = Piece(lo, hi, coef, Half(0, 0, 1))
bad = 0
for ch in np.linspace(lo + 1e-3, hi - 1e-9, 25):
    for w in (1e-3, 1e-6, 1e-9):
        c = arb(fmpq(int(ch*2**50), 2**50), w)
        M, dM = ap.MdM(c); Md, dMd = ap.MdM_direct(c)
        Mf, dMf = p.M(ch), p.dM(ch)
        for a in range(3):
            for b in range(3):
                ok = M[a][b].overlaps(Md[a][b]) and dM[a][b].overlaps(dMd[a][b]) and abs(complex(float(M[a][b].real.mid()), float(M[a][b].imag.mid())) - Mf[a, b]) < 1e-6 + 2*float(M[a][b].real.rad())+1e-6*abs(Mf[a,b])
                bad += not ok
        if w == 1e-6 and abs(ch - (hi - 1e-9)) < 1e-6:
            print('near end, width 1e-6: rad M00 mean-value %.1e direct %.1e ; rad dM00 %.1e direct %.1e' % (
                float(M[0][0].real.rad()), float(Md[0][0].real.rad()), float(dM[0][0].real.rad()), float(dMd[0][0].real.rad())))
print('inconsistent cases:', bad)
