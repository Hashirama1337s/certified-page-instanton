# Instrument control: Ghat (cancelled formula, float and Arb) against G/w computed directly from the definitions
#   G = w (A - mu0) + S' - S^2/p,  S = S_H + sin^2 M,  S' by central differences,  A = cellop.A_float (singular terms included).
import sys, pickle, numpy as np
from flint import arb, fmpq
import cellop as co
from fl import PageCell
from halfdata import Half, ghat_float
from build import Piece
from cert_core import ArbPiece, ghat_arb
D = pickle.load(open(sys.argv[1], 'rb')); j, q, mu0 = D['j'], D['q'], D['mu0']
cell = PageCell(j, q)
worst = 0; worsta = 0
for end in (0, 1):
    e = 1 if end == 0 else -1
    half = Half(j, q, e)
    for (lo, hi, coef) in D['halves'][end]:
        p = Piece(lo, hi, coef, half); ap = ArbPiece(coef, arb(lo), arb(hi))
        for ch in np.concatenate([np.linspace(lo, hi, 9)[1:-1], [lo + 2e-3, hi - 2e-3]]):
            def S(c):
                B, SH, dH, c2, c3 = half.pieces(co.Pt(xv=np.cos(c)))
                return np.diag(SH).astype(complex) + np.sin(c)**2*p.M(c)
            h = 1e-5
            dS = (S(ch + h) - S(ch - h))/(2*h)
            pp = cell.ptil(ch)*np.sin(ch); ww = cell.wtil(ch)*np.sin(ch)
            Gd = (ww*(cell.A(ch) - mu0*np.eye(cell.d)) + dS - S(ch) @ S(ch)/pp)/ww
            Gf = ghat_float(half, ch, p.M(ch), p.dM(ch), mu0)
            err = np.abs(Gd - Gf).max()/max(1, np.abs(Gf).max())
            c1 = arb(fmpq(int(ch*2**40), 2**40)); c2 = c1 + arb(fmpq(1, 2**40))
            Ga = ghat_arb(half, ap, c1, c2, mu0, 0.0)
            Gam = np.array([[complex(float(v.real.mid()), float(v.imag.mid())) for v in row] for row in Ga])
            erra = np.abs(Gam - ghat_float(half, float(((c1 + c2)/2).mid()), p.M(float(((c1+c2)/2).mid())), p.dM(float(((c1+c2)/2).mid())), mu0)).max()
            worst = max(worst, err); worsta = max(worsta, erra)
            if err > 1e-8: print("  chi %.4f rel err %.1e  (|V| scale %.1e)" % (ch, err, np.abs(cell.A(ch)).max()))
print('max rel |Ghat_float - G_direct/w| = %.2e   max |Ghat_arb(mid) - Ghat_float| = %.2e' % (worst, worsta))
# null: drop the S_H part in the direct G (wrong certificate) -> must disagree
