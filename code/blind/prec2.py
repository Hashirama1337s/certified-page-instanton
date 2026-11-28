"""Convergence evidence: (a) Lehmann enclosures for cell (0,0) at 120-bit precision (main run: 200 bits), N=16;
(b) Riccati index certificate for (0,0) with a different parameter set (mu'=2.5, width 0.01, m=10, Smax=5000, sJ=0.25)."""
import pickle, json
from flint import ctx
import ric3
from lehmann import ArbCell, assemble, to_exact, bounds
from galf import FloatCell, ritz
pf = 'cells/prep_u1_j0_q0_m0_Page.pkl'
fc = FloatCell(pf); A0f, A1f, A2f, _, idx = fc.assemble(16); ev, Xf = ritz(A0f, A1f)
ctx.prec = 120
A0, A1, A2, _ = assemble(ArbCell(pf), 16, verbose=False)
rz, lo, _ = bounds(A0, A1, A2, to_exact(Xf[:, :2]), 2.0)
print('120-bit N=16:', [(l.str(17), r.str(17)) for l, r in zip(lo, rz)], flush=True)
D = pickle.load(open(pf, 'rb'))
rep = ric3.certify(D, 2.0, 2.5, sJ=0.25, width=0.01, m=10, Smax=5000.0, verbose=True)
print(json.dumps({k: rep[k] for k in ('r', 'verified', 'restarts_left', 'restarts_right', 'junction_neg', 'panels')}))
