"""Driver: rigorous count + enclosures for one Page cell.
  1. Riccati index certificate (ric3): lambda_{r+1} >= rho.
  2. Rigorous Galerkin matrices (lehmann.assemble), Ritz upper bounds and Lehmann-Maehly lower bounds for lambda_1..r
     using the r lowest float Ritz vectors as trial functions, rho from step 1.
  3. Optional independent cross-check: Riccati at a level mu0 below lambda_1 with r = 0.
Writes results/cell_<name>.json."""
import sys, json, math, pickle, time
import numpy as np
from flint import arb, ctx
import ric3
from lehmann import ArbCell, assemble, to_exact, bounds
from galf import FloatCell, ritz


def run(name, prepfile, N, rho, mup, extra=None):
    t0 = time.time()
    D = pickle.load(open(prepfile, 'rb'))
    rep = dict(cell=name, prep=prepfile, N=N, rho=rho, mup=mup)
    ric = ric3.certify(D, rho, mup, verbose=True)
    rep['riccati'] = ric
    assert ric['verified'], 'Riccati certificate failed'
    r = ric['r']
    rep['index_bound'] = 'lambda_%d >= %g' % (r + 1, rho)
    out = {}
    for NN in (N - 4, N):
        fc = FloatCell(prepfile)
        A0f, A1f, A2f, _, idx = fc.assemble(NN)
        ev, Xf = ritz(A0f, A1f)
        ctx.prec = 200
        cell = ArbCell(prepfile)
        A0, A1, A2, idx2 = assemble(cell, NN, verbose=False)
        if r == 0:
            out[NN] = dict(float_ritz=[float(x) for x in ev[:4]])
            continue
        X = to_exact(Xf[:, :r])
        ritzv, lows, _ = bounds(A0, A1, A2, X, rho)
        encl = []
        for i in range(r):
            lo = lows[i].lower(); hi = ritzv[i].upper()
            # RELEASE FIX 2026-11-28: floats rounded outward (float() rounds to nearest); the ball strings are unchanged
            encl.append([math.nextafter(float(lo), -math.inf), math.nextafter(float(hi), math.inf), lows[i].str(18), ritzv[i].str(18)])
        out[NN] = dict(float_ritz=[float(x) for x in ev[:r + 2]], enclosures=encl)
        print('N=%d enclosures:' % NN, [(e[2], e[3]) for e in encl], flush=True)
    rep['lehmann'] = out
    if extra is not None:
        mu0, mup0 = extra
        rep['riccati_crosscheck'] = ric3.certify(D, mu0, mup0, verbose=True)
    rep['seconds'] = time.time() - t0
    with open('../results/cell_%s.json' % name, 'w') as fh:
        json.dump(rep, fh, indent=1, default=str)
    print('wrote', name, '%.1fs' % rep['seconds'])
    return rep


if __name__ == '__main__':
    name, pf, N, rho, mup = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    extra = None
    if len(sys.argv) > 7:
        extra = (float(sys.argv[6]), float(sys.argv[7]))
    run(name, pf, N, rho, mup, extra)
