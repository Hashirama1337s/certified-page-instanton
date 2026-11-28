# Float exploration (NOT a certificate): f_num(j,q) = min over a grid of lambda_min(A_cell(x)); compare with B4 numbers.
import json, sys, time
import numpy as np
import cellop as co

JMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 4
t0 = time.time()
th = np.linspace(0, np.pi, 401)[1:-1]
xs = np.concatenate([np.cos(th), [1 - 1e-9, -1 + 1e-9]])
pts = [co.Pt(xv=x) for x in xs]
print('points built %.1fs' % (time.time() - t0), flush=True)
N = {}
for k in ('A', 'B'):
    for c in json.load(open('../../v5_allsectors/results/N_%s.json' % k))['cells']:
        r = N.setdefault((c['j'], c['q']), [None, None])
        for i, f in enumerate(('lowest_tt', 'lowest_scalar')):
            if c[f] is not None:
                r[i] = c[f] if r[i] is None else min(r[i], c[f])
out = {}
j = 0.0
while j <= JMAX + 1e-9:
    row = []
    for q in np.arange(-j - 2, j + 2.01, 1.0):
        vals = []
        for pt, x in zip(pts, xs):
            A = co.A_float(pt, j, q)
            if A is None:
                break
            vals.append(np.linalg.eigvalsh((A + A.conj().T)/2)[0])
        if not vals:
            continue
        i = int(np.argmin(vals)); f = vals[i]
        fs = None
        if abs(q) <= j:
            fs = min(4*q*q/pt.a1**2 + 4*(j*(j + 1) - q*q)/pt.b**2 for pt in pts)
        ref = N.get((j, q), [None, None])
        out[(j, q)] = (f, xs[i], fs)
        row.append('q=%+.1f f=%8.3f@x=%+.3f tt=%s | fs=%s s=%s' % (q, f, xs[i], 'None' if ref[0] is None else '%.3f' % ref[0],
                   'None' if fs is None else '%.3f' % fs, 'None' if ref[1] is None else '%.3f' % ref[1]))
    print('j=%.1f  min_q f = %.4f' % (j, min(out[(j, q)][0] for q in np.arange(-j - 2, j + 2.01, 1.0) if (j, q) in out)), flush=True)
    for r_ in row:
        print('   ', r_)
    j += 0.5
print('time %.1fs' % (time.time() - t0))
