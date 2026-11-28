# v11 proof seat: rigorous Rayleigh-Ritz lower counts for cell (0,0) with EXACT rational thresholds b.
# Uses rr.run (copied unedited from v9_lowcells/seat) with b passed as an Arb ball containing the exact rational.
# Certified statement for each b: K - b M negative definite on the n-dim trial space  =>  #eig(L|trace-free,(0,0)) < b  >= n.
import json
from flint import arb, fmpq
import rr

out = {}
for nvec, bs in ((1, [(-13, 8), (-163, 100)]), (2, [(-11, 100), (-1, 10)])):
    balls = [arb(fmpq(p, q)) for (p, q) in bs]
    o = rr.run(balls, nvec, tag='[%d vec exact]' % nvec)
    for t, (p, q) in zip(o['tests'], bs):
        t['b'] = '%d/%d' % (p, q)
    out['nvec%d' % nvec] = o
json.dump(out, open('rr_exact.json', 'w'), indent=1)
print('rr_exact done')
