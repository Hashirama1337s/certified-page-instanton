"""null_n1b.py - amended null N1b for BAR-SAT (see BAR-SAT-amend1.md). Imports the sealed instrument span_rank.py
unchanged. For each object and Lambda: the last torus generator K_m is replaced by Ad(h2)(K_1 + K_m), which does not
commute with K_1 (all pairwise brackets are recorded); the 2n Lambda Casimir check of H must then be FALSE.
Writes null_n1b.json."""
import os, sys, json, hashlib
import numpy as np
from fractions import Fraction as Fr
import span_rank as S

HERE = os.path.dirname(os.path.abspath(__file__))
out = {'instrument_sha256': S.sha_self(), 'runner_sha256': hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest(),
       'expected_false': ['every key starting with null_'], 'objects': {}}
for name in ('S4', 'S5', 'CP2', 'S2xS2', 'S2xS3', 'S3xS3'):
    out['objects'][name] = {}
    for Lam in S.LAMS:
        p = S.PRIMES[0]
        sp = S.Space(S.SPEC[name], Lam, p)
        rng = np.random.RandomState(5)
        h = sp.rand_group(rng)
        Ks = [sp.conj(h, T) for T in sp.torus[:sp.m]]
        h2 = sp.rand_group(rng)
        Kbad = Ks[:-1] + [sp.conj(h2, (Ks[0] + Ks[-1]) % p)]
        commutes = all(not np.any(sp.bracket(Kbad[i], Kbad[j])) for i in range(sp.m) for j in range(i + 1, sp.m))
        target = 2 * sp.n * sp.lam_p % p
        b0, c0, d0 = S.casimir_and_div(sp, Ks, sp.H_all, sp.n - 1)
        b2, c2, d2 = S.casimir_and_div(sp, Kbad, sp.H_all, sp.n - 1)
        out['objects'][name]['Lambda=%s' % Lam] = {
            'honest_casimir_2nLambda_all': bool(all(np.array_equal(c, target * b % p) for c, b in zip(c0, b0))),
            'bad_tuple_all_pairs_commute': bool(commutes),
            'null_casimir_2nLambda_any': bool(any(np.array_equal(c, target * b % p) and np.any(b) for c, b in zip(c2, b2))),
            'null_casimir_2nLambda_all': bool(all(np.array_equal(c, target * b % p) for c, b in zip(c2, b2))),
            'null_div_zero_all': bool(all(not np.any(d) for d in d2))}
        print(name, Lam, out['objects'][name]['Lambda=%s' % Lam], flush=True)
ok = all((v['honest_casimir_2nLambda_all'] and not v['bad_tuple_all_pairs_commute'] and not v['null_casimir_2nLambda_all'])
         for o in out['objects'].values() for v in o.values())
out['N1b'] = 'HOLD' if ok else 'FAILED'
print('N1b', out['N1b'])
json.dump(out, open(os.path.join(HERE, 'null_n1b.json'), 'w'), indent=1)
sys.exit(0 if ok else 1)
