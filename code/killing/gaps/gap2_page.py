# GAP 2, step 1: exact cell coordinates on the PAGE metric (coefficients in Q(nu)(x)) of one representative of each
# U(2)-isotypic family of the Killing-triple tensors
#     Hhat(Z;K1,K2) = tf H(Z;K1,K2) - Phi_beta(Z;K1,K2)/(2 Lambda)        (paper Theorem 3(c)),
# built literally from the definitions (2.2), (2.3) of the paper with the structure constants measured in-run.
# Engine: byte copies of the lab modules core/cand/pipe/natsearch/verify (seatP), path line removed (seatP_copy/).
# Usage: gap2_page.py <TA|TB|TD|S0|QA|QB>      -> gap2_<name>.pkl  (us, us_H, us_beta, Bmat, basis, meta)
import sys, time, pickle, itertools
sys.path.insert(0, '<LAB>/release/gaps/seatP_copy')
import sympy as sp
import core
from core import x, nu, QUART, Y, XI as XIF, ZR, vf_apply
import pipe
import natsearch as NS
from cand import killing_flat, xi1_flat, d1form, hodge, symprod, tracefree, interior, compose, symmetrize, scale, add

name = sys.argv[1]
t0 = time.time()
G = core.Geo('PAGE')
ein = G.check_einstein()
print(f'[PAGE] Einstein violations (Ric - g, mod quartic): {ein}', flush=True)
assert ein == []
LAM = sp.Integer(1)

# ---- structure constants, measured on the vector fields themselves (R^4 = quaternions, fields tangent to S^3)
def brk(V, W):
    return [sp.expand(vf_apply(V, W[a]) - vf_apply(W, V[a])) for a in range(4)]
cset = set()
for a, b in itertools.permutations(range(3), 2):
    c3 = 3 - a - b
    e = int(sp.LeviCivita(a, b, c3))
    bb = brk(ZR[a], ZR[b])
    # [Z_a, Z_b] = c eps_abc Z_c
    rat = [sp.cancel(bb[k]/(e*ZR[c3][k])) for k in range(4) if ZR[c3][k] != 0]
    assert all(sp.expand(bb[k] - rat[0]*e*ZR[c3][k]) == 0 for k in range(4))
    cset.add(rat[0])
assert len(cset) == 1
C = cset.pop()
for a in range(3):
    assert all(v == 0 for v in brk(XIF[0], ZR[a])), 'xi does not commute with Z_a'
print(f'structure constant c = {C} ([Z_a,Z_b] = c eps_abc Z_c), [xi, Z_a] = 0, Lambda = {LAM}', flush=True)

FLD = {'X': xi1_flat(G, r2=False), 0: killing_flat(G, 0), 1: killing_flat(G, 1), 2: killing_flat(G, 2)}
NZ = {'X': 0, 0: 1, 1: 1, 2: 1}
_dc = {}
def dd(f):
    if f not in _dc:
        d = d1form(FLD[f]); _dc[f] = (d, hodge(d))
    return _dc[f]
_tc = {}
def T(K, U, V):                 # tf( K . i_U *dV ) = tf(K . omega_UV)
    key = (K, U, V)
    if key not in _tc:
        _tc[key] = tracefree(symprod(FLD[K], interior(FLD[U], dd(V)[1])))
    return _tc[key]
_bc = {}
def BETA(U, V):                 # beta(U,V) = tf{Q^U, P^V} = (1/2) tf sym(*dU o dV)
    key = (U, V)
    if key not in _bc:
        _bc[key] = scale(sp.Rational(1, 2), tracefree(symmetrize(compose(dd(U)[1], dd(V)[0]))))
    return _bc[key]

def bracket(A, B):              # -> list of (coef, field)
    if A == 'X' or B == 'X' or A == B:
        return []
    c3 = 3 - A - B
    return [(C*int(sp.LeviCivita(A, B, c3)), c3)]

def Hterms(Z, K1, K2):          # (2.2): Z.(om_K1K2 - om_K2K1) + K2.om_K1Z - K1.om_K2Z
    n = NZ[Z] + NZ[K1] + NZ[K2]
    return [(1, T(Z, K1, K2), n), (-1, T(Z, K2, K1), n), (1, T(K2, K1, Z), n), (-1, T(K1, K2, Z), n)]

def PhiBeta(Z, K1, K2):         # (2.3) with gamma = beta
    out = []
    for cf, F in bracket(Z, K1):
        out.append((cf, BETA(F, K2), NZ[F] + NZ[K2]))
    for cf, F in bracket(Z, K2):
        out.append((cf, BETA(K1, F), NZ[K1] + NZ[F]))
    for cf, F in bracket(K1, K2):
        out.append((2*cf, BETA(Z, F), NZ[Z] + NZ[F]))
    return out

def Hhat(Z, K1, K2, w=1):
    return [(w*c, t, n) for c, t, n in Hterms(Z, K1, K2)], [(-w*c/(2*LAM), t, n) for c, t, n in PhiBeta(Z, K1, K2)]

def comb(*parts):
    H, B = [], []
    for h, b in parts:
        H += h; B += b
    return H, B

X_ = 'X'
FORM = {
    # spin-1 families, free index f = 0  (cell j = 1)
    'TA': (lambda: comb(Hhat(X_, X_, 0)), 1),                                   # Hhat(xi; xi, Z_f)
    'TB': (lambda: comb(Hhat(X_, 1, 2)), 1),                                    # (1/2) eps_fab Hhat(xi; Z_a, Z_b)
    'TD': (lambda: comb(Hhat(1, 0, 1), Hhat(2, 0, 2)), 1),                      # sum_a Hhat(Z_a; Z_f, Z_a)
    # spin-0 family (cell j = 0)
    'S0': (lambda: comb(Hhat(0, X_, 0), Hhat(1, X_, 1), Hhat(2, X_, 2)), 0),    # sum_a Hhat(Z_a; xi, Z_a)
    'S0ctl': (lambda: ([(1, T(a, X_, a), 2) for a in range(3)], []), 0),          # POSITIVE CONTROL: one piece of S0 alone, must be nonzero
    # spin-2 families, free symmetric pair (f,g) = (0,1)  (cell j = 2)
    'QA': (lambda: comb(Hhat(0, X_, 1), Hhat(1, X_, 0)), 2),                    # Hhat(Z_f; xi, Z_g) + (f<->g)
    'QB': (lambda: comb(Hhat(0, 2, 0), Hhat(1, 1, 2)), 2),                      # (1/2) eps_gbc Hhat(Z_f; Z_b, Z_c) + (f<->g)
}
(fn, j) = FORM[name]
Hpart, Bpart = fn()
mz = max(t[2] for t in Hpart + Bpart)
print(f'{name}: cell j = {j}; {len(Hpart)} cubic terms, {len(Bpart)} beta terms; homogenised to {mz} Z-factors', flush=True)
cell = pipe.build_cell('PAGE', j)


def proj(terms):
    if not terms:
        return [sp.Integer(0)]*cell['Dq']
    h = add(*[scale(c*NS.R2**(mz - nz), hh) for c, hh, nz in terms])
    h = type(h)(h.geo, 2, {k: sp.expand(sp.together(v)) for k, v in h.T.items()})
    us, res = NS.project_exact(h, cell['basis'], cell['Bmat'])
    assert all(sp.cancel(r) == 0 for r in res), 'leaves the q = 0 cell'
    return [sp.cancel(v) for v in us]


usH = proj(Hpart)
print(f'  cubic part projected ({time.time() - t0:.0f}s)', flush=True)
usB = proj(Bpart)
print(f'  beta part projected ({time.time() - t0:.0f}s)', flush=True)
us = [sp.cancel(a + b) for a, b in zip(usH, usB)]


def redq(e):
    n_, d_ = sp.fraction(sp.together(sp.sympify(e)))
    n_ = sp.expand(n_)
    if n_.has(nu):
        n_ = sp.expand(sp.rem(n_, QUART, nu))
    return n_


supp = [s for s in range(len(us)) if redq(us[s]) != 0]
suppH = [s for s in range(len(usH)) if redq(usH[s]) != 0]
suppB = [s for s in range(len(usB)) if redq(usB[s]) != 0]
print(f'  support (nonzero mod quartic): Hhat {supp}; tf H alone {suppH}; beta part {suppB}', flush=True)
for s in supp:
    n_, d_ = sp.fraction(sp.together(us[s]))
    print(f'   u{s}: num deg {sp.Poly(sp.expand(n_), x).degree()}, den {sp.factor(d_)}', flush=True)
pickle.dump(dict(us=us, us_H=usH, us_beta=usB, Bmat=cell['Bmat'], basis=cell['basis'], j=j, c=C, Lambda=LAM, name=name),
            open(f'<LAB>/release/gaps/gap2_{name}.pkl', 'wb'))
print(f'done {name} ({time.time() - t0:.0f}s)', flush=True)
