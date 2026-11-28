# GAP 2, step 2: exact comparison (identities in x over Q(nu) = Q[nu]/(nu^4+4nu^3-6nu^2+12nu-3)) of the Killing-triple
# representatives gap2_<name>.pkl with the lab's closed-form 8 Lambda modes closed_PAGE_{1_H1,1_P,2_H2,2_P}.pkl.
# All zero tests: numerator of a rational function of (x, nu), expanded, reduced modulo the quartic.
import sys, pickle, json, time
import sympy as sp
x, nu = sp.symbols('x nu')
QUART = nu**4 + 4*nu**3 - 6*nu**2 + 12*nu - 3
G = '<LAB>/release/gaps/'
V7 = '<LAB>/vectors/v7_symmetry/seat/'
t0 = time.time()


def redq(e):
    n_, d_ = sp.fraction(sp.together(sp.sympify(e)))
    n_ = sp.expand(n_)
    if n_.has(nu):
        n_ = sp.expand(sp.rem(n_, QUART, nu))
    return n_


def qnu(e):
    """canonical representative (cubic in nu) of a constant element of Q(nu)."""
    n_, d_ = sp.fraction(sp.together(sp.sympify(e)))
    n_, d_ = sp.expand(n_), sp.expand(d_)
    assert not n_.has(x) and not d_.has(x)
    if d_.has(nu):
        d_ = sp.rem(d_, QUART, nu)
        n_ = n_*sp.invert(d_, QUART, nu); d_ = 1
    return sp.expand(sp.rem(sp.expand(n_), QUART, nu)/d_) if sp.expand(n_).has(nu) else sp.nsimplify(n_/d_)


def supp(u):
    return [s for s in range(len(u)) if redq(u[s]) != 0]


def ratio(ua, ub):
    """ua = r ub with r constant in Q(nu)?  -> (ok, r or None, message)."""
    sa, sb = supp(ua), supp(ub)
    if sa != sb:
        return False, None, f'supports differ {sa} vs {sb}'
    if not sa:
        return False, None, 'both zero'
    s0 = sa[0]
    bad = [s for s in sa[1:] if redq(ua[s]*ub[s0] - ua[s0]*ub[s]) != 0]
    if bad:
        return False, None, f'cross-ratio fails in components {bad}'
    # constancy in x: r = ua/ub at two different rational points must agree in Q(nu) AND d/dx of the ratio vanishes
    num = sp.together(ua[s0]); den = sp.together(ub[s0])
    r1 = qnu((num/den).subs(x, sp.Rational(1, 3))); r2 = qnu((num/den).subs(x, sp.Rational(-2, 7)))
    dz = redq(sp.diff(num, x)*den - num*sp.diff(den, x))
    ok = (sp.expand(r1 - r2) == 0) and dz == 0
    return ok, r1, ('constant ratio' if ok else 'ratio depends on x')


def load(f, key='us'):
    D = pickle.load(open(f, 'rb'))
    u = D[key]
    if key == 'us' and isinstance(u, list) and len(u) == 1 and isinstance(u[0], (list, tuple)):
        u = u[0]
    return list(u), D


out = {}
def say(k, v):
    out[k] = v; print(k, '=>', v, flush=True)

res = {}
for nm in ('TA', 'TB', 'TD', 'S0', 'S0ctl', 'QA', 'QB'):
    res[nm], D = load(G + f'gap2_{nm}.pkl')
    res[nm + '_H'] = list(D['us_H']); res[nm + '_D'] = D
    say(f'support[{nm}]', supp(res[nm]))
cl = {}
for nm, f in (('H1', 'closed_PAGE_1_H1.pkl'), ('P1', 'closed_PAGE_1_P.pkl'), ('H2', 'closed_PAGE_2_H2.pkl'), ('P2', 'closed_PAGE_2_P.pkl')):
    cl[nm], D = load(V7 + f)
    j = 1 if nm.endswith('1') else 2
    mine = res['TA_D'] if j == 1 else res['QA_D']
    assert D['Bmat'] == mine['Bmat'] and [sp.expand(a - b) for a, b in zip(D['basis'], mine['basis'])] == [0]*len(mine['basis']), 'cell basis mismatch'
    say(f'support[closed {nm}]', supp(cl[nm]))
say('cell bases identical to the closed-form files', True)

# ---- cell (1,0)
ok, r, m = ratio(res['TA'], cl['H1']); say('TA = Hhat(xi;xi,Z0)  vs closed H1', [ok, str(r), m]); okA = ok
ok, r, m = ratio(res['TB'], cl['P1']); say('TB = Hhat(xi;Z1,Z2)  vs closed P1', [ok, str(r), m]); okB = ok
ok, r, m = ratio(res['TD'], res['TA']); say('TD = sum_a Hhat(Za;Z0,Za) vs TA', [ok, str(r), m]); okD = ok; lamD = r
ind1 = set(supp(res['TA'])).isdisjoint(supp(res['TB'])) and supp(res['TA']) and supp(res['TB'])
say('cell (1,0): TA, TB nonzero with disjoint supports (rank 2)', bool(ind1))
# ---- cell (0,0)
say('S0 = sum_a Hhat(Za;xi,Za) is identically zero', supp(res['S0']) == [])
say('CONTROL S0ctl (one piece of S0) nonzero', supp(res['S0ctl']) != [])
# ---- cell (2,0)
ok, r, m = ratio(res['QA'], cl['H2']); say('QA = Hhat(Z0;xi,Z1)+Hhat(Z1;xi,Z0) vs closed H2', [ok, str(r), m]); okQA = ok
ok, r, m = ratio(res['QB'], cl['P2']); say('QB = Hhat(Z0;Z2,Z0)+Hhat(Z1;Z1,Z2) vs closed P2', [ok, str(r), m]); okQB = ok
ind2 = set(supp(res['QA'])).isdisjoint(supp(res['QB'])) and supp(res['QA']) and supp(res['QB'])
say('cell (2,0): QA, QB nonzero with disjoint supports (rank 2)', bool(ind2))
# ---- controls (must FAIL): drop the beta correction
ok, r, m = ratio(res['TB_H'], cl['P1']); say('CONTROL tf H(xi;Z1,Z2) without beta term vs closed P1 (must fail)', [ok, m]); c1 = not ok
ok, r, m = ratio(res['TD_H'], res['TA']); say('CONTROL TD without beta term vs TA (must fail)', [ok, m]); c2 = not ok
ok, r, m = ratio(res['TB'], cl['H1']); say('CONTROL TB vs closed H1 (must fail)', [ok, m]); c3 = not ok
allok = all([okA, okB, okD, ind1, supp(res['S0']) == [], supp(res['S0ctl']) != [], okQA, okQB, ind2, c1, c2, c3])
say('rank count', 'spin-1: 3 families (TA,TB,TD) -> rank 2, x3 = 6 ; spin-2: 2 families (QA,QB) -> rank 2, x5 = 10 ; spin-0: 0 ; total 16' if allok else 'NOT ESTABLISHED')
say('VERDICT', 'PASS' if allok else 'FAIL')
out['secs'] = round(time.time() - t0, 1)
json.dump(out, open(G + 'gap2_compare.json', 'w'), indent=1)
