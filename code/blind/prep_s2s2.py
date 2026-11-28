"""S2xS2 (Page eq. 25) j = 0 cell, basis adapted at chi = 0 (cellbuild basis_tri2), variable u = tan(chi/4):
   sin(chi/2) = 2u/(1+u^2), cos(chi/2) = (1-u^2)/(1+u^2), d/dchi = (1+u^2)/4 d/du.
Half 0: s = u (chi from 0).  Half 1 = MIRROR: the isometry iota (chi -> pi - chi, w1 -> w2, w2 -> -w1, w3 -> w3) maps the
basis adapted at 0 to a basis adapted at pi; in that basis the radial data at s' = tan((pi - chi)/4) are those of half 0
with the B-blocks (F'^* B F terms) negated (d/dchi -> -d/dchi).  The junction compares both through the exact
basis-change matrix R at chi_J (s2s2_junction.py)."""
import sympy as sp, pickle, sys, time
import ratfun
ratfun.JF[0] = 4
from ratfun import CR, T, ONE, ZERO, from_sympy, ratdata
from radial import load
from cellsym import gs, dgs, ddgs, rr

HALF = sp.Rational(1, 2)


def profile():
    sh = CR(2 * T, ZERO, ONE + T * T)            # sin(chi/2)
    ch = CR(ONE - T * T, ZERO, ONE + T * T)      # cos(chi/2)
    G = [CR.const(HALF), 8 * sh * sh, 8 * ch * ch, CR.const(8)]
    rrv = 4 * sh
    vol = 16 * sh * ch
    cosx = ch * ch - sh * sh
    return G, rrv, vol, cosx, sh, ch


def prep(tag='tri2_j0_qNone_m0'):
    cell = load(tag)
    d = cell['Mmat'].shape[0]
    G, rrv, vol, cosx, sh, ch = profile()
    assert (vol * vol - G[0] * G[1] * G[2] * G[3]).iszero()
    assert (rrv * rrv - G[1] / G[0]).iszero()
    env = {}
    for i in range(4):
        env[gs[i]] = G[i]; d1 = G[i].dchi(); env[dgs[i]] = d1; env[ddgs[i]] = d1.dchi()
    env[rr] = rrv
    Kv = [[from_sympy(cell['Kmat'][i, k], env) * vol for k in range(2 * d)] for i in range(2 * d)]
    M = [[from_sympy(cell['Mmat'][i, k], env) * vol for k in range(d)] for i in range(d)]
    for i in range(2 * d):
        for k in range(2 * d):
            assert (Kv[i][k] - Kv[k][i].conj()).iszero()
    H0 = dict(vol=ratdata(vol, 0), cosx=ratdata(cosx, 0),
              Kv=[[ratdata(Kv[i][k], 0) for k in range(2 * d)] for i in range(2 * d)],
              M=[[ratdata(M[i][k], 0) for k in range(d)] for i in range(d)],
              Mh=[[ratdata(M[i][k] * vol.inv(), 0) for k in range(d)] for i in range(d)])
    Kv1 = [[(CR.const(-1) * Kv[i][k] if ((i < d) != (k < d)) else Kv[i][k]) for k in range(2 * d)] for i in range(2 * d)]
    H1 = dict(vol=H0['vol'], cosx=ratdata(CR.const(-1) * cosx, 0),
              Kv=[[ratdata(Kv1[i][k], 0) for k in range(2 * d)] for i in range(2 * d)], M=H0['M'], Mh=H0['Mh'])
    for H in (H0, H1):
        H['Kv_shift'] = [[x['shift'] for x in row] for row in H['Kv']]
    out = dict(tag=tag, metric='S2S2', d=d, names=cell['names'], n0=cell['n0abs'], npi=cell['n0abs'],
               halves=[H0, H1], jacfac=4, Kv_cr=Kv, M_cr=M)
    return out


if __name__ == '__main__':
    out = prep()
    print('names', out['names'], 'classes', out['n0'])
    print('Kv shifts half0:'); [print('  ', r) for r in out['halves'][0]['Kv_shift']]
    print('M shifts:', [[x['shift'] for x in r] for r in out['halves'][0]['M']])
    o2 = {k: v for k, v in out.items() if k not in ('Kv_cr', 'M_cr')}
    pickle.dump(o2, open('cells/prep_tri2_S2S2.pkl', 'wb'))
    print('saved')
