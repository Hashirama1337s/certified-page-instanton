# GAP 1 machine check: every intermediate identity of the hand proof of
#     beta(U,V) = -(1/4) L_{alpha(U,V)} g      (U, V Killing, Einstein 4-manifold)
# with exact rational Taylor jets (engine eng.py / mets.py = byte copies of v15_partners/refereeP2).
# Usage: gap1_check.py <kds|cp2|biax|s2s2|ctrl_noneinstein>
# Identities (numbering as in GAPS-CLOSED.md, Gap 1):
#   (K)  nabla_e P^V_cd = R_fecd V^f                                   Killing transport (any metric)
#   (Q)  {X,*Y} + {*X,Y} = -<X,*Y> g   for X = P^U, Y = P^V             Lemma Q (pointwise, n = 4)
#   (A)  nabla_e alpha_b = 2 (P^U Q^V - P^V Q^U)_eb + 2 (*R)_abfe B^af  B = U^V; (*R)_abfe = 1/2 eps_ab^cd R_cdfe (any metric)
#   (S)  (L_alpha g)_eb = -4 beta_eb + 2 S_eb,  S_eb = [(*R)_abfe + (*R)_aefb] B^af      (any metric)
#   (W1) R = W + (Lam/3)(g g - g g): W has all traces zero            (Einstein)
#   (W2) (*G)_abfe = eps_abfe for G = g g - g g                        (algebra)
#   (W3) double dual  1/4 eps_ab^pq eps_cd^rs W_pqrs = sigma W_abcd,  sigma = sign det g     (trace-free W, n = 4)
#   (W4) pair symmetry (*W)_abfe = (*W)_feab, hence (*R)_abfe = (*R)_feab               (Einstein, n = 4)
#   (Z)  S = 0 and zeta := beta + 1/4 L_alpha g = 0
#   (D)  delta alpha = 0 and alpha = delta theta_UV, theta_ab = eps_abcd U^c V^d
#   (E)  S_eb = -(theta_b^d E_de + theta_e^d E_db), E = trace-free Ricci      (any metric; shows where Einstein enters)
# Controls: wrong coefficient (zeta' = beta + 1/2 L_alpha g) must be nonzero; on the non-Einstein control metric
# (K), (Q), (A), (S), (W2), (D) must still hold and (W4), (Z) must FAIL.
import sys, json, time
from fractions import Fraction as Fr
import sympy as sp
import mets
from eng import Ctx, Geom, Kill, Jet, LC, R4, tmax, tmaxall

which = sys.argv[1]
R = sp.Rational
I = sp.I
x0, x1, x2, x3 = mets.X
N = 3
ctx = Ctx(N, exact=True)

if which == 'kds':
    g, F = mets.kerr_ds(R(1), R(1, 2), R(3, 100))
    pts = [(R(0), R(3), R(1, 3), R(0)), (R(1, 2), R(5, 2), R(-2, 5), R(1, 7))]
    pairs = [('dt', 'dph')]
elif which == 'cp2':
    g, z = mets.cp2()
    E = lambda i, j: sp.Matrix(3, 3, lambda a, b: 1 if (a, b) == (i, j) else 0)
    A0 = sp.Matrix([[I, 1 + 2*I, -1], [-1 + 2*I, -2*I, 2 - I], [1, -2 - I, I]])
    A1 = sp.Matrix([[0, 2, I], [-2, I, 1 + I], [I, -1 + I, -I]])
    assert (A0 + A0.H) == sp.zeros(3, 3) and (A1 + A1.H) == sp.zeros(3, 3)
    F = {'g0': mets.cp2_field(A0, z), 'g1': mets.cp2_field(A1, z),
         'Sa': mets.cp2_field(I*(E(1, 1) - E(2, 2)), z), 'Sb': mets.cp2_field(E(1, 2) - E(2, 1), z),
         'xi': mets.cp2_field(I*(2*E(0, 0) - E(1, 1) - E(2, 2)), z)}
    pts = [(R(1, 2), R(1, 3), R(-1, 5), R(2, 7)), (R(-3, 4), R(1, 6), R(2, 3), R(-1, 9))]
    pairs = [('g0', 'g1'), ('Sa', 'Sb'), ('xi', 'Sa')]
elif which == 'biax':
    s, d1 = 1, 0
    r = x0
    D = -r**4/3 + (2*s**2 + 4)*r**2 + d1*r + s**4 + 4*s**2
    g, F = mets.biaxial_euler(s**2*D/(r**2 - s**2), (r**2 - s**2), None, (r**2 - s**2)/D)
    pts = [(R(2), sp.atan2(4, 3), sp.atan2(3, 4), sp.atan2(5, 12)), (R(5, 2), sp.atan2(12, 5), sp.atan2(-4, 3), sp.atan2(8, 15))]
    pairs = [('xi', 'Z1'), ('Z1', 'Z2'), ('Z2', 'Z3')]
elif which == 's2s2':
    g, F = mets.s2s2()
    F = dict(F)
    F['m0'] = [F['R1'][a] + 2*F['Ta2'][a] for a in range(4)]
    F['m1'] = [F['Ta1'][a] - F['R2'][a] + 3*F['Tb2'][a] for a in range(4)]
    pts = [(R(1, 2), R(1, 3), R(-1, 5), R(2, 7)), (R(-3, 4), R(1, 6), R(2, 3), R(-1, 9))]
    pairs = [('m0', 'm1'), ('R1', 'm1')]
elif which == 'ctrl_noneinstein':
    # biaxial Bianchi IX with a NON-Einstein profile: same U(2) Killing fields, trace-free Ricci != 0
    r = x0
    g, F = mets.biaxial_euler(2 + r**2, 1 + r**2, None, sp.Integer(1))
    pts = [(R(2), sp.atan2(4, 3), sp.atan2(3, 4), sp.atan2(5, 12)), (R(1, 2), sp.atan2(12, 5), sp.atan2(-4, 3), sp.atan2(8, 15))]
    pairs = [('xi', 'Z1'), ('Z1', 'Z2')]
else:
    raise SystemExit('unknown metric')


def Z(G, n=None):
    return G.Z(n)


def nabla1(G, w):  # (D w)_eb = d_e w_b - G^d_eb w_d
    return [[w[b].d(e) - sum((G.G[d][e][b]*w[d] for d in R4), G.Z()) for b in R4] for e in R4]


def mx(T):
    """max |value| over all components and all jet orders available."""
    if isinstance(T, Jet):
        return T.maxabs()
    if isinstance(T, dict):
        return max(v.maxabs() for v in T.values())
    return max(mx(t) for t in T)


out = {'metric': which, 'jet_order_N': N, 'points': []}
t0 = time.time()
for p in pts:
    G = Geom(ctx, g, mets.X, p, which)
    KL = Kill(G, F)
    half = Fr(1, 2)
    rec = {'p': [str(v) for v in p], 'einstein_res': str(G.einstein_res), 'Lambda': str(G.Lam), 'sign_det': G.sig_det}
    Lam = G.Lam
    Rl = G.Rl  # R_abcd, order N-2
    # ---- Weyl split (uses Lam = scal/4; on the control metric W is then NOT trace-free)
    W = [[[[Rl[a][b][c][d] - (G.g[a][c]*G.g[b][d] - G.g[a][d]*G.g[b][c])*(Lam/3) for d in R4] for c in R4] for b in R4] for a in R4]
    rec['W_norm'] = str(mx(W))
    rec['W1_trace_of_W'] = str(max(sum((G.gi[a][c]*W[a][b][c][d] for a in R4 for c in R4), G.Z()).maxabs() for b in R4 for d in R4))

    def leftdual(T):  # (*T)_abfe = 1/2 eps_ab^cd T_cdfe
        o = [[[[None]*4 for _ in R4] for _ in R4] for _ in R4]
        for f in R4:
            for e in R4:
                Fm = [[T[c][d][f][e] for d in R4] for c in R4]
                H = G.hodge(Fm)
                for a in R4:
                    for b in R4:
                        o[a][b][f][e] = H[a][b]
        return o
    sR = leftdual(Rl)
    sW = leftdual(W)
    Gt = [[[[G.g[a][c]*G.g[b][d] - G.g[a][d]*G.g[b][c] for d in R4] for c in R4] for b in R4] for a in R4]
    sG = leftdual(Gt)
    # (W2) *G = eps  (eps_abfe = s [abfe])
    w2 = 0
    for a in R4:
        for b in R4:
            for f in R4:
                for e in R4:
                    ep = G.s*LC.get((a, b, f, e), 0)
                    w2 = max(w2, (sG[a][b][f][e] - ep).maxabs())
    rec['W2_starG_minus_eps'] = str(w2)
    # (W4) pair symmetry
    rec['W4_pair_sym_starW'] = str(max((sW[a][b][f][e] - sW[f][e][a][b]).maxabs() for a in R4 for b in R4 for f in R4 for e in R4))
    rec['W4_pair_sym_starR'] = str(max((sR[a][b][f][e] - sR[f][e][a][b]).maxabs() for a in R4 for b in R4 for f in R4 for e in R4))
    # (W3) double dual with the TRUE s^2 = |det g| (quadratic in eps): right-dual of sW
    d0 = sp.Matrix(4, 4, lambda a, b: sp.Rational(G.g[a][b].val().numerator, G.g[a][b].val().denominator)).det()
    ad = abs(Fr(int(d0.p), int(d0.q)))
    s0 = G.s.val()
    fix = ad/(s0*s0)          # true s^2 = (engine s)^2 * fix
    dd = [[[[None]*4 for _ in R4] for _ in R4] for _ in R4]
    for a in R4:
        for b in R4:
            Fm = [[sW[a][b][r][s_] for s_ in R4] for r in R4]   # 2-form in (r,s)
            H = G.hodge(Fm)
            for c in R4:
                for d in R4:
                    dd[a][b][c][d] = H[c][d]*fix
    rec['W3_doubledual_minus_sigmaW'] = str(max((dd[a][b][c][d] - W[a][b][c][d]*G.sig_det).maxabs()
                                                for a in R4 for b in R4 for c in R4 for d in R4))
    rec['pairs'] = {}
    for (Un, Vn) in pairs:
        dU, dV = KL.data(Un), KL.data(Vn)
        U, V, PU, PV, QU, QV = dU['V'], dV['V'], dU['P'], dV['P'], dU['Q'], dV['Q']
        pr = {'killing_res': [str(KL.killing_res(Un)), str(KL.killing_res(Vn))]}
        # (K) Killing transport for V and U
        kres = 0
        for (Vv, Pv) in ((V, PV), (U, PU)):
            DP = G.nabla2(Pv)   # [e][c][d] = nabla_e P_cd
            for e in R4:
                for c in R4:
                    for d in R4:
                        rhs = sum((Rl[f][e][c][d]*Vv[f] for f in R4), G.Z())
                        kres = max(kres, (DP[e][c][d] - rhs).maxabs())
        pr['K_transport'] = str(kres)
        # (Q) Lemma Q
        ip = sum((PU[a][b]*G.raise2(QV)[a][b] for a in R4 for b in R4), G.Z())   # <P^U, *P^V>
        LQ = G.add((1, G.mm(PU, QV)), (1, G.mm(QV, PU)), (1, G.mm(QU, PV)), (1, G.mm(PV, QU)))
        pr['Q_lemma'] = str(max((LQ[a][b] + G.g[a][b]*ip).maxabs() for a in R4 for b in R4))
        # alpha, beta
        al = KL.alpha(Un, Vn)
        be = KL.beta(Un, Vn)
        pr['beta_norm'] = str(mx(be))
        pr['alpha_norm'] = str(mx(al))
        Dal = nabla1(G, al)                       # [e][b]
        Bm = [[U[a]*V[f] - U[f]*V[a] for f in R4] for a in R4]   # B^af
        first = G.add((2, G.mm(PU, QV)), (-2, G.mm(PV, QU)))
        curv = [[sum((sR[a][b][f][e]*Bm[a][f] for a in R4 for f in R4), G.Z())*2 for b in R4] for e in R4]   # [e][b]
        pr['A_nabla_alpha'] = str(max((Dal[e][b] - first[e][b] - curv[e][b]).maxabs() for e in R4 for b in R4))
        # (S)
        S = [[sum(((sR[a][b][f][e] + sR[a][e][f][b])*Bm[a][f] for a in R4 for f in R4), G.Z()) for b in R4] for e in R4]
        alu = G.raise1(al)
        Lag = G.lieg(alu)
        pr['S_Lie_equals_sym_nabla'] = str(max((Lag[e][b] - Dal[e][b] - Dal[b][e]).maxabs() for e in R4 for b in R4))
        pr['S_structure_Lag_plus4beta_minus2S'] = str(max((Lag[e][b] + be[e][b]*4 - S[e][b]*2).maxabs() for e in R4 for b in R4))
        pr['Z_S_norm'] = str(mx(S))
        zeta = G.add((1, be), (Fr(1, 4), Lag))
        pr['Z_zeta_norm'] = str(mx(zeta))
        zc = G.add((1, be), (Fr(1, 2), Lag))
        pr['CTRL_wrong_coeff_half_norm'] = str(mx(zc))
        # (D) delta alpha = 0 ; alpha = delta theta
        pr['D_delta_alpha'] = str(sum((G.gi[e][b]*Dal[e][b] for e in R4 for b in R4), G.Z()).maxabs())
        th = [[G.Z() for _ in R4] for _ in R4]
        for (a, b, c, d), sg in LC.items():
            th[a][b] = th[a][b] + G.s*U[c]*V[d]*sg
        Dth = G.nabla2(th)
        dth = [-sum((G.gi[c][a]*Dth[c][a][b] for c in R4 for a in R4), G.Z()) for b in R4]
        pr['D_alpha_minus_delta_theta'] = str(max((al[b] - dth[b]).maxabs() for b in R4))
        # (E) general (non-Einstein) form of the defect: S_eb = -(theta_b^d E_de + theta_e^d E_db), E = Ric - (scal/4) g
        Etf = [[G.Ric[a][b] - G.g[a][b]*Lam for b in R4] for a in R4]
        thE = G.mm(th, Etf)        # (theta E)_be = theta_b^d E_de
        pr['E_S_plus_2sym_thetaE'] = str(max((S[e][b] + thE[b][e] + thE[e][b]).maxabs() for e in R4 for b in R4))
        pr['E_thetaE_norm'] = str(mx(thE))
        rec['pairs']['%s,%s' % (Un, Vn)] = pr
    out['points'].append(rec)
    print(json.dumps(rec, indent=1), flush=True)

# verdict
einstein = all(pt['einstein_res'] == '0' for pt in out['points'])
always = ['E_S_plus_2sym_thetaE', 'K_transport', 'Q_lemma', 'A_nabla_alpha', 'S_Lie_equals_sym_nabla', 'S_structure_Lag_plus4beta_minus2S',
          'D_delta_alpha', 'D_alpha_minus_delta_theta']
ok = True
for pt in out['points']:
    ok &= pt['W2_starG_minus_eps'] == '0'
    for pr in pt['pairs'].values():
        ok &= all(pr[k] == '0' for k in always)
        ok &= pr['killing_res'] == ['0', '0']
        ok &= pr['beta_norm'] != '0' and pr['CTRL_wrong_coeff_half_norm'] != '0'
    if which != 'ctrl_noneinstein':
        ok &= pt['einstein_res'] == '0' and pt['W_norm'] != '0'
        ok &= all(pt[k] == '0' for k in ('W1_trace_of_W', 'W3_doubledual_minus_sigmaW', 'W4_pair_sym_starW', 'W4_pair_sym_starR'))
        ok &= all(pr['Z_S_norm'] == '0' and pr['Z_zeta_norm'] == '0' for pr in pt['pairs'].values())
    else:
        ok &= pt['einstein_res'] != '0' and pt['W4_pair_sym_starR'] != '0'
        ok &= all(pr['Z_S_norm'] != '0' and pr['Z_zeta_norm'] != '0' for pr in pt['pairs'].values())
out['verdict'] = ('PASS' if ok else 'FAIL') + (' (control: Einstein-dependent identities FAIL as required, the rest hold)'
                                              if which == 'ctrl_noneinstein' and ok else '')
out['secs'] = round(time.time() - t0, 1)
json.dump(out, open('<LAB>/release/gaps/gap1_%s.json' % which, 'w'), indent=1)
print('VERDICT', which, out['verdict'], out['secs'], 's')
