# one-off patch 2: exact (rational, possibly non-dyadic) run end points and a basis-change matrix R at the junction.
s = open('ric2.py').read()
old = """    for (h, sf, st) in legs:
        fh = fhs[h]
        s = sf"""
new = """    for (h, sf, st) in legs:
        fh = fhs[h]
        s = float(sf); st = float(st)"""
assert old in s
s = s.replace(old, new)
open('ric2.py', 'w').write(s)

s = open('ric3.py').read()
old = """def verify_run3(D, mu, segs, jumps, endpanel_half, endSS, s0, direction, width, m, stats, maxdepth=16):"""
new = """def verify_run3(D, mu, segs, jumps, endpanel_half, endSS, s0, direction, width, m, stats, maxdepth=16, exact_end=None):"""
s = s.replace(old, new)
old = """            piece = Piece(arb(lo), arb(hi), vals, d)"""
new = """            A_ = arb(lo); B_ = arb(hi)
            if exact_end is not None and is_last[0] and abs(hi - float(exact_end)) < 1e-12:
                B_ = arb(exact_end.numerator) / exact_end.denominator      # exact rational run end (junction)
            piece = Piece(A_, B_, vals, d)"""
assert old in s
s = s.replace(old, new)
old = """        npan = max(1, int(np.ceil(abs(sbb - sa) / width)))
        edges = np.linspace(sa, sbb, npan + 1)"""
new = """        npan = max(1, int(np.ceil(abs(sbb - sa) / width)))
        edges = np.linspace(sa, sbb, npan + 1)
        is_last = [si == len(segs) - 1]"""
assert old in s
s = s.replace(old, new)
# Taylor check: cover rounding of float panel ends
s = s.replace("        m = (arb(lo) + arb(hi)) / 2; h = (hi - lo) / 2\n",
              "        m = (arb(lo) + arb(hi)) / 2; h = (hi - lo) / 2 * (1 + 1e-9) + 1e-15\n")
old = """def certify(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, width=0.02, m=12, Smax=3000.0, verbose=True):
    t0 = time.time()
    ric2.SMAX[0] = Smax
    B = ric2.build(D, mu, mup, sJ, s0, theta, margin, verbose)
    d = D['d']
    st = dict(panels=0, fail=[])
    okL, SL, njL = verify_run3(D, mu, B['left'][0], B['left'][1], 0, B['ends'][0], s0, +1, width, m, st)
    okR, SR, njR = verify_run3(D, mu, B['right'][0], B['right'][1], 1, B['ends'][1], s0, -1, width, m, st)
    J = [[SL[i][k] - SR[i][k] for k in range(d)] for i in range(d)]"""
new = """def certify(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, width=0.02, m=12, Smax=3000.0, verbose=True,
            legs=None, R=None, Rf=None):
    \"\"\"legs: optional ([left legs], [right legs]) with exact Fraction end points; R: exact acb basis change at the
    junction (A-coordinates = R x B-coordinates), Rf its float version; then J = S_L - R^{-*} S_R R^{-1}.\"\"\"
    t0 = time.time()
    ric2.SMAX[0] = Smax
    B = ric2.build(D, mu, mup, sJ, s0, theta, margin, verbose, legs=legs, Rmat=Rf)
    d = D['d']
    st = dict(panels=0, fail=[])
    eL = legs[0][-1][2] if legs is not None else None
    eR = legs[1][-1][2] if legs is not None else None
    okL, SL, njL = verify_run3(D, mu, B['left'][0], B['left'][1], 0, B['ends'][0], s0, +1, width, m, st, exact_end=eL)
    okR, SR, njR = verify_run3(D, mu, B['right'][0], B['right'][1], 1, B['ends'][1], s0, -1, width, m, st, exact_end=eR)
    if R is not None:
        from flint import acb_mat
        Rm = acb_mat(R); Ri = Rm.inv(); RiH = Ri.transpose().conjugate()
        SRm = acb_mat(SR)
        T_ = RiH * SRm * Ri
        SR = [[T_[i, k] for k in range(d)] for i in range(d)]
    J = [[SL[i][k] - SR[i][k] for k in range(d)] for i in range(d)]"""
assert old in s
s = s.replace(old, new)
open('ric3.py', 'w').write(s)
print('patched 2')
