# one-off patch: generalise the Riccati code to dchi/ds = sgn * JF/(1+s^2) (JF = 2 Page, 4 S2xS2) and to non-diagonal P.
s = open('riccati.py').read()
s = s.replace("""    def __init__(self, H, d, half):
        self.h = HalfData(H, d, 'f', galerkin=False)
        self.d = d; self.half = half
        self.sgn = 1.0 if half == 0 else -1.0      # dchi/ds = sgn * 2/(1+s^2)""",
"""    def __init__(self, H, d, half, jf=2):
        self.h = HalfData(H, d, 'f', galerkin=False)
        self.d = d; self.half = half; self.jf = jf
        self.sgn = 1.0 if half == 0 else -1.0      # dchi/ds = sgn * jf/(1+s^2)""")
s = s.replace("        return Sp * self.sgn * 2 / (1 + s * s)                       # dS/ds",
              "        return Sp * self.sgn * self.jf / (1 + s * s)                 # dS/ds")
s = s.replace("            S2[A, A] = sgn * ((cCv - mu * cM).real - margin * abs(cM))",
              "            S2[A, A] = sgn * D.get('jacfac', 2) / 2 * ((cCv - mu * cM).real - margin * abs(cM))")
s = s.replace("""        self.sgn = 1 if half == 0 else -1

    def base(""", """        self.sgn = 1 if half == 0 else -1
        self.jf = D.get('jacfac', 2)

    def base(""")
s = s.replace("                        out[A][A] = sg * 2 * s * S2[A]",
              "                        out[A][A] = sg * 2 * s * S2[A] * 2 / self.jf")
s = s.replace("                        out[A][A] = sg * (1 + s * s) * S2[A]",
              "                        out[A][A] = sg * (1 + s * s) * S2[A] * 2 / self.jf")
s = s.replace("                Sp = sg * (1 + s * s) / 2 * Ss[A][B]", "                Sp = sg * (1 + s * s) / self.jf * Ss[A][B]")
s = s.replace("                    Spp = sg * (s * Ss[A][B] + (1 + s * s) / 2 * Sss[A][B])",
              "                    Spp = sg * (2 * s / self.jf * Ss[A][B] + (1 + s * s) / self.jf * Sss[A][B])")
assert s.count('self.jf') >= 6, s.count('self.jf')
open('riccati.py', 'w').write(s)

s = open('ric2.py').read()
s = s.replace("    fhs = {h: FHalf(D['halves'][h], d, h) for h in (0, 1)}",
              "    fhs = {h: FHalf(D['halves'][h], d, h, D.get('jacfac', 2)) for h in (0, 1)}")
old = """def build(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, verbose=True):
    S0l, S2l = end_panel(D, 0, mu, theta, margin)
    S0r, S2r = end_panel(D, 1, mu, theta, margin)
    left = run(D, [(0, s0, 1.0), (1, 1.0, sJ)], S0l + S2l * s0**2, mup, +1, verbose=verbose)
    right = run(D, [(1, s0, sJ)], S0r + S2r * s0**2, mup, -1, verbose=verbose)
    J = left[2] - right[2]"""
new = """def build(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, verbose=True, legs=None, Rmat=None):
    S0l, S2l = end_panel(D, 0, mu, theta, margin)
    S0r, S2r = end_panel(D, 1, mu, theta, margin)
    if legs is None:
        legs = ([(0, s0, 1.0), (1, 1.0, sJ)], [(1, s0, sJ)])
    left = run(D, legs[0], S0l + S2l * s0**2, mup, +1, verbose=verbose)
    right = run(D, legs[1], S0r + S2r * s0**2, mup, -1, verbose=verbose)
    SRa = right[2] if Rmat is None else np.linalg.inv(Rmat).conj().T @ right[2] @ np.linalg.inv(Rmat)
    J = left[2] - SRa"""
assert old in s
s = s.replace(old, new)
open('ric2.py', 'w').write(s)

s = open('ric3.py').read()
s = s.replace("                Sp[i][k] = self.sgn * (1 + s * s) / 2 * (dv * fac)",
              "                Sp[i][k] = self.sgn * (1 + s * s) / self.jf * (dv * fac)")
old = """        self.d = D['d']; self.mu = arb(mu); self.sgn = 1 if half == 0 else -1
        H = self.V.H
        d = self.d
        for i in range(d):
            for k in range(d):
                if i != k:
                    assert H.Kv[d + i][d + k].zero, 'P not diagonal'"""
new = """        self.d = D['d']; self.mu = arb(mu); self.sgn = 1 if half == 0 else -1
        self.jf = D.get('jacfac', 2)
        H = self.V.H
        d = self.d
        self.pdiag = all(H.Kv[d + i][d + k].zero for i in range(d) for k in range(d) if i != k)"""
assert old in s
s = s.replace(old, new)
old = """        Pinv = [1 / p for p in Pd]
        Sig = [[None] * d for _ in range(d)]
        for i in range(d):
            for k in range(d):
                acc = C[i][k] - self.mu * M[i][k] - Sp[i][k]
                for l in range(d):
                    acc = acc - L[i][l] * Pinv[l] * R[l][k]
                Sig[i][k] = acc
        return Sig, Pd"""
new = """        if self.pdiag:
            PR = [[R[l][k] / Pd[l] for k in range(d)] for l in range(d)]
        else:
            Pm = [[rf_eval(H.Kv[d + i][d + k], s) for k in range(d)] for i in range(d)]
            PR = gauss_solve(Pm, R, d)
        Sig = [[None] * d for _ in range(d)]
        for i in range(d):
            for k in range(d):
                acc = C[i][k] - self.mu * M[i][k] - Sp[i][k]
                for l in range(d):
                    acc = acc - L[i][l] * PR[l][k]
                Sig[i][k] = acc
        return Sig, Pd"""
assert old in s
s = s.replace(old, new)
s = s.replace("class TaylorCheck:", '''def gauss_solve(A, Bm, d):
    """solve A X = Bm (entries acb or acb_series) by Gauss-Jordan without pivoting; A is a Gram-type positive matrix
    (nonzero pivots); a pivot ball containing 0 makes the division non-finite and the panel check fails."""
    A = [row[:] for row in A]; X = [row[:] for row in Bm]
    for c in range(d):
        inv = 1 / A[c][c]
        for k in range(d):
            A[c][k] = A[c][k] * inv
        for k in range(len(X[c])):
            X[c][k] = X[c][k] * inv
        for r_ in range(d):
            if r_ == c:
                continue
            f = A[r_][c]
            for k in range(d):
                A[r_][k] = A[r_][k] - f * A[c][k]
            for k in range(len(X[r_])):
                X[r_][k] = X[r_][k] - f * X[c][k]
    return X


class TaylorCheck:''')
old = """        ball = acb(arb(float((lo + hi) / 2), h * 1.000001))
        _, Pb = None, [rf_eval(self.V.H.Kv[d + i][d + i], ball) for i in range(d)]
        okP = all(p.real > 0 for p in Pb)"""
new = """        ball = acb(arb(float((lo + hi) / 2), h * 1.000001))
        if self.pdiag:
            Pb = [rf_eval(self.V.H.Kv[d + i][d + i], ball) for i in range(d)]
            okP = all(p.real > 0 for p in Pb)
        else:
            # P(mid) - sig I PD (equilibrated, arb Cholesky) and Lipschitz bound of P on the panel
            Pm = [[rf_eval(self.V.H.Kv[d + i][d + k], acb(m)) for k in range(d)] for i in range(d)]
            Pdd = [[self.V.H.Kv[d + i][d + k].deriv(ball) if not self.V.H.Kv[d + i][d + k].zero else acb(0)
                    for k in range(d)] for i in range(d)]
            Ep = [arb(float(1 / np.sqrt(float(Pm[i][i].real.mid())))) for i in range(d)]
            Pf = np.array([[complex(float((Pm[i][k] * Ep[i] * Ep[k]).real.mid()), float((Pm[i][k] * Ep[i] * Ep[k]).imag.mid()))
                            for k in range(d)] for i in range(d)])
            lp = np.linalg.eigvalsh((Pf + Pf.conj().T) / 2).min()
            sp_ = arb(float(0.9 * lp))
            okP = bool(lp > 0) and chol_pd([[Pm[i][k] * Ep[i] * Ep[k] - (sp_ if i == k else 0) for k in range(d)]
                                            for i in range(d)], d)
            if okP:
                nrm = 0.0
                for i in range(d):
                    for k in range(d):
                        x = abs(Pdd[i][k] * Ep[i] * Ep[k]); u = float(x.mid() + x.rad()); nrm += u * u
                okP = float(sp_.lower()) > h * np.sqrt(nrm)"""
assert old in s
s = s.replace(old, new)
open('ric3.py', 'w').write(s)
print('patched')
