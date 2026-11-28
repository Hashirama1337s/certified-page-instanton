# one-off patch 3: end-panel S2 may be a full Hermitian block on the n = 0 components (needed for S2xS2, where n = 0
# components couple at leading order); diagonal behaviour for Page is unchanged (its n=0 blocks are 1x1 or decoupled).
s = open('riccati.py').read()
old = """        else:
            assert (pC is None or pC >= 1) and pM == 1
            cCv = cC if pC == 1 else 0.0  # pC None: C identically 0
            # (C - mu M - S')/s at s=0 with S = s2 s^2, S' = dS/dchi = sgn*s2*s*(1+s^2) ~ sgn*s2*s:  cC - mu cM - sgn*s2
            S2[A, A] = sgn * D.get('jacfac', 2) / 2 * ((cCv - mu * cM).real - margin * abs(cM))
    return S0, S2"""
new = """        else:
            assert (pC is None or pC >= 1) and pM == 1
    # n = 0 block: (C - mu M - S')/s at s = 0 with S = S2 s^2, S' = sgn (1+s^2) (2/jf) S2 s:  C1 - mu M1 - sgn (2/jf) S2
    z = [A for A in range(d) if n0[A] == 0]
    jf = D.get('jacfac', 2)
    for A in z:
        for B in z:
            cC, pC = leading(H['Kv'][A][B]); cM, pM = leading(H['M'][A][B])
            c1 = cC if pC == 1 else 0.0
            m1 = cM if pM == 1 else 0.0
            assert pC is None or pC >= 1
            val = c1 - mu * m1
            if A == B:
                val = val.real - margin * abs(cM)
            S2[A, B] = sgn * jf / 2 * val
    S2 = (S2 + S2.conj().T) / 2
    return S0, S2"""
assert old in s
s = s.replace(old, new)
old = """            S0, S2 = endpanel
            for A in range(d):
                # S_AA = S0 + S2 s^2;  S' = sg (1+s^2) S2 s
                if e[A] == 1:       # n != 0: S2 = 0 required
                    assert S2[A] == 0
                    # (A,A): s * S' = 0 ; (A,A'): s^0 * S = S0
                    out[A][d + A] = acb(0) if deriv else S0[A]
                    out[d + A][A] = out[A][d + A]
                else:               # n = 0: S0 = 0 required
                    assert S0[A] == 0
                    # (A,A): s^-1 S' = sg (1+s^2) S2 ; (A,A'): s^-1 S = S2 s
                    if deriv:
                        out[A][A] = sg * 2 * s * S2[A] * 2 / self.jf
                        out[A][d + A] = S2[A]
                    else:
                        out[A][A] = sg * (1 + s * s) * S2[A] * 2 / self.jf
                        out[A][d + A] = S2[A] * s
                    out[d + A][A] = out[A][d + A]
            return out"""
new = """            S0, S2 = endpanel          # S0: diagonal list (n != 0 comps); S2: d x d list, nonzero only on the n = 0 block
            for A in range(d):
                if e[A] == 1:       # n != 0: S_AA = S0[A] constant, no S2 entries in row A
                    assert all(S2[A][B] == 0 and S2[B][A] == 0 for B in range(d))
                    out[A][d + A] = acb(0) if deriv else S0[A]
                    out[d + A][A] = out[A][d + A]
                else:               # n = 0: S0 = 0; S_AB = S2_AB s^2 on the n = 0 block
                    assert S0[A] == 0
                    for B in range(d):
                        if S2[A][B] == 0:
                            continue
                        # (A,B): s^-1 S'_AB = sg (1+s^2) (2/jf) S2_AB ; (A,B'): s^-1 S_AB = S2_AB s ; (B',A) = conj
                        if deriv:
                            out[A][B] = sg * 2 * s * S2[A][B] * 2 / self.jf
                            out[A][d + B] = S2[A][B]
                        else:
                            out[A][B] = sg * (1 + s * s) * S2[A][B] * 2 / self.jf
                            out[A][d + B] = S2[A][B] * s
                        out[d + B][A] = out[A][d + B].conjugate()
            return out"""
assert old in s
s = s.replace(old, new)
open('riccati.py', 'w').write(s)

s = open('ric3.py').read()
old = """    S0 = [ex(S0f[A, A]) if V0.e[A] == 1 else acb(0) for A in range(d)]
    S2 = [ex(S2f[A, A]) if V0.e[A] != 1 else acb(0) for A in range(d)]
    ok = True
    for k in range(8):
        ok &= check_panel(V0, s0 * k / 8, s0 * (k + 1) / 8, endpanel=(S0, S2), stats=stats)
    sb = arb(s0)
    Scur = [[(S0[A] + S2[A] * sb * sb) if A == B else acb(0) for B in range(d)] for A in range(d)]"""
new = """    S0 = [ex(S0f[A, A]) if V0.e[A] == 1 else acb(0) for A in range(d)]
    S2h = herm_exact(S2f)
    S2 = [[S2h[A][B] if (V0.e[A] != 1 and V0.e[B] != 1) else acb(0) for B in range(d)] for A in range(d)]
    ok = True
    for k in range(8):
        ok &= check_panel(V0, s0 * k / 8, s0 * (k + 1) / 8, endpanel=(S0, S2), stats=stats)
    sb = arb(s0)
    Scur = [[(S0[A] if A == B else acb(0)) + S2[A][B] * sb * sb for B in range(d)] for A in range(d)]"""
assert old in s
s = s.replace(old, new)
open('ric3.py', 'w').write(s)
print('patched 3')
