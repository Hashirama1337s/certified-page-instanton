"""Stage 2: substitute a metric profile into a symbolic cell and produce the radial coefficient matrices as exact rational
functions of t = tan(chi/2) (first half, chi in [0, pi/2]) and of t' = cot(chi/2) (second half), with vol folded in:
   Q(F) = int_0^pi [F'^* P F' + F'^* B F + F^* B^H F' + F^* C F] dchi,   N(F) = int_0^pi F^* M F dchi.
Also the leading behaviour at each end (power of t and coefficient)."""
import sympy as sp, pickle, sys
from metrics import subs_dict, vol, t, n
from cellsym import gs, dgs, ddgs, igs

NUQ = n**4 + 4*n**3 - 6*n**2 + 12*n - 3


def load(tag):
    with open('cells/%s.pkl' % tag, 'rb') as fh:
        return pickle.load(fh)


def radial(cell, metric, half=0):
    rep, G = subs_dict(metric)
    vv = vol(metric)
    d = cell['Mmat'].shape[0]
    K = cell['Kmat']; M = cell['Mmat']
    def sub(e):
        e = sp.cancel(sp.together(e.subs(rep) * vv))
        if half == 1:
            e = sp.cancel(sp.together(e.subs(t, 1 / t)))
        return e
    Kv = K.applyfunc(sub)
    Mv = M.applyfunc(sub)
    P = Kv[d:, d:]; B = Kv[d:, :d]; C = Kv[:d, :d]; BH = Kv[:d, d:]
    return dict(P=P, B=B, C=C, BH=BH, M=Mv, d=d, names=cell['names'], metric=metric, half=half)


def lead(e):
    """(power, coefficient) of the leading term at t = 0 of a rational function e(t)."""
    if e == 0:
        return None
    num, den = sp.fraction(sp.cancel(e))
    pn = sp.Poly(num, t); pd = sp.Poly(den, t)
    def low(p):
        terms = sorted(p.terms(), key=lambda x: x[0][0])
        return terms[0][0][0], terms[0][1]
    a, ca = low(pn); b, cb = low(pd)
    return a - b, sp.simplify(ca / cb)


def show_leads(R, nuval=None):
    d = R['d']
    for key in ('P', 'B', 'C', 'M'):
        Mx = R[key]
        print(key)
        for i in range(Mx.shape[0]):
            row = []
            for k in range(Mx.shape[1]):
                L = lead(Mx[i, k])
                if L is None:
                    row.append('   .   ')
                else:
                    cval = L[1] if nuval is None else sp.N(L[1].subs(n, nuval), 4)
                    row.append('t^%d(%s)' % (L[0], cval))
            print('  ', R['names'][i], ' | '.join(row))


if __name__ == '__main__':
    tag = sys.argv[1]; metric = sys.argv[2]
    cell = load(tag)
    for half in (0, 1):
        R = radial(cell, metric, half)
        print('=== half', half, 'names', R['names'])
        show_leads(R, sp.Float('0.28170155790877400592', 20))
