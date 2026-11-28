"""Rigorous enclosure of Page's nu: the root in (0,1) of p(nu) = nu^4 + 4 nu^3 - 6 nu^2 + 12 nu - 3
(sources/0912.4922v1.txt, text after eq. 11, 'nu^4 + 4nu^3 - 6nu^2 + 12nu - 3 = 0').
Certificate: interval Newton / sign change on a tiny interval, plus uniqueness in (0,1) from p' > 0 there
(p'(x) = 4x^3 + 12x^2 - 12x + 12 = 4x^3 + 12(x - 1/2)^2 + 9 > 0)."""
from flint import arb, ctx

def p(x):
    return x**4 + 4 * x**3 - 6 * x**2 + 12 * x - 3

def nu_ball(prec=256):
    old = ctx.prec
    ctx.prec = prec
    # bisection with exact dyadic endpoints, sign checks done in ball arithmetic (must be certain)
    lo, hi = arb(0), arb(1)
    assert p(lo) < 0 and p(hi) > 0
    from fractions import Fraction
    a, b = Fraction(0), Fraction(1)
    for _ in range(prec - 20):
        m = (a + b) / 2
        pm = p(arb(m.numerator) / m.denominator)
        if pm > 0:
            b = m
        elif pm < 0:
            a = m
        else:
            break
    A = arb(a.numerator) / a.denominator
    B = arb(b.numerator) / b.denominator
    assert p(A) < 0 and p(B) > 0
    nu = A.union(B)
    ctx.prec = old
    return nu

if __name__ == '__main__':
    ctx.prec = 256
    nu = nu_ball(256)
    print('nu =', nu.str(60, radius=True))
    print('Page eq.14 quotes ~0.28170156')
