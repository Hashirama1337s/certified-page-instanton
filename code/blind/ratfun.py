"""Exact complex rational functions in (t, n) on top of python-flint fmpq_mpoly (fast gcd), and univariate
'RatData' in s with coefficients in Q[n] reduced modulo Page's quartic q(n) (nu is its root in (0,1)).
Used instead of sympy cancel, which was far too slow for the substituted cell forms."""
import sympy as sp
from flint import fmpq_mpoly_ctx, fmpq_poly, fmpq

CTX = fmpq_mpoly_ctx.get(('t', 'n'), 'lex')
T, N = CTX.gens()
ONE = CTX.from_dict({(0, 0): 1})
ZERO = CTX.from_dict({})
QN = fmpq_poly([-3, 12, -6, 4, 1])     # n^4 + 4 n^3 - 6 n^2 + 12 n - 3
JF = [2]


def _gcd3(a, b, c):
    g = c
    if not a.is_zero():
        g = g.gcd(a)
    if not b.is_zero():
        g = g.gcd(b)
    return g


class CR:
    __slots__ = ('re', 'im', 'den')

    def __init__(self, re, im=None, den=None, norm=True):
        self.re = re
        self.im = ZERO if im is None else im
        self.den = ONE if den is None else den
        if norm:
            self._norm()

    def _norm(self):
        if self.re.is_zero() and self.im.is_zero():
            self.den = ONE
            return
        g = _gcd3(self.re, self.im, self.den)
        if not g.is_one():
            self.re = self.re / g; self.im = self.im / g; self.den = self.den / g
        lc = self.den.leading_coefficient()
        if lc != 1:
            c = CTX.from_dict({(0, 0): 1 / lc})
            self.re = self.re * c; self.im = self.im * c; self.den = self.den * c

    @staticmethod
    def const(c):
        c = sp.nsimplify(c)
        re, im = sp.Rational(sp.re(c)), sp.Rational(sp.im(c))
        mk = lambda r: CTX.from_dict({(0, 0): fmpq(int(r.p), int(r.q))}) if r != 0 else ZERO
        return CR(mk(re), mk(im), ONE, norm=False)

    def iszero(self):
        return self.re.is_zero() and self.im.is_zero()

    def __add__(self, o):
        if not isinstance(o, CR): o = CR.const(o)
        if self.iszero(): return o
        if o.iszero(): return self
        if self.den == o.den:
            return CR(self.re + o.re, self.im + o.im, self.den)
        return CR(self.re * o.den + o.re * self.den, self.im * o.den + o.im * self.den, self.den * o.den)
    __radd__ = __add__

    def __neg__(self):
        return CR(-self.re, -self.im, self.den, norm=False)

    def __sub__(self, o):
        if not isinstance(o, CR): o = CR.const(o)
        return self + (-o)

    def __rsub__(self, o):
        return CR.const(o) - self

    def __mul__(self, o):
        if not isinstance(o, CR): o = CR.const(o)
        if self.iszero() or o.iszero(): return CR(ZERO)
        return CR(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re, self.den * o.den)
    __rmul__ = __mul__

    def conj(self):
        return CR(self.re, -self.im, self.den, norm=False)

    def inv(self):
        assert not self.iszero()
        if self.im.is_zero():
            return CR(self.den, ZERO, self.re)
        m = self.re * self.re + self.im * self.im
        return CR(self.re * self.den, -self.im * self.den, m)

    def __truediv__(self, o):
        if not isinstance(o, CR): o = CR.const(o)
        return self * o.inv()

    def __rtruediv__(self, o):
        return CR.const(o) * self.inv()

    def __pow__(self, k):
        assert int(k) == k
        k = int(k)
        if k < 0:
            return self.inv() ** (-k)
        r = CR(ONE)
        b = self
        while k:
            if k & 1: r = r * b
            b = b * b; k >>= 1
        return r

    def dt(self):
        dre = self.re.derivative('t'); dim = self.im.derivative('t'); dd = self.den.derivative('t')
        return CR(dre * self.den - self.re * dd, dim * self.den - self.im * dd, self.den * self.den)

    def dchi(self):
        """d/dchi = (1+t^2)/JF d/dt  (JF = 2: t = tan(chi/2), Page;  JF = 4: t = tan(chi/4), S2xS2)."""
        return CR(ONE + T * T) * CR.const(sp.Rational(1, JF[0])) * self.dt()


def from_sympy(e, env):
    """evaluate a sympy expression (Add/Mul/Pow/Rational/I/symbols) with symbols mapped to CR by env."""
    cache = {}

    def ev(x):
        if x in cache:
            return cache[x]
        if x.is_Symbol:
            r = env[x]
        elif x.is_Number or x is sp.I or (x.is_number and x.is_finite and not x.free_symbols):
            r = CR.const(x)
        elif x.is_Add:
            r = CR(ZERO)
            for a in x.args:
                r = r + ev(a)
        elif x.is_Mul:
            r = CR(ONE)
            for a in x.args:
                r = r * ev(a)
        elif x.is_Pow:
            b, k = x.args
            assert k.is_Integer, ('non-integer power', x)
            r = ev(b) ** int(k)
        else:
            raise ValueError('unsupported node %s' % type(x))
        cache[x] = r
        return r
    return ev(sp.sympify(e))


# ---------------- univariate RatData in s with coefficients in Q[n]/q(n) ----------------

def _coeffs_by_t(p):
    """fmpq_mpoly in (t, n) -> dict t-power -> fmpq_poly in n."""
    out = {}
    for (et, en), c in p.to_dict().items() if hasattr(p, 'to_dict') else []:
        out.setdefault(et, {})[en] = c
    res = {}
    for et, dn in out.items():
        deg = max(dn)
        lst = [fmpq(0)] * (deg + 1)
        for en, c in dn.items():
            lst[en] = c
        res[et] = fmpq_poly(lst)
    return res


def ratdata(cr, half, modq=True):
    """CR (function of t) -> RatData for half 0 (s = t) or half 1 (s = 1/t):
    dict(num_re, num_im: list of fmpq_poly(n) by s-power, den: list of fmpq_poly(n), shift k): f = s^k num/den."""
    if cr.iszero():
        return dict(zero=True, shift=None)
    re = _coeffs_by_t(cr.re); im = _coeffs_by_t(cr.im); de = _coeffs_by_t(cr.den)
    dn = max(list(re.keys()) + list(im.keys()))
    dd = max(de.keys())
    def lst(dic, deg):
        L = [fmpq_poly([0])] * (deg + 1)
        for k, v in dic.items():
            L[k] = (v % QN) if modq else v
        return L
    nre = lst(re, dn); nim = lst(im, dn); den = lst(de, dd)
    shift = 0
    if half == 1:
        nre = nre[::-1]; nim = nim[::-1]; den = den[::-1]
        shift = dd - dn       # f(1/s) = s^(dd - dn) rev(num)/rev(den)
    # strip common powers of s (exact zero mod q)
    def lowzero(L):
        k = 0
        while k < len(L) and L[k] == 0:
            k += 1
        return k
    kn = min(lowzero(nre), lowzero(nim)); kd = lowzero(den)
    nre = nre[kn:]; nim = nim[kn:]; den = den[kd:]
    shift += kn - kd
    conv = lambda L: [[(int(c.p), int(c.q)) for c in P.coeffs()] for P in L]
    return dict(zero=False, num_re=conv(nre), num_im=conv(nim), den=conv(den), shift=shift)
