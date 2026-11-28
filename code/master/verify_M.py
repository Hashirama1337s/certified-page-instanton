"""verify_M.py - BAR-M M3 symbolic core.
(1) From the generic frame operator (generic_M.pkl) with HKSW's chart, Ag^2 = S/A, Bg^2 = 4 S alpha^2 A, Cg^2 = 4 S B
    (A(x), B(x) left as GENERIC functions), eliminate c via (div h)_0 = 0 and b = -a - 2c, insert into L00 = mu a,
    change unknown to y = h_xx = (S/A) a.  Check against the closed forms
       C_ours = 2A'/A + B'/B - 2F'/F,   D_ours = 2(A'/A)' - (B'/B)^2 - 2(A'/A + E)F'/F,
       F := A'/A - B'/B,  E := (AB)'/(AB),  and the mu-term = -(S mu/A) y.
(2) Printed HKSW (3.6),(3.10) in the same generic A, B (with W := AB, so (2b+12cx^2)/W = W''/W, E = W'/W), with F generic:
    identity  om*F = -2F' - (A'/A + 3B'/B) F  and the differences C_pr - C_ours, D_pr - D_ours.
(3) Explicit Page data: W = c x^4 + b x^2 + d equals A B exactly; printed F (3.9) vs F_true; Einstein check (numeric, 30 digits).
"""
import pickle, sys
import sympy as sp
import mpmath as mp
here = __file__.replace('\\', '/').rsplit('/', 1)[0]
sys.path.insert(0, here)
from geom import x, Af, Bf, Cf
g = pickle.load(open(here + '/logs/generic_M.pkl', 'rb'))
S, al, mu = sp.symbols('S alpha mu', positive=True)
AH, BH = sp.Function('AH')(x), sp.Function('BH')(x)
Ag = sp.sqrt(S/AH); Bg = 2*al*sp.sqrt(S*AH); Cg = 2*sp.sqrt(S*BH)


def sub(e):
    reps = {}
    for f, val in ((Af, Ag), (Bf, Bg), (Cf, Cg)):
        for k in (3, 2, 1):
            reps[sp.Derivative(f, (x, k))] = sp.diff(val, x, k)
    return sp.simplify(e.subs(reps).subs({Af: Ag, Bf: Bg, Cf: Cg}))

a, b, c = [sp.Function(n)(x) for n in ('a', 'b', 'c')]
A0, A1, A2, Bs, Cs = sp.symbols('A0 A1 A2 Bs Cs')
def symb(e):
    return e.subs({sp.diff(a, x, 2): A2}).subs({sp.diff(a, x): A1}).subs({a: A0, b: Bs, c: Cs})
div0 = sub(symb(g['div'][0])); L00 = sub(symb(g['L'][0][0]))
csol = sp.solve(div0.subs(Bs, -A0 - 2*Cs), Cs)[0]
eq = sp.expand(sp.simplify((L00.subs(Bs, -A0 - 2*Cs).subs(Cs, csol) - mu*A0)))
k2 = eq.coeff(A2)
# a = (AH/S) y
Y0, Y1, Y2 = sp.symbols('Y0 Y1 Y2')
ys = sp.Function('y')(x)
aex = AH/S*ys
eqy = (k2*sp.diff(aex, x, 2) + eq.coeff(A1)*sp.diff(aex, x) + eq.coeff(A0)*aex)
eqy = eqy.subs({sp.diff(ys, x, 2): Y2}).subs({sp.diff(ys, x): Y1}).subs({ys: Y0})
eqy = sp.expand(eqy)
n2 = eqy.coeff(Y2)
Cy = sp.simplify(eqy.coeff(Y1)/n2); Dmu = sp.simplify(eqy.coeff(Y0)/n2)
Dy = sp.simplify(Dmu.subs(mu, 0)); mterm = sp.simplify(sp.diff(Dmu, mu))
la = sp.diff(AH, x)/AH; be = sp.diff(BH, x)/BH
F = la - be; E = la + be
C_cf = 2*la + be - 2*sp.diff(F, x)/F
D_cf = 2*sp.diff(la, x) - be**2 - 2*(la + E)*sp.diff(F, x)/F
print('(1) c(a,a\') =', sp.simplify(csol), '   [expected -(a\' + E a)/F]:', sp.simplify(csol + (A1 + E*A0)/F) == 0)
print('(1) mu-term coefficient =', mterm, '  (expected S/AH)')
print('(1) C_ours - closed form =', sp.simplify(Cy - C_cf))
print('(1) D_ours - closed form =', sp.simplify(Dy - D_cf))
# (2) printed in generic blocks, with generic F symbol-function Fg
Fg = sp.Function('Fg')(x)
W = AH*BH; EW = sp.diff(W, x)/W; W2 = sp.diff(W, x, 2)/W
om = (4*sp.diff(BH, x, 2)/BH + EW**2 - 2*W2)/Fg
C_pr = 3*EW + be + om
D_pr = EW**2/2 + 3*EW*be/2 - be**2 + W2 + 3*EW*om/2
print('(2) om*F - (-2F\' - (A\'/A + 3B\'/B)F) with F = A\'/A - B\'/B:',
      sp.simplify((om*Fg).subs(Fg, F) - (-2*sp.diff(F, x) - (la + 3*be)*F)))
print('(2) C_pr(F_true) - C_ours =', sp.simplify(C_pr.subs(Fg, F).doit() - C_cf))
print('(2) D_pr(F_true) - D_ours =', sp.simplify(D_pr.subs(Fg, F).doit() - D_cf), '   [-(3/2) E B\'/B =', sp.simplify(-sp.Rational(3, 2)*E*be), ']')
# (3) explicit
nu = sp.Symbol('nu', positive=True)
kq = 3 + 6*nu**2 - nu**4
Ax = (3 - nu**2 - nu**2*(1 + nu**2)*x**2)*(1 - x**2)/(1 - nu**2*x**2); Bx = (1 - nu**2*x**2)/kq
Wx = nu**2*(1 + nu**2)/kq*x**4 - (3 + nu**4)/kq*x**2 + (3 - nu**2)/kq
print('(3) W - A B =', sp.cancel(Wx - Ax*Bx))
Ftrue = sp.cancel(sp.diff(Ax, x)/Ax - sp.diff(Bx, x)/Bx)
for name, poly in (('printed (3+nu^2+x^2)', 3 + nu**2 + x**2), ('fixed (3+nu^2 x^2)', 3 + nu**2*x**2)):
    Fp = 2*x*poly/(Bx*Wx)*((-1 + 2*nu**2 - nu**4)/kq**2)
    print('(3) F_' + name, '/ F_true =', sp.factor(sp.cancel(Fp/Ftrue)))
print('(3) F_true =', sp.factor(Ftrue))
