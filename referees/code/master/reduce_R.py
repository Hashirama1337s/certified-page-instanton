# Referee B3c: reduce the coordinate TT system to one ODE for y = h_xx and compare with printed/corrected forms.
import sympy as sp, pickle, sys
dat = pickle.load(open(sys.argv[1], 'rb'))
x, th = sp.symbols('x th', real=True)
S, al, mu, nu = sp.symbols('S alpha mu nu', positive=True)
A = sp.Function('A')(x); B = sp.Function('B')(x)
p, q, r = [sp.Function(n)(x) for n in ('p','q','r')]
Lh, div, tr, g, Ric = dat['Lh'], dat['div'], dat['tr'], dat['g'], dat['Ric']

# ---------- explicit metric functions (HKSW 2.2) ----------
De = 3 + 6*nu**2 - nu**4
Ax = (3 - nu**2 - nu**2*(1+nu**2)*x**2)*(1-x**2)/(1-nu**2*x**2)
Bx = (1 - nu**2*x**2)/De
alx = 1/(2*(3+nu**2))
Sx = 3*(1+nu**2)
nuv = [r_ for r_ in sp.Poly(nu**4+4*nu**3-6*nu**2+12*nu-3, nu).nroots(n=40) if r_.is_real and r_ > 0][0]
print('nu =', nuv)
def expl(e):
    return e.subs({A: Ax, B: Bx}).doit().subs({al: alx, S: Sx})
# Einstein control: Ric - g at a few points (Lambda = 1)
for xv, tv in [(sp.Rational(-3,10), sp.Rational(7,10)), (sp.Rational(1,2), sp.Rational(2,10))]:
    M = (Ric - g).applyfunc(lambda e: sp.N(expl(e).subs({nu: nuv, x: xv, th: tv}), 30))
    print('Einstein residual max at', xv, ':', max(abs(v) for v in M))
# null: perturbed nu
M = (Ric - g).applyfunc(lambda e: sp.N(expl(e).subs({nu: nuv*sp.Rational(101,100), x: sp.Rational(-3,10), th: sp.Rational(7,10)}), 20))
print('Einstein residual with nu*1.01 (null, must be nonzero):', max(abs(v) for v in M))

# ---------- reduction ----------
# trace=0 -> q ; div_x = 0 -> r
qs = sp.solve(sp.Eq(tr, 0), q)[0]
dv = sp.simplify(div[0].subs(q, qs))
print('div after trace (depends on derivatives of r?):', dv.has(sp.Derivative(r, x)))
rs = sp.solve(sp.Eq(dv, 0), r)[0]
qs2 = sp.simplify(qs.subs(r, rs))
Exx = Lh[0, 0] - mu*p
print('Lh_xx contains q\', r\':', Exx.has(sp.Derivative(q, x)), Exx.has(sp.Derivative(r, x)))
for k in range(4):
    for l in range(4):
        if (k, l) not in [(0,0),(1,1),(2,2),(2,3),(3,2),(3,3)] and sp.simplify(Lh[k, l]) != 0:
            print('nonzero off-ansatz component', k, l)
E1 = sp.expand(Exx.subs(q, qs2).subs(r, rs).doit())
P2, P1 = sp.Derivative(p, (x, 2)), sp.Derivative(p, x)
s2, s1, s0 = sp.symbols('s2 s1 s0')
E1s = E1.subs(P2, s2).subs(P1, s1).subs(p, s0)
c2 = sp.simplify(E1s.coeff(s2)); c1 = sp.simplify(E1s.coeff(s1)); c0 = sp.simplify(E1s.coeff(s0))
rest = sp.simplify(E1s - c2*s2 - c1*s1 - c0*s0)
print('remainder (must be 0):', rest)
Cm = sp.simplify(c1/c2)
c0mu = sp.simplify(c0.coeff(mu)); c0n = sp.simplify(c0 - c0mu*mu)
Dm = sp.simplify(c0n/c2)
print('mu coefficient / c2 =', sp.simplify(c0mu/c2), ' (want -S/A)')
print('alpha in C, D:', Cm.has(al), Dm.has(al))
# ---------- closed forms ----------
Ap, Bp = sp.diff(A, x), sp.diff(B, x)
F = Ap/A - Bp/B
E = sp.diff(A*B, x)/(A*B)
C_claim = 2*Ap/A + Bp/B - 2*sp.diff(F, x)/F
D_claim = 2*sp.diff(Ap/A, x) - (Bp/B)**2 - 2*(Ap/A + E)*sp.diff(F, x)/F
print('C_mine - C_claim =', sp.simplify(Cm - C_claim))
print('D_mine - D_claim =', sp.simplify(Dm - D_claim))
def printed(Fv, dfac):
    W = A*B; Wpp_W = sp.diff(W, x, 2)/W
    om = (4*sp.diff(B, x, 2)/B + E**2 - 2*Wpp_W)/Fv
    Cp = 3*E + Bp/B + om
    Dp = E**2/2 + dfac*E*Bp/B - (Bp/B)**2 + Wpp_W + sp.Rational(3, 2)*E*om
    return Cp, Dp
Cp, Dp = printed(F, sp.Rational(3, 2))
print('printed C (F true) - C_mine =', sp.simplify(Cp - Cm))
print('printed D (F true) - D_mine =', sp.simplify(Dp - Dm))
Cp3, Dp3 = printed(F, 3)
print('D with 3EB\'/B (F true) - D_mine =', sp.simplify(Dp3 - Dm))
# ---------- explicit checks ----------
W_pr = nu**2*(1+nu**2)/De*x**4 - (3+nu**4)/De*x**2 + (3-nu**2)/De
print('W_printed - A*B =', sp.simplify(W_pr - Ax*Bx))
b_ = -(3+nu**4)/De; c_ = nu**2*(1+nu**2)/De
print('E_printed - W\'/W =', sp.simplify(2*x*(b_+2*c_*x**2)/W_pr - sp.diff(W_pr, x)/W_pr))
Ftrue = sp.diff(Ax, x)/Ax - sp.diff(Bx, x)/Bx
Fpr = 2*x*(3+nu**2+x**2)/(Bx*W_pr)*((-1+2*nu**2-nu**4)/De**2)
Fcor = 2*x*(3+nu**2*x**2)/(Bx*W_pr)*((-1+2*nu**2-nu**4)/De**2)
print('F_true (factored):', sp.factor(Ftrue))
print('F_printed / F_true =', sp.factor(sp.simplify(Fpr/Ftrue)))
print('F_corrected - F_true =', sp.simplify(Fcor - Ftrue))
pickle.dump(dict(Cm=Cm, Dm=Dm), open('reduce_R.pkl', 'wb'))
