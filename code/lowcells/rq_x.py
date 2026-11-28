# v11 proof seat: exact upper bound on the first nonzero U(2)-invariant scalar eigenvalue of the Page metric (Lambda = 1),
# using the trial function u = x = cos(chi).  Replaces the BAR-C lambda_1 enclosure in the L3 gauge argument.
#   dvol = K b^2 dx w123,  |grad x|^2 = 1/F^2 = U (1 - x^2)/K,  U b^2 = K[(1 - nu^2 x^2)/nu - 2 nu (1 - x^2)/(3 + nu^2)].
#   RQ(nu) = int U(1-x^2) b^2 dx / int x^2 K b^2 dx
#          = [ (1/nu)(4/3 - 4 nu^2/15) - 32 nu/(15 (3 + nu^2)) ] / [ K (1/nu)(2/3 - 2 nu^2/5) ],  K = 3(1 + nu^2)/(3 + nu^2).
# Part 1: exact rationals only (Fraction): a rational bracket [a, b] for nu, then a monotone/interval upper bound of RQ.
# Part 2: the same quantity in Arb on the certified nu ball (nuball.py), plus a symbolic re-derivation of the integrals (sympy).
from fractions import Fraction as Fr
import sympy as sp

q = lambda v: v**4 + 4*v**3 - 6*v**2 + 12*v - 3
a, b = Fr(28170155, 10**8), Fr(28170156, 10**8)
assert q(a) < 0 < q(b), 'bracket'
# q'(v) = 4v^3 + 12v^2 - 12v + 12 = 4v^3 + 12(v - 1/2)^2 + 9 > 0 on (0,1): the root in (0,1) is unique, so nu in (a, b).
K = lambda v: 3*(1 + v**2)/(3 + v**2)
Nn = lambda v: (1/v)*(Fr(4, 3) - Fr(4, 15)*v**2) - Fr(32, 15)*v/(3 + v**2)      # decreasing on (0, 1) (both terms)
# Denominator: K increasing on (0,1); (1/v)(2/3 - 2v^2/5) decreasing and positive.  Lower bound: K(a) * (that at b).
Dlo = K(a)*(1/b)*(Fr(2, 3) - Fr(2, 5)*b**2)
RQ_hi = Nn(a)/Dlo
Nlo = Nn(b); Dhi = K(b)*(1/a)*(Fr(2, 3) - Fr(2, 5)*a**2)
RQ_lo = Nlo/Dhi
print('nu in (%s, %s)' % (a, b))
print('RQ(x) in [%.15f, %.15f]  (exact rational bounds)' % (float(RQ_lo), float(RQ_hi)))
print('certified RQ(x) < 2 :', RQ_hi < 2, ';  RQ(x) < 189/100 :', RQ_hi < Fr(189, 100))

# symbolic re-derivation of the two integrals (independent of the hand algebra above)
x, nu = sp.symbols('x nu', positive=True)
Ks = 3*(1 + nu**2)/(3 + nu**2)
Us = 1 - 2*nu**2*(1 - x**2)/((3 + nu**2)*(1 - nu**2*x**2))
B2 = Ks*(1/nu - nu*x**2)
num = sp.integrate(sp.cancel(Us*(1 - x**2)*B2), (x, -1, 1))
den = sp.integrate(x**2*Ks*B2, (x, -1, 1))
RQs = sp.simplify(num/den)
RQhand = ((1/nu)*(sp.Rational(4, 3) - sp.Rational(4, 15)*nu**2) - sp.Rational(32, 15)*nu/(3 + nu**2))/(Ks*(1/nu)*(sp.Rational(2, 3) - sp.Rational(2, 5)*nu**2))
print('symbolic == hand formula:', sp.simplify(RQs - RQhand) == 0)
print('RQ(nu) closed form:', sp.factor(RQs))

from flint import arb, ctx
from nuball import nu_ball
ctx.prec = 200
NB = nu_ball()
f = sp.lambdify(nu, RQs, 'math')
RQb = ((1/NB)*(arb(4)/3 - arb(4)/15*NB**2) - arb(32)/15*NB/(3 + NB**2))/((3*(1 + NB**2)/(3 + NB**2))*(1/NB)*(arb(2)/3 - arb(2)/5*NB**2))
print('Arb on nu ball: RQ(x) =', RQb.str(25))
# consistency control: RQ must be >= the BAR-C enclosure of lambda_1 (min-max); null: a wrong density (drop b^2) must differ
lam1_hi = Fr(258798061487, 2**37)
print('control RQ >= BAR-C lambda_1 upper end:', RQ_lo >= lam1_hi, float(RQ_lo - lam1_hi))
numN = sp.integrate(sp.cancel(Us*(1 - x**2)), (x, -1, 1)); denN = sp.integrate(x**2*Ks, (x, -1, 1))
print('null (density without b^2):', float((numN/denN).subs(nu, 0.2817015579)))
