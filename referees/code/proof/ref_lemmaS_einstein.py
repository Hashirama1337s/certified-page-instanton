# REFEREE-PROOF (second referee): independent checks of (1) Ric = Lambda g with Lambda = 1 in the document's normalisation,
# (2) Lemma S closed form by direct quadrature of the raw definitions, (3) lambda_1 of the U(2)-invariant scalar Laplacian
# by a Legendre Galerkin (upper bounds by min-max), (4) wrong-measure and perturbed-nu nulls.
# Coordinates (x, psi, theta, phi); w_i = sigma_i/2 with d sigma_1 = sigma_2 ^ sigma_3, so d w_1 = 2 w_2 ^ w_3 (Page eq. 20).
import sympy as sp
import mpmath as mp
import numpy as np

mp.mp.dps = 40
nu = mp.findroot(lambda v: v**4 + 4*v**3 - 6*v**2 + 12*v - 3, 0.2817)
print('nu =', nu)


def ricci_check(nuv, pts):
    x, ps, th, ph = sp.symbols('x psi theta phi')
    n = sp.Float(str(nuv), 45)
    K = (3 + 3*n**2)/(3 + n**2)
    U = 1 - 2*n**2*(1 - x**2)/((3 + n**2)*(1 - n**2*x**2))
    F2 = K/(U*(1 - x**2)); a2 = K*U*(1 - x**2); b2 = K*(1/n - n*x**2)
    # g = F2 dx^2 + a2 (dpsi + cos th dphi)^2/4 + b2 (dth^2 + sin^2 th dphi^2)/4
    X = [x, ps, th, ph]
    g = sp.zeros(4)
    g[0, 0] = F2
    g[1, 1] = a2/4; g[1, 3] = g[3, 1] = a2*sp.cos(th)/4
    g[2, 2] = b2/4
    g[3, 3] = a2*sp.cos(th)**2/4 + b2*sp.sin(th)**2/4
    gi = g.inv()
    Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4))/2
             for c in range(4)] for b in range(4)] for a in range(4)]
    out = []
    for (xv, tv) in pts:
        sub = {x: sp.Float(xv, 45), th: sp.Float(tv, 45)}
        # Ric_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ad Gam^d_bc - Gam^a_cd Gam^d_ba
        worst = 0
        for b in range(4):
            for c in range(4):
                r = 0
                for a in range(4):
                    r += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                    for d in range(4):
                        r += Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a]
                val = sp.N((r - g[b, c]).subs(sub), 30)
                scale = abs(sp.N(g[b, b].subs(sub), 30))
                worst = max(worst, abs(float(val))/float(scale))
        out.append(worst)
    return out


pts = [('0.3', '0.7'), ('-0.8', '1.9'), ('0.95', '0.4')]
print('max |Ric - g|/|g_bb| at true nu      :', ricci_check(nu, pts))
print('NULL nu*1.01                         :', ricci_check(nu*mp.mpf('1.01'), pts[:1]))

# ---- Lemma S by raw quadrature (density sqrt(det g) up to the SU(2) volume factor: F a1 b^2) ----
K = (3 + 3*nu**2)/(3 + nu**2)
U = lambda x: 1 - 2*nu**2*(1 - x**2)/((3 + nu**2)*(1 - nu**2*x**2))
F = lambda x: mp.sqrt(K/(U(x)*(1 - x**2)))
a1 = lambda x: mp.sqrt(K*U(x)*(1 - x**2))
b2 = lambda x: K*(1/nu - nu*x**2)
dens = lambda x: F(x)*a1(x)*b2(x)
num = mp.quad(lambda x: dens(x)/F(x)**2, [-1, 0, 1])           # |grad x|^2 = 1/F^2
den = mp.quad(lambda x: x**2*dens(x), [-1, 0, 1])
mean = mp.quad(lambda x: x*dens(x), [-1, 0, 1])
RQ = num/den
closed = 2*(nu**4 + 6*nu**2 - 15)/(3*(nu**2 + 1)*(3*nu**2 - 5))
print('int x dvol (must be 0)               :', mp.nstr(mean, 5))
print('RQ(x) raw quadrature                 :', mp.nstr(RQ, 25))
print('closed form                          :', mp.nstr(closed, 25), ' diff', mp.nstr(RQ - closed, 3))
print('F*a1 - K at x=0.3 (must be 0)        :', mp.nstr(F(0.3)*a1(0.3) - K, 3))

# ---- lambda_1 of invariant scalar Laplacian: -(1/(K b^2)) (U (1-x^2) b^2 u')' = lambda u, Legendre Galerkin ----
xs, ws = np.polynomial.legendre.leggauss(200)
nuf = float(nu); Kf = float(K)
Uf = 1 - 2*nuf**2*(1 - xs**2)/((3 + nuf**2)*(1 - nuf**2*xs**2))
b2f = Kf*(1/nuf - nuf*xs**2)
for N in (6, 10, 16, 24):
    P = np.array([np.polynomial.legendre.Legendre.basis(k)(xs) for k in range(N)])
    dP = np.array([np.polynomial.legendre.Legendre.basis(k).deriv()(xs) for k in range(N)])
    Km = (dP*(Uf*(1 - xs**2)*b2f*ws)) @ dP.T
    Mm = (P*(Kf*b2f*ws)) @ P.T
    ev = np.sort(np.real(np.linalg.eigvals(np.linalg.solve(Mm, Km))))
    print('Galerkin N=%2d invariant eigenvalues:' % N, np.round(ev[:4], 12))
print('Lichnerowicz floor 4/3 = 1.3333; doc lambda_1 = 1.883003726 (mu_b = -0.116996274)')
