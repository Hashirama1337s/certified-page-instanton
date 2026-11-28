# Seat A geometry: Bianchi IX metrics g = F(x)^2 dx^2 + a1^2 w1^2 + a2^2 w2^2 + a3^2 w3^2, x = cos chi,
# with Page's left-invariant forms (0912.4922 eq 19) obeying d w_i = eps_ijk w_j ^ w_k (eq 20).
# Dual left-invariant fields xi_i: [xi_i, xi_j] = -2 eps_ijk xi_k  (from dw(X,Y) = -w([X,Y]) and dw1 = 2 w2^w3).
# Orthonormal frame E0 = (1/F) d/dx, E_i = xi_i / a_i.  Connection by Koszul, curvature from the frame connection.
# Everything below is derived here; only the metric functions are transcribed (eqs 23-26 with Lambda = 1).
import numpy as np
import sympy as sp

x = sp.Symbol('x', real=True)
NU = sp.Float('0.28170155790877400592', 30)   # BAR-N fixed input
EPS = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    EPS[i, j, k] = s


def metric(name):
    """Return (F, a1, a2, a3, orbit) as sympy expressions in x; Lambda = 1.  orbit = 'S3' or 'RP3'."""
    s2 = 1 - x**2
    if name == 'S4':      # eq (23): 3[dchi^2 + sin^2 chi (w1^2+w2^2+w3^2)]
        F = sp.sqrt(3/s2); a = sp.sqrt(3*s2)
        return F, a, a, a, 'S3'
    if name == 'CP2':     # eq (24): 3/2[dchi^2 + sin^2 chi w1^2 + 4 sin^2(chi/2)(w2^2+w3^2)], sin^2(chi/2) = (1-x)/2
        F = sp.sqrt(sp.Rational(3, 2)/s2); a1 = sp.sqrt(sp.Rational(3, 2)*s2); a2 = sp.sqrt(3*(1 - x))
        return F, a1, a2, a2, 'S3'
    if name == 'S2S2':    # eq (25): 1/2[dchi^2 + 16 sin^2(chi/2) w1^2 + 16 cos^2(chi/2) w2^2 + 16 w3^2]
        F = sp.sqrt(sp.Rational(1, 2)/s2); a1 = 2*sp.sqrt(1 - x); a2 = 2*sp.sqrt(1 + x); a3 = sp.sqrt(8)
        return F, a1, a2, a3, 'RP3'
    if name == 'PAGE':    # eq (26) = eq (12): K[U^-1 dchi^2 + U sin^2chi w1^2 + (1/nu - nu cos^2 chi)(w2^2+w3^2)]
        nu = NU
        K = (3 + 3*nu**2)/(3 + nu**2)
        U = 1 - 2*nu**2*s2/((3 + nu**2)*(1 - nu**2*x**2))
        F = sp.sqrt(K/(U*s2)); a1 = sp.sqrt(K*U*s2); a2 = sp.sqrt(K*(1/nu - nu*x**2))
        return F, a1, a2, a2, 'S3'
    raise ValueError(name)


class Geometry:
    def __init__(self, name):
        self.name = name
        F, a1, a2, a3, orbit = metric(name)
        self.orbit = orbit
        self.sym = (F, a1, a2, a3)
        a = [None, a1, a2, a3]
        # structure functions C[A][B][C] = g([E_A, E_B], E_C)
        Z = sp.Integer(0)
        C = [[[Z]*4 for _ in range(4)] for _ in range(4)]
        for i in (1, 2, 3):
            c = -sp.diff(a[i], x)/(F*a[i])          # [E0, E_i] = -(a_i'/(F a_i)) E_i
            C[0][i][i] = c; C[i][0][i] = -c
            for j in (1, 2, 3):
                for k in (1, 2, 3):
                    e = EPS[i-1, j-1, k-1]
                    if e != 0:                      # [E_i, E_j] = -2 eps_ijk a_k/(a_i a_j) E_k
                        C[i][j][k] = -2*int(e)*a[k]/(a[i]*a[j])
        G = [[[(C[A][B][Cc] + C[Cc][A][B] - C[B][Cc][A])/2 for Cc in range(4)] for B in range(4)] for A in range(4)]
        dG = [[[sp.diff(G[A][B][Cc], x) for Cc in range(4)] for B in range(4)] for A in range(4)]
        self._C = sp.lambdify(x, C, 'numpy')
        self._G = sp.lambdify(x, G, 'numpy')
        self._dG = sp.lambdify(x, dG, 'numpy')
        self._F = sp.lambdify(x, F, 'numpy')
        self._a = sp.lambdify(x, [a1, a2, a3], 'numpy')
        self._da = sp.lambdify(x, [sp.diff(a1, x), sp.diff(a2, x), sp.diff(a3, x)], 'numpy')

    @staticmethod
    def _arr(v, xs):
        return np.array([[[np.broadcast_to(np.asarray(e, dtype=float), xs.shape) for e in r2] for r2 in r1] for r1 in v])

    def at(self, xs):
        """Numerical frame data at points xs: F, a (3,n), Gamma (4,4,4,n), C, Rm4 (4,4,4,4,n), Ric (4,4,n), dvol density."""
        xs = np.asarray(xs, dtype=float)
        F = np.broadcast_to(np.asarray(self._F(xs), float), xs.shape)
        a = np.array([np.broadcast_to(np.asarray(v, float), xs.shape) for v in self._a(xs)])
        G = self._arr(self._G(xs), xs)
        dG = self._arr(self._dG(xs), xs)
        C = self._arr(self._C(xs), xs)
        n = xs.size
        # <R(E_A,E_B)E_C,E_D> = E_A(G_BCD) - E_B(G_ACD) + G_BCE G_AED - G_ACE G_BED - C_ABE G_ECD ; E_0 f = f'/F
        R = np.zeros((4, 4, 4, 4, n))
        EG = np.zeros((4, 4, 4, 4, n)); EG[0] = dG/F
        R += EG.transpose(0, 1, 2, 3, 4)                      # E_A(G_BCD): index [A][B][C][D]
        R -= EG.transpose(1, 0, 2, 3, 4)                      # E_B(G_ACD)
        R += np.einsum('bcen,aedn->abcdn', G, G)
        R -= np.einsum('acen,bedn->abcdn', G, G)
        R -= np.einsum('aben,ecdn->abcdn', C, G)
        Ric = np.einsum('abcan->bcn', R)                      # Ric_BC = sum_A <R(E_A,E_B)E_C,E_A>
        dvol = F*a[0]*a[1]*a[2]
        return dict(x=xs, F=F, a=a, G=G, C=C, R=R, Ric=Ric, dvol=dvol)


def check(name, pts=(-0.93, -0.5, -0.11, 0.2, 0.61, 0.97)):
    g = Geometry(name)
    d = g.at(np.array(pts))
    R = d['R']
    ric_err = np.abs(d['Ric'] - np.eye(4)[:, :, None]).max()
    sym1 = np.abs(R + R.transpose(1, 0, 2, 3, 4)).max()
    sym2 = np.abs(R + R.transpose(0, 1, 3, 2, 4)).max()
    sym3 = np.abs(R - R.transpose(2, 3, 0, 1, 4)).max()
    bian = np.abs(R + R.transpose(1, 2, 0, 3, 4) + R.transpose(2, 0, 1, 3, 4)).max()
    metric_compat = np.abs(d['G'] + d['G'].transpose(0, 2, 1, 3)).max()
    return dict(ric_err=ric_err, antisym12=sym1, antisym34=sym2, pair=sym3, bianchi=bian, compat=metric_compat)


if __name__ == '__main__':
    for nm in ('S4', 'CP2', 'S2S2', 'PAGE'):
        print(nm, {k: '%.1e' % v for k, v in check(nm).items()})
    # sphere curvature form: <R(X,Y)Z,W> = (<Y,Z><X,W> - <X,Z><Y,W>)/3 on S4 of radius sqrt3
    d = Geometry('S4').at(np.array([0.3]))
    I = np.eye(4)
    ref = (np.einsum('bc,ad->abcd', I, I) - np.einsum('ac,bd->abcd', I, I))/3
    print('S4 Rm vs round form:', np.abs(d['R'][..., 0] - ref).max())
    # null: a perturbed metric constant must break Einstein (control can fail)
    import sympy as _s
    print('null (PAGE with nu*1.01):', end=' ')
    NU_save = NU
    globals()['NU'] = NU_save*1.01
    print('%.2e' % check('PAGE')['ric_err'])
    globals()['NU'] = NU_save
