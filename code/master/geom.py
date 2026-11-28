"""geom.py - seat A symbolic engine (sympy) for U(2)-invariant (cohomogeneity-one, Bianchi IX, two equal directions) metrics

    g = A(x)^2 dx^2 + C(x)^2 (s1^2 + s2^2) + B(x)^2 s3^2,

orthonormal coframe  th0 = A dx, th1 = C s1, th2 = C s2, th3 = B s3, with left-invariant forms on S^3
    s3 = (dpsi + cos(theta) dphi)/2,  s1 = (sin psi dtheta - cos psi sin theta dphi)/2,  s2 = (cos psi dtheta + sin psi sin theta dphi)/2,
so that s1^2 + s2^2 = (dtheta^2 + sin^2 theta dphi^2)/4 and d s_k = -2 s_i ^ s_j (cyclic; checked in check_forms()).
Dual frame e0 = (1/A) d/dx, e_i = xi_i / C (i=1,2), e3 = xi_3 / B, with [xi_i, xi_j] = 2 eps_ijk xi_k (from d s_k = -2 s_i^s_j and
ds(X,Y) = X s(Y) - Y s(X) - s([X,Y])).

Frame conventions (all derived in NOTES-A.md):
  [e_b, e_c] = Cs[a][b][c] e_a
  Gam[a][c][b] = g(nabla_{e_c} e_b, e_a) = (Cs[a][c][b] - Cs[b][c][a] - Cs[c][b][a]) / 2       (Koszul, orthonormal frame)
  R4[a][b][c][d] = g(R(e_c, e_d) e_b, e_a),  R(X,Y) = [nabla_X, nabla_Y] - nabla_[X,Y]   (round sphere: R_1212 = +1)
  Ric[b][d] = sum_a R4[a][b][a][d]
  Rm(h)_ab = sum R4[a][c][b][d] h_cd   (unit round sphere: Rm(h) = tr(h) g - h, Rm(g) = Ric)
  rough Laplacian  nabla*nabla h = - sum_c (nabla nabla h)_{c c ..}
  L h = nabla*nabla h - 2 Rm(h)  ( = Delta_L h - 2 Lambda h  on an Einstein metric with Ric = Lambda g, Ric o h := (Ric h + h Ric)/2 )
Invariant tensors have frame components depending on x only, so e_c(f) = delta_c0 f'(x)/A.
"""
import itertools
import sympy as sp

x = sp.Symbol('x', real=True)
Af, Bf, Cf = sp.Function('A')(x), sp.Function('B')(x), sp.Function('C')(x)
N4 = range(4)


def structure(A=Af, B=Bf, C=Cf, c=2):
    Cs = [[[sp.Integer(0)] * 4 for _ in N4] for _ in N4]

    def setb(b, cc, a, val):
        Cs[a][b][cc] = val
        Cs[a][cc][b] = -val
    Cp, Bp = sp.diff(C, x), sp.diff(B, x)
    setb(0, 1, 1, -Cp / (A * C))
    setb(0, 2, 2, -Cp / (A * C))
    setb(0, 3, 3, -Bp / (A * B))
    setb(1, 2, 3, c * B / C**2)
    setb(2, 3, 1, c / B)
    setb(3, 1, 2, c / B)
    return Cs


def connection(Cs):
    G = [[[None] * 4 for _ in N4] for _ in N4]
    for a, cc, b in itertools.product(N4, N4, N4):
        G[a][cc][b] = (Cs[a][cc][b] - Cs[b][cc][a] - Cs[cc][b][a]) / 2
    return G


def e(cidx, f, A):
    return sp.diff(f, x) / A if cidx == 0 else sp.Integer(0)


def riemann(Cs, G, A):
    R = [[[[None] * 4 for _ in N4] for _ in N4] for _ in N4]
    for a, b, cc, d in itertools.product(N4, N4, N4, N4):
        v = e(cc, G[a][d][b], A) - e(d, G[a][cc][b], A)
        for ee in N4:
            v += G[a][cc][ee] * G[ee][d][b] - G[a][d][ee] * G[ee][cc][b] - Cs[ee][cc][d] * G[a][ee][b]
        R[a][b][cc][d] = v
    return R


def ricci(R):
    return sp.Matrix(4, 4, lambda b, d: sum(R[a][b][a][d] for a in N4))


def cov(T, G, A):
    """T: dict index-tuple -> expr (all components, rank k). returns rank k+1 dict, derivative index first."""
    k = len(next(iter(T)))
    out = {}
    for cc in N4:
        for idx in itertools.product(N4, repeat=k):
            v = e(cc, T[idx], A)
            for i in range(k):
                for d in N4:
                    j = list(idx); j[i] = d
                    v -= G[d][cc][idx[i]] * T[tuple(j)]
            out[(cc,) + idx] = v
    return out


def tens2(M):
    return {(a, b): M[a, b] for a in N4 for b in N4}


def rough_lap(h, G, A):
    D2 = cov(cov(tens2(h), G, A), G, A)
    return sp.Matrix(4, 4, lambda a, b: -sum(D2[(cc, cc, a, b)] for cc in N4))


def rm_action(R, h):
    return sp.Matrix(4, 4, lambda a, b: sum(R[a][cc][b][d] * h[cc, d] for cc in N4 for d in N4))


def lich(h, G, R, A, curv_sign=1):
    """L h = nabla*nabla h - 2 Rm(h)   (curv_sign=-1: the NULL with the curvature term flipped)."""
    return rough_lap(h, G, A) - 2 * curv_sign * rm_action(R, h)


def div(h, G, A):
    """(div h)_b = sum_a (nabla h)_{a a b}"""
    D = cov(tens2(h), G, A)
    return [sum(D[(a, a, b)] for a in N4) for b in N4]


def hess(u, G, A):
    du = {(0,): e(0, u, A), (1,): sp.Integer(0), (2,): sp.Integer(0), (3,): sp.Integer(0)}
    D = cov(du, G, A)
    return sp.Matrix(4, 4, lambda a, b: D[(a, b)])


def lap_scalar(u, G, A):
    """positive Laplacian Delta u = - tr Hess u"""
    return -hess(u, G, A).trace()


def deltastar(xi, G, A):
    """delta* xi = sym nabla xi  (xi: list of 4 frame components)"""
    D = cov({(i,): xi[i] for i in N4}, G, A)
    return sp.Matrix(4, 4, lambda a, b: (D[(a, b)] + D[(b, a)]) / 2)


def check_forms():
    """verify d s_k = -2 s_i ^ s_j for the Euler-angle forms (coordinate check)."""
    th, ph, ps = sp.symbols('theta phi psi')
    X = [th, ph, ps]
    s = [sp.Matrix([sp.sin(ps), -sp.cos(ps) * sp.sin(th), 0]) / 2,
         sp.Matrix([sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]) / 2,
         sp.Matrix([0, sp.cos(th), 1]) / 2]          # components along (dtheta, dphi, dpsi)

    def dform(w):
        return sp.Matrix(3, 3, lambda i, j: sp.diff(w[j], X[i]) - sp.diff(w[i], X[j]))

    def wedge(u, v):
        return sp.Matrix(3, 3, lambda i, j: u[i] * v[j] - u[j] * v[i])
    ok = True
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        diff = sp.simplify(dform(s[k]) + 2 * wedge(s[i], s[j]))
        ok = ok and diff == sp.zeros(3, 3)
    return ok
