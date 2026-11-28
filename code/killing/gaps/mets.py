# Referee P2 metric zoo: sympy metrics + Killing bases (all re-verified in-run by the engine).
import sympy as sp

X = sp.symbols('x0:4', real=True)
x0, x1, x2, x3 = X
I = sp.I


def diag(*a):
    return sp.diag(*a)


def conf_flat(Omega2, eta):
    return sp.diag(*[e * Omega2 for e in eta])


def conformal_fields(eta, extra_trans=True):
    """Killing fields of eta-flat space restricted (translations, rotations) -- generic helpers."""
    pass


def s4():
    r2 = sum(v**2 for v in X)
    g = conf_flat(4 / (1 + r2)**2, [1, 1, 1, 1])
    F = {}
    for i in range(4):
        for j in range(i + 1, 4):
            v = [0] * 4
            v[i], v[j] = X[j], -X[i]
            F['R%d%d' % (i, j)] = v
    for i in range(4):
        v = [X[i] * X[k] for k in range(4)]
        v[i] += (1 - r2) / 2
        F['T%d' % i] = v
    return g, F


def upper_half(eta):
    """(eta) metric / x3^2 with x3 the 'radial' coordinate; eta = signature of (x0,x1,x2), x3 spacelike."""
    et = list(eta) + [1]
    g = conf_flat(1 / x3**2, et)
    xl = [et[A] * X[A] for A in range(4)]
    xx = sum(et[A] * X[A]**2 for A in range(4))
    F = {}
    for m in range(3):
        v = [0] * 4
        v[m] = 1
        F['P%d' % m] = v
    for m in range(3):
        for n in range(m + 1, 3):
            v = [0] * 4
            # M_mn = x_m d_n - x_n d_m  (indices lowered with eta)
            v[n] += xl[m]
            v[m] -= xl[n]
            F['M%d%d' % (m, n)] = v
    F['D'] = list(X)
    for m in range(3):
        v = [2 * xl[m] * X[A] for A in range(4)]
        v[m] -= xx
        F['K%d' % m] = v
    return g, F


def h4():
    return upper_half([1, 1, 1])


def ads4():
    return upper_half([-1, 1, 1])


def ds4():
    # (-d eta^2 + dx^2+dy^2+dz^2)/eta^2 with eta = x3 ... write as upper-half with x3 timelike
    et = [1, 1, 1, -1]
    g = conf_flat(1 / x3**2, et)
    xl = [et[A] * X[A] for A in range(4)]
    xx = sum(et[A] * X[A]**2 for A in range(4))
    F = {}
    for m in range(3):
        v = [0] * 4
        v[m] = 1
        F['P%d' % m] = v
    for m in range(3):
        for n in range(m + 1, 3):
            v = [0] * 4
            v[n] += xl[m]
            v[m] -= xl[n]
            F['M%d%d' % (m, n)] = v
    F['D'] = list(X)
    for m in range(3):
        v = [2 * xl[m] * X[A] for A in range(4)]
        v[m] -= xx
        F['K%d' % m] = v
    return g, F


def kahler_real(K, zs):
    """zs = [(x,y),(x,y)] real pairs; K real Kaehler potential. Returns real 4x4 metric g = sum h_jk (dz_j dzb_k + dzb_k dz_j)."""
    def dz(f, j):
        x, y = zs[j]
        return (sp.diff(f, x) - I * sp.diff(f, y)) / 2

    def dzb(f, j):
        x, y = zs[j]
        return (sp.diff(f, x) + I * sp.diff(f, y)) / 2
    h = [[sp.simplify(dz(dzb(K, k), j)) for k in range(2)] for j in range(2)]
    # basis order (x_0, y_0, x_1, y_1); dz_j(d x_j) = 1, dz_j(d y_j) = i
    def dzv(j, A):
        jj, part = divmod(A, 2)
        if jj != j:
            return 0
        return 1 if part == 0 else I
    g = sp.zeros(4, 4)
    for A in range(4):
        for B in range(4):
            e = 0
            for j in range(2):
                for k in range(2):
                    e += h[j][k] * (dzv(j, A) * sp.conjugate(dzv(k, B)) + sp.conjugate(dzv(k, A)) * dzv(j, B))
            e = sp.simplify(sp.expand(e))
            g[A, B] = e
    return g


def holo_to_real(vz):
    out = []
    for v in vz:
        v = sp.expand(v)
        out += [sp.re(v), sp.im(v)]
    return out


def cp2():
    zs = [(x0, x1), (x2, x3)]
    z = [x0 + I * x1, x2 + I * x3]
    K = sp.log(1 + x0**2 + x1**2 + x2**2 + x3**2)
    g = kahler_real(K, zs)
    return g, z


def cp2_field(A, z):
    """A: 3x3 anti-Hermitian traceless (sympy). Holomorphic field of e^{sA} on chart z_i = Z_i/Z_0."""
    Zv = [1, z[0], z[1]]
    AZ = [sum(A[i, j] * Zv[j] for j in range(3)) for i in range(3)]
    vz = [AZ[1] - z[0] * AZ[0], AZ[2] - z[1] * AZ[0]]
    return holo_to_real(vz)


def ch2_siegel():
    # coords z = x0 + i x1, w = x2 + i x3 ; domain x3 > x0^2 + x1^2 ; K = -log(Im w - |z|^2)
    zs = [(x0, x1), (x2, x3)]
    K = -sp.log(x3 - x0**2 - x1**2)
    g = kahler_real(K, zs)
    z = x0 + I * x1
    F = {}
    F['T'] = holo_to_real([0, 1])                          # w -> w + t
    F['A1'] = holo_to_real([1, 2 * I * z])                 # a = 1 : z -> z + s, w -> w + 2 i z s
    F['Ai'] = holo_to_real([I, 2 * I * (-I) * z])          # a = i : abar = -i
    F['Dil'] = holo_to_real([z, 2 * (x2 + I * x3)])        # z -> l z, w -> l^2 w
    F['Rot'] = holo_to_real([I * z, 0])                    # z -> e^{i t} z
    return g, F


def s2s2():
    def fac(a, b):
        r2 = a**2 + b**2
        return 4 / (1 + r2)**2
    g = sp.diag(fac(x0, x1), fac(x0, x1), fac(x2, x3), fac(x2, x3))
    F = {}
    for (a, b, ia, ib, tag) in [(x0, x1, 0, 1, '1'), (x2, x3, 2, 3, '2')]:
        r2 = a**2 + b**2
        v = [0] * 4; v[ia], v[ib] = b, -a; F['R' + tag] = v
        v = [0] * 4; v[ia], v[ib] = (1 - r2) / 2 + a * a, a * b; F['Ta' + tag] = v
        v = [0] * 4; v[ia], v[ib] = a * b, (1 - r2) / 2 + b * b; F['Tb' + tag] = v
    return g, F


def h2h2():
    g = sp.diag(1 / x1**2, 1 / x1**2, 1 / x3**2, 1 / x3**2)
    F = {}
    for (a, b, ia, ib, tag) in [(x0, x1, 0, 1, '1'), (x2, x3, 2, 3, '2')]:
        v = [0] * 4; v[ia] = 1; F['P' + tag] = v
        v = [0] * 4; v[ia], v[ib] = a, b; F['D' + tag] = v
        v = [0] * 4; v[ia], v[ib] = a**2 - b**2, 2 * a * b; F['K' + tag] = v
    return g, F


def kerr_ds(M, a, Lam):
    t, r, x, ph = X
    rho2 = r**2 + a**2 * x**2
    Dr = (r**2 + a**2) * (1 - Lam * r**2 / 3) - 2 * M * r
    Dx = 1 + Lam * a**2 * x**2 / 3
    Xi = 1 + Lam * a**2 / 3
    s2 = 1 - x**2
    g = sp.zeros(4, 4)
    # -Dr/(Xi^2 rho2) (dt - a s2 dph)^2 + Dx s2/(Xi^2 rho2) (a dt - (r^2+a^2) dph)^2 + rho2/Dr dr^2 + rho2/(Dx s2) dx^2
    A1 = [1, 0, 0, -a * s2]
    A2 = [a, 0, 0, -(r**2 + a**2)]
    for i in range(4):
        for j in range(4):
            g[i, j] = -Dr / (Xi**2 * rho2) * A1[i] * A1[j] + Dx * s2 / (Xi**2 * rho2) * A2[i] * A2[j]
    g[1, 1] += rho2 / Dr
    g[2, 2] += rho2 / (Dx * s2)
    F = {'dt': [1, 0, 0, 0], 'dph': [0, 0, 0, 1]}
    return g, F


def flat():
    g = sp.eye(4)
    q = list(X)
    # quaternion left multiplication by i, j, k on q = x0 + x1 i + x2 j + x3 k
    Li = [-q[1], q[0], -q[3], q[2]]
    Lj = [-q[2], q[3], q[0], -q[1]]
    Lk = [-q[3], -q[2], q[1], q[0]]
    Ri = [-q[1], q[0], q[3], -q[2]]
    F = {'Li': Li, 'Lj': Lj, 'Lk': Lk, 'Ri': Ri}
    return g, F


def eguchi_hanson(a2):
    zs = [(x0, x1), (x2, x3)]
    s = x0**2 + x1**2 + x2**2 + x3**2
    u = sp.sqrt(s**2 + a2**2)
    K = u + a2 * sp.log(s / (a2 + u))
    g = kahler_real(K, zs)
    z = [x0 + I * x1, x2 + I * x3]
    return g, z


def su2_linear(z):
    # su(2) acting linearly on C^2: i sigma_k / 2-type generators
    mats = {'Za': sp.Matrix([[I, 0], [0, -I]]), 'Zb': sp.Matrix([[0, 1], [-1, 0]]), 'Zc': sp.Matrix([[0, I], [I, 0]])}
    F = {}
    for k, A in mats.items():
        vz = [A[0, 0] * z[0] + A[0, 1] * z[1], A[1, 0] * z[0] + A[1, 1] * z[1]]
        F[k] = holo_to_real(vz)
    F['xi'] = holo_to_real([I * z[0], I * z[1]])
    return F


def biaxial_euler(A, B, C, F2):
    """g = F2 dchi-like: coords (x, th, ph, ps): g = F2 dx^2 + A w1^2 + B (w2^2 + w3^2), w = sigma/2 (Euler)."""
    x, th, ph, ps = X
    s1 = [0, sp.sin(ps), -sp.sin(th) * sp.cos(ps), 0]
    s2 = [0, sp.cos(ps), sp.sin(th) * sp.sin(ps), 0]
    s3 = [0, 0, sp.cos(th), 1]
    g = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            g[i, j] = A * s3[i] * s3[j] / 4 + B * (s1[i] * s1[j] + s2[i] * s2[j]) / 4
    g[0, 0] += F2
    # Killing: left translations (preserve sigma_i): candidates; xi = d/dps generates right action (U(1) along w1)
    Fd = {
        'Z1': [0, sp.cos(ph), -sp.sin(ph) * sp.cos(th) / sp.sin(th), sp.sin(ph) / sp.sin(th)],
        'Z2': [0, sp.sin(ph), sp.cos(ph) * sp.cos(th) / sp.sin(th), -sp.cos(ph) / sp.sin(th)],
        'Z3': [0, 0, 1, 0],
        'xi': [0, 0, 0, 1],
    }
    return g, Fd
