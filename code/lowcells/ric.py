# Float Riccati families (construction aid only).  S = -p Phi' Phi^{-1} for the bolt-regular solution family.
import numpy as np
from scipy.integrate import solve_ivp


def family(cell, mu, end, chi_stop, delta=1e-4, npts=400, rtol=1e-11):
    d = cell.d
    if end == 0:
        c0 = delta; e = cell.e0; sgn = 1.0
    else:
        c0 = np.pi - delta; e = cell.ep; sgn = -1.0
    s = delta
    Phi = np.diag(s**e.astype(float)).astype(complex)
    pp = cell.ptil(c0)*np.sin(c0)
    dPhi = np.diag([sgn*ei*s**(ei - 1) if ei else 0.0 for ei in e]).astype(complex)   # d/dchi
    Psi = pp*dPhi

    def rhs(c, y):
        P = y[:d*d].reshape(d, d); Q = y[d*d:].reshape(d, d)
        p = cell.ptil(c)*np.sin(c); w = cell.wtil(c)*np.sin(c)
        A = cell.A(c)
        return np.concatenate([(Q/p).ravel(), (w*(A - mu*np.eye(d)) @ P).ravel()])
    grid = np.linspace(c0, chi_stop, npts)
    sol = solve_ivp(rhs, (c0, chi_stop), np.concatenate([Phi.ravel(), Psi.ravel()]), method='DOP853',
                    t_eval=grid, rtol=rtol, atol=1e-14)
    out = []
    for k, c in enumerate(sol.t):
        P = sol.y[:d*d, k].reshape(d, d); Q = sol.y[d*d:, k].reshape(d, d)
        S = -Q @ np.linalg.inv(P)
        out.append((c, S, np.linalg.svd(P, compute_uv=False)))
    return out
