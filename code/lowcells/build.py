# BAR-L seat: float construction of the piecewise Riccati certificate S (construction aid; the proof is cert_core.py).
#   On each piece the target S solves the Riccati equation of the cell at mu' (> mu0): S' = V - mu' w - S^2/p, S = -p Phi' Phi^-1.
#   Bolt pieces start from the bolt-regular family (Frobenius leading term); interior pieces restart at a point c from
#   S(c) = S_prev(c) with its one exploding eigenvalue reset (a rank-one jump with exactly one negative direction).
#   Each piece stores Chebyshev coefficients (in chi) of M = (S - S_H)/sin^2(chi) (S_H the half's Hardy part).
import numpy as np
from scipy.integrate import solve_ivp
import cellop as co
from halfdata import Half, ghat_float

C = np.polynomial.chebyshev


def _rhs(cell, mu):
    d = cell.d

    def rhs(c, y):
        P = y[:d*d].reshape(d, d); Q = y[d*d:].reshape(d, d)
        p = cell.ptil(c)*np.sin(c); w = cell.wtil(c)*np.sin(c)
        A = cell.A(c)
        return np.concatenate([(Q/p).ravel(), (w*(A - mu*np.eye(d)) @ P).ravel()])
    return rhs


def integrate(cell, mu, c0, c1, Phi0, Psi0, n=500, Tblow=None):
    """Integrate from c0 toward c1; stop early (event) if the largest |eig S| exceeds Tblow. Returns (chis, Ss)."""
    d = cell.d
    grid = np.linspace(c0, c1, n)
    ev = None
    if Tblow is not None:
        def ev(c, y):
            P = y[:d*d].reshape(d, d); Q = y[d*d:].reshape(d, d)
            try:
                S = -Q @ np.linalg.inv(P)
            except np.linalg.LinAlgError:
                return -1.0
            return Tblow - np.abs(np.linalg.eigvalsh((S + S.conj().T)/2)).max()
        ev.terminal = True
    sol = solve_ivp(_rhs(cell, mu), (c0, c1), np.concatenate([Phi0.ravel(), Psi0.ravel()]).astype(complex),
                    method='DOP853', t_eval=grid, rtol=1e-11, atol=1e-14, events=ev)
    chis = sol.t
    Ss = []
    for k in range(len(chis)):
        P = sol.y[:d*d, k].reshape(d, d); Q = sol.y[d*d:, k].reshape(d, d)
        S = -Q @ np.linalg.inv(P); Ss.append((S + S.conj().T)/2)
    stop = None
    if Tblow is not None and sol.t_events[0].size:
        stop = sol.t_events[0][0]
    return chis, np.array(Ss), stop


def bolt_start(cell, end, delta=1e-4):
    e = cell.e0 if end == 0 else cell.ep
    c0 = delta if end == 0 else np.pi - delta
    sgn = 1.0 if end == 0 else -1.0
    Phi = np.diag(delta**e.astype(float)).astype(complex)
    dPhi = np.diag([sgn*ei*delta**(ei - 1) if ei else 0.0 for ei in e]).astype(complex)
    return c0, Phi, cell.ptil(c0)*np.sin(c0)*dPhi


class Piece:
    def __init__(self, lo, hi, coef, half):
        self.lo, self.hi, self.coef, self.half = lo, hi, coef, half
        self.deg = coef.shape[0] - 1
        d = coef.shape[1]
        self.dcoef = np.array([C.chebder(coef[:, a, b]) for a in range(d) for b in range(d)]).T.reshape(self.deg, d, d)*2/(hi - lo)

    def u(self, chi):
        return (chi - (self.lo + self.hi)/2)/((self.hi - self.lo)/2)

    def M(self, chi):
        return np.einsum('k,kab->ab', C.chebvander(np.array([self.u(chi)]), self.deg)[0], self.coef)

    def dM(self, chi):
        return np.einsum('k,kab->ab', C.chebvander(np.array([self.u(chi)]), self.deg - 1)[0], self.dcoef)


def fit_piece(half, chis, Ss, lo, hi, deg, bolt_end=None, skip=0.03):
    xs = np.cos(chis)
    SH = np.array([np.diag(half.float_data(c)[1] if hasattr(half, "float_data") else half.pieces(co.Pt(xv=x))[1]) for c, x in zip(chis, xs)])
    Mt = (Ss - SH)/np.sin(chis)[:, None, None]**2
    sel = np.ones(chis.size, bool)
    if bolt_end is not None:
        sel = np.abs(chis - bolt_end) > skip
    u = (chis - (lo + hi)/2)/((hi - lo)/2)
    V = C.chebvander(u[sel], deg)
    d = Ss.shape[1]
    coef = np.linalg.lstsq(V, Mt[sel].reshape(sel.sum(), -1), rcond=None)[0].reshape(deg + 1, d, d)
    coef = (coef + coef.conj().transpose(0, 2, 1))/2
    resid = np.abs(np.einsum('qk,kab->qab', V, coef) - Mt[sel]).max()
    return Piece(lo, hi, coef, half), resid


def build_half(cell, j, q, end, mup, deg=24, Tblow=40.0, n=600, max_restart=4, reset=-1.0, tau=0.05, half=None):
    """Pieces covering the half (end 0: [0, pi/2]; end 1: [pi/2, pi]) and the list of interior jumps (c, J)."""
    e = 1 if end == 0 else -1
    half = Half(j, q, e) if half is None else half
    target = np.pi/2
    c0, Phi, Psi = bolt_start(cell, end)
    bolt_chi = 0.0 if end == 0 else np.pi
    pieces = []; jumps = []
    cur = c0; first = True
    for _ in range(max_restart + 1):
        chis, Ss, stop = integrate(cell, mup, cur, target, Phi, Psi, n=n, Tblow=Tblow)
        if stop is not None:
            # back off a little from the blow-up and cut the piece there
            cut = stop - (0.02 if end == 0 else -0.02)
            keep = (chis <= cut) if end == 0 else (chis >= cut)
            chis2, Ss2, _ = integrate(cell, mup, cur, cut, Phi, Psi, n=n)
            lo, hi = (bolt_chi if first else cur, cut) if end == 0 else (cut, bolt_chi if first else cur)
            p, r = fit_piece(half, chis2, Ss2, lo, hi, deg, bolt_end=bolt_chi if first else None)
            pieces.append((p, r))
            Sc = Ss2[-1]
            w, U = np.linalg.eigh(Sc)
            k = np.argmax(np.abs(w))
            Snew = Sc - (1 - reset)*w[k]*np.outer(U[:, k], U[:, k].conj())   # exploding eigenvalue w_k -> reset*w_k
            # + tau on the other directions, so J = S(c+) - S(c-) is -(...) v v^* + tau I (robust inertia: one negative)
            Snew = Snew + (tau if end == 0 else -tau)*np.eye(cell.d)
            # orientation: J = S(c+) - S(c-) (c+ = larger chi)
            J = (Snew - Sc) if end == 0 else (Sc - Snew)
            jumps.append((cut, J))
            cur = cut; Phi = np.eye(cell.d, dtype=complex); Psi = -Snew
            first = False
            continue
        lo, hi = (bolt_chi if first else cur, target) if end == 0 else (target, bolt_chi if first else cur)
        p, r = fit_piece(half, chis, Ss, lo, hi, deg, bolt_end=bolt_chi if first else None)
        pieces.append((p, r))
        return half, pieces, jumps
    raise RuntimeError('too many restarts')


def check_float(pieces, mu0, n=300):
    out = []
    for p, r in pieces:
        worst = 1e9
        grid = np.concatenate([np.linspace(p.lo, p.hi, n), [p.lo + 1e-7, p.hi - 1e-7]])
        for ch in grid:
            ev = np.linalg.eigvalsh(ghat_float(p.half, ch, p.M(ch), p.dM(ch), mu0))[0]
            if ev < worst:
                worst, wch = ev, ch
        out.append((p.lo, p.hi, r, worst, wch))
    return out


def jump_mid(p0, pp):
    """J at chi = pi/2 between the last piece of the 0-half (p0) and of the pi-half (pp): sin^2 = 1, S_H = 0 at x = 0."""
    J = pp.M(np.pi/2) - p0.M(np.pi/2)
    return (J + J.conj().T)/2
