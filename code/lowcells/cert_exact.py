# BAR-L seat: certify one stored certificate S_<j>_<q>_<mu0>.pkl (Page cell) in Arb.
# Output: per piece PD verdict of Ghat - mu0 (cover leaves), per jump the certified bound "at most k eigenvalues <= 0",
# and the resulting certified statement  #{eigenvalues of L on trace-free tensors in the cell that are <= mu0} <= sum k.
import sys, time, json, pickle
import numpy as np
from flint import arb, acb, fmpq
import cellop as co
from halfdata import Half
from cert_core import ArbPiece, cert_piece, inertia_le, herm_acb, PI

T0 = time.time()
fn = sys.argv[1]
D = pickle.load(open(fn, 'rb'))
j, q, mu0_float = D['j'], D['q'], D['mu0']
P_, Q_ = (int(t) for t in sys.argv[2].split('/'))
MU0_Q = fmpq(P_, Q_)
mu0 = arb(MU0_Q)          # Arb ball containing the EXACT rational threshold
assert mu0.rad() < arb(fmpq(1, 2**120))
TAG = '_exact_%d_%d' % (P_, Q_)
log = open(fn.replace('.pkl', TAG + '_cert.log'), 'w')


def say(*a):
    s = ' '.join(str(t) for t in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()


def A(v):            # exact arb of a float / special ends
    return arb(float(v))


say('cell', (j, q), 'EXACT mu0 =', MU0_Q, 'ball', mu0.str(30), 'built at float', mu0_float, 'mu_prime', D['mup'], 'file', fn)
halves = {}
ok_all = True
pieces_out = []
for end in (0, 1):
    e = 1 if end == 0 else -1
    half = Half(j, q, e)
    plist = []
    for (lo, hi, coef) in D['halves'][end]:
        ap = ArbPiece(coef, A(lo), A(hi))                 # map u = (chi - mid)/hw with the stored dyadic lo, hi
        # true domain ends: 0, pi/2, pi are replaced by exact balls
        def fix(v):
            if abs(v) < 1e-15:
                return arb(0)
            if abs(v - np.pi/2) < 1e-12:
                return PI/2
            if abs(v - np.pi) < 1e-12:
                return PI
            return A(v)
        lo_b, hi_b = fix(lo), fix(hi)
        t = time.time()
        ok, leaves, info = cert_piece(half, ap, lo_b, hi_b, mu0, 0.0)
        say('  end', end, 'piece [%.6f, %.6f]' % (lo, hi), 'PD' if ok else 'FAILED', 'leaves', leaves, 'info', info,
            '%.0fs' % (time.time() - t))
        ok_all &= ok
        plist.append((ap, lo_b, hi_b, lo, hi))
        pieces_out.append(dict(end=end, lo=lo, hi=hi, ok=ok, leaves=leaves))
    halves[end] = (half, plist)


def S_at(half, ap, chi):
    """S(chi) = S_H(x) + sin^2(chi) M(chi) as acb matrix (chi an arb ball)."""
    M, _ = ap.MdM(chi)
    x = chi.cos(); s2 = chi.sin()**2
    xl = co.arb  # noqa
    d = half.d
    # S_H = -s_a x ImW_a b^2 via the h rational functions at the ball x (RF accepts arb)
    out = [[s2*M[a][b] for b in range(d)] for a in range(d)]
    for a in range(d):
        if a not in half.ker:
            h, _ = half.hrf[a]
            out[a][a] = out[a][a] - half.s[a]*h(x)
    return out


def sub(A_, B_):
    return [[A_[a][b] - B_[a][b] for b in range(len(A_))] for a in range(len(A_))]


def to_float(Mat):
    return np.array([[complex(float(v.real.mid()), float(v.imag.mid())) for v in row] for row in Mat])


jumps_out = []
kt = 0
# interior jumps
for end in (0, 1):
    half, plist = halves[end]
    for (cc, Jf) in D['jumps'][end]:
        c = A(cc)
        # pieces adjacent at c
        left = [p for p in plist if abs(p[4] - cc) < 1e-14][0]     # piece with hi == c  (chi < c side)
        right = [p for p in plist if abs(p[3] - cc) < 1e-14][0]    # piece with lo == c
        J = sub(S_at(half, right[0], c), S_at(half, left[0], c))
        Jfl = to_float(J); Jfl = (Jfl + Jfl.conj().T)/2
        w, U = np.linalg.eigh(Jfl)
        k = int(np.sum(w < 0))
        ok = inertia_le(J, U[:, k:])
        say('  jump end', end, 'at %.6f float eig' % cc, np.round(w, 4), '=> at most', k, 'eigs <= 0:', 'CERT' if ok else 'FAILED')
        ok_all &= ok; kt += k
        jumps_out.append(dict(c=cc, k=k, ok=ok, eig=w.tolist()))
# the jump at pi/2
h0, p0 = halves[0]; hp, pp = halves[1]
last0 = [p for p in p0 if abs(p[4] - np.pi/2) < 1e-12][0]
firstp = [p for p in pp if abs(p[3] - np.pi/2) < 1e-12][0]
c = PI/2
J = sub(S_at(hp, firstp[0], c), S_at(h0, last0[0], c))
Jfl = to_float(J); Jfl = (Jfl + Jfl.conj().T)/2
w, U = np.linalg.eigh(Jfl)
k = int(np.sum(w < 0))
ok = inertia_le(J, U[:, k:])
say('  jump at pi/2 float eig', np.round(w, 4), '=> at most', k, 'eigs <= 0:', 'CERT' if ok else 'FAILED')
ok_all &= ok; kt += k
jumps_out.append(dict(c='pi/2', k=k, ok=ok, eig=w.tolist()))
say('RESULT cell', (j, q), 'certified: #eig(L|trace-free, cell) <= mu0 =', mu0, 'is at most', kt, '' if ok_all else '(NOT CERTIFIED)',
    'time %.0fs' % (time.time() - T0))
json.dump(dict(j=j, q=q, mu0_exact=str(MU0_Q), mu0_ball=mu0.str(40), mu0_float_built=mu0_float, mup=D['mup'], ok=ok_all, count_le=kt, pieces=pieces_out, jumps=jumps_out),
          open(fn.replace('.pkl', TAG + '_cert.json'), 'w'), indent=1)
