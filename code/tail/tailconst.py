# Float preview (NOT a certificate) of the j-independent constants of the tail bound.
import numpy as np
import cellop as co

th = np.linspace(0, np.pi, 801)[1:-1]
xs = np.concatenate([np.cos(th), [1 - 1e-12, -1 + 1e-12]])
beta = 0; sig = 0; p = 0; a1m = 0; bm = 0
for x in xs:
    pt = co.Pt(xv=x)
    for t in range(9):
        mu = (pt.g1d[t]/1j).real            # W1 = i(2k + mu), k = q - s
        beta = max(beta, abs(mu - 2*co.S_TAU[t]))
    g2 = np.array(pt.gam2)*pt.a1; g3 = np.array(pt.gam3)*pt.a1
    H = g2.conj().T @ g2 + g3.conj().T @ g3
    sig = max(sig, np.linalg.eigvalsh(H).max())
    P = np.array(pt.P)
    p = max(p, np.linalg.eigvalsh(-(P + P.conj().T)/2).max())
    a1m = max(a1m, pt.a1**2); bm = max(bm, pt.b**2)
K = (3 + 3*co.NUF**2)/(3 + co.NUF**2)
print('beta=%.6f sigma23=%.6f p=%.6f a1max^2=%.6f (K=%.6f) bmax^2=%.6f (K/nu=%.6f)' % (beta, sig, p, a1m, K, bm, K/co.NUF))
a1m = K; bm = K/co.NUF
for eps in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
    al = 4*(1 - eps)/bm; ga = 4/a1m
    c0 = al*ga*(2 + beta/2)**2/(ga - al) + (1/eps - 1)*sig + p
    # smallest j (half-integer) with al j(j+1) > c0
    j = 0.0
    while al*j*(j + 1) <= c0:
        j += 0.5
    print('eps=%.1f alpha=%.4f const=%.3f  J_an=%.1f' % (eps, al, c0, j))
