import pickle, sys, numpy as np
import ric2
D = pickle.load(open(sys.argv[1], 'rb'))
for smax in (300.0, 3000.0, 30000.0):
    for mup in [float(x) for x in sys.argv[2].split(',')]:
        B = ric2.build(D, mup - 0.5, mup, verbose=False) if False else None
        legsL = None
        S0l, S2l = ric2.end_panel(D, 0, mup - 0.5); S0r, S2r = ric2.end_panel(D, 1, mup - 0.5)
        L = ric2.run(D, [(0, 0.05, 1.0), (1, 1.0, 0.3)], S0l + S2l * 0.05**2, mup, +1, Smax=smax, verbose=False)
        R = ric2.run(D, [(1, 0.05, 0.3)], S0r + S2r * 0.05**2, mup, -1, Smax=smax, verbose=False)
        wJ = np.linalg.eigvalsh(L[2] - R[2])
        print('Smax %g mu\'=%.3f restarts %d+%d junction %s r=%d' % (smax, mup, len(L[1]), len(R[1]),
              np.array2string(wJ, precision=3), len(L[1]) + len(R[1]) + int((wJ < 0).sum())), flush=True)
