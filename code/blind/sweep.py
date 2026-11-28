import pickle, sys, numpy as np
from ric2 import build
D = pickle.load(open(sys.argv[1], 'rb'))
for mup in [float(x) for x in sys.argv[2].split(',')]:
    B = build(D, mup - 0.5, mup, verbose=False)
    print('mu\'=%.3f  restarts L %d R %d  junction %s  r=%d' % (mup, len(B['left'][1]), len(B['right'][1]),
          np.array2string(B['wJ'], precision=3), B['r']), flush=True)
