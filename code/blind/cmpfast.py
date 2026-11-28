"""Regression control: fast (3-point theta sampling) builder vs exact-cancel builder on cell (0,0): Kmat, Mmat identical."""
import pickle, sympy as sp, sys
from cellbuild import build
out = build('u1', 0, 0)
ref = pickle.load(open('cells/u1_j0_q0_m0.pkl', 'rb'))
dK = (out['Kmat'] - ref['Kmat']).applyfunc(lambda e: sp.cancel(sp.together(e)))
dM = (out['Mmat'] - ref['Mmat']).applyfunc(lambda e: sp.cancel(sp.together(e)))
print('fast vs slow builder identical:', dK == sp.zeros(*dK.shape) and dM == sp.zeros(*dM.shape))
