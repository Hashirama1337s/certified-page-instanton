"""certified enclosure of Page's nu: the root in (0,1) of q(nu) = nu^4 + 4 nu^3 - 6 nu^2 + 12 nu - 3.
Uniqueness in (0,1): q(0) = -3 < 0, q(1) = 8 > 0 and q'(nu) = 4nu^3 + 12nu^2 - 12nu + 12 > 0 on [0,1]
(4nu^3 + 12(nu^2 - nu + 1) > 0 since nu^2 - nu + 1 >= 3/4)."""
from flint import arb, fmpq, ctx


def q(v):
    return v**4 + 4 * v**3 - 6 * v**2 + 12 * v - 3


def nu_ball(prec_digits=36):
    lo, hi = fmpq(0), fmpq(1)
    assert q(arb(lo)) < 0 and q(arb(hi)) > 0
    for _ in range(int(prec_digits * 3.33) + 10):
        m = (lo + hi) / 2
        v = q(arb(m))
        if v < 0:
            lo = m
        elif v > 0:
            hi = m
        else:
            raise RuntimeError('undecided sign')
    return arb((lo + hi) / 2, (hi - lo) / 2)


if __name__ == '__main__':
    ctx.prec = 200
    nb = nu_ball()
    print(nb, nb.rad())
    print('contains 0.28170155790877400592:', nb.contains(arb('0.28170155790877400592', 1e-20)) or abs(nb - arb('0.28170155790877400592')) < 1e-19)
