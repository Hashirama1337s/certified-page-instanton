"""level_dim.py - exact dimension of the transverse-traceless (TT) eigenspaces of the Lichnerowicz Laplacian on
compact symmetric Einstein spaces that are products of round spheres S^d (d >= 2) and CP^2, with one common Lambda.

Independent of any Killing construction. Exact integer / rational arithmetic only (fractions.Fraction).

Method (all STANDARD, not opened here; checked in-run against closed formulas, see controls()):
- Frobenius reciprocity: the lambda-isotypic part of the sections of a homogeneous bundle G x_K W is
  V_lambda (x) Hom_K(V_lambda, W).
- On a symmetric space with metric -B/(2 Lambda) restricted to p, Delta_L acts on every tensor bundle as the
  Casimir operator, so Delta_L / Lambda = 2 sum_f Cas_{B_f}(lambda), Cas_B(adjoint) = 1, per simple factor f.
- TT = orthogonal complement of (Im delta^* + C^inf g) in sections of Sym^2:
  m_TT(lambda) = m_{Sym^2 p}(lambda) - (m_p(lambda) - m_Killing(lambda)) - (m_1(lambda) - m_ckv(lambda)),
  m_ckv = 1 only for the proper conformal Killing fields of a single round sphere (lambda = vector rep).
- Weight multiplicities by Freudenthal's formula; K-branching by multiplying the restricted character with
  prod_{alpha in Delta_K^+} (1 - e^{-alpha}) and reading the K-dominant coefficients.

Usage:  python level_dim.py --controls            (closed-formula controls + toy S^3)
        python level_dim.py --main                 (all objects of BAR-SAT; writes level_result.json)
"""
import sys, json, itertools, hashlib, os
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def vadd(a, b, c=1):
    return tuple(x + c * y for x, y in zip(a, b))


class Factor:
    """One irreducible symmetric space G/K. Weights are tuples of Fractions in orthogonal coordinates.
    simple_factors: list of lists of positive roots (one list per simple ideal of g).
    kproj: function weight -> restricted weight on the torus of K. kpos: positive roots of K (restricted coords).
    hw_iter(bound): yields dominant highest weights with eig <= bound."""

    def __init__(self, name, dim, simple_factors, simple_roots, kproj, kpos, rankK, hw_list, label):
        self.name, self.dim = name, dim
        self.simple_factors = simple_factors
        self.pos = [r for f in simple_factors for r in f]
        self.simple_roots = simple_roots
        self.rho = tuple(sum(r[i] for r in self.pos) / 2 for i in range(len(self.pos[0])))
        self.kproj, self.kpos, self.rankK = kproj, kpos, rankK
        self.hw_list, self.label = hw_list, label
        self.rank = len(self.pos[0]) if name != 'CP2' else 2
        self._cache = {}
        # weights of p (complexified), Sym^2 p
        gw = {}
        for r in self.pos:
            for s in (1, -1):
                w = kproj(tuple(s * x for x in r))
                gw[w] = gw.get(w, 0) + 1
        zero = kproj(tuple(Fr(0) for _ in self.pos[0]))
        gw[zero] = gw.get(zero, 0) + self.rank
        for r in kpos:
            for s in (1, -1):
                w = tuple(s * x for x in r)
                gw[w] -= 1
        gw[zero] -= rankK
        assert all(v >= 0 for v in gw.values()), gw
        self.pw = {w: m for w, m in gw.items() if m}
        assert sum(self.pw.values()) == dim, (name, self.pw)
        plist = [w for w, m in self.pw.items() for _ in range(m)]
        s2 = {}
        for i in range(len(plist)):
            for j in range(i, len(plist)):
                w = vadd(plist[i], plist[j])
                s2[w] = s2.get(w, 0) + 1
        self.s2w = s2
        self.dec_triv = {zero: 1}
        self.dec_p = self.kdecomp(self.pw)
        self.dec_s2 = self.kdecomp(self.s2w)

    # ---- representation theory of G
    def eig(self, lam):
        """Delta_L / Lambda on V_lam = 2 * sum over simple ideals of <lam, lam + 2 rho_f> / <theta_f, theta_f + 2 rho_f>."""
        key = ('eig', tuple(lam))
        if key in self._cache:
            return self._cache[key]
        tot = Fr(0)
        for f in self.simple_factors:
            rho_f = tuple(sum(r[i] for r in f) / 2 for i in range(len(f[0])))
            theta = max(f, key=lambda r: dot(r, rho_f))
            # projection of lam on span(f): solve by Gram (ideals here have rank <= 3; use orthogonal projection)
            lam_f = self._proj(lam, f)
            num = dot(lam_f, lam_f) + 2 * dot(lam_f, rho_f)
            den = dot(theta, theta) + 2 * dot(theta, rho_f)
            tot += Fr(num) / Fr(den)
        self._cache[key] = 2 * tot
        return 2 * tot

    @staticmethod
    def _proj(lam, roots):
        # Gram-Schmidt on the roots, exact
        basis = []
        for r in roots:
            v = tuple(Fr(x) for x in r)
            for b in basis:
                c = dot(v, b) / dot(b, b)
                v = vadd(v, b, -c)
            if any(v):
                basis.append(v)
        out = tuple(Fr(0) for _ in lam)
        for b in basis:
            out = vadd(out, b, dot(lam, b) / dot(b, b))
        return out

    def weyl_dim(self, lam):
        num = den = Fr(1)
        for a in self.pos:
            num *= dot(vadd(lam, self.rho), a)
            den *= dot(self.rho, a)
        d = num / den
        assert d.denominator == 1
        return int(d)

    def weights(self, lam):
        """Freudenthal. Returns {weight: multiplicity}."""
        lam = tuple(Fr(x) for x in lam)
        if lam in self._cache:
            return self._cache[lam]
        rho = self.rho
        m = {lam: 1}
        top = dot(vadd(lam, rho), vadd(lam, rho))
        frontier = {lam}
        while frontier:
            nxt = set()
            for nu in frontier:
                for a in self.simple_roots:
                    nxt.add(vadd(nu, a, -1))
            new = set()
            for mu in nxt:
                if mu in m:
                    continue
                den = top - dot(vadd(mu, rho), vadd(mu, rho))
                if den == 0:
                    continue
                s = Fr(0)
                for a in self.pos:
                    k = 1
                    while True:
                        w = vadd(mu, a, k)
                        if w not in m:
                            break
                        s += m[w] * dot(w, a)
                        k += 1
                val = 2 * s / den
                assert val.denominator == 1 and val >= 0, (lam, mu, val)
                if val > 0:
                    m[mu] = int(val)
                    new.add(mu)
            frontier = new
        assert sum(m.values()) == self.weyl_dim(lam), (self.name, lam, sum(m.values()), self.weyl_dim(lam))
        self._cache[lam] = m
        return m

    # ---- branching to K
    def kdecomp(self, wdict):
        """wdict: {restricted weight: mult} of a K-module. Returns {K-dominant highest weight: multiplicity}."""
        ch = dict(wdict)
        for a in self.kpos:
            new = dict(ch)
            for w, c in ch.items():
                w2 = vadd(w, a, -1)
                new[w2] = new.get(w2, 0) - c
            ch = new
        out = {}
        for w, c in ch.items():
            if c and all(dot(w, a) >= 0 for a in self.kpos):
                assert c > 0, (w, c)
                out[w] = c
        return out

    def mults(self, lam):
        """(m_1, m_p, m_Sym2p) = dim Hom_K(V_lam, 1 / p / Sym^2 p)."""
        rw = {}
        for w, c in self.weights(lam).items():
            r = self.kproj(w)
            rw[r] = rw.get(r, 0) + c
        dec = self.kdecomp(rw)
        hom = lambda d: sum(c * d.get(w, 0) for w, c in dec.items())
        return hom(self.dec_triv), hom(self.dec_p), hom(self.dec_s2)

    def is_adjoint(self, lam):
        lam = tuple(Fr(x) for x in lam)
        for f in self.simple_factors:
            rho_f = tuple(sum(r[i] for r in f) / 2 for i in range(len(f[0])))
            theta = max(f, key=lambda r: dot(r, rho_f))
            if tuple(Fr(x) for x in theta) == lam:
                return True
        return False


F0, F1 = Fr(0), Fr(1)


def sphere(d):
    """S^d = SO(d+1)/SO(d), d = 2..5."""
    if d == 2:
        pos = [[(F1,)]]
        simple = [(F1,)]
        kproj, kpos, rankK = (lambda w: w), [], 1
        hw = lambda b: [(Fr(l),) for l in range(0, b)]
    elif d == 3:
        pos = [[(F1, -F1)], [(F1, F1)]]
        simple = [(F1, -F1), (F1, F1)]
        kproj, kpos, rankK = (lambda w: (w[0],)), [(F1,)], 1
        hw = lambda b: [(Fr(a), Fr(c)) for a in range(0, b) for c in range(-a, a + 1)]
    elif d == 4:
        pos = [[(F1, -F1), (F1, F1), (F1, F0), (F0, F1)]]
        simple = [(F1, -F1), (F0, F1)]
        kproj, kpos, rankK = (lambda w: w), [(F1, -F1), (F1, F1)], 2
        hw = lambda b: [(Fr(a), Fr(c)) for a in range(0, b) for c in range(0, a + 1)]
    elif d == 5:
        e = lambda i, s=1: tuple(Fr(s) if k == i else F0 for k in range(3))
        pos = [[vadd(e(i), e(j), s) for i in range(3) for j in range(i + 1, 3) for s in (1, -1)]]
        simple = [vadd(e(0), e(1), -1), vadd(e(1), e(2), -1), vadd(e(1), e(2), 1)]
        kproj = lambda w: (w[0], w[1])
        kpos, rankK = [(F1, -F1), (F1, F1), (F1, F0), (F0, F1)], 2
        hw = lambda b: [(Fr(a), Fr(c), Fr(g)) for a in range(0, b) for c in range(0, a + 1) for g in range(-c, c + 1)]
    elif d == 6:
        e = lambda i: tuple(F1 if k == i else F0 for k in range(3))
        pos = [[vadd(e(i), e(j), s) for i in range(3) for j in range(i + 1, 3) for s in (1, -1)] + [e(i) for i in range(3)]]
        simple = [vadd(e(0), e(1), -1), vadd(e(1), e(2), -1), e(2)]
        kproj = lambda w: w
        kpos, rankK = [vadd(e(i), e(j), s) for i in range(3) for j in range(i + 1, 3) for s in (1, -1)], 3
        hw = lambda b: [(Fr(a), Fr(c), Fr(g)) for a in range(0, b) for c in range(0, a + 1) for g in range(0, c + 1)]
    else:
        raise ValueError(d)
    return Factor('S%d' % d, d, pos, simple, kproj, kpos, rankK, hw, lambda lam: '(' + ','.join(str(x) for x in lam) + ')')


def cp2():
    """CP^2 = SU(3)/S(U(1)xU(2)); weights as traceless vectors in Q^3; isotropy root e2 - e3 (base point = first axis)."""
    e = lambda i: tuple(F1 if k == i else F0 for k in range(3))
    pos = [[vadd(e(0), e(1), -1), vadd(e(1), e(2), -1), vadd(e(0), e(2), -1)]]
    simple = [vadd(e(0), e(1), -1), vadd(e(1), e(2), -1)]
    kproj, kpos, rankK = (lambda w: w), [vadd(e(1), e(2), -1)], 2

    def hw(b):
        out = []
        for p in range(0, b):
            for q in range(0, b):
                v = (Fr(p + q), Fr(q), F0)
                t = sum(v) / 3
                out.append(tuple(x - t for x in v))
        return out

    def label(lam):
        return '(%s,%s)' % (lam[0] - lam[1], lam[1] - lam[2])

    return Factor('CP2', 4, pos, simple, kproj, kpos, rankK, hw, label)


def make_factor(name):
    return cp2() if name == 'CP2' else sphere(int(name[1:]))


_FACT = {}


def factor(name):
    if name not in _FACT:
        _FACT[name] = make_factor(name)
    return _FACT[name]


def tt_level(names, target, hw_bound=9):
    """All irreps of G = prod G_i with Delta_L/Lambda = target and their TT multiplicity. Returns (dim, pieces)."""
    facs = [factor(nm) for nm in names]
    per = []
    for f in facs:
        rows = []
        for lam in f.hw_list(hw_bound):
            ev = f.eig(lam)
            if ev <= target:
                rows.append((lam, ev))
        per.append(rows)
    single_sphere = (len(facs) == 1 and facs[0].name.startswith('S'))
    pieces, total = [], 0
    for combo in itertools.product(*per):
        if sum(ev for _, ev in combo) != target:
            continue
        data = [(f.mults(lam), f.weyl_dim(lam)) for f, (lam, _) in zip(facs, combo)]
        m1 = 1
        for (a, _, _), _ in data:
            m1 *= a
        mp = 0
        ms = 0
        for i, ((a, b, c), _) in enumerate(data):
            rest = 1
            for j, ((a2, _, _), _) in enumerate(data):
                if j != i:
                    rest *= a2
            mp += b * rest
            ms += c * rest
        for i in range(len(data)):
            for j in range(i + 1, len(data)):
                rest = 1
                for k2, ((a2, _, _), _) in enumerate(data):
                    if k2 not in (i, j):
                        rest *= a2
                ms += data[i][0][1] * data[j][0][1] * rest
        # Killing fields: lam = adjoint of one simple ideal, trivial elsewhere
        nontriv = [i for i, (lam, ev) in enumerate(combo) if ev != 0]
        mkill = 1 if (len(nontriv) == 1 and facs[nontriv[0]].is_adjoint(combo[nontriv[0]][0])) else 0
        mckv = 0
        if single_sphere:
            lam = combo[0][0]
            if lam[0] == 1 and all(x == 0 for x in lam[1:]):
                mckv = 1
        if all(ev == 0 for _, ev in combo):
            mckv = 0
        mtt = ms - (mp - mkill) - (m1 - mckv)
        assert mtt >= 0, (names, combo, ms, mp, m1)
        d = 1
        for _, dd in data:
            d *= dd
        if mtt:
            pieces.append({'irrep': ' x '.join(f.label(lam) for f, (lam, _) in zip(facs, combo)), 'dim': d, 'm_TT': mtt,
                           'm_Sym2': ms, 'm_p': mp, 'm_1': m1})
            total += mtt * d
    return total, pieces


def gTT_closed(n, k):
    """Closed formula used in CONJECTURES-2026-11-27/scripts/misc_checks.py:29-30 (S^n, TT level k >= 2)."""
    from math import factorial as f
    v = Fr((n + 1) * (n - 2) * (k + n) * (k - 1) * (2 * k + n - 1) * f(k + n - 3), 2 * f(n - 1) * f(k + 1))
    assert v.denominator == 1
    return int(v)


def controls():
    out = {'instrument_sha256': hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest(),
           'resume_tested': 'n/a - no checkpoint path'}
    ok = True
    # C-L1: S^n TT levels against the closed formula, n = 4, 5, k = 2..5 (eig/Lambda = (k(k+n-1)+2(n-1))/(n-1))
    rows = []
    for n in (4, 5):
        for k in (2, 3, 4, 5):
            target = Fr(k * (k + n - 1) + 2 * (n - 1), n - 1)
            d, pcs = tt_level(['S%d' % n], target, hw_bound=k + 3)
            rows.append({'n': n, 'k': k, 'eig_over_Lambda': str(target), 'engine': d, 'closed': gTT_closed(n, k),
                         'pieces': [p['irrep'] for p in pcs]})
            ok &= (d == gTT_closed(n, k))
    out['CL1_sphere_levels'] = rows
    # C-L2: toy S^3 (n = 3, outside the claim): level 6 Lambda = (2,0)+(0,2) -> 10
    d, pcs = tt_level(['S3'], Fr(6))
    out['CL2_toy_S3_level6'] = {'engine': d, 'expected': 10, 'pieces': pcs}
    ok &= (d == 10)
    # C-L3: no TT tensors on S^2 at any level up to 30 (2D: Sym^2_0 sections are all gauge + conformal)
    tot = sum(tt_level(['S2'], Fr(t))[0] for t in range(0, 31))
    out['CL3_S2_no_TT'] = {'engine_total': tot, 'expected': 0}
    ok &= (tot == 0)
    # C-L4: the Killing level 2 Lambda carries no TT tensors on S^4 / CP^2 (Delta_L >= ... ) descriptive only
    out['controls_all'] = bool(ok)
    return out


OBJECTS = {
    'S4': (['S4'], 8), 'S5': (['S5'], 10), 'CP2': (['CP2'], 8), 'S2xS2': (['S2', 'S2'], 8),
    'S2xS3': (['S2', 'S3'], 10), 'S3xS3': (['S3', 'S3'], 12),
    'S6': (['S6'], 12), 'S2xS2xS2': (['S2', 'S2', 'S2'], 12),
}


def main():
    res = {'instrument_sha256': hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest(), 'objects': {}}
    for name, (facs, lev) in OBJECTS.items():
        n = sum(factor(f).dim for f in facs)
        assert lev == 2 * n
        entry = {'n': n, 'level_over_Lambda': lev}
        d, pcs = tt_level(facs, Fr(lev))
        entry['dim_TT_level'] = d
        entry['pieces'] = pcs
        # adjacent TT levels (descriptive + null N5): nearest nonempty TT levels below and above 2n
        adj = {}
        cands = sorted({Fr(a, b) for b in (1, 2, 3, 4) for a in range(0, 4 * b * (lev + 8))})
        below = [c for c in cands if c < lev]
        above = [c for c in cands if lev < c <= lev + 8]
        for c in reversed(below):
            dd, _ = tt_level(facs, c)
            if dd:
                adj['below'] = {'eig_over_Lambda': str(c), 'dim': dd}
                break
        for c in above:
            dd, _ = tt_level(facs, c)
            if dd:
                adj['above'] = {'eig_over_Lambda': str(c), 'dim': dd}
                break
        entry['adjacent'] = adj
        res['objects'][name] = entry
        print(name, 'n', n, 'level', lev, 'dim', d, [(p['irrep'], p['dim'], p['m_TT']) for p in pcs], 'adjacent', adj, flush=True)
    json.dump(res, open(os.path.join(HERE, 'level_result.json'), 'w'), indent=1)


if __name__ == '__main__':
    if '--controls' in sys.argv:
        o = controls()
        json.dump(o, open(os.path.join(HERE, 'controls_level.json'), 'w'), indent=1)
        print(json.dumps({k: v for k, v in o.items() if k != 'CL1_sphere_levels'}, indent=1, default=str))
        for r in o['CL1_sphere_levels']:
            print(r)
        sys.exit(0 if o['controls_all'] else 1)
    elif '--toy' in sys.argv:
        print('toy S3 level 6:', tt_level(['S3'], Fr(6)))
        print('toy S2 TT total up to 30:', sum(tt_level(['S2'], Fr(t))[0] for t in range(0, 31)))
    elif '--main' in sys.argv:
        main()
    else:
        print(__doc__)
