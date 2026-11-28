"""Assemble results/BL.json from the per-cell certificate files (outward-rounded floats)."""
import json, math

R = '../results/'
# RELEASE FIX 2026-11-28: cert_cell.py now rounds the cell enclosures outward at the source, so they are passed through
# unchanged here (stepping twice would only widen them); the S^2 x S^2 control file is still stepped outward here.
def lo(x): return float(x)
def hi(x): return float(x)
def lo1(x): return math.nextafter(float(x), -math.inf)
def hi1(x): return math.nextafter(float(x), math.inf)

c00 = json.load(open(R + 'cell_c00_tracefree.json'))
sc = json.load(open(R + 'cell_c00_scalar.json'))
hp = json.load(open(R + 'cell_c_half_plus.json'))
hm = json.load(open(R + 'cell_c_half_minus.json'))
c10 = json.load(open(R + 'cell_c_10.json'))
s2 = json.load(open(R + 's2s2_control.json'))

for c in (c00, sc, hp, hm, c10):
    assert c['riccati']['verified']
assert s2['riccati']['verified'] and s2['exact_eigenfunction']

e00 = c00['lehmann']['18']['enclosures']
assert c00['riccati']['r'] == 2 and e00[0][1] < 0 and e00[1][1] < 0 and c00['rho'] > 0
esc = sc['lehmann']['18']['enclosures']
assert sc['riccati']['r'] == 2 and sc['rho'] > 2 and 0 < esc[1][0] and esc[1][1] < 2


def pos(c):
    e = c['lehmann']['18']['enclosures']
    assert all(x[0] > 0 for x in e) and c['riccati']['r'] == len(e) and c['rho'] > 0
    return dict(count=0, lower_bound=lo(e[0][0]))


out = {
    "c00_tracefree_count": 2,
    "c00_enclosures": [[lo(e00[0][0]), hi(e00[0][1])], [lo(e00[1][0]), hi(e00[1][1])]],
    "s2s2_count": 1,
    "s2s2_enclosure": [lo1(s2['enclosure'][0]), hi1(s2['enclosure'][1])],
    "c_half_plus": pos(hp),
    "c_half_minus": pos(hm),
    "c_10": pos(c10),
    "method": ("Coordinate-basis cell operators built exactly (sympy coordinate Christoffels/Riemann, exact Wigner orbit "
               "integrals; flint exact rational functions in t=tan(chi/2) and nu modulo its quartic).  Index (a-priori "
               "spectral parameter rho <= lambda_{r+1}): Legendre-Riccati/Jacobi certificate with rank-one restarts, "
               "W >= 0 verified on every panel in arb (Taylor model of the Riccati defect + Cauchy tail; scaled "
               "Lipschitz check on bolt end-panels); jump inertias exact.  Enclosures: rigorous Rayleigh-Ritz (upper) and "
               "Lehmann-Maehly (lower, operator-domain trial functions p_A(chi) T_k(cos chi) = smooth tensors) with "
               "Gauss-Legendre quadrature enclosed by arb (flint GL nodes, Bernstein-ellipse error bound, analyticity "
               "certified by ball covering).  S2xS2 through the same Riccati/Lehmann code (mirror half + exact basis "
               "change at the junction; exact eigenfunction g1-g2)."),
    "assumptions": [
        "Page metric = eqs. 12-13 of arXiv:0912.4922 with Lambda=1, psi of period 4pi (S^3 orbits, Page p.5): metric formula transcribed (Bianchi-IX form eq.26); Ric=g verified EXACTLY here (symbolic, modulo nu's quartic); bolt smoothness G1/(G0 chi^2)->1 at both ends PROVED (U(0)=U(pi)=1); the global identification itself is CITED (Page p.5).",
        "nu = root in (0,1) of nu^4+4nu^3-6nu^2+12nu-3: PROVED enclosure (sign change, p'>0 on (0,1)); quartic irreducible over Q (flint factor) so exact reduction mod q is legitimate.",
        "Completeness/orthogonality of the U(2) cell decomposition (Peter-Weyl on S^3 with the left-invariant frame) and L commuting with it: STANDARD (cited, not proved here). Cell content (components with |q-c_A|<=j) DERIVED from Wigner index ranges; m'-independence checked numerically (cells (1/2,1/2) m'=+-1/2 and (1,0) m'=0,1 give identical spectra).",
        "Orbit integration: every frame component of h, nabla h, Rm(h) is r(chi) d^j_{k'm'}(theta) (representation theory, STANDARD); checked EXACTLY at 3 theta sample points per component in the fast builder, and with full symbolic cancellation (slow builder) for cell (0,0) - identical matrices.",
        "Smooth classes at the bolts (coefficient of the nu-adapted basis ~ chi^|n| x even, n = 2q -+ w) DERIVED (normal-plane polar argument); consistency checks: all Lehmann integrands analytic at both bolts (exact), form-vs-operator A0 agreement <= 5e-10 (no boundary terms) - so trial functions are smooth tensors, hence in the operator domain D(A) (STANDARD: closure of L on smooth sections, compact manifold).",
        "Self-adjoint realisation = closure of L on smooth trace-free tensors (form domain H^1, core = smooth cell tensors): STANDARD. Riccati boundary terms at the bolts vanish on that core by the structural zeros of S (DERIVED); extension by density STANDARD.",
        "Trace-free vs TT in cell (0,0): trace-free = TT + gauge {(L_X g)^0}, L-invariant on Einstein manifolds; co-closed gauge modes have L-eigenvalue >0; exact gauge modes Hess^0 f have eigenvalue lambda_f - 2 (Hess^0 f != 0 by Obata since Page is not round): STANDARD (Lichnerowicz/Besse ch.12), CITED not opened.  Certified here: scalar cell (0,0) has eigenvalues 0 (constants), 1.88300372600578701..., then >= 2.5, so exactly one gauge mode is negative (-0.116996273994212987..., equal to the second trace-free eigenvalue to all 17 digits).",
        "S2xS2 (eq. 25 read as 1/2[dchi^2+16 sin^2(chi/2) w1^2+16 cos^2(chi/2) w2^2+16 w3^2], RP^3 orbits): Ric=g verified exactly; eigenfunction g1-g2 = 8 sin(chi) w1.w2 + 4 dchi.w3 DERIVED (Euler-angle identification of the diagonal SO(3) action), sign fixed by exactness (the other sign is not an eigenfunction - checked) and smoothness; mirror isometry chi->pi-chi, w1->w2, w2->-w1 DERIVED."
    ],
    "notes": ("BRIEF HYGIENE: the brief and BAR-L.md (which the brief named as the spec) state the targets (TT ~ -1.63/-1.6299, "
              "gauge lambda_1-2 ~ -0.1170, counts 2/1/0, S2xS2 -2) and seat-B NOTES-B.md (allowed lineage) prints "
              "-1.62990091787, -0.11699627, 1.8830037260, 3.7909010; nothing was tuned to them: counts come from "
              "certificates and enclosures from free Ritz/Lehmann computations.  Results: c00 trace-free lambda_1 = "
              "-1.62990091787298998(4), lambda_2 = -0.116996273994212987(5), lambda_3 >= 2 (Ritz 3.57874...); hence "
              "exactly 1 negative TT eigenvalue in cell (0,0) given the cited TT/gauge relation.  Scalar cell (0,0): "
              "lambda_2 = 1.88300372600578701(3).  (1/2,+-1/2): lambda_1 = 0.4577063946911(6) > 0, lambda_2 = 0.55268370090599(4), "
              "lambda_3 >= 0.9; independent Riccati r=0 check lambda_1 >= 0.4.  (1,0): lambda_1 = 0.2008662098723915(8) > 0, "
              "lambda_2 >= 1; independent check lambda_1 >= 0.15.  S2xS2 j=0: lambda_1 = -2 exactly enclosed, lambda_2 >= 1 "
              "(true lambda_2 = 2, multiple).  Convergence: Lehmann at N=14/16/18 Chebyshev modes per component and at "
              "120/200 bits agree to >=16 digits; Riccati certificate re-run with a second parameter set (mu', panel "
              "width, order, Smax, junction) gives the same index.  Controls: Riccati negative control (S built at mu'=3, "
              "verified at mu=4 > lambda_3) NOT certified as required; sharpness sweep reproduces Ritz counts away from "
              "eigenvalues (can over-count within ~0.03 of an eigenvalue - conservative).  All counts and bounds are "
              "conditional only on the assumptions listed.")
}
json.dump(out, open(R + 'BL.json', 'w'), indent=1)
print(json.dumps(out, indent=1)[:1500])
