# BAR-C — the U(2)-invariant cell of the Page instanton, derived by us (sealed before any run)

## In plain words
Before we try to prove "exactly one downhill direction" everywhere, we must show our own machinery gets the one
place where people have already computed it: the most symmetric sector (cell (0,0)). We derive the operator ourselves
from Page's metric, never copying Young's or Hennigar et al.'s equations, and count its negative eigenvalues two
independent ways. We also read off the lowest eigenvalue. Two published values disagree by 12%; the hidden targets
file says how our value will be scored against them. Our COUNT is the claim. The eigenvalue only reads out the tension.

## Fixed inputs
- Metric: Page, arXiv 0912.4922 eqs. (12)-(15) (<LAB>/sources/0912.4922v1.txt), with
  nu = 0.28170155790877400592 (the unique root in (0,1) of nu^4 + 4nu^3 - 6nu^2 + 12nu - 3, verified by sources/check_nu.py).
  Any chart is allowed, but the seat states it and the induced volume form explicitly.
- Operator: L = Delta_L - 2 Lambda on symmetric 2-tensors, Delta_L h = -nabla^a nabla_a h - 2 Rm(h) + 2 Ric∘h (sign convention:
  positive on high modes). TT = transverse (div h = 0) and traceless. Report eigenvalues mu of L as mu/Lambda.
- Cell (0,0) = tensors invariant under the full U(2) isometry group (functions of the cohomogeneity coordinate only).
- Arithmetic: interval/ball arithmetic (mpmath iv or python-flint arb) for every certified number; floats only for exploration.
  All Python under memcap.

## Predictions and items (scored by verdict_C.py; FAILED otherwise)
- **C0 (instruments, must all pass before C1-C4 are scored; any failure makes the whole bar VOID, not HOLD):**
  - C0a: Ric = Lambda g holds exactly (symbolic, reduced modulo the quartic for nu). Positive control.
  - C0b: for the first nonconstant invariant scalar eigenfunction u (Delta u = lambda_s u, computed by the seat), the trace-free
    Hessian satisfies L(Hess_0 u) = (lambda_s - 2 Lambda) Hess_0 u (on an Einstein space Delta_L commutes with Hess; STANDARD).
    Checked with the seat's own L: relative residual < 1e-20 at 20 sample points.
    Null N0: the same check with the sign of the curvature term in Delta_L flipped must FAIL (residual > 1e-6).
  - C0c: the Biquard-Ozuch tensor identity P h_BO = -f^-3 h_BO holds symbolically (exact zero). Source: 2310.10109.
- **C1 (scalar positive control):** a certified enclosure [lo, hi] of the first nonconstant U(2)-invariant scalar Laplacian
  eigenvalue (in units of Lambda), width < 1e-8. It must contain the value in TARGETS-C.md (T-C1) and lie in (4/3, 1.89]
  (Hall-Murphy 1206.5489, rigorous). Null N1: the same code with the volume weight replaced by its square root must return a
  value outside the enclosure and outside the TARGETS-C T-C1 tolerance (this tests that the seat uses the measure from det g).
- **C2 (THE CLAIM: the count in cell (0,0)):**
  - (A) seat A: own TT reduction of L in cell (0,0) to an ODE problem; certified count of negative eigenvalues (Sturm oscillation /
    node count with a validated shooter, both singular endpoints handled by Frobenius data the seat derives).
  - (B) seat B (blind replicator, from this BAR only): unconstrained Galerkin of L on trace-free tensors in cell (0,0); its spectrum
    must contain (lambda_s - 2Lambda) for the first three nonconstant invariant scalar eigenvalues lambda_s to 1e-8 (the Hess_0 u
    modes; internal control, can fail);
    count_B = (number of negative eigenvalues of L on trace-free cell-(0,0) tensors) - N_s, where N_s is the number of gauge/scalar
    eigenvalues among them, identified by the internal control.
  - HOLDS iff count_A = count_B, both integers, both from certified (A) or converged-to-1e-8 (B) computations.
  - Prediction (sealed): count_A = count_B = 1.
- **C3 (tension readout, not a claim):** a certified enclosure of the lowest TT eigenvalue mu_0/Lambda in cell (0,0), width < 1e-8,
  scored against TARGETS-C.md by the rule written there (verdict H / Y / SLIP-<factor> / NEITHER). Every verdict is a result.
- **C4:** the part of cell (0,0) that is off-diagonal in the invariant coframe (if the seat's decomposition has one) is counted
  separately. Prediction (sealed): it carries no negative TT eigenvalue (count 0). FAILED if count >= 1.
- **Nifa check (descriptive, not scored):** mu_0/Lambda below Nifa's rigorous bound (Zenodo 22851442 Thm C, as converted in PRIOR-ART-B1).

## What counts as new content
C2 and C4 test new content (no rigorous count exists in any sector; PRIOR-ART-B1). C0 and C1 are instrument controls. C3 is a
readout of a published disagreement.

## Seats and fences
- Seat A (builder) and seat B (blind replicator) are blind to each other's folders (seatA/, seatB/) and to: TARGETS-C.md,
  <LAB>/vectors/v1_gate/ (literature numbers), <LAB>/vectors/v2_audit/PLAN-B2.md, all memory and transcripts.
  Enforced by `lab.py fence add` (guard v0.3.0+) and stated in each brief.
- Each seat writes results/<seat>.json with the fields named in verdict_C.py.

## Descriptive only
Wall time, code size, convergence plots, the Frobenius exponents.
