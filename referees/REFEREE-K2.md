# REFEREE-K2: second hostile referee of PROOF-K (edges and physics)

Written before reading REFEREE-K1 or refereeK1/. Scripts and logs are in `v14_hidden/refereeK2/`. They use a new engine
(`jet.py`: truncated Taylor jets at a point, 40-digit mpmath) that shares no code with seatK or proofK. Every run went
through memcap. The peak was 0.46 GB and the longest run about 4 min.

## In plain words

I tried hard to break the theorem and could not. It held to 1e-40 on more than 30 cases (each case is one metric, one point, one
ordered Killing pair). These include a metric with fully general half-Weyl curvature, a case with kappa != 0 and
Lambda != 0, null Killing fields, neutral signature, Killing fields that are not coordinate fields, and points on an
axis. Every control failed when it should have. Three things need fixing:
- One factor of 2 is missing in Section 4.
- The open gap "not pure gauge for Lambda != 0" closes with a five-line argument, which the draft should include.
- The physics wording in RESULT-K overclaims.

Unsealed exploration found that the identity seems to extend to 5D, with eigenvalue 10 Lambda.

## Verdicts

**T1 (TT, Delta_L K = 8 Lambda K; any signature) — CORRECT.**
- Engine calibration: Kerr-dS matches RESULT-K (`k2_run1.log`).
- New metrics, all with the Einstein condition checked inside the run (`k2_run2.log`, `k2_run7_neutral.log`):
  - Plebanski-Demianski with acceleration, NUT and Lambda < 0, Lorentzian, in three Killing bases.
  - Calderbank-Pedersen toric selfdual Einstein metrics, two choices of F, Lambda = +3 and -3, two points each.
  - Siklos and Kaigorodov AdS waves, with a null Killing field d_v in either slot.
  - Round S^4 in a stereographic chart, with rotation fields (not coordinate fields), at a generic point and on the
    J12 axis.
  - Neutral (2,2) Plebanski.
- Result: relative residual <= 1e-39 and |div| <= 6e-37 everywhere. Best-fit mu/Lambda = 8.000.
- Controls that fire: mu = 5 Lambda (0.375; 7e-4 at one CP point, still far above 1e-37); non-commuting (J12, J23) (div 0.545); coefficients (1,-1,1).
- Sources:
  - CP metric (1.1) and the PDE F_rr + F_ee = 3F/(4 rho^2): OPENED, math/0105263 Thm 1.1.
  - PD (Griffiths-Podolsky form), Siklos, Kerr-AdS5: written from memory, not opened. Each passes the in-run Einstein
    check.
- Fix, first sentence: the draft's caveat ("test metrics are type D, kappa = 0") is out of date. Cite these two:
  - CP with F = rho^{3/2}/2 + rho^{-1/2} + basic: W+ eigenvalues are -2.984, -0.788, +3.772 (three distinct, not type D)
    (`k2_run5_weyl.log`).
  - **Kaigorodov, K(d_u; d_x): kappa = 3, Lambda = -3** (checked by hand: F^{vz} = -3z^4, vol = z^-4). This is the
    first test on an actual metric of the -(3 kappa/4) g and -6 Lambda kappa g terms. It passes.
- Fix, second sentence: the CLW result (seatW K8.json) is not re-run here. It converges with resolution: M = 18 gives
  4.0e-4, M = 30 gives 3.8e-6.

**Lemma 2 / the kappa remark — CORRECT.** Kappa is constant in every run. The "no axis" sector is not empty when
Lambda != 0: the Kaigorodov pair above lies in it.

**Section 4, Lambda = 0 gauge formula — CORRECT. Lambda != 0 split — CORRECT WITH FIX (factor 2).**
- The Lambda = 0 bullet defines d psi = omega_AA/2. With that, B.omega_AA = L_{psi B} g.
- So X_Lambda = -(1/4) phi_+ A + **psi B**, not (1/2) psi B.
- Fix: either change the coefficient, or redefine d psi = omega_AA in that line.

**Curl obstruction d(omega_AB - 2 omega_BA) = 6 Lambda *(A^B) — CORRECT.**
- Error 9e-41 against |d alpha| = 2.37 on Kerr-dS. theta_rx / vol = 1.000. d omega_AA = 0 (`k2_run3.log` iv-a).

**"Why 8 Lambda" matrix and S^4 Casimir — CORRECT.**
- The matrix [[4,-2,0],[-4,6,0],[2,-2,2]] has eigenvalues 2, 2, 8. The 8 eigenvector is (1,-2,1).
- (3,2) gives 18 + 6 = 24 = 8 Lambda, and dim (3,2) = 105.
- Independent check (`k2_run4_ctrl4d.log`): among all 8 cubic terms tf[U.i_V *dW] on Kerr-dS, scanning mu from -40 to
  40 Lambda finds only mu = 8 Lambda. The smallest singular value there is 1.3e-12; at 5 Lambda it is 0.29.

**"Not locally pure gauge for Lambda != 0" (draft: gap 3; RESULT-K: "proved within the parity class") — CORRECT WITH
FIX. The gap closes in general.**
- Lemma (referee): suppose Ric = Lambda g, Lambda != 0, and K is TT with Delta_L K = mu K, mu != 2 Lambda. If
  K = L_X g + c g on an open set, then K = 0 there. Proof:
  - tr K = 0 gives div X = -2c, a constant.
  - div K = 0 then gives Delta_H X = 2 Lambda X.
  - On Einstein metrics Delta_L L_X g = L_{Delta_H X} g. This is a STANDARD identity, not opened, but verified to 5e-40
    on Kerr-dS; on Kerr-Newman it fails, 0.136. So Delta_L K = 2 Lambda L_X g.
  - Comparing with mu K forces L_X g proportional to g, and then trace-free forces K = 0.
- Second gauge-invariant witness: the linearised Teukolsky scalars on Kerr-dS.
  - K(d_phi; d_t) has dPsi0 = 0.170 - 1.533i (Lambda = 1/2) and -0.539 + 8.089i (Lambda = -2/3).
  - Both scalars are 0 on Kerr, as RESULT-K found.
  - Controls: L_X g gives 0 and g gives 0. A random h gives 1.81 - 0.55i.
  - **But K(d_t; d_phi) has dPsi0 = dPsi4 = 0 even at Lambda != 0.** For that ordering the lemma is the only witness.
- RESULT-K's argument restricts to X = F d_t + G d_phi. It is incomplete: X linear in t or phi is not covered. The lemma
  supersedes it.

**Regularity at horizons and axis (RESULT-K: "not examined") — CORRECT (new).**
- K is built covariantly from Killing fields that are globally smooth. So it is smooth wherever g is smooth: both
  horizons and the axis.
- Numerical check, exactly at the horizon (Delta_r = 0): ingoing coordinates at r_+ = 1, outgoing coordinates at
  r_c = 1.6775. K is finite (max |K_ab| = 0.56 to 1.54) and the eigen-equation holds there to 3e-41.
- Caveat for Lambda < 0: on pure AdS, K_ab K^ab grows like r^6 (r = 10 gives 1.7e7; r = 100 gives 1.6e13). So K is
  non-normalizable in AdS, a source-type solution and not a state.

**Physics reading m^2 = -6 Lambda, BHJR level 1 — the conversion is CORRECT; the interpretation needs FIXES.**
- The conversion:
  - OPENED, 1812.08167 eq. (2.15): "□ − H²[s+D−2−(s−1)(s+D−4)] − m²". For s = 2, D = 4 this is (□ - 2H² - m²) h = 0.
  - On dS with TT h, Delta_L h = -□h + 8H² h. So Delta_L = 2 Lambda - m², and m² = -6 Lambda = -18 H².
  - Eq. (2.16) for k = 1 gives "−(k+2)(k+D−3+2s)H²", which is -18 H². This matches.
- Fixes:
  - (a) Off pure dS, "shift-symmetric" is only a label for the mass value. BHJR p.8, after (2.10): "Since the free action
    is quadratic in the field, any solution to the equation of motion is a symmetry of the action." What makes their
    shifts special is the ambient construction (2.18)-(2.19), which exists only on pure (A)dS.
  - (b) For Lambda > 0 the mass is tachyonic and non-unitary. For Lambda < 0 it is positive, but K is
    non-normalizable.
  - (c) A massive field has no diffeomorphism gauge symmetry. So "physical when Lambda != 0" can only mean
    "K ≠ L_X g + c g". It must not be read as a graviton degree of freedom, since K solves no linearised Einstein
    equation.
- Delete RESULT-K's "exactly -3 Lambda of it becomes real". The -3 Lambda vol is the curl of one particular ansatz, not a
  measure of content.

**When K = 0 (brief item 2) — new result, referee's hand proof, CORRECT on the checks run.**
- K(A; cA) = K(A; 0) = 0. Verified: PD gives 9e-41; S^4 gives exactly 0.
- Proof:
  - Write S' = A.alpha + B.beta.
  - Where A ^ B != 0, the form S'(X,X) vanishes on ker A ∩ ker B. g is not totally null there in Riemannian or
    Lorentzian signature. So K = 0 at the point forces kappa = 0, alpha = bB and beta = -bA.
  - beta(A) = 0, so b g(A,A) = 0.
- Consequences:
  - **If Lambda != 0 and A is non-null, K vanishes on no open set unless A and B are linearly dependent**, because
    d alpha = 6 Lambda *(A^B) != 0. So the mode is never empty.
  - If Lambda = 0, K = 0 iff A ^ dA = 0 and omega_AB = 2 omega_BA. Translations are an example; the flat case gives
    exactly 0.
- Open: A null on an open set, and neutral signature (where totally null planes exist). The Siklos and Kaigorodov null
  pairs are all non-zero.

**Other dimensions / non-Einstein — EXPLORATION, UNSEALED, POST HOC.**
- 5D (Kerr-AdS5 with two rotations, Einstein checked; `k2_run4_5d.log`, `k2_run6_5d_holdout.log`):
  - Ansatz: the 27 quartic terms tf[U . i_W i_V *dX] built from d_t, d_phi, d_psi.
  - Result: a solution space of dimension at least 3 with TT and **Delta_L = 10 Lambda**, smallest singular values
    3e-16.
  - It holds on a holdout point: residual 2.7e-13 against |Delta_L T| = 1.6e3. The null 9 Lambda gives 1.6e2.
  - Positive control: the same scan finds 8 Lambda in 4D.
  - The pattern mu = 2n Lambda fits S^n TT level k = n-1. By the lemma above, these are not gauge.
- Einstein-Maxwell (Kerr-Newman): K stays TT, but it is not an eigentensor (fit residual 0.63 and 0.14).

## Blocks release?

Nothing blocks T1. Before release:
1. Fix the X_Lambda factor.
2. Add the no-gauge lemma, the kappa != 0 test and the non-type-D test.
3. Rewrite the physics paragraph in RESULT-K and the draft as in (a)-(c).

## Next strike

Pin the 5D space down exactly:
- Rationalise the coefficients, modulo the 3 linear relations among the 27 terms.
- Re-test on a second 5D Einstein metric with three commuting Killing fields. S^5 in Hopf coordinates is not enough on
  its own; use a non-maximally-symmetric metric.
- Seal the bar first, with mu = 2n Lambda as the prediction.

## After reading REFEREE-K1 (added after the verdicts above were written)

REFEREE-K1 found the same X_Lambda factor of 2, independently. It tested kappa != 0 only at Lambda = 0 (Kasner). The
Kaigorodov case here (kappa = 3, Lambda = -3), the no-gauge lemma for Lambda != 0, the Teukolsky witness, horizon
regularity and the physics fixes are not in K1. There is no disagreement on any verdict.
