# PROOF-K: Delta_L K = 8 Lambda K for two commuting Killing fields on any Einstein 4-manifold

**Status: PROOF DRAFT, one seat, unrefereed.** (Proof seat, Boss 3, thread T1, 2026-11-07.)
Check scripts and logs are in `v14_hidden/proofK/`. Every Python run went through `memcap.py`; the largest peak was 0.06 GB
and the longest run took 15 s.

## In plain words

The cubic formula K(A;B) always works, and now there is a proof that you can follow by hand.
- It needs only the Einstein condition, dimension 4, and the fact that the two symmetries commute.
- No curvature beyond the Ricci tensor enters. The Weyl tensor never has to be handled.
- The proof is about two pages of index algebra. It leans on two short algebraic facts about 2-forms in 4D, which
  are where "dimension 4" really bites.

The proof also answers the two "why" questions.
- **Why 8 Lambda.** K sits in a 3-dimensional family of cubic tensors. Up to gauge, Delta_L acts on that family with
  eigenvalues 2 Lambda, 2 Lambda and 8 Lambda. The two 2 Lambda directions are coordinate changes (gauge). K is the only
  direction that is not gauge, so its eigenvalue is 8 Lambda.
- **Why it is pure gauge at Lambda = 0.** The three 1-forms in K have curls proportional to Lambda. At Lambda = 0 they
  are gradients, so K = L_X g with an explicit X. This X reproduces RESULT-K's Kerr formula exactly. For Lambda != 0 the
  leftover curl is exactly 3 Lambda *(A ^ B). This is RESULT-K's "-3 Lambda vol" obstruction, explained in one line.

Magic-trick line: two commuting symmetries, one cubic formula, and a three-line calculation turns the formula into a
gravitational-wave mode on every Einstein 4-space. At Lambda = 0 the same three lines show it is a coordinate illusion.

## Scorecard

| item | verdict | one line |
|---|---|---|
| (1) hand proof, Riemannian | **PROVED (by hand, unrefereed)** | Route L below; every step is index algebra or a cited STANDARD fact; each lemma is also machine-checked |
| (1) any signature (Lorentzian, neutral) | **PROVED (by hand, unrefereed)** | the differential steps are signature-free; the two algebraic facts transfer by a polynomial-identity argument (and are machine-checked in Lorentzian frames) |
| (1) non-commuting Killing fields | **FAILS** (counterexample) | the proof uses [A,B] = 0 in 4 places; the pointwise identity fails without it (C2 control) and K fails on S^4 (RESULT-S6 t12) |
| (1) other dimensions | **OPEN** | i_V *dW is a 1-form only in n = 4; the two algebraic facts are quaternionic (Lambda^+ / Lambda^-); Lemma L itself holds in every dimension |
| (2) why 8 Lambda | **EXPLAINED** | mod gauge, Delta_L on span{A.omega_AB, A.omega_BA, B.omega_AA} has eigenvalues 2, 2, 8 (x Lambda); 2 Lambda = the gauge directions |
| (3) gauge at Lambda = 0 | **PROVED** | K = L_X g - (3 kappa/4) g, X = phi A + psi B, d phi = (omega_AB - 2 omega_BA)/2, d psi = omega_AA/2; kappa = 0 whenever the torus has a fixed axis |
| (3) the -3 Lambda vol obstruction | **PROVED** | d(omega_AB - 2 omega_BA) = 6 Lambda *(A ^ B); on Kerr-dS, *(A ^ B) = vol dr ^ dx (machine) |
| (4) machine checks | **ALL PASS, controls fire** | C1-C6 below, exact symbolic; one independent pointwise route (Route R) cross-checks the theorem |

## 0. Conventions (exactly those of `v7_symmetry/seatK/rfeng.py`, lines 1-10 and 182-280)

- Riemann: [nabla_c, nabla_d] V^a = R^a_bcd V^b, R_abcd = g_ae R^e_bcd, Ric_bd = R^a_bad. Einstein: Ric = Lambda g.
- Forms: (dw)_ab = nabla_a w_b - nabla_b w_a. (*F)_ab = (1/2) eps_abcd F^cd with eps_abcd = vol [abcd], vol = sqrt|det g|,
  [0123] = +1. (i_V F)_b = V^a F_ab. For a 3-form, (i_V beta)_ab = V^e beta_eab.
- Symmetric product: u.v = (u (x) v + v (x) u)/2. tf h = h - (1/4)(tr h) g.
- Matrix product of 2-tensors: (XY)_ab = X_a^c Y_cb. Anticommutator {X, Y} = XY + YX. Inner product <X, Y> = X_ab Y^ab.
- Delta_L h = nabla*nabla h + Ric.h + h.Ric - 2 Rcirc h, with nabla*nabla = -nabla^c nabla_c and (Rcirc h)_ab = R_acbd h^cd.
  On Einstein metrics Delta_L h = -nabla^2 h - 2 Rcirc h + 2 Lambda h. This is the engine's `lich_residual` with
  mu = -2 Lambda. So Delta_L K = 8 Lambda K is the engine's test -nabla^2 K - 2 Rcirc K - 6 Lambda K = 0.
- Hodge Laplacian on 1-forms: Delta_H = d delta + delta d, with delta w = -nabla^a w_a and (delta F)_b = -nabla^a F_ab.
- delta* w = sym nabla w, so (L_Y g) = 2 delta*(Y-flat).
- For a Killing field V: P^V_ab := nabla_a V_b, which is antisymmetric. Then dV = 2 P^V.
- Shorthand (all 1-forms): omega_VW := i_V *dW, theta_VW := *(V ^ W), sigma_VW := 2 <P^V, *P^W>, kappa := (*dA)(A, B).

Then K = tf S', where

    S' = A.omega_AB - 2 A.omega_BA + B.omega_AA.

## 1. Ingredients

STANDARD facts, cited but not re-opened:
- (S1) Killing transport. nabla_c P_ab = R_dcab V^d. Derived in the scratch work from the Killing equation and the first
  Bianchi identity (the cyclic trick). Machine-checked as (KT) in C1.
- (S2) nabla^c nabla_c V_a = -Ric_ab V^b = -Lambda V_a. This is the trace of (S1).
- (S3) Bochner formula on 1-forms: Delta_H w = -nabla^c nabla_c w + Ric(w). Valid in any signature.
- (S4) Cartan's formula L_V = d i_V + i_V d, and L_V commutes with d.
  - For V Killing, L_V also commutes with *, because L_V g = 0 and L_V eps = (div V) eps = 0.
  - For V Killing, L_V (W-flat) = ([V,W])-flat.
- (S5) Schouten identity in dimension 4: antisymmetrising over 5 indices gives zero, so g_f[e eps_abcd] = 0. Valid in any signature.
- (S6) The Riemannian 4D splitting Lambda^2 = Lambda^+ (+) Lambda^- into the +1/-1 eigenspaces of * (** = 1 on 2-forms). Two facts follow:
  - (F1) If X and Y are both in Lambda^+, or both in Lambda^-, then XY + YX = -(1/2) <X,Y> g.
  - (F2) Elements of Lambda^+ commute with elements of Lambda^-.
  - These are the quaternion relations of so(4) = so(3) + so(3). Machine-checked symbolically in C4.

### Lemma 1 (twist calculus). For Killing V, W with [V, W] = 0 on an Einstein 4-manifold:

    (D1)  d omega_VW = 2 Lambda theta_VW,
    (D2)  delta omega_VW = sigma_VW  (symmetric in V, W),     delta theta_VW = omega_VW - omega_WV,
    (D3)  Delta_H omega_VW = d sigma_VW + 2 Lambda (omega_VW - omega_WV).

*Proof.*

(D1)
- Put G = *dW. By (S4), d omega_VW = d i_V G = L_V G - i_V dG.
- L_V G = * d L_V W-flat = * d [V,W]-flat = 0. **[A,B] = 0 is used here.**
- Contract (S5) with nabla^f F^cd, where F = dW. The last two terms of the expansion are equal, which gives
  (d*F)_eab = eps_abed nabla_c F^cd.
- Here nabla_c F^cd = 2 nabla_c nabla^c W^d = -2 Lambda W^d by (S2). **Einstein is used here.**
- So (dG)_eab = -2 Lambda eps_eabd W^d.
- Therefore (d omega)_ab = 2 Lambda eps_abed V^e W^d = 2 Lambda (theta_VW)_ab, since theta_ab = eps_abcd V^c W^d.

(D2)
- omega_b = V^a eps_abcd P^W cd. Then nabla^b omega_b = P^V ba eps_abcd P^W cd + V^a eps_abcd nabla^b P^W cd.
- The second term is eps_abcd R_f^bcd W^f, which is 0 by the first Bianchi identity.
- The first term is -2 <P^V, *P^W>. So delta omega = sigma.
- sigma is symmetric because <X, *Y> = (1/2) eps_abcd X^ab Y^cd.
- For theta: -nabla^a theta_ab = -eps_abcd (P^V ac W^d + V^c P^W ad).
- The even relabelling eps_abcd = eps_cbda gives -eps_abcd V^c P^W ad = omega_VW,b. The other term gives -omega_WV,b in the same way.

(D3)
- Delta_H = d delta + delta d. Use (D2), then (D1), then (D2) again. QED.

All steps are index identities that use eps exactly once, so they hold in every signature. Machine-checked: C5 (D1, D2, D3)
on Lorentzian Kerr-dS (M, a, Lambda symbolic), on the Riemannian Plebanski / Kerr-NUT-(A)dS family (m, n, k, Lambda
symbolic) with two different commuting pairs, and on Kerr. The control with the wrong sign (-2 Lambda) fails.

### Lemma 2 (trace constant). kappa = (*dA)(A,B) is locally constant and tr S' = 3 kappa.

*Proof.*
- kappa = omega_AA(B), so d kappa = d i_B omega_AA = L_B omega_AA - i_B d omega_AA.
- L_B omega_AA = 0, because B is Killing and commutes with A. **[A,B] = 0 is used here.**
- d omega_AA = 2 Lambda *(A ^ A) = 0 by (D1).
- tr(U.w) = w(U), and omega_AB(A) = 0, omega_BA(A) = -kappa, omega_AA(B) = kappa. So tr S' = 0 + 2 kappa + kappa = 3 kappa. QED.

Remark: if A ^ B = 0 at some point (a fixed axis of the torus action, a bolt or a nut), then kappa = 0. All test metrics
have kappa = 0 (C5, KC).

So K = S' - (3 kappa/4) g. Since Delta_L g = 0 on Einstein metrics (-nabla^2 g = 0, Rcirc g = Ric = Lambda g), we get
**Delta_L K = Delta_L S'**.

### Lemma 3 (Leibniz formula; any dimension, any signature). For U Killing, w ANY 1-form, Ric = Lambda g:

    Delta_L (U.w) = U.(Delta_H w + 2 Lambda w)  +  {dw, P^U}  -  L_{nabla_w U} g,         (nabla_w U)_b = w^a P^U_ab.

*Proof.*
- Leibniz: -nabla^2 (U.w) = (-nabla^2 U).w + U.(-nabla^2 w) - 2 nabla_c U . nabla^c w.
- By (S2), -nabla^2 U = Lambda U. By (S3), -nabla^2 w = Delta_H w - Lambda w.
- So Delta_L (U.w) = U.Delta_H w + 2 Lambda U.w + I, with I = -2 nabla_c U . nabla^c w - 2 Rcirc(U.w).
- By (S1) and R_acbd = R_cadb: R_acbd U^c w^d = w^d nabla_a P^U_db = nabla_a (nabla_w U)_b - (nabla_a w^d) P^U_db.
  So Rcirc(U.w) is the symmetrisation of this tensor.
- Write nabla w = s + (1/2) dw, with s symmetric. Then
  I = -2 delta*(nabla_w U) + 2 sym[ s P + P s ] + sym[ dw P + P dw ].
- sP + Ps is antisymmetric (s symmetric, P antisymmetric), so its symmetric part vanishes.
- dw P + P dw is already symmetric (both factors antisymmetric).
- Finally -2 delta* Y-flat = -L_Y g. QED.

Machine-checked in C5 (LL) with an arbitrary rational 1-form w on all four metrics. The control with the wrong sign of
L_X g fails in all 10 components.

### Lemma 4 (two pointwise algebraic identities; 4D)

    (I)  A.omega_BA - B.omega_AA + {theta_AB, P^A} = -kappa g
    (Z)  Z' := (1/2) sigma_AA B - (1/2) sigma_AB A - nabla_{omega_AB} A + 2 nabla_{omega_BA} A - nabla_{omega_AA} B = 0

Both hold for arbitrary vectors A, B and arbitrary 2-forms P^A, P^B. No constraint is needed.

*Proof, Riemannian.* Write Q = *P.

Two elementary facts:
- For 1-forms u, v and any 2-form Y, expanding the matrix products gives {u ^ v, Y} = 2 (u.i_v Y - v.i_u Y).
- (i_{i_V Q} P)_b = V^c Q_c^a P_ab = i_V (QP).

Proof of (I):
- Since omega_BA = 2 i_B Q^A and omega_AA = 2 i_A Q^A, the first two terms equal {A ^ B, *P^A}.
- Put X = A ^ B and Y = P^A, so theta = *X. The left side is {X, *Y} + {*X, Y}.
- Split X = X+ + X- and Y = Y+ + Y-. In the expansion every mixed term (one factor in Lambda^+, one in Lambda^-) appears
  twice with opposite signs. What remains is 2{X+, Y+} - 2{X-, Y-}.
- By (F1) that equals -(<X+,Y+> - <X-,Y->) g = -<X, *Y> g.
- <A ^ B, *P^A> = 2 (*P^A)(A,B) = kappa.

Proof of (Z):
- nabla_{omega_BA} A = 2 i_B (Q^A P^A).
  - Q^A P^A = (P+ - P-)(P+ + P-) = P+P+ - P-P- by (F2).
  - By (F1), P+P+ - P-P- = -(1/4) <P^A, Q^A> g.
  - So nabla_{omega_BA} A = -(1/2) <P^A, Q^A> B.
- Hence Z' = -<P^A, Q^B> A - 2 i_A (Q^B P^A + Q^A P^B).
- Q^B P^A + Q^A P^B = *Y X + *X Y, with X = P^A and Y = P^B.
  - By (F2) this equals {X+, Y+} - {X-, Y-}.
  - By (F1) that equals -(1/2) <X, *Y> g = -(1/2) <P^A, Q^B> g.
- So the second term of Z' is +<P^A, Q^B> A, and Z' = 0. QED (Riemannian).

*Any signature.*
- Both identities are linear in eps = s [abcd], with g^-1 entering rationally.
- In an oriented orthonormal frame they hold (above). By tensoriality they then hold for every positive-definite g,
  with s = sqrt det g.
- Write each identity as s * C(g, A, B, P^A, P^B) = 0. Then the rational function C vanishes on an open set of
  matrices g, so C vanishes identically.
- So (I) and (Z) hold for every non-degenerate g and every value of s, in particular Lorentzian and neutral signature.

Machine-checked in C4 with all of A, B, P^A, P^B symbolic and s free, for g = delta, g = eta, a random non-diagonal
Lorentzian g and a random non-diagonal Riemannian g. The controls fire: the opposite sign of the anticommutator, and
coefficient 1 instead of 2 in (Z).

## 2. The theorem (T1)

**Theorem.**
- Hypotheses: (M^4, g) satisfies Ric = Lambda g, in any signature and with any sign of Lambda. A and B are Killing fields
  with [A, B] = 0.
- Conclusion: K(A;B) is trace-free, divergence-free, and Delta_L K = 8 Lambda K.

*Proof.* Trace-free holds by construction.

**Divergence.**
- For U Killing and any 1-form w: div(U.w) = (1/2)(nabla_U w + nabla_w U + (div w) U).
- nabla_U w = L_U w + nabla_w U.
- For our w = omega_VW, two simplifications hold:
  - L_U omega_VW = i_[U,V] *dW + i_V * d [U,W]-flat = 0. **[A,B] = 0 is used here.**
  - div omega = -sigma by (D2).
- So div S' = sum_i c_i (nabla_{w_i} U_i - (1/2) sigma_i U_i) = -Z'. Here c = (1, -2, 1) and sigma_AB = sigma_BA is used.
- div K = div S' - (1/4) d(tr S') = -Z' (Lemma 2), and this is 0 by (Z).

**Eigenvalue.**
- Apply Lemma 3 to the three terms of S'. Use (D3) for Delta_H omega, and (D1) for d omega:
  d omega_AB = 2 Lambda theta, d omega_BA = -2 Lambda theta, d omega_AA = 0, with theta = theta_AB.

      Delta_L S' = A.[d sigma_AB + 2Lambda(2 omega_AB - omega_BA)] - 2 A.[d sigma_BA + 2Lambda(2 omega_BA - omega_AB)]
                   + B.[d sigma_AA + 2Lambda omega_AA] + 6 Lambda {theta, P^A} - L_Z g,
      Z = nabla_{omega_AB} A - 2 nabla_{omega_BA} A + nabla_{omega_AA} B.

- The sigma terms are gauge, because U.df = (1/2) L_{fU} g for U Killing. Since sigma_AB = sigma_BA:
  A.d sigma_AB - 2 A.d sigma_BA + B.d sigma_AA = L_{(sigma_AA B - sigma_AB A)/2} g.
- So the total gauge vector is exactly Z'.
- Collect the Lambda terms. 2 Lambda (2 omega_AB - omega_BA) - 4 Lambda (2 omega_BA - omega_AB) = 8 Lambda omega_AB - 10 Lambda omega_BA.
- Comparing with 8 Lambda S' gives

      Delta_L S' - 8 Lambda S' = 6 Lambda [ A.omega_BA - B.omega_AA + {theta, P^A} ] + L_{Z'} g = -6 Lambda kappa g

  by (I) and (Z).
- Therefore Delta_L K = Delta_L S' = 8 Lambda S' - 6 Lambda kappa g = 8 Lambda (K + (3/4) kappa g) - 6 Lambda kappa g = 8 Lambda K. QED.

**Where each hypothesis enters.**
- **Einstein:** (S2) (Ric V = Lambda V); (S3) and Lemma 3 (Ric w = Lambda w for an arbitrary w, Ric.h = Lambda h);
  (D1) (nabla_c dW^cd = -2 Lambda W^d); Delta_L g = 0. No other curvature is used. In particular the Weyl tensor never appears.
- **Dimension 4:** in the definition (i_V *dW is a 1-form), in (S5) inside (D1), and in (F1)/(F2) inside Lemma 4.
  Lemma 3 holds in any dimension.
- **[A,B] = 0:** L_V *dW = 0 in (D1); L_B omega_AA = 0 in Lemma 2; L_U omega_VW = 0 in the divergence. (I) and (Z)
  themselves need no constraint.
- **Non-commuting pairs:** every one of those three places acquires terms in [A,B], and the conclusion fails. Evidence:
  - C2 control: with random non-commuting Killing data at a point, all residual components are nonzero.
  - RESULT-S6 S3: K(Z1; Z0) with [Z1, Z0] != 0 fails on S^4.
  - Not explored: whether a corrected formula exists for non-abelian pairs. T2's "partners" may live there.
- **Other dimensions (OPEN):**
  - Lemma 3 and the computation pattern survive in every dimension.
  - In n dimensions the natural analogue contracts *dW with n-3 commuting Killing fields to get a 1-form.
  - (I) and (Z) use the quaternionic structure of Lambda^2(R^4), so no claim is made. Untested.

## 3. Why 8 Lambda (structure)

Let e1 = A.omega_AB, e2 = A.omega_BA, e3 = B.omega_AA. Lemma 3, (D1)-(D3) and (I) show that, modulo gauge (L_Y g) and
multiples of g, Delta_L maps span{e1, e2, e3} to itself. The matrix (columns = images, units of Lambda) is

    e1 -> 4 e1 - 4 e2 + 2 e3,   e2 -> -2 e1 + 6 e2 - 2 e3,   e3 -> 2 e3.

Its eigenvalues are 2, 2, 8.
- The two 2 Lambda eigenvectors are e1 + e2 = A.(omega_AB + omega_BA) and e3 = B.omega_AA.
  - omega_AB + omega_BA and omega_AA are closed for every Lambda by (D1).
  - So locally both are Lie derivatives: (1/2) L_{phi A} g and (1/2) L_{psi B} g.
- 2 Lambda is the eigenvalue of L_Y g whenever Delta_H Y = 2 Lambda Y (Killing level). This is the "2E" sequence of
  Schwahn-Semmelmann 2507.18463 Thm 2.21, as quoted in PRIOR-ART-S6 (OPENED there; not re-opened here).
- The unique non-gauge eigenvector is e1 - 2 e2 + e3 = S', eigenvalue 8 Lambda. That is K.
- Breakdown of the 8:
  - The Killing factor contributes 2 Lambda (Delta_H U = 2 Lambda U).
  - The twist factors contribute 0 or 4 Lambda (the matrix 2 Lambda [[1,-1],[-1,1]] on (omega_AB, omega_BA)).
  - The curl-twist coupling {d omega, P^U} contributes 6 Lambda {theta, P^A}. By (I) this equals 6 Lambda (e3 - e2).
- The theorem upgrades "mod gauge" to an exact statement, because the gauge vector Z' vanishes identically (Lemma 4 (Z)).
- Consistency on S^4 (INFERRED, my arithmetic):
  - Delta_L acts as the SO(5) Casimir <lambda, lambda + 2 rho>, with rho = (3/2, 1/2) (STANDARD, not opened).
  - Killing fields, lambda = (1,1): 6 = 2 Lambda (Lambda = 3).
  - Killing tensors, (2,2): 16 = 16 Lambda/3, i.e. the mu = 10 Lambda/3 level.
  - Young (3,2): 24 = 8 Lambda. This matches PRIOR-ART-S6's identification of the 8 Lambda eigenspace with Boucetta's
    k = 3 TT space (105 = dim (3,2)).
  - So on S^4, K is a cubic-in-Killing representative of the (3,2) irrep.

## 4. Gauge at Lambda = 0, and the obstruction

By Lemma 2: K = A.alpha + B.beta - (3 kappa/4) g, with alpha = omega_AB - 2 omega_BA and beta = omega_AA. By (D1):

    d alpha = 6 Lambda *(A ^ B),     d beta = 0,     d(omega_AB + omega_BA) = 0.

**Lambda = 0.**
- alpha and beta are closed. On any simply connected region put d phi = alpha/2 and d psi = beta/2.
- U.df = (1/2) L_{fU} g, so

      K = L_X g - (3 kappa/4) g,      X = phi A + psi B.

- If the torus has a fixed axis anywhere, then kappa = 0 and K is pure gauge.
- If kappa != 0 (no axis), K is gauge plus a constant rescaling of g, which is still a trivial deformation of a Ricci-flat metric.
- This generalises RESULT-K to every Ricci-flat 4-metric with two commuting Killing fields.
  - C6 check: RESULT-K's explicit Kerr X = F d_t + G d_phi satisfies exactly d(coef of A) = alpha/2 and d(coef of B) = beta/2,
    for both orderings, M and a symbolic.
  - The decomposition K = A.alpha + B.beta - (3 kappa/4) g holds exactly on Kerr and on Kerr-dS.

**Lambda != 0.**
- d(omega_AB + omega_BA) = 0 and d omega_AA = 0 still hold. So

      K = L_{X_Lambda} g + (3/2) A.nu - (3 kappa/4) g,   nu = omega_AB - omega_BA,  d nu = 4 Lambda *(A ^ B),
      X_Lambda = -(1/4) phi_+ A + (1/2) psi B,  d phi_+ = omega_AB + omega_BA.

  The part that cannot be removed this way is (3/2) tf(A.nu), whose curl is proportional to Lambda.
- RESULT-K's test integrates dF = alpha/2 (coefficient of d_t). Its curl is d(alpha/2) = 3 Lambda *(A ^ B).
  - On Kerr-dS, *(A ^ B)_rx = vol, exactly (C5 prints theta_rx/vol = 1). So (d dF)_rx = +3 Lambda vol.
  - RESULT-K printed "curl dF" = d_x dF_r - d_r dF_x = -(d dF)_rx = -3 Lambda vol. The two agree, and the opposite
    sign for the reversed ordering is theta_BA = -theta_AB.
- Not proved here: that K is not pure gauge locally for Lambda != 0 on a general metric. Two partial results exist.
  - RESULT-K proved it on Kerr-dS within the parity class.
  - On closed manifolds it follows from 8 Lambda != 2 Lambda (PRIOR-ART-S6, via 2507.18463 Thm 2.21 / Cor. 2.22, OPENED there).

## 5. Machine checks (separate from the proof)

The scripts are in `proofK/`.
- Metrics:
  - `metrics.py`.
  - The Riemannian Plebanski form was found by `pleb_search.py` (`pleb_search.log`) and stored in `pleb_form.py`:
    g = rho2/P dp^2 + rho2/Q dq^2 + Q/rho2 (dtau + p^2 dsig)^2 + P/rho2 (dtau + q^2 dsig)^2, rho2 = q^2 - p^2,
    P = k + 2np + p^2 + Lambda p^4/3, Q = -k + 2mq - q^2 - Lambda q^4/3.
  - Ric = Lambda g is verified exactly in every run.
- All metric checks are exact rational-function identities in the symbolic parameters, using the seatK flint engine.
- Caveat on genericity: the test metrics are type D (orthogonally transitive, kappa = 0). Generic curvature and generic
  kappa are covered by the pointwise checks C2 and C4.

| check | what | result | controls |
|---|---|---|---|
| C1 `c1_reduction.py` | Route R reduction (Lemma R, below): pointwise formula for -nabla^2 T - 2 Rcirc T and div T, for each of the 8 single tensors T(U;V,W), against the engine's direct computation | **0 mismatches**: Kerr-dS (M, a, Lambda symbolic), Plebanski (m, n, k, Lambda symbolic), Plebanski with the pair (d_t + 2 d_phi, d_phi - 3/5 d_t); (KT) Killing transport holds | non-Einstein deformed Plebanski: **32 mismatches** (fires) |
| C2 `c2_algebraic.py` | Route R pointwise identity: random exact data (4 seeds) and **fully symbolic** (16 free symbols after solving C1, C2) | **Delta_L K - 8 Lambda K = 0, div K = 0, identically** | mu = 5 Lambda fails (9-10 comps); non-commuting data fails; dropping C2 fails |
| C3 `c3_structure.py` | with C1 only, the residual depends on the Weyl tensor only through W(A ^ B) | holds (3 seeds, 4-dim kernel) | a direction outside the kernel changes E |
| C4 `c4_handlemmas.py` | Lemma 4 (I), (Z), with all variables symbolic and eps = s [abcd], s free; also (F1), (F2) | **true** for delta, eta, random Lorentzian g, random Riemannian g; c = -kappa | anticommutator sign flipped: fails; coefficient 2 -> 1 in Z': fails |
| C5 `c5_kinematics.py` | (D1), (D2), (D3), Lemma 3 (arbitrary w), Lemma 2, and the full theorem | **all true** on Kerr-dS, Plebanski x2, Kerr | D1 with -2 Lambda fails when Lambda != 0; Lemma 3 with +L_X g fails (10 comps) |
| C6 `c6_gauge.py` | Section 4: decomposition, d alpha = 6 Lambda theta, RESULT-K's X | **all true** (Kerr both orderings; Kerr-dS) | - |

### Route R (independent cross-check, computer-assisted)

**Lemma R (reduction, hand-derived).** Use (S1), (S2), and nabla^c nabla_c P_ab = -R_abcd P^cd. The last needs
nabla^c R_dcab = 0, the contracted Bianchi identity on Einstein metrics. With these, -nabla^2 T - 2 Rcirc T and div T for
T(U;V,W) = U.i_V *P^W become pointwise polynomials in (g, eps, R, U, V, W, P^U, P^V, P^W). The formulas are coded in
`kalg.py`.

**Lemma A.** At a point, commuting Killing data must satisfy two constraints:
- (C1) i_A P^B = i_B P^A, which is [A,B] = 0 at the point.
- (C2) [P^A, P^B]_cb = R_cbad A^a B^d, which is nabla [A,B] = 0 at the point.
  - Proof of (C2): differentiate C_b = A^a P^B_ab - B^a P^A_ab using (S1) and the first Bianchi identity.
  - A Killing field vanishes iff its value and its P vanish at one point (STANDARD), so C1 + C2 is equivalent to [A,B] = 0.

Then Delta_L K - 8 Lambda K = 0 and div K = 0 hold as a polynomial identity. This was proved by exact sympy expansion in an
SO(4)-adapted Riemannian frame (A = a e0, B = b1 e0 + b2 e1, valid wherever A ^ B != 0), with C1 and C2 solved exactly.

Lessons from Route R:
- C1 alone is **not** enough pointwise. C2 is needed, which shows why the hand proof must use L_U = 0 statements and not
  just the value of [A,B].
- The Weyl tensor enters the naive residual only through W(A ^ B), the C2 combination (C3).
- Route R is a computer-assisted proof for Riemannian signature at points where A ^ B != 0. It is superseded by Route L,
  which needs no frame and no generic-point assumption, but it is an independent confirmation.

## 6. What is proved, and the gaps

- **Proved (one seat, unrefereed):** T1 on every Einstein 4-manifold, in any signature and with any sign of Lambda, for
  commuting Killing fields. Also proved: the Lambda = 0 gauge formula (with the kappa caveat) and the 3 Lambda *(A ^ B) curl obstruction.
- **Gaps / to referee:**
  1. Signs and normalisations in Lemma 3 and (D1)-(D3) were derived by hand and confirmed by machine. A referee should
     redo the sign of (S5) contracted in (D1), and the relabelling eps_abcd = eps_cbda in (D2).
  2. Lemma 4 for non-Riemannian signatures rests on the polynomial-identity transfer, plus direct symbolic checks in
     Lorentzian frames. A purely hand proof in Lorentzian (complex Lambda^+/-) is not written.
  3. Locally "not pure gauge" for Lambda != 0 is not proved in general (see Section 4).
  4. Other dimensions and non-commuting pairs: open / failing as stated.
- **Prior art:** PRIOR-ART-S6 found the identity OPEN at its search floor (2026-11-06). Lemma 3, and the reduction of T1
  to (I) and (Z), were not searched separately.
  - Lemma 3 is the kind of Leibniz/Weitzenboeck formula that may well be classical.
  - Suggested search terms: "Lichnerowicz Laplacian" "Killing" product formula; Delta_L(X (.) alpha).
- **Gear for the next fights:**
  - Lemma 3 holds in any dimension, for any Killing U and any 1-form w.
  - The 3x3 "mod gauge" matrix method is a recipe for finding exact eigentensors built from symmetries. It may help with
    T2: try the same method with non-abelian pairs, or with Killing-Yano forms on the type D metrics.
