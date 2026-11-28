# PROOF-P: the su(2) partner modes. Every Killing triple gives an 8 Lambda mode; the su(2) quintuplet needs no correction

**Status: PROOF DRAFT, one seat, unrefereed.** (Proof seat, Boss 4, 2026-11-07.)
Check scripts, logs and hashes are in `v15_partners/proofP/` (`SHA256SUMS.txt`). Every Python run went through memcap
(largest peak 0.07 GB). Seat U's engine was copied byte-for-byte, not edited: `engine/{ujet,geoms,p2core,bix_series,p3_run}.py`
have exactly the hashes in `SEALS-P3.txt` (checked, `SHA256SUMS.txt`).

## In plain words

Seat U found that a formula built from three non-commuting symmetries (an su(2)) gives exact gravitational-wave-type modes
(Delta_L = 8 Lambda) on every Einstein 4-space tested. This file proves it by hand, and finds the general rule behind it.
- **The su(2) formula is a sum of PROOF-K's formula.** Each component P^{fg} is a sum of copies of the commuting-case formula
  K, with the pair of symmetries replaced by the two su(2) fields "dual" to f. The epsilon and the 1/2 in the formula do
  exactly that and nothing else. (The 1/2 is the only value that removes a stray term.)
- **What breaks when symmetries don't commute is one clean term.** For ANY three symmetries Z, K1, K2, the K-type tensor
  H(Z;K1,K2) misses the eigen-equation by a single algebraic expression Phi, built from brackets of the symmetries. Nothing
  else goes wrong: no curvature, no gauge vector.
- **For su(2), Phi points in the "spin-1" direction only.** So the symmetric (spin-2, five components) part has Phi = 0, and it
  is an exact mode. That is Claim A. The antisymmetric (spin-1) part and the trace (spin-0) part do get hit.
- **Phi itself is fixable.** The quadratic tensors beta(U,V) = tf{*dU, dV} (up to factors) are exact Delta_L eigentensors with
  eigenvalue 4 Lambda for ANY two symmetries. Subtracting Phi/(2 Lambda) turns every H(Z;K1,K2) into an exact 8 Lambda TT mode.
  Claim B (the u(2) partner with the central field xi) is exactly this corrected tensor for the triple (xi; Z1, Z2). This also
  explains why seat P's partner formula has a coefficient that is really c/(2 Lambda), not a pure number.
- **Gauge.** For Lambda != 0 none of these modes is a coordinate change (REFEREE-K2's lemma), wherever they are nonzero. For
  Lambda = 0 the su(2) quintuplet is NOT a coordinate change on flat R^4 (its linearised curvature is nonzero), unlike K,
  which is pure gauge at Lambda = 0. So the non-abelian modes are genuinely new physics-type objects even when Lambda = 0.

Magic-trick line: take any three symmetries of an Einstein space, twist them into PROOF-K's cubic formula, subtract one
quadratic correction, and out comes an exact gravitational mode at 8 Lambda; when the three symmetries form an su(2), the
correction vanishes for five of the nine combinations by pure group theory.

## Scorecard

| item | verdict | one line |
|---|---|---|
| Lemma 1' (twist calculus, non-commuting) | **PROVED** (hand) + machine | d omega_VW = 2 Lambda theta_VW + *d[V,W]; delta omega_VW = sigma_VW, delta theta, Delta_H omega unchanged |
| Theorem A' (any three Killing fields) | **PROVED** (hand) + machine | (Delta_L - 8 Lambda) tf H = -2 Phi_beta, div tf H = Phi_alpha / 4, exactly |
| Claim A (su(2) quintuplet S^{fg}) | **PROVED** (hand, any signature) + machine on 8 su(2) metrics | P^{fg} = M^{fg}/4 + (1/2) delta_fg N; Phi of M^{fg} is antisymmetric in (f,g) |
| why the eps and the 1/2 | **EXPLAINED** | eps = "dual pair"; 1/2 kills the bare Z_g.tau_f term (coefficient 1 + 2 beta) |
| why only spin 2 survives | **EXPLAINED** | spin 1: Phi = 12 c eps_fag betahat_a != 0; spin 0: N lies outside the H-span (gauge vector != 0) |
| Lemma B (beta(U,V), any two Killing fields) | **PROVED** (hand, Riemannian; transfer to any signature) + machine | Delta_L beta = 4 Lambda beta, div beta = (Lambda/2)(omega_UV - omega_VU) |
| Theorem C (every Killing triple, Lambda != 0) | **PROVED** + machine (incl. generic so(5) triples on S^4) | Hhat = tf H - Phi_beta/(2 Lambda) is TT, Delta_L Hhat = 8 Lambda Hhat |
| Claim B (u(2) partner P1 + su(2) triplet) | **PROVED** + machine | P1 = Hhat(xi; Z1, Z2); coefficient of the quadratic term is c/(2 Lambda) (= -1 only when c = -2, Lambda = 1) |
| spin-1 su(2) modes with correction | **PROVED** (corollary of Thm C) + machine | tf M^{[fg]} - (6c/Lambda) eps_fag betahat_a are also exact 8 Lambda TT modes |
| why 8 Lambda | **EXPLAINED** | bookkeeping matrix on the 27 tensors Z_i.omega_jk: eigenvalues 8 (x8, = the H-span) and 2 (x19); H/beta system triangular, 8 vs 4 |
| Lambda != 0: not gauge | **PROVED** where the mode is not identically zero | REFEREE-K2 no-gauge lemma + real-analyticity; non-vanishing only machine-checked |
| Lambda = 0: Claim A gauge? | **NOT GAUGE on flat R^4** (machine, exact jets) | linearised Riemann of S^{fg} != 0; control K (commuting pair) gives 0 |
| Lambda = 0, curved Ricci-flat | **OPEN** | eigen-equation holds (machine, Taub-NUT-type member); gauge status not decided |
| machine checks | **ALL PASS, controls fire** | C1 exact algebra (3 signatures); C2 jets on 10 metrics incl. Lambda < 0 Riemannian, Lorentzian, Ricci-flat, flat |

## 0. Conventions and sources

Exactly PROOF-K Sec 0 (OPENED, `v14_hidden/PROOF-K.md` lines 39-56) = seat U's `ujet.py` docstring (OPENED, lines 7-11):
- [nabla_c, nabla_d] V^a = R^a_bcd V^b, Ric_bd = R^a_bad, Ric = Lambda g. (dw)_ab = nabla_a w_b - nabla_b w_a.
- eps_abcd = s [abcd], s = sqrt|det g|, [0123] = +1. (*F)_ab = (1/2) eps_abcd F^cd. (i_V F)_b = V^a F_ab.
- u.v = (u v + v u)/2. tf h = h - (1/4)(tr h) g. (XY)_ab = X_a^c Y_cb, {X,Y} = XY + YX, <X,Y> = X_ab Y^ab.
- Delta_L h = -nabla^2 h - 2 Rcirc h + 2 Lambda h, (Rcirc h)_ab = R_acbd h^cd. Delta_H = d delta + delta d, delta w = -nabla^a w_a,
  (delta F)_b = -nabla^a F_ab.
- Killing V: P^V_ab = nabla_a V_b, dV = 2 P^V, Q^V := *P^V. (nabla_w U)_b := w^a P^U_ab. L_Y g = 2 sym nabla Y.
- omega_VW := i_V *dW = 2 i_V Q^W, theta_VW := (eps_abcd V^c W^d), sigma_VW := 2 <P^V, Q^W>, alpha(V,W) := omega_VW - omega_WV,
  beta(V,W) := tf{Q^V, P^W}, R(F)_ab := (1/2) R_abcd F^cd (curvature operator).
- su(2): [Z_a, Z_b] = c eps_abc Z_c, eps_012 = +1, c != 0 any real number. Seat U normalises to c = -2 (cand.py convention,
  `geoms.py` lines 4-7, OPENED); every statement below is written for general c and checked at c = -2.
- The claim's tensors: P^{fg} = sum_{b,c} eps_fbc [Z_g . omega_bc - (1/2) Z_b . omega_gc] (then tf; omega_bc := omega_{Z_b Z_c}),
  S^{fg} = its symmetric trace-free part in (f,g). This is exactly `p2core.py` A^{fg} - (1/2) B^{fg} (OPENED, lines 4-7).

New notation of this file. For any three Killing fields Z, K1, K2 (no relation assumed):

    H(Z;K1,K2) := Z.(omega_{K1K2} - omega_{K2K1}) + K2.omega_{K1 Z} - K1.omega_{K2 Z}                         (0.1)

This is PROOF-H's S(Z) for n = 4 (OPENED, PROOF-H.md lines 64-77) with Z no longer required to lie in span(K1,K2), and with
non-commuting fields allowed. It is linear in Z and antisymmetric in (K1,K2). PROOF-H's n = 4 reduction (OPENED, lines 74-77)
gives H(A;A,B) = S'(A;B), the numerator of PROOF-K's K(A;B). For an antisymmetric bilinear gamma on Killing fields put

    Phi_gamma(Z;K1,K2) := gamma([Z,K1],K2) + gamma(K1,[Z,K2]) + 2 gamma(Z,[K1,K2]).                           (0.2)

Refereed results used (OPENED, with locators):
- PROOF-K Lemma 1 proof (lines 74-100): the derivations of dG = -2 Lambda eps(.,W) for G = *dW, of delta omega = sigma, and of
  delta theta. These steps do NOT use [V,W] = 0; only the line "L_V G = 0" does (line 85).
- PROOF-K Lemma 3 (lines 120-134; accepted REFEREE-K1.md line 40): Delta_L(U.w) = U.(Delta_H w + 2 Lambda w) + {dw, P^U}
  - L_{nabla_w U} g, for ANY Killing U and ANY 1-form w.
- PROOF-H Lemma 4_n for n = 4 (lines 182-237; PROVED per PROOF-H-FIXES.md line 3): (I_4) and (Z_4), for arbitrary vectors and
  arbitrary 2-forms, with no constraint, any signature. In the notation here:
  - (I)  {theta_VW, Y} = W.(2 i_V *Y) - V.(2 i_W *Y) - <theta_VW, Y> g, so {theta_jk, P_i} = Z_k.omega_ji - Z_j.omega_ki - (.) g.
  - (Z)  the gauge vector of H(Z;K1,K2) vanishes (Sec 2, step E3).
- PROOF-K proof of (I) (line 154-158): {X, *Y} + {*X, Y} = -<X, *Y> g for any two 2-forms ("Lemma Q"), any signature by
  the transfer argument (lines 171-177).
- PROOF-K Lemma R (line 321): nabla^c nabla_c P_ab = -R_abcd P^cd on Einstein metrics, i.e. -nabla^2 P = 2 R(P).
- REFEREE-K2.md lines 61-69: the no-gauge lemma for Lambda != 0.

STANDARD facts (not opened):
- (S1) Killing transport nabla_c P_ab = R_dcab V^d; (S2) nabla^a nabla_a V = -Lambda V; Cartan L_V = d i_V + i_V d; for V
  Killing L_V commutes with d and *, and L_V W-flat = [V,W]-flat; brackets of Killing fields are Killing.
- (S8) On Einstein metrics Delta_L (phi g) = (Delta phi) g and tr Delta_L h = Delta tr h, so Delta_L tf = tf Delta_L.
  (One line: nabla g = 0 and Rcirc g = Ric = Lambda g; g^ab R_acbd = Ric_cd.)
- (S9) Riemannian 4D: Lambda^2 = Lambda^+ + Lambda^- (parallel subbundles); X in Lambda^+, Y in Lambda^- commute as matrices
  and XY is symmetric trace-free; (X, Y) -> XY is an isomorphism Lambda^+ (x) Lambda^- -> S^2_0 (PROOF-K F1/F2, line 69-72).
- (S10) Einstein in 4D <=> the curvature operator R commutes with * (Singer-Thorpe); then R = R^+ + R^-, R^+- = W^+- + Lambda/3.
- (S11) Schur's lemma for SO(4) = SU(2)+ x SU(2)-: Lambda^+ = (1,0), Lambda^- = (0,1), S^2_0 = Lambda^+ (x) Lambda^- = (1,1)
  irreducible; Hom_{SO(3)}((2) (x) (1), (1)) is one-dimensional.
- (S12) Einstein metrics are real-analytic in harmonic coordinates (DeTurck-Kazdan), so tensors polynomial in g, Killing
  fields and their derivatives are real-analytic.

## 1. Lemma 1' (twist calculus for non-commuting Killing fields)

For Killing V, W on an Einstein 4-manifold, with Y := [V, W]:

    (D1')  d omega_VW = 2 Lambda theta_VW + *dY            ( = 2 Lambda theta_VW + 2 Q^Y )
    (D2)   delta omega_VW = sigma_VW (symmetric in V,W),   delta theta_VW = omega_VW - omega_WV
    (D3)   Delta_H omega_VW = d sigma_VW + 2 Lambda (omega_VW - omega_WV)              (unchanged)
    (L)    L_U omega_VW = omega_{[U,V] W} + omega_{V [U,W]}   for any Killing U
    (Tr)   d (omega_VW(U)) = L_U omega_VW - 2 Lambda i_U theta_VW - omega_{U Y}

*Proof.*
- (D1'). Put G = *dW. Cartan: d omega_VW = L_V G - i_V dG.
  - L_V G = * d L_V W-flat = * d Y-flat. In PROOF-K this term was 0; here it is *dY.
  - PROOF-K's derivation of dG (line 86-89) does not use commutation: (dG)_eab = -2 Lambda eps_eabd W^d (Einstein via (S2)).
  - So (i_V dG)_ab = -2 Lambda eps_eabd V^e W^d = -2 Lambda eps_abed V^e W^d = -2 Lambda (theta_VW)_ab (cyclic move: even).
  - Hence d omega_VW = *dY + 2 Lambda theta_VW. Y is Killing, so *dY = 2 Q^Y.
- (D2). PROOF-K's proof (lines 92-97) uses only that V and W are Killing, (S1) and the first Bianchi identity.
- (D3). Delta_H omega = d delta omega + delta d omega = d sigma + 2 Lambda delta theta + delta *dY.
  - delta *dY = 0: (delta *F)_b = -(1/2) eps_abcd nabla^a F^cd vanishes for any closed F (nabla_[a F_cd] = 0), and F = dY is closed.
  - So (D3) holds unchanged.
- (L). L_U i_V = i_V L_U + i_{[U,V]}, and L_U *dW = *d [U,W]-flat.
- (Tr). omega_VW(U) = i_U omega_VW. d i_U = L_U - i_U d, then (D1'), and i_U *dY = 2 i_U Q^Y = omega_UY.

Where commutation entered in PROOF-K, it now produces exactly the bracket terms *dY (in D1'), and the right side of (L).
Machine: C2 columns D1', D2s, D2t, D3 on every metric; the control "D1 without *dY" fails (relative residual 1.0).

## 2. Theorem A' (any three Killing fields)

**Theorem A'.** Let (M^4, g) be Einstein (Ric = Lambda g; any signature, any Lambda, connected, oriented) and Z, K1, K2 any
Killing fields. Then

    (Delta_L - 8 Lambda) tf H(Z;K1,K2) = -2 Phi_beta(Z;K1,K2),        div tf H(Z;K1,K2) = (1/4) Phi_alpha(Z;K1,K2),

with Phi from (0.2), alpha(U,V) = omega_UV - omega_VU and beta(U,V) = tf{*P^U, P^V}. Both alpha and beta are antisymmetric
(beta by Lemma Q).

*Proof.* Write H = sum_i c_i U_i . omega_{V_i W_i}: (U, V, W, c) = (Z, K1, K2, 1), (Z, K2, K1, -1), (K2, K1, Z, 1), (K1, K2, Z, -1).
Put Y_i = [V_i, W_i] and theta_i = theta_{V_i W_i}.

**E1 (Lemma 3 per term).** Lemma 3 with w = omega_i, then (D3) and (D1'):

    Delta_L(U_i.omega_i) = U_i.(d sigma_i + 2 Lambda (2 omega_{V_iW_i} - omega_{W_iV_i})) + 2 Lambda {theta_i, P^{U_i}}
                           + 2 {Q^{Y_i}, P^{U_i}} - L_{nabla_{omega_i} U_i} g.

Since U.df = (1/2) L_{fU} g for U Killing, U_i.d sigma_i - L_{nabla_omega U} g = L_{G_i} g, G_i := (1/2) sigma_i U_i - nabla_{omega_i} U_i.

**E2 (the Lambda part is zero modulo g).** Write E(U;V,W) := U.omega_VW. Subtracting 8 Lambda U_i.omega_i and using (I) for
{theta_VW, P^U}, the Lambda part of term i is 2 Lambda F(U_i;V_i,W_i) modulo multiples of g, where

    F(U;V,W) = -2 E(U;V,W) - E(U;W,V) + E(W;V,U) - E(V;W,U).

For the four terms of H, the 6 distinct E's cancel in pairs (hand table; also C1 column A2, all 27 index patterns):

| E | from (Z;K1,K2) | from -(Z;K2,K1) | from (K2;K1,Z) | from -(K1;K2,Z) | total |
|---|---|---|---|---|---|
| E(Z;K1,K2) | -2 | +1 | +1 | 0 | 0 |
| E(Z;K2,K1) | -1 | +2 | 0 | -1 | 0 |
| E(K2;K1,Z) | +1 | +1 | -2 | 0 | 0 |
| E(K1;K2,Z) | -1 | -1 | 0 | +2 | 0 |
| E(K2;Z,K1) | 0 | 0 | -1 | +1 | 0 |
| E(K1;Z,K2) | 0 | 0 | -1 | +1 | 0 |

So the Lambda part is a multiple of g. No commutation and no relation between Z, K1, K2 is used.

**E3 (the gauge vector is zero).** sum_i c_i G_i is exactly PROOF-H's Ygauge for n = 4 with (K_1, K_2, Z) = (K1, K2, Z):
the sigma-terms are (1/2)(sigma_{K1K2} - sigma_{K2K1}) Z + (1/2) sigma_{K1 Z} K2 - (1/2) sigma_{K2 Z} K1, and the nabla-terms match
term by term. (Z_4) states Ygauge = 0 for arbitrary vectors and 2-forms. So Ygauge = 0 identically. (C1 column B2 re-checks
this in three signatures with arbitrary integer data, and the explore run found that these are the ONLY linear relations
among the 27 gauge vectors G(i;j,k): rank 8 = the span of the H-patterns.)

**E4 (the commutator part).** The only new terms are 2 sum_i c_i {Q^{Y_i}, P^{U_i}}. After tf (Lemma Q: tf{Q^Y,P^U} = beta(Y,U)
= -beta(U,Y)):

    2 [ beta([K1,K2],Z) - beta([K2,K1],Z) + beta([K1,Z],K2) - beta([K2,Z],K1) ]
    = -2 [ beta([Z,K1],K2) + beta(K1,[Z,K2]) + 2 beta(Z,[K1,K2]) ] = -2 Phi_beta.

By (S8), (Delta_L - 8 Lambda) tf H = tf[(Delta_L - 8 Lambda) H] = -2 Phi_beta.

**Divergence.** For U Killing and w with delta w = sigma_w (true for every omega by (D2)):
- div(U.w) = (1/2)(nabla_U w + nabla_w U + (div w) U), and nabla_U w = L_U w + nabla_w U. So div(U.w) = -G_w + (1/2) L_U w.
- Hence div H = -Ygauge + (1/2) sum_i c_i L_{U_i} omega_i = (1/2) sum_i c_i L_{U_i} omega_i.
- tr H = sum_i c_i omega_i(U_i). By (Tr): d tr H = sum c_i L_{U_i} omega_i - 2 Lambda sum c_i i_{U_i} theta_i - sum c_i omega_{U_i Y_i}.
- i_U theta_VW = eps_.bcd-contraction U^a V^c W^d is totally antisymmetric in (U,V,W). The four terms give the signs
  (+1, +1, -1, -1) on i_Z theta_{K1K2}, so sum c_i i_{U_i} theta_i = 0.
- So div tf H = div H - (1/4) d tr H = (1/4) [ sum c_i L_{U_i} omega_i + sum c_i omega_{U_i Y_i} ].
- Expanding with (L) and collecting (11 terms; two pairs cancel):

      4 div tf H = alpha([Z,K1],K2) + alpha(K1,[Z,K2]) + 2 alpha(Z,[K1,K2]) = Phi_alpha.   QED.

Checks by hand: (i) Z = A = K1, K2 = B commuting gives PROOF-K's theorem (Phi = 0). (ii) Z = K1 = A, K2 = B arbitrary gives
div K(A;B) = (3/4) alpha(A,[A,B]) and (Delta_L - 8 Lambda) K(A;B) = 6 beta([A,B],A): this is why K fails for non-commuting pairs
(PROOF-K Sec 2, "Non-commuting pairs"). (iii) Commuting K1, K2, Z with Z outside span(K1,K2) (three commuting fields): H is
again an exact mode, slightly extending PROOF-H's n = 4 case.
Machine: C2 "Theorem A'" on all su(2) metrics (24 triples on the biaxial metrics, 9 on the others) and on generic so(5) and
so(3)+so(3) triples; the control "drop Phi" fails.

## 3. Claim A: the su(2) quintuplet

**Theorem A.** Under the hypotheses of Claim A, each S^{fg} is TT with Delta_L S^{fg} = 8 Lambda S^{fg}.

*Proof.*
- **Step 1 (decomposition; index algebra).** Put tau_f := sum_bc eps_fbc omega_bc, alpha_bc := alpha(Z_b,Z_c) = eps_bcq tau_q
  (since alpha is antisymmetric and tau_q = (1/2) sum eps_quv alpha_uv), and

      M^{fg} := sum_{a,b} eps_fab H(Z_g; Z_a, Z_b),        N := sum_a Z_a . tau_a.

  Then, as tensors,

      P^{fg} = (1/4) M^{fg} + (1/2) delta_fg N,       sum_f M^{ff} = 0.                                     (3.1)

  - M^{fg} = 2 Z_g.tau_f - 2 sum_ab eps_fab Z_a.omega_bg (relabel a <-> b in the K2-term of (0.1)).
  - P^{fg} = Z_g.tau_f - (1/2) sum_ab eps_fab Z_a.omega_gb (definition).
  - P^{fg} - M^{fg}/4 = (1/2)[Z_g.tau_f + sum_ab eps_fab Z_a.alpha_bg] = (1/2)[Z_g.tau_f + sum eps_fab eps_bgq Z_a.tau_q]
    = (1/2)[Z_g.tau_f + delta_fg N - Z_g.tau_f] = (1/2) delta_fg N, by eps_bfa eps_bgq = delta_fg delta_aq - delta_fq delta_ag.
  - sum_f M^{ff} = 2[H(Z_0;Z_1,Z_2) + H(Z_1;Z_2,Z_0) + H(Z_2;Z_0,Z_1)], and this cyclic sum is 0 term by term from (0.1).
  - Off the diagonal this reads P^{fg} = (1/2) eps_fgh S'(Z_g; Z_h) (h the third index): **each off-diagonal P^{fg} is half of
    PROOF-K's numerator S' for the non-commuting pair (Z_g, Z_h).** E.g. P^{01} = (1/2) S'(Z_1;Z_2), P^{10} = -(1/2) S'(Z_0;Z_2).
  - Consequence: tf P^{fg} = (1/4) tf M^{fg} + (1/2) delta_fg tf N, and the symmetric trace-free part in (f,g) is
    S^{fg} = (1/4) tf M^{(fg)}, with M^{(fg)} = (M^{fg} + M^{gf})/2 (the delta N part is removed by the (f,g)-trace, and M is
    already (f,g)-traceless).
- **Step 2 (Phi for su(2)).** For antisymmetric gamma write gamma(Z_u,Z_v) = eps_uvq ghat_q. With [Z_x,Z_a] = c eps_xap Z_p and
  three contractions eps eps = delta delta - delta delta:

      Phi_gamma(Z_x;Z_a,Z_b) = c [ (delta_xb ghat_a - delta_ab ghat_x) + (delta_ab ghat_x - delta_xa ghat_b) + 2 (delta_bx ghat_a - delta_ax ghat_b) ]
                            = 3c (delta_xb ghat_a - delta_xa ghat_b),
      sum_ab eps_fab Phi_gamma(Z_g;Z_a,Z_b) = 6c sum_a eps_fag ghat_a,                                          (3.2)

  which is ANTISYMMETRIC in (f,g).
- **Step 3.** By Theorem A' and linearity, (Delta_L - 8 Lambda) tf M^{fg} = -12 c sum_a eps_fag betahat_a and
  div tf M^{fg} = (3c/2) sum_a eps_fag alphahat_a. Both are antisymmetric in (f,g), so they vanish on M^{(fg)}, and tr = 0
  by construction. Hence S^{fg} is TT with Delta_L S^{fg} = 8 Lambda S^{fg}. QED.

**Hypotheses used.** Einstein (through Lemma 1', Lemma 3, (S8)), dimension 4 (i_V *dW is a 1-form; (I), (Z), Lemma Q), the su(2)
relations (only in Step 2). No orbit-dimension assumption, no Riemannian signature (all ingredients are signature-free index
calculus or transferred pointwise identities), no value of c (c = 0 gives back the abelian case).

**Why the eps-contraction and the 1/2.**
- The eps-contraction makes sum_bc eps_fbc (.)_{bc} the "dual pair" of f: P^{fg} is built from the twist of the pair
  (Z_a, Z_b) with eps_fab = 1, contracted with the third slot Z_g. That is PROOF-H's torus formula with the torus replaced by
  the dual pair.
- With a general coefficient beta in place of -1/2, the same algebra gives
  P_beta^{fg} = (1 + 2 beta) Z_g.tau_f - (beta/2) M^{fg} - beta delta_fg N (C1 column A5). The bare term Z_g.tau_f is NOT in the
  span of the H's (its gauge vector does not vanish; explore2 found the H-patterns are the only gauge-free combinations), so it
  must be removed: 1 + 2 beta = 0. That is the 1/2. (Seat U's "1/2 -> 1" null, residual 0.21-0.83, is this term.)
- The overall sign of eps is irrelevant (P -> -P); seat U correctly flagged the eps-flip null as vacuous.

**Why only the spin-2 part survives.** Under su(2), P^{fg} = 3 (x) 3 = 0 + 1 + 2.
- Spin 2 (symmetric trace-free): Phi = 0 by (3.2). Exact modes.
- Spin 1 (antisymmetric): Phi[M^{fg} - M^{gf}] = 12 c sum_a eps_fag betahat_a, which is nonzero whenever beta(Z_u,Z_v) != 0. The
  uncorrected spin-1 tensors fail (C2: smallest relative residual 0.19-3.0 per metric, matching seat U's 0.34-0.93). BUT by Theorem C below,
  tf(M^{fg} - M^{gf}) - (6c/Lambda) sum_a eps_fag betahat_a IS an exact TT 8 Lambda mode for Lambda != 0 (C2, "A_corrected").
- Spin 0: P^{ff} summed = (3/2) N. N's coefficient pattern eps_abc is not in the H-span (C1 A1/A2: F(N) != 0), and its gauge
  vector is nonzero (explore1). It fails (seat U: residual 0.65-1.24).

## 4. Lemma B, Theorem C, and Claim B

**Lemma B.** For ANY two Killing fields U, V on an Einstein 4-manifold (any signature):

    (B1)  Delta_L beta(U,V) = 4 Lambda beta(U,V),          (B2)  div beta(U,V) = (Lambda/2)(omega_UV - omega_VU).

*Proof, Riemannian.* Write P^U = P^U_+ + P^U_- (S9). Since *P_+- = +-P_+-, Q^U = P^U_+ - P^U_-, and by (F1) the same-type
anticommutators are multiples of g:

    beta(U,V) = 2 [ m(P^U_+, P^V_-) - m(P^V_+, P^U_-) ],        m(X,Y) := XY = YX  (X in Lambda^+, Y in Lambda^-).

Facts for a Killing field V (any metric with Ric = Lambda g):
- nabla^a P^V_ac = nabla^a nabla_a V_c = -Lambda V_c (S2), and nabla^a Q^V_ac = (1/2) eps_acde R_f^{ade} V^f = 0 (first Bianchi).
  So nabla^a (P^V_+-)_ac = -(Lambda/2) V_c.
- nabla_c P^V = R(V ^ e_c) by (S1) (index check: (1/2) R_abpq (V ^ e_c)^pq = R_abpc V^p = R_dcab V^d). With (S10),
  nabla_c P^V_+- = R^+-((V ^ e_c)_+-).
- -nabla^2 P^V = 2 R(P^V) (PROOF-K Lemma R); with (S10), -nabla^2 P^V_+- = 2 R(P^V_+-).

(B2): Let X = P^U_+, Y = P^V_-. div m(X,Y)_b = (nabla^a X_a^c) Y_cb + X^ac nabla_a Y_cb.
- First term: -(Lambda/2) (i_U Y)_b.
- Second term: nabla_a Y is in Lambda^- (parallel subbundle), so it commutes with X: X^ac (nabla_a Y)_cb = (nabla_a Y)^ac X_cb
  = (nabla^a Y_a^c) X_cb = -(Lambda/2)(i_V X)_b.
- So div m(P^U_+, P^V_-) = -(Lambda/2)(i_U P^V_- + i_V P^U_+). Subtracting the (U <-> V) term:
  div beta = Lambda [ i_U (P^V_+ - P^V_-) - i_V (P^U_+ - P^U_-) ] = Lambda (i_U Q^V - i_V Q^U) = (Lambda/2)(omega_UV - omega_VU).

(B1): Delta_L(XY) = -nabla^2(XY) - 2 Rcirc(XY) + 2 Lambda XY, and -nabla^2(XY) = 2R(X)Y + 2XR(Y) - 2 sum_c nabla_c X nabla_c Y.
- **Algebraic identity:** for R an algebraic curvature tensor with Ric = Lambda g, X in Lambda^+, Y in Lambda^-:
  Rcirc(XY) = R(X) Y + X R(Y) - Lambda XY. Proof: split R = R_0 + W^+ + W^- (S10), R_0 = (Lambda/3)(g g - g g).
  - R_0: Rcirc_0 h = (Lambda/3)(g tr h - h) = -(Lambda/3) h for trace-free h; right side (2/3 - 1) Lambda XY. Equal.
  - W^+: both Wcirc^+(XY) and W^+(X) Y are SO(4)-equivariant and trilinear in (W^+, X, Y) in S^2_0(Lambda^+) x Lambda^+ x Lambda^-,
    with values in S^2_0 = Lambda^+ (x) Lambda^-. By (S11) the space of such maps is one-dimensional, so Wcirc^+(XY) = k W^+(X) Y.
    One example fixes k = 1: W = (1/2) sum w_ij I_i (x) I_j with w = diag(2,-1,-1), X = I_1, Y = J_1, quaternion relations
    I_2 I_1 I_2 = I_3 I_1 I_3 = I_1, I_1^3 = -I_1 give Wcirc(XY) = -(1/2)(2(-I_1) - I_1 - I_1) J_1 = 2 I_1 J_1 = W(X) Y.
    W^+ kills Lambda^-, so X W^+(Y) = 0.
  - W^-: the same with orientation reversed.
  (C1 column B4 checks the identity with random exact W^+, W^-, Lambda; the control Lambda -> Lambda/2 fails.)
- Hence Delta_L(XY) = 4 Lambda XY - 2 B(U,V) for X = P^U_+, Y = P^V_-, where
  B(U,V) := sum_c R^+((U ^ e_c)_+) R^-((V ^ e_c)_-) = m o (R^+ (x) R^-)(b(U,V)), b(U,V) := sum_c (U^e_c)_+ (x) (V^e_c)_-.
- b is SO(4)-equivariant and bilinear, T (x) T -> Lambda^+ (x) Lambda^- = (1,1); its antisymmetric part factors through
  Lambda^2 T = (1,0) + (0,1), so it is zero by (S11). So b, and hence B, is symmetric in (U,V) (C1 B4 "Schur").
- Delta_L beta = 2[(4 Lambda m(P^U_+,P^V_-) - 2B(U,V)) - (4 Lambda m(P^V_+,P^U_-) - 2B(V,U))] = 4 Lambda beta. QED (Riemannian).

*Any signature.* After substituting (S1), (S2) and Lemma R, (B1) and (B2) become pointwise polynomial identities in
(g, g^-1, s, R, U, V, P^U, P^V) with R an algebraic curvature tensor of Ric = Lambda g. Such R are exactly
R = pi_g(T) + (Lambda/3) R_0(g), T any algebraic curvature tensor (a g-independent linear space) and pi_g the Weyl projection
(rational in g). The identities hold for every positive-definite g, hence identically on det g != 0 (PROOF-K transfer, lines
171-177). Machine: Lemma B passes on the Lorentzian metric tnlor (C2).

**Theorem C.** For Lambda != 0 and ANY Killing fields Z, K1, K2,

    Hhat(Z;K1,K2) := tf H(Z;K1,K2) - (1/(2 Lambda)) Phi_beta(Z;K1,K2)

is TT and Delta_L Hhat = 8 Lambda Hhat. For Lambda = 0, Phi_beta(Z;K1,K2) is itself TT with Delta_L Phi_beta = 0.
*Proof.* Phi_beta is a combination of beta's of Killing fields (brackets are Killing). By Lemma B,
(Delta_L - 8 Lambda) Phi_beta = -4 Lambda Phi_beta and div Phi_beta = (Lambda/2) Phi_alpha. With Theorem A':
(Delta_L - 8 Lambda) Hhat = -2 Phi_beta + 2 Phi_beta = 0 and div Hhat = Phi_alpha/4 - Phi_alpha/4 = 0. beta is trace-free. QED.

**Claim B.** P1 = tf H(xi; Z_1, Z_2) + (c/(2 Lambda)) tf sym(dxi o *dZ_0) = Hhat(xi; Z_1, Z_2). Hence P1 is TT with
Delta_L P1 = 8 Lambda P1. The su(2)-covariant family is P1^{(f)} = (1/2) sum_ab eps_fab Hhat(xi; Z_a, Z_b) (a triplet).
*Proof.*
- First term: sum_bc eps_0bc [xi.omega_bc - Z_b.omega_{c xi}] = xi.(omega_12 - omega_21) - Z_1.omega_{2xi} + Z_2.omega_{1xi}
  = H(xi;Z_1,Z_2) by (0.1). (C2 "literal_vs_tfH" checks this to 1e-40.)
- Phi_gamma(xi;Z_1,Z_2) = gamma([xi,Z_1],Z_2) + gamma(Z_1,[xi,Z_2]) + 2 gamma(xi,[Z_1,Z_2]) = 2c gamma(xi, Z_0) ([xi, Z_a] = 0).
- tf sym(dxi o *dZ_0) = tf sym(4 P^xi Q_0) = 2 tf{Q_0, P^xi} = 2 beta(Z_0, xi) = -2 beta(xi, Z_0) (Lemma Q).
  (C2 "SO_plus_2beta" = 3e-40.)
- So Hhat(xi;Z_1,Z_2) = tf H - (c/Lambda) beta(xi,Z_0) = tf H + (c/(2 Lambda)) tf sym(dxi o *dZ_0) = P1.
- With seat U's normalisation c = -2 and Lambda = 1 the coefficient is -1, exactly the "-tf sym(dxi o *dZ_0)" of the claim.
  For Lambda != 1 the fixed coefficient -1 is wrong (C2: fails on tnads, tnlor with Lambda = -3); the correct one is c/(2 Lambda).
  Seat P's family check could not see this because every member had Lambda = 1 (BAR-P2 dictionary: coefficients rational
  and member-independent).
- The triplet: Phi(xi;Z_a,Z_b) = 2c eps_abp gamma(xi,Z_p), so Hhat(xi;Z_a,Z_b) is the same construction for each f. Also
  Hhat(Z_a; xi, Z_b) (Phi = c eps_abp gamma(xi,Z_p)) and the combinations H(xi;Z_1,Z_2) - 2 H(Z_1;xi,Z_2), which have Phi = 0 and
  need no correction at all, are exact u(2) modes (C2, all 24 triples on the biaxial metrics). QED.

**Lambda = 0 for Claim B.** The formula has 1/Lambda. Multiplying by Lambda and setting Lambda = 0 leaves -c beta(xi, Z_0),
which by Theorem C is TT with Delta_L = 0; tf H(xi; Z_1, Z_2) alone is not an eigentensor there (C2 tnflat, flat).

## 5. Why 8 Lambda again

- **Bookkeeping matrix.** On the 27 tensors E(i;j,k) = Z_i.omega_jk, Lemma 3, (D1'), (D3) and (I) give, modulo gauge tensors,
  multiples of g and the commutator terms, Delta_L E = 2 Lambda (4 E + F(E)) with F from Sec 2 E2. This 27 x 27 matrix
  (C1 A3) has eigenvalues **8 (multiplicity 8)** and **2 (multiplicity 19)**, in units of Lambda.
  - The 8 Lambda eigenspace is exactly the span of the H-patterns (rank 8 = 9 patterns minus the cyclic relation).
  - Every other direction sits at 2 Lambda, the eigenvalue of gauge tensors L_Y g with Delta_H Y = 2 Lambda Y (PROOF-K Sec 3;
    PROOF-K-FIXES item 4: in the true quotient by gauge only the 8 Lambda classes survive).
  - This is PROOF-K's 3 x 3 matrix (2, 2, 8) blown up to three fields: 2 Lambda (Killing factor) + 4 Lambda or 0 (twist factor,
    2 Lambda [[1,-1],[-1,1]] on (omega_VW, omega_WV)) + 2 Lambda per unit of {d omega, P}-coupling, which (I) turns back into E's.
- **What non-commutation adds.** Exactly the tensors Phi_beta, which live in the quadratic beta-sector. On the pair of spaces
  (tf H's, beta's) Delta_L acts triangularly: [[8 Lambda, 0], [-2 Phi, 4 Lambda]]. The beta-sector has its own eigenvalue
  4 Lambda = 2 Lambda (Lambda^+ factor at Killing level) + 2 Lambda (Lambda^- factor), with the cross-gradient term symmetric and
  cancelling (Lemma B). Because 8 Lambda != 4 Lambda when Lambda != 0, the system diagonalises: Hhat. For su(2) spin 2 the
  coupling is already zero.
- **Spin labels.** The 8 H-patterns per triple are 3 (x) 3 minus the cyclic relation = spin 1 + spin 2 for su(2); Claim A is the
  spin-2 piece, Theorem C repairs the spin-1 piece.
- **S^4 consistency (INFERRED).** On S^4, 8 Lambda is the Young (3,2) irrep of so(5), dimension 105 (PROOF-K Sec 3, OPENED
  there via PRIOR-ART-S6; not re-opened). Hhat is cubic in Killing fields and lands there; C2 s4full checks two generic
  so(5) triples (|Hhat| != 0).

## 6. Gauge

**Lambda != 0: not gauge.** REFEREE-K2's lemma (REFEREE-K2.md lines 61-69, OPENED): a TT tensor h with Delta_L h = mu h,
mu != 2 Lambda, which equals L_X g + c g on an open set vanishes there. Here mu = 8 Lambda != 2 Lambda.
- So S^{fg}, P1 and every Hhat are nowhere-locally gauge, except on open sets where they vanish identically.
- By (S12) they are real-analytic, so on connected M they vanish on an open set only if they vanish everywhere.
- Non-vanishing is NOT proved in general (gap G3). Machine: |S^{fg}|, |P1|, |Hhat| are of order 1-100 at every test point.

**Lambda = 0, flat R^4: the su(2) quintuplet is NOT gauge.** On flat space h = L_X g + c g implies that the linearised Riemann
tensor delta R[h] vanishes. C2 "flat" builds the su(2) of left multiplications on R^4 = H (3-dim orbits = round 3-spheres),
computes S^{fg} exactly as jets, and finds delta R[S^{fg}] != 0 at both points. Control: for the commuting pair
(left i, right i), K(A;B) has delta R = 0 (it is pure gauge by PROOF-K Sec 4).
- This is a real difference from the abelian theory: at Lambda = 0, K and H(Z) are locally L_X g (PROOF-K Sec 4,
  PROOF-H Sec 5); the non-abelian quintuplet is not.
- The reason in the twist calculus: at Lambda = 0, (D1') gives d omega_ab = 2c eps_abl Q_l, not 0. Locally *dZ_l = d eta_l
  (d *dZ = 0 when Lambda = 0), so omega_ab = c eps_abl eta_l + d psi_ab and, modulo gauge,
  M^{(fg)} = 6c tf(Z_(g . eta_f)). The eta_f are not closed (d eta_f = 2 Q_f), so nothing forces this to be gauge, and on flat
  space it is not.
- Curved Ricci-flat (gap G4): on the Ricci-flat biaxial member tnflat the eigen-equation holds (C2), but no gauge test was run.

## 7. Machine checks (separate from the proof)

Scripts in `proofP/`; hashes in `SHA256SUMS.txt`; full numbers in `c_alg.json`, `c_geom_<geom>.json/.log`, `summary.md`.

**C1 `c_alg.py` (exact rational / sympy arithmetic, `c_alg.log`).**
- A1: P^{fg} = M^{fg}/4 + (1/2) delta_fg N as coefficient tensors, all 9 (f,g): TRUE; sum_f M^{ff} = 0: TRUE. Control
  (1/2 -> 1): FALSE (fires). A5: the beta-decomposition P_beta = (1+2beta) Z_g.tau_f - (beta/2) M - beta delta N: TRUE.
- A2: F kills all 27 H-patterns (incl. three distinct formal labels): TRUE; F(N) != 0 (control fires). rank(H-span) = 8 = dim ker F.
- A3: bookkeeping matrix eigenvalues {8: 8, 2: 19} (units Lambda); the 8 eigenspace equals the H-span.
- A4: Phi(Z_x;Z_a,Z_b) = 3c(delta_xb ghat_a - delta_xa ghat_b) and the eps-contraction (3.2): TRUE (symbolic c, ghat).
- B (signatures R, L, N; 2 seeds each; random integer data, unimodular non-diagonal g): (I), (Z) for all 27 index patterns
  and Lemma Q: exact 0; controls (sign of the g-term in (I), sign of the last term of (Z), sign in Q) fire in all 6 cases.
- B4 (Lemma B algebra, Riemannian frame, random exact W^+, W^-, Lambda): curvature model satisfies Bianchi and Ric = Lambda g;
  Rcirc(XY) = R(X)Y + XR(Y) - Lambda XY exact (control Lambda -> Lambda/2 fires); Schur symmetry of b(U,V) exact, b != 0.
- `explore1.py`, `explore2.py` (exploration, also exact): the gauge vector of P^{fg} vanishes for f != g with unconstrained data;
  the 27 gauge vectors G(i;j,k) satisfy exactly 8 linear relations, and they are the H-pattern relations (so (Z) is the
  complete list).

**C2 `c_geom.py` (seat U's 40-digit jets; 2 points per metric; Einstein and Killing residuals measured in-run; the su(2)
structure constants c = -2 and [xi, Z_a] = 0 verified on the jets to order 2).** Relative residuals, worst over points and items
(`summary.md`):

| metric | sig, Lambda | Einstein | D1' / D2 / D3 | Leibniz | Lemma B (5L ctrl) | Thm A' (no-Phi ctrl) | Thm C | S^{fg} (min norm) | spin-1 uncorr / corr | P1 c/2L (fixed -1) |
|---|---|---|---|---|---|---|---|---|---|---|
| ctrl: biaxial (3/7, -5/11) | ++++, 1 | 4e-39 | 6e-40 / 2e-39 / 1e-39 | 7e-41 | 7e-39 (0.25) | 6e-39 (0.18) | 6e-39 | 1e-39 (18) | 0.93 / 3e-39 | 2e-39 (= same, coef -1) |
| s2s2: S^2 x S^2, diagonal SO(3) | ++++, 1 | 5e-40 | 2e-40 / 1e-40 / 2e-40 | 4e-41 | 3e-40 (0.25) | 2e-40 (0.20) | 2e-40 | 2e-40 (27) | 0.34 / 2e-40 | - |
| s4: S^4, irreducible SO(3) | ++++, 3 | 4e-40 | 3e-40 / 7e-40 / 2e-40 | 4e-41 | 3e-40 (0.25) | 2e-40 (0.12) | 2e-40 | 2e-40 (98) | 0.19 / 2e-40 | - |
| bix: triaxial Bianchi IX series | ++++, 1 | 1e-39 | 1e-40 / 1e-39 / 3e-40 | 8e-41 | 3e-40 (0.25) | 2e-40 (0.39) | 3e-40 | 2e-40 (18) | 1.2 / 2e-40 | - |
| **tnads**: biaxial Lambda = -3, S2 = 1/4 (NEW) | ++++, -3 | 5e-39 | 3e-40 / 3e-39 / 8e-40 | 7e-41 | 6e-39 (0.25) | 1e-39 (0.11) | 1e-39 | 4e-40 (21) | 0.66 / 1e-39 | 3e-40 (**0.73**, coef 1/3) |
| **tnlor**: biaxial Lambda = -3, S2 = -1/2, Lorentzian (NEW) | -+++, -3 | 5e-39 | 4e-40 / 1e-40 / 4e-40 | 1e-40 | 3e-40 (0.25) | 1e-40 (0.06) | 1e-40 | 2e-40 (22) | 0.28 / 1e-40 | 8e-41 (**0.77**, coef 1/3) |
| **tnflat**: biaxial Lambda = 0 (Ricci-flat, NEW) | ++++, 0 | 1e-38 abs | 3e-40 / 4e-40 / 2e-39 | 6e-41 | 1e-37 | 1e-37 (1.0) | n/a | 1e-38 (22) | 1.0 / n/a | Lam=0: beta(xi,Z0) TT 4e-38; tfH(xi) fails 1.0 |
| **flat**: R^4, left su(2) (NEW) | ++++, 0 | 0 | 0 / 0 / 0 | 0 | 0 | 3e-41 (1.0) | n/a | 7e-42 (7.8) | 3.0 / n/a | Lam=0: beta(xi,Z0) TT 0; tfH(xi) fails 1.0 |
| **s4full**: S^4, 2 generic so(5) triples (NEW) | ++++, 3 | 4e-40 | - | - | 2e-40 (0.25) | 9e-41 (0.33) | 1e-40 | - | - | - |
| **s2s2full**: S^2 x S^2, 2 generic so(3)+so(3) triples (NEW) | ++++, 1 | 5e-40 | - | - | 3e-40 (0.25) | 6e-41 (0.20) | 1e-40 | - | - | - |

- The new biaxial members use the general-Lambda biaxial family derived in `derive_biax.py` (own Koszul derivation, sympy):
  g = (q/D) dX^2 + (S2 D/q) w_1^2 + q (w_2^2 + w_3^2), q = X^2 - S2, D = -(Lambda/3) X^4 + 2(Lambda S2 + 2) X^2 + a1 X + S2(Lambda S2 + 4)
  (it reduces to seat U's ctrl family at Lambda = 1). S2 < 0 gives Lorentzian signature. These are Taub-NUT-(A)dS-type
  metrics; the label is descriptive, the Einstein property is what was verified in-run (relative 1e-39).
- Claim A jet identity P^{fg} = M^{fg}/4 + (1/2) delta_fg N holds to every Taylor coefficient (worst 1e-38) on all 8 su(2) metrics,
  using seat U's own P2Builder for P^{fg}.
- Claim B literal-term check (the claim's first sum = tf H(xi;Z1,Z2)) and SO = -2 beta(xi,Z0): 1e-39 or better.
- Theorem A' was checked on 24 triples per biaxial metric (9 su(2) triples + 15 with xi) and 9 elsewhere, Theorem C on all of
  them for Lambda != 0, plus the P1 triplet and the corrected spin-1 tensors.
- Flat gauge test: linearised Riemann of S^{01}, S^{02}, S^{12} = 36 (constant, both points; |S| = 2.5-11.5); control K(left i;
  right i): exactly 0.
- Normalisation note: relative residuals are divided by the largest of |Delta_L h|, |mu h|, |h| (and, for divergences, |nabla h|).
  At Lambda = 0 this is effectively an absolute test against |h| = O(1-20), which is why tnflat shows 1e-37.
- Controls fire everywhere: D1 without *dY (0.34-1.0), Leibniz with +L_X g (0.6-1.7), Lemma B with 5 Lambda (0.25),
  Theorem A' without Phi (0.06-1.0), P1 with fixed coefficient -1 at Lambda = -3 (0.73, 0.77).

## 8. What is proved, and the gaps

**Proved (one seat, unrefereed; hand proofs, every step machine-checked):**
1. Lemma 1' (non-abelian twist calculus) and Theorem A': for ANY three Killing fields on an Einstein 4-manifold, any signature,
   (Delta_L - 8 Lambda) tf H = -2 Phi_beta and div tf H = Phi_alpha/4.
2. **Claim A** (Theorem A) in full generality as stated (any signature, any Lambda, any c; no orbit assumption).
3. Lemma B: beta(U,V) = tf{*P^U, P^V} satisfies Delta_L beta = 4 Lambda beta and div beta = (Lambda/2) alpha(U,V) for any Killing U, V.
4. Theorem C: for Lambda != 0 every Killing triple gives the exact TT 8 Lambda tensor Hhat = tf H - Phi_beta/(2 Lambda).
5. **Claim B** with the corrected coefficient: P1 = Hhat(xi; Z1, Z2), the quadratic coefficient is c/(2 Lambda) (the claim's -1 is
   the value at c = -2, Lambda = 1). Plus its su(2) triplet and the other u(2) triples.
6. The structure: the eps and 1/2 (Sec 3), spin 2 vs 1 vs 0, why 8 Lambda (Sec 5).
7. Lambda != 0: no mode is locally L_X g + c g unless it vanishes identically (REFEREE-K2 + analyticity).
8. Lambda = 0, flat R^4: the quintuplet is not gauge (exact jet computation of the linearised Riemann tensor).

**Gaps / to referee:**
- G1. Signs in (D1') (the cyclic move eps_eabd -> eps_abed) and in the 11-term divergence collection of Theorem A' were done by
  hand and confirmed by machine only. A referee should redo them.
- G2. Lemma B rests on standard SO(4) representation theory (S11) and Singer-Thorpe (S10), not opened; the k = 1 constant is a
  hand computation in one example (plus machine). Non-Riemannian signatures use the polynomial transfer with the Weyl-projection
  parametrisation of algebraic Einstein curvature tensors; a referee should check that this parametrisation is rational and
  covers all of them (it does for det g != 0, by the Ricci decomposition).
- G3. Non-vanishing: no general proof that S^{fg}, P1 or Hhat are not identically zero (cf. PROOF-H's non-vanishing lemma for
  the abelian case). They are nonzero (norms 2-100) at every test point. Hhat may vanish for special triples (e.g. dependent fields).
- G4. Lambda = 0 on curved Ricci-flat metrics: the eigen-equation holds (tnflat), but whether S^{fg} is locally gauge there is
  not decided; only flat space was tested. The heuristic M^{(fg)} = 6c tf(Z_(g . eta_f)) mod gauge (Sec 6) is not a proof.
- G5. "Taub-NUT-(A)dS type" for the new biaxial members is a description; no global/regularity claim is made.
- G6. Prior art: Theorem C (every Killing triple) and Lemma B are not covered by PRIOR-ART-P's search (which searched the su(2)
  formulas). Lemma B looks like it could be classical (Lambda^+ (x) Lambda^- products of Killing 2-forms on Einstein 4-manifolds);
  it should be searched before any novelty wording. Suggested terms: "Lichnerowicz Laplacian" "self-dual" "anti-self-dual"
  product Killing; "Killing 2-form" S^2_0; conformal Killing-Yano.
- G7. S^4 identification with Boucetta's (3,2) space for Hhat is INFERRED from the eigenvalue only.

**Gear for the next fight:** the obstruction formula Phi (any three Killing fields), Lemma B (a 4 Lambda family for any two Killing
fields), Theorem C (8 Lambda family for any three), and the 27 x 27 bookkeeping recipe. On Page (U(2)), Theorem C produces
partner candidates from every triple of u(2); the count of independent ones versus RESULT-S6's 8 partners is untested.
