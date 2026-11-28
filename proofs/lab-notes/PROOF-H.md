# PROOF-H: the hidden symmetry in every dimension. Delta_L H(Z) = 2n Lambda H(Z) for n-2 commuting Killing fields

**Status: PROOF DRAFT, one seat, unrefereed.** (Proof seat, Boss 3, thread "all dimensions", 2026-11-07.)
Check scripts, logs and hashes are in `v14_hidden/proofH/` (`SHA256SUMS.txt`). Every Python run went through memcap. The
largest peak was 0.07 GB and the longest single run about 20 s. Seat H's engine was copied, not edited: `hjet.py`
d452640e..., `jet_k2copy.py` a4b91d2e..., `metrics.py` e9ee51c3...; these hashes match SEALS-H5.txt.

## In plain words

PROOF-K showed that two commuting symmetries of a 4D Einstein space build a gravitational-wave-type mode with eigenvalue
8 Lambda. Seat H found numerically that the same thing works in every dimension n: n-2 commuting symmetries give modes with
eigenvalue 2n Lambda. This file proves it by hand, for every n >= 4 and every signature.
- The proof is the PROOF-K proof with two upgrades. The two "4D-only" algebraic facts turn out to hold in every dimension.
  Their real reason is not the quaternions. It is something much simpler:
  - The 2-form theta = *(K_1 ^ ... ^ K_{n-2}) always lives in a single 2-plane.
  - Everything is linear in the (n-2)-plane spanned by the symmetries. So one coordinate plane is enough, and on that plane
    the gauge identity collapses to "a cross product is antisymmetric".
- The gauge vector is again **exactly zero**, not just zero modulo something.
- At Lambda = 0 the mode is locally a coordinate change (plus a constant rescaling when the twist constant is nonzero).
- At Lambda != 0 it is never locally a coordinate change, and never zero on an open set, wherever the symmetry orbits are
  non-degenerate. This part is new, and the argument is shorter than the 4D one.
- Every lemma was checked by machine in n = 4, 5, 6, 7 (exact integer algebra, three signatures). The theorem was checked on
  16 Einstein metrics, 6 of them in 7D, including a Lambda > 0 Lorentzian 7D metric. Every control fails as it should.

Magic-trick line: in any dimension, take n-2 symmetries that commute, wedge them, take one curl, and the result is a
gravitational mode whose frequency is fixed by the dimension alone: 2n Lambda. At Lambda = 0 the same formula shows the
mode is a coordinate illusion.

## Scorecard

| item | verdict | one line |
|---|---|---|
| (1) Theorem: div H(Z) = 0, Delta_L H(Z) = 2n Lambda H(Z), n >= 4, any signature | **PROVED (by hand, unrefereed)** | Sec 3; uses only Einstein, [K_i, K_j] = 0 and Lemmas 0-4 below |
| (1) n = 4 reduction H(A) = K(A;B), H(B) = -K(B;A) | **PROVED** (one line) + machine (N4) | Sec 1 |
| (1) Lemma 1_n twist calculus (D1_n, D2_n, D3_n) | **PROVED** | the sign (-1)^(k+n+1) = +1 is checked by hand and by machine |
| (1) Lemma 4_n (I_n) general-n anticommutator identity | **PROVED**; real reason found | linear in Xi = K_1^...^K_m, and theta is simple for a basis m-vector; NOT quaternionic |
| (1) Lemma 4_n (Z_n) exact vanishing of the gauge vector | **PROVED** (new: nobody had written it) | multilinear in slots; reduces to eps_abc (p_a q_c + q_a p_c) = 0 in a 3-space |
| (2) twist scalars kappa_X = (*dX)(K_1..K_m) | **PROVED** constant; tr S(Z) = (n-1)(n-3)! kappa_Z; kappa_X = <theta, P^X> | generalises PROOF-K Lemma 2; classical in spirit (generalised twist constants, STANDARD, not opened) |
| (3) Lambda = 0 | **PROVED: locally pure gauge** up to -(n-1)(n-3)! kappa_Z/n g | explicit X = sum phi_l K_l; scope as PROOF-K-FIXES 1-2 (local; multivalued on compact quotients) |
| (3) Lambda != 0 | **PROVED: nowhere locally gauge, nowhere locally zero** (non-degenerate orbits, Z != 0) | REFEREE-K2's no-gauge lemma, re-proved for every n, plus a new non-vanishing lemma |
| mechanism (2 + 2(n-2) + 2) Lambda = 2n Lambda | **PROVED** in the bookkeeping quotient | H(Z) = ((n-1)/(n-2)) Z.tau mod locally-gauge tensors (Sec 4) |
| (4) machine checks | **ALL PASS, controls fire** | C1 exact algebra n = 3..7 x 3 signatures; C2 every lemma on 16 metrics (n = 4..7) + 1 non-Einstein control |
| 7D example | **6 genuine 7D Einstein metrics** with 5 commuting Killing fields | Kaigorodov-7 (kappa = -6 != 0, non-orthogonally-transitive), AdS4-brane x H^3 (cohomogeneity 2), AdS7 black brane Lorentzian and Riemannian, Lambda > 0 Lorentzian cosmological 7D brane, all with tilted fields; plus Kerr x R^3 (Ricci-flat) |
| compact Lambda > 0 7D example | **none found easily** | products of spheres reach a rank-4 torus at most (S^7, S^3 x S^4, S^2 x S^2 x S^3); not searched further |

## 0. Conventions and sources

Exactly those of PROOF-K Sec 0 (OPENED, PROOF-K.md lines 39-56) and `hjet.py` docstring (OPENED, lines 1-10), in dimension n:
- Riemann: [nabla_c, nabla_d] V^a = R^a_bcd V^b, Ric_bd = R^a_bad, Ric = Lambda g. (dw)_ab = nabla_a w_b - nabla_b w_a.
- eps_{a1..an} = s [a1..an], s = sqrt|det g|. (*F)_{a1..a(n-2)} = (1/2) eps_{a1..a(n-2) d e} F^de for a 2-form F.
  i_V contracts the FIRST index.
- u.v = (u v + v u)/2. tf h = h - (tr h/n) g. (XY)_ab = X_a^c Y_cb. {X, Y} = XY + YX. <X, Y> = X_ab Y^ab.
- Delta_L h = -nabla^2 h - 2 Rcirc h + 2 Lambda h on Einstein metrics; (Rcirc h)_ab = R_acbd h^cd. Delta_H = d delta + delta d,
  delta w = -nabla^a w_a, (delta F)_b = -nabla^a F_ab.
- For a Killing field V: P^V_ab := nabla_a V_b (antisymmetric), dV = 2 P^V. (nabla_w U)_b := w^a P^U_ab.

Notation for this file. m = n - 2 and k = n - 3. K_1..K_m are commuting Killing fields, t = span_R(K_i) (constant
coefficients), and Z = sum_l z_l K_l is in t.
- omega(V_1..V_k; X)_c = V_1^a1 .. V_k^ak (*dX)_{a1..ak c} = eps_{a1..ak c d e} V_1^a1..V_k^ak P_X^de.
  This is i_{V_k} ... i_{V_1} *dX, and it is alternating in the V's.
- theta(W_1..W_m)_ce = eps_{a1..am c e} W_1^a1..W_m^am. This is a 2-form, alternating in the W's. Put theta := theta(K_1..K_m).
  It equals *(K_1 ^ ... ^ K_m) up to the stated ordering, and it agrees with seat H's code (`h5x_twist.py` lines 32-39, OPENED).
- tau = sum_{sigma in S_m} eps_sigma omega(K_s1..K_sk; K_sm). This is the torus twist 1-form.
- kappa_X = (*dX)(K_1, ..., K_m) for X in t. These are the twist scalars.
- S(Z) = sum_sigma eps_sigma [ Z . omega(K_s1..K_sk; K_sm) + K_sm . omega(K_s1..K_sk; Z) ] and H(Z) = tf S(Z). This is the
  claim's formula, written without the tf.
- Useful rewriting. Every eps_sigma-sum over S_m with last entry sm = j collapses to k! times one sorted term, with sign
  (-1)^(m-j). So:

      tau = k! sum_j (-1)^(m-j) omega(K_1..^K_j..K_m; K_j),      S(Z) = sum_l K_l . alpha_l,
      alpha_l := z_l tau + k! (-1)^(m-l) omega(K_1..^K_l..K_m; Z).                                        (0.1)

**n = 4 reduction.** m = 2 and k = 1, so tau = omega_AB - omega_BA.
- S(A) = A.(omega_AB - omega_BA) + B.omega_AA - A.omega_BA = A.omega_AB - 2 A.omega_BA + B.omega_AA. This is PROOF-K's S'.
- S(B) = B.(omega_AB - omega_BA) + B.omega_AB - A.omega_BB = -(B.omega_BA - 2 B.omega_AB + A.omega_BB) = -S'(B;A).
- Hence H(A) = K(A;B) and H(B) = -K(B;A). Machine: column N4 below, to 1e-40.

**STANDARD facts (not opened), as in PROOF-K Sec 1.**
- (S1) Killing transport: nabla_c P_ab = R_dcab V^d.
- (S2) nabla^c nabla_c V = -Lambda V.
- (S3) Bochner: Delta_H w = -nabla^2 w + Ric(w).
- (S4) Cartan's formula. For V Killing, L_V commutes with d and with *, and L_V (W-flat) = [V,W]-flat.
- (S5) First Bianchi identity R_a[bcd] = 0.
- (S6) An alternating multilinear map factors through the exterior power.
- (S7) On Einstein metrics, Delta_L L_X g = L_{Delta_H X} g. This is the identity REFEREE-K2 uses (REFEREE-K2.md line 67,
  OPENED, where it is itself STANDARD and numerically verified).

The hypotheses "connected, oriented" are used exactly as in PROOF-K-FIXES item 1 (OPENED, line 6): all statements are local,
H flips sign with orientation, and kappa is constant on connected M.

## 1. Lemmas

### Lemma 0 (invariance)
For U, V_i, X, W_i in t: L_U omega(V..;X) = 0, L_U theta(W) = 0, L_U tau = 0, L_U alpha_l = 0.
*Proof.*
- By (S4), L_U *dX = * d [U,X]-flat = 0.
- L_U i_V = i_V L_U + i_{[U,V]}, and [U, V] = 0.
- theta(W) is built from eps (L_U eps = 0) and the W's (L_U W = 0). QED.

This is the only place where commutation enters. It is used in Lemma 1 (D1_n), in Lemma 2, and in the divergence.

### Lemma 1_n (twist calculus, any n, any signature)

    (D1_n)  d omega(V_1..V_k; X) = 2 Lambda theta(V_1..V_k, X)                     (V_i, X in t)
    (D2_n)  delta theta(W_1..W_m) = sum_j (-1)^(m-j) omega(W_1..^W_j..W_m; W_j)     (any Killing W_j); so delta theta = tau / k!
    (Dsig)  delta omega(V..;X) = sig(V..;X) := - sum_i eps_{a1..ak c d e} V_1^a1..(P_{V_i})^{c a_i}..V_k^ak P_X^de
    (D3_n)  Delta_H omega(V..;X) = d sig(V..;X) + 2 Lambda delta theta(V.., X)

*Proof of (D1_n).*
- **Step a (d of a dual 2-form, any n).** For any 2-form F, put G = *F. Then

      (dG)_{b a1..a(n-2)} = (-1)^n eps_{b a1..a(n-2) d} nabla_c F^cd.

  - dG is an (n-1)-form, so dG = eps_{b a.. d} v^d for some vector v.
  - Contract with eps^{b a1..a(n-2) f}. The right side gives s'(n-1)! v^f, with s' = sign det g.
  - On the left, the n-1 terms of the antisymmetrisation contribute equally, which gives
    (n-1) eps^{b A f} nabla_b G_A = ((n-1)/2) eps^{b A f} eps_{A d e} nabla_b F^de.
  - Use eps^{b A f} = (-1)^(n-1) eps^{A f b} and eps^{A f b} eps_{A d e} = s'(n-2)! (delta^f_d delta^b_e - delta^f_e delta^b_d).
    The left side becomes (n-1)! (-1)^n s' nabla_b F^bf.
  - Hence v^f = (-1)^n nabla_c F^cf. The factor s' cancels, so no signature enters.
  - For n = 4 this is PROOF-K's (d*F)_eab = eps_eabd nabla_c F^cd. REFEREE-K1 re-derived that case independently
    (REFEREE-K1.md line 21, OPENED).
- **Step b.** For F = dX with X Killing: F^cd = 2 nabla^c X^d. By (S2), nabla_c F^cd = -2 Lambda X^d. **This is where Einstein
  enters.** So dG = (-1)^(n+1) 2 Lambda eps_{b a.. d} X^d.
- **Step c (Cartan).** omega = i_{V_k}...i_{V_1} G, and each partial contraction is invariant under the next V (Lemma 0). So
  d i_V alpha = L_V alpha - i_V d alpha = -i_V d alpha at every step, and d omega = (-1)^k i_{V_k}..i_{V_1} dG.
- **Step d.** (i_{V..} dG)_ce = (-1)^(n+1) 2 Lambda eps_{x1..xk c e d} V..X^d = (-1)^(n+1) 2 Lambda eps_{x1..xk d c e} V..X^d.
  Moving d past e and c is two transpositions. The result is (-1)^(n+1) 2 Lambda theta(V.., X)_ce.
- **Total sign:** (-1)^k (-1)^(n+1) = (-1)^(2n-2) = +1. QED.

*Corollaries.*
- omega(V..;X) is closed whenever X is in span(V), because theta is alternating. This holds for every Lambda.
- d tau = sum_sigma eps_sigma 2 Lambda eps_sigma theta = (n-2)! 2 Lambda theta.
- These match seat H's measured d tau = (n-2)! 2 Lambda theta and its closedness (h5x_twist.log, OPENED; e.g. kads5:
  error 0.0 against |d tau| = 96.93).

*Proof of (D2_n).*
- (delta theta)_e = -nabla^c theta_ce = -sum_j eps_{c1..cm c e} (prod_{i != j} W_i^ci) (P_{W_j})^{c c_j}.
- Move c_j to the last slot. It passes (m-j) + 2 indices. Then swap c and e. The total sign is -(-1)^(m-j).
- The j-th term is therefore (-1)^(m-j) eps_{..^c_j.. e c c_j} W.. P_{W_j}^{c c_j} = (-1)^(m-j) omega(W..^W_j..; W_j)_e.
- With W = K, the S_m-sum collapses as in (0.1): tau = k! delta theta. Nothing beyond nabla W = P is used.

*Proof of (Dsig).*
- -nabla^c omega_c gives two kinds of terms.
- The derivative of a V_i gives (P_{V_i})^{c a_i}.
- The derivative of P_X gives eps_{..c d e} R_f^{cde} X^f by (S1). This vanishes by (S5).

*Proof of (D3_n).* Delta_H = d delta + delta d, then (Dsig) and (D1_n).

### Lemma 2_n (twist scalars; the analogue of kappa)
- (a) kappa_X = <theta, P^X>.
- (b) For each X in t, kappa_X is locally constant, hence constant on connected M, for every Lambda.
- (c) tr S(Z) = (n-1)(n-3)! kappa_Z.
- (d) If K_1 ^ ... ^ K_m = 0 at some point (an axis of the torus action), then kappa = 0 identically.

*Proof.*
- (a) kappa_X = (1/2) eps_{a1..am d e} K..(dX)^de = eps_{a..de} K.. P_X^de = theta_de P_X^de.
- (b) kappa_X = i_{K_m} omega(K_1..K_k; X).
  - So d kappa_X = L_{K_m} omega - i_{K_m} d omega = 0 - 2 Lambda i_{K_m} theta(K_1..K_k, X), using Lemma 0 and (D1_n).
  - theta(K_1..K_k, X) = x_m theta, where X = sum x_j K_j.
  - i_{K_m} theta = 0, because K_m would be contracted into eps twice.
- (c) tr(U.w) = w(U).
  - The second sum of S(Z) gives sum_sigma eps_sigma (*dZ)(K_s1..K_sk, K_sm) = (n-2)! kappa_Z.
  - The first term gives tau(Z) = sum_sigma eps_sigma z_sm eps_sigma kappa_{K_sm} = k! kappa_Z.
  - The total is (k! + (n-2)!) kappa_Z = (n-1) k! kappa_Z.
  - For n = 4 this is PROOF-K's tr S' = 3 kappa.
- (d) Constancy, plus kappa_X being linear in K_1 ^ ... ^ K_m.

Credit. In 4D this is the classical twist-scalar constancy (PROOF-K-FIXES item 6, OPENED, line 12; Calderbank-Pedersen OPENED
by REFEREE-K1, not by me). In higher dimensions, the constancy of the twists (*(K_1 ^..^ K_m ^ dK_i)) for vacuum metrics with
n-2 commuting Killing fields underlies the generalised Weyl/rod-structure literature (Emparan-Reall 2002 and successors).
That is STANDARD, not opened by me, and it should be cited, not claimed. The Lambda != 0 version is the same one-line
argument. Kaigorodov-n shows kappa != 0 does occur when Lambda != 0: kappa_{d_u} = -(n-1) for n = 4..7 (machine, below).

### Lemma 3 (Leibniz, any n, any signature): PROOF-K Lemma 3, unchanged

    Delta_L (U.w) = U.(Delta_H w + 2 Lambda w) + {dw, P^U} - L_{nabla_w U} g        (U Killing, w ANY 1-form, Ric = Lambda g).

The PROOF-K proof (PROOF-K.md lines 120-134, OPENED) uses only (S1)-(S3) and contains no dimension. REFEREE-K1 re-derived it
(REFEREE-K1.md line 43, OPENED). New here: machine-checked with an arbitrary polynomial 1-form in n = 3, 5, 6, 7 (column L3).

### Lemma 4_n (two pointwise algebraic identities; arbitrary vectors K_i, Z, arbitrary 2-forms P_i, P^Z, Y; no constraint)

    (I_n)  {theta, Y} = (2/k!) sum_sigma eps_sigma K_sm . i_{K_s1..K_sk} *Y  -  <theta, Y> g
    (Z_n)  Ygauge := sum_sigma eps_sigma [ (1/2) sig(K_s';K_sm) Z - nabla_{omega(K_s';K_sm)} Z
                                           + (1/2) sig(K_s';Z) K_sm - nabla_{omega(K_s';Z)} K_sm ] = 0

Here K_s' = (K_s1..K_sk). In (Z_n) every omega and sig is the algebraic expression of Lemma 1, with P_X in place of nabla X.

**Proof of (I_n), Riemannian. The real reason.**
- Let D(K_1..K_m; Y) be the difference of the two sides. D is linear in Y. It is also alternating multilinear in the K's:
  theta is, and the right side is an alternating sum.
- By (S6), D depends only on Xi = K_1 ^ ... ^ K_m in Lambda^m. Basis m-vectors e_I of an orthonormal frame span Lambda^m. So it
  is enough to take K_i = e_i, i = 1..m, after relabelling the frame. Both sides are linear in eps, so a relabelling that
  reverses orientation does not matter.
- Then W = span(e_1..e_m), the orthogonal 2-plane is Pi = span(e_p, e_q) with p = n-1, q = n, and theta = e^p ^ e^q is
  **simple**: it is the rotation generator of Pi and kills W. Direct expansion gives:
  - {theta, Y} is 0 on W x W. On Pi x Pi it is -2 Y_pq 1_Pi. On the mixed blocks, {theta,Y}_jp = -Y_jq and
    {theta,Y}_jq = Y_jp (j in W).
  - i_{e_1..^e_j..e_m} *Y = (-1)^(m-j) (Y_pq e_j + Y_qj e_p + Y_jp e_q). This is the 3D Hodge dual of Y on span(e_j, e_p, e_q).
    So (2/k!) sum_sigma ... = 2 sum_j e_j.(Y_pq e_j + Y_qj e_p + Y_jp e_q). That is 2 Y_pq 1_W, plus exactly the same mixed blocks.
  - The difference is -2 Y_pq (1_W + 1_Pi) = -2 Y_pq g = -<theta, Y> g. QED (Riemannian).
- So (I_n) is a statement about a simple 2-form and the generalised cross product. It has nothing to do with Lambda^+ / Lambda^-.
- PROOF-K's quaternionic route works in 4D only because A ^ B and *(A ^ B) are both simple there.
- The block formulas above are machine-confirmed for n = 4..7 in `c1b_frame.py`.

**Proof of (Z_n), Riemannian.**
- First, sum_sigma eps_sigma sig(K_s'; K_sm) = delta tau = k! delta delta theta = 0 on actual fields, by (Dsig) and (D2_n). It is
  also algebraically zero (C1, column Dd): the two P's sit in different slots and the terms cancel in pairs. Drop that term.
- **Slot structure.** Call slot j the pair xi_j = (K_j, P_j). Every remaining term contains each slot exactly once, either as
  K_j or as P_j, and contains exactly one P_j in total, plus P^Z. The vector Z itself never appears.
  - So Ygauge is alternating multilinear in (xi_1..xi_m) and linear in P^Z.
  - Expanding xi_j = (K_j, 0) + (0, P_j) gives Ygauge = sum_j +- F(K_1..^K_j..K_m; P_j, P^Z), with one function F alternating in
    its k vectors.
  - So it suffices to show F = 0. By (S6), take the vectors as e_1..e_k, put P_m = P, P^Z = Q, and let T = span(e_{n-2}, e_{n-1}, e_n).
- **Frame computation.** Put p_c = (1/2) eps_cde P_de and q_c = (1/2) eps_cde Q_de on T. These are the 3D duals of the
  T-blocks.
  - tau -> k! omega(e_1..e_k; P) = 2 k! p. Only sigma with sm = m survive.
  - The -nabla_tau Z term and the -nabla_{omega(K';Z)} K_last term give -i_tau Q - k! i_{omega(e..;Q)} P = -2 k! (i_p Q + i_q P).
  - The sig(K_s'; Z) K_sm term needs slot m inside sig, with K_sm in {e_1..e_k}. On U_l = span(e_l) + T, sig is the 4D
    pairing 2(-1)^(k-l) <P, *_4 Q>_{U_l}, and <P, *_4 Q>_{U_l} = -2[(i_q P)_l + (i_p Q)_l].
  - This term therefore equals +2 k! sum_{l<=k} [(i_q P)_l + (i_p Q)_l] e_l. It cancels the W-components of the first two kinds
    exactly.
  - The T-components that remain are -2 k! [(i_p Q)_b + (i_q P)_b] = -2 k! eps_abc (p_a q_c + q_a p_c) = 0 (b in T), because
    the cross product is antisymmetric. QED (Riemannian).
- In 4D (k = 1) this is PROOF-K's (Z). The (F1)/(F2) quaternion relations used there were a 4D shortcut, not the mechanism.
- Every intermediate formula above is machine-confirmed exactly in `c1b_frame.py` for n = 4..7.

**Any signature (both identities).**
- Both identities have the form s * C(g, g^-1, data) = 0, with C polynomial. Each is linear in eps.
- They hold for every positive-definite g in every basis (tensoriality from the orthonormal frame). So C vanishes on an open
  set of symmetric matrices, hence identically on det g != 0.
- This is the PROOF-K transfer argument (PROOF-K.md lines 171-177, OPENED; accepted in REFEREE-K1.md line 50, OPENED).
- Directly checked: exact integer arithmetic in Riemannian, Lorentzian and (2, n-2) signature, n = 4..7 (C1).

## 2. A remark that falls out: S(Z) is divergence-free on ANY metric
The divergence computation in Sec 3 uses only Lemma 0, (Dsig) and (Z_n), none of which needs Einstein. So div S(Z) = 0 for
every metric with n-2 commuting Killing fields. Einstein is needed only for the constancy of tr S (Lemma 2), and hence for
div H, and for the eigenvalue. Machine: on the non-Einstein control brane7BAD, div H = 0 (its kappa = 0 trivially) while the
eigen-equation fails.

## 3. The theorem

**Theorem.** Let (M^n, g) be connected and oriented, n >= 4, any signature, Ric = Lambda g. Let K_1..K_{n-2} be Killing fields
with [K_i, K_j] = 0, and Z in their constant-coefficient span. Then H(Z) is trace-free, div H(Z) = 0, and
Delta_L H(Z) = 2n Lambda H(Z). Linear independence of the K_i is not needed. If they are dependent, theta = 0 and H(Z) may vanish.

*Proof.* Write S(Z) = sum_i c_i U_i . w_i over two families indexed by sigma in S_m:
- family A: (U, w, c) = (Z, omega(K_s'; K_sm), eps_sigma), with theta_i := theta(K_s', K_sm) = eps_sigma theta;
- family B: (U, w, c) = (K_sm, omega(K_s'; Z), eps_sigma), with theta_i := theta(K_s', Z) = z_sm eps_sigma theta (alternating
  in the entries, Z = sum z_j K_j).

**Divergence.**
- For U Killing and L_U w = 0 (Lemma 0): div(U.w) = (1/2)(nabla_U w + nabla_w U + (div w) U) and nabla_U w = L_U w + nabla_w U.
  So div(U.w) = nabla_w U - (1/2) sig_w U.
- Hence div S = -Ygauge, which is 0 by (Z_n).
- tr S is constant (Lemma 2). So div H = div S - (1/n) d tr S = 0.

**Eigenvalue.**
- Lemma 3 with (D1_n) and (D3_n), for each term:
  Delta_L(U_i.w_i) = U_i.(d sig_i + 2 Lambda delta theta_i + 2 Lambda w_i) + 2 Lambda {theta_i, P^{U_i}} - L_{nabla_{w_i} U_i} g.
- Since U.df = (1/2) L_{fU} g for U Killing, the sig-terms and the last terms add up to L_Y g with Y = Ygauge = 0 by (Z_n).
  This is the same vector as in the divergence. So

      Delta_L S = 2 Lambda S + 2 Lambda sum_i c_i [ U_i . delta theta_i + {theta_i, P^{U_i}} ].

- Family A gives (n-2)! [Z.delta theta + {theta, P^Z}].
- Family B gives sum_sigma z_sm [K_sm.delta theta + {theta, P^{K_sm}}] = k! [Z.delta theta + {theta, P^Z}].
- The total is (n-1) k! [Z.delta theta + {theta, P^Z}] = (n-1) Z.tau + (n-1) k! {theta, P^Z}, by (D2_n).
- (I_n) with Y = P^Z, using omega(..; Z) = 2 i_{..} *P^Z and <theta, P^Z> = kappa_Z (Lemma 2a), gives
  k! {theta, P^Z} = sum_sigma eps_sigma K_sm . omega(K_s'; Z) - k! kappa_Z g.
- So the bracket sum is (n-1) S - (n-1) k! kappa_Z g = (n-1) S - (tr S) g (Lemma 2c), and

      Delta_L S = 2 Lambda S + 2(n-1) Lambda S - 2 Lambda (tr S) g = 2n Lambda (S - (tr S/n) g) = 2n Lambda H.

- Delta_L g = 0 on Einstein metrics, so Delta_L H = Delta_L S = 2n Lambda H. QED.

**Where each hypothesis enters.**
- Einstein: (S2) in D1_n step b; (S3) and Ric.h = Lambda h in Lemma 3; Delta_L g = 0; constancy of kappa (through D1_n).
- Commutation: only through Lemma 0 (Cartan in D1_n, kappa constancy, L_U w = 0 in the divergence).
- Dimension: nowhere, beyond k = n-3 >= 0. The same algebra also holds at n = 3 (C1 n = 3 exact; round S^3: Delta_L = 6 Lambda
  to 2e-41). n = 3 is outside the claim, and there Einstein means constant curvature.
- Signature: only through the transfer step of Lemma 4_n.

## 4. Mechanism: 2 Lambda + 2(n-2) Lambda + 2 Lambda (seat H's sketch, now exact where it can be)
- From (0.1) and (D1_n): d alpha_l = z_l [(n-2)! + k!] 2 Lambda theta = 2 Lambda (n-1) k! z_l theta.
- So beta_l := alpha_l - z_l ((n-1)/(n-2)) tau is closed for every Lambda, and K_l . beta_l is locally L_{f K_l} g.
- Hence H(Z) = ((n-1)/(n-2)) tf(Z.tau) modulo locally-gauge tensors and multiples of g. This is seat H's statement.
- On Z.tau, Lemma 3 splits the eigenvalue into three parts:
  - 2 Lambda from the Killing factor;
  - 2(n-2) Lambda from Delta_H tau = delta d tau = (n-2)! 2 Lambda tau/k!;
  - 2 Lambda from the coupling {d tau, P^Z} = (n-2)! 2 Lambda {theta, P^Z}, which by (I_n) is 2(n-2) Lambda sum eps K_sm.omega(..;Z),
    i.e. 2 Lambda Z.tau mod the same gauge.
- Total 2n Lambda. As in PROOF-K-FIXES item 4 (OPENED, line 9), this is a bookkeeping quotient: in the true quotient by all
  gauge tensors only the class of H(Z) survives, with eigenvalue 2n Lambda. The Theorem upgrades this to an exact statement,
  because Ygauge = 0 identically.
- For n = 4: (n-1)/(n-2) = 3/2, matching PROOF-K's "(3/2) A.nu".

## 5. Gauge questions

**Lambda = 0: locally pure gauge (scope: PROOF-K-FIXES items 1-2).**
- Every alpha_l is closed (d alpha_l = 2 Lambda (n-1) k! z_l theta = 0). On a simply connected region put d phi_l = alpha_l / 2.
- Then K_l . alpha_l = L_{phi_l K_l} g, and

      H(Z) = L_X g - ((n-1)(n-3)! kappa_Z / n) g,      X = sum_l phi_l K_l.

- If the torus has an axis, kappa = 0 and H(Z) is locally pure gauge. Otherwise H(Z) is gauge plus a constant rescaling of g.
- On compact quotients, or with periodic orbits, the phi_l can be multivalued. REFEREE-K1 found them linear in the Killing
  coordinates on Kasner (REFEREE-K1.md lines 89-96, OPENED). So "pure gauge" is local only.
- For n = 4 this reproduces PROOF-K Sec 4 with alpha_1 = omega_AB - 2 omega_BA and alpha_2 = omega_AA, and d alpha_1 = 6 Lambda theta.
- Machine: d alpha_l = 0 on Kerr x R and Kerr x R^3 (column AL), and Delta_L H = 0, div H = 0 there.

**Lambda != 0: nowhere locally gauge, and nowhere locally zero.**
- *No-gauge lemma* (REFEREE-K2.md lines 63-69, OPENED; re-proved here for every n). Let h be TT with Delta_L h = mu h,
  mu != 2 Lambda, and suppose h = L_X g + c g on an open set. Then:
  - tr h = 0 gives div X = -nc/2, a constant.
  - div h = 0 gives nabla^2 X + Lambda X = 0, i.e. Delta_H X = 2 Lambda X.
  - By (S7), Delta_L h = 2 Lambda L_X g. Comparing with mu (L_X g + c g) gives L_X g proportional to g, so h is a multiple of
    g. Trace-free then forces h = 0.
  - Here mu = 2n Lambda != 2 Lambda.
- *Non-vanishing lemma (new).* Suppose Lambda != 0 and Z != 0. Work at points where K_1..K_m are independent and span a
  non-degenerate m-plane, i.e. the Gram matrix G_ij = g(K_i,K_j) is invertible. This is automatic in Riemannian signature and
  generic in Lorentzian. Then H(Z) vanishes on no open set. Proof:
  - Suppose H(Z) = 0 on an open set. Then S = c g there, with c constant.
  - For X in K-perp, a non-degenerate 2-plane, S(X,X) = sum_l K_l(X) alpha_l(X) = 0. So c = 0, and then kappa_Z = 0 by Lemma 2c.
  - From sum_l K_l . alpha_l = 0: putting X in K-perp gives alpha_l(X) = 0, so alpha_l = sum_j a_lj K_j. Then independence of the
    K_l . K_j forces a to be antisymmetric.
  - But alpha_l(K_i) is computed from (0.1): alpha_l(K_i) = k! (z_l kappa_i + delta_il kappa_Z). This needs tau(K_i) = k! kappa_i
    and (*dZ)(K_1..^K_l..K_m, K_i) = delta_il (-1)^(m-l) kappa_Z.
  - So a G = k! z kappa^T, which has rank at most 1. An antisymmetric matrix of rank at most 1 is zero. So alpha_l = 0 for every l.
  - But d alpha_l = 2 Lambda (n-1) k! z_l theta != 0 for z_l != 0, since theta != 0 where the K's are independent.
    Contradiction. QED.
- Together: for Lambda != 0, H is injective on t (so the image has dimension m, matching seat H's H_rank = m), and each nonzero
  H(Z) is a genuine, nowhere-locally-gauge TT eigentensor on the non-degenerate-orbit region.
  - For n = 4 this strengthens REFEREE-K2's "K vanishes on no open set unless A, B dependent". Its hypothesis was "A non-null";
    here it is "span(A,B) non-degenerate", and the argument covers kappa != 0.
- Not covered: open sets on which the orbit m-plane is degenerate (null orbits), and neutral signature with totally null
  K-perp. Machine: H != 0 on kaig7null (a null field inside a non-degenerate orbit), min |H| = 18.
- Physics wording: PROOF-K-FIXES item 10 (OPENED, lines 21-23) applies verbatim. "Physical" means only "not L_X g + c g". In
  (A)dS these modes are non-normalizable source-type solutions, and for Lambda > 0 the mass label is tachyonic.

## 6. Machine checks (separate from the proof)

**C1 `c1_algebra.py` (exact integer arithmetic, `c1_algebra.log`).**
- Setup: n = 4, 5, 6, 7. Signatures Riemannian, Lorentzian, (2, n-2). Two seeds each, so 24 cases. g = B^T E B with B
  unimodular, so g and g^-1 are integral. K_i, Z, P_i, P^Z, Y are random integers with NO commutation constraint.
- Results:
  - (I_n): residual exactly 0, with beta = -<theta, Y> exactly.
  - (Z_n): |Ygauge| = 0 exactly.
  - Dd: sum eps sig(K'; K_last) = 0 exactly.
- Controls fire in all 24 cases: coefficient 1/k! instead of 2/k! in (I_n) gives residual 344 up to 1.8e14; flipping the sign
  of the last term of (Z_n) gives |Y| 1328 up to 5.2e13.
- `c1_n3.py`: the same identities hold at n = 3.
- `c1b_frame.py`: every intermediate formula of the two hand proofs (block structure of {theta,Y}, the 3D-dual
  formulas, term-by-term split of (Z_n)) matches exactly for n = 4..7.

**C2 `c2_metrics.py` + `summarize.py` (`summary.md`, `c2_<case>.log/json`).**
- Method: seat H's 40-digit jet engine, two points per case. The Einstein and Killing residuals of each input metric are
  checked in-run.
- Fields: Z runs over every K_l and over a generic combination z = (1, -2/3, 1/2, 3/7, -5/4).
- Relative errors are taken against the object's own scale.

| case (n) | Lambda | sig | kappa_K | D1n | Dsig | D2n | L3 | eig 2n Lambda | div H | tr S = (n-1)k! kappa | AL | null (2n-1) Lambda | P-sign ctrl |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| kds4 (4) Kerr-dS | 1/2 | L | 0, 0 | 7e-41 | 3e-41 | 2e-41 | 2e-41 | 2e-40 | 2e-41 | exact | 1e-40 | 0.12 | 2.8 |
| kaig4 (4) Kaigorodov | -3 | L | **-3**, 0 | 9e-41 | 0 | 2e-41 | 5e-41 | 9e-41 | 1e-42 | exact (-9 = -9) | 1e-39 | 0.12 | 10 |
| kerrR1 (5) Kerr x R | 0 | L | 0 | 9e-41 abs (d omega = 0) | 2e-41 | 2e-41 | 3e-41 | 8e-41 | 2e-41 | exact | 2e-40 | n/a | 0.32 |
| kads5 (5) Kerr-AdS5 | -4 | L | 0 | 1e-41 | 2e-39 | 3e-41 | 2e-41 | 3e-41 | 2e-42 | exact | 1e-38 | 0.10 | 0.65 |
| kaig5 (5) | -4 | L | **-4** | 2e-41 | 0 | 1e-41 | 2e-41 | 4e-41 | 6e-43 | exact | 1e-39 | 0.10 | 10 |
| s2xs3 (5) | 1 | R | 0 | 5e-41 | 5e-41 | 1e-41 | 4e-41 | 3e-41 | 2e-42 | exact | 4e-40 | 0.10 | 3.6 |
| s3xs3 (6) | 1 | R | 0 | 8e-41 | 5e-41 | 3e-41 | 2e-41 | 2e-40 | 5e-42 | exact | 1e-39 | 0.083 | 5.0 |
| kaig6 (6) | -5 | L | **-5** | 2e-41 | 0 | 2e-41 | 4e-41 | 7e-41 | 8e-43 | exact | 2e-38 | 0.083 | 12 |
| ads4xh2 (6) | -3 | L | 0 | 4e-41 | 7e-40 | 2e-41 | 1e-41 | 7e-41 | 1e-41 | exact | 3e-39 | 0.083 | 1.8 |
| **kaig7 (7)** non-OT AdS wave | -6 | L | **-6** | 2e-41 | 0 | 2e-41 | 4e-41 | 3e-40 | 4e-42 | exact (kappa != 0) | 6e-37 abs | 0.071 | 13 |
| **kaig7null (7)** (d_u, d_v null, d_x1..3) | -6 | L | 0 | 2e-41 | 0 | 1e-41 | 4e-41 | 4e-40 | 0 | exact | 6e-37 abs | 0.071 | 13 |
| **ads4xh3 (7)** AdS4-brane x H^3 | -3 | L | 0 | 4e-41 | 4e-40 | 2e-41 | 3e-41 | 2e-40 | 2e-41 | exact | 9e-38 abs | 0.071 | 0.93 |
| **brane7L (7)** AdS7 black brane, tilted fields | -6 | L | 0 | 2e-41 | 0 | 1e-41 | 1e-41 | 2e-40 | 0 | exact | 2e-37 abs | 0.071 | 0.80 |
| **brane7E (7)** Euclidean AdS7 brane | -6 | R | 0 | 2e-41 | 0 | 1e-41 | 1e-41 | 2e-40 | 0 | exact | 2e-37 abs | 0.071 | 0.80 |
| **brane7dS (7)** Lambda > 0 cosmological brane | **+6** | L | 0 | 4e-41 | 0 | 2e-41 | 2e-41 | 7e-40 | 0 | exact | 3e-37 abs | 0.071 | 0.78 |
| **kerrR3 (7)** Kerr x R^3 | 0 | L | 0 | 9e-41 abs (d omega = 0) | 2e-41 | 2e-41 | 3e-41 | 4e-40 | 1e-40 | exact | 1e-38 | n/a | 0.32 |
| s3 (3) round S^3 (remark, outside claim) | 1 | R | 0.943 | 2e-41 | 0 | 3e-41 | 3e-41 | 2e-41 | 7e-42 | exact | 8e-41 | 0.17 | - |
| **brane7BAD (7) NON-Einstein control** | - | L | 0 | **0.29 FAILS** | 0 | 1e-41 | **0.037 FAILS** | **0.012 FAILS** | 0 (Sec 2) | - | **59 FAILS** | - | - |

How to read the table:
- D1n: every sorted (n-3)-subset V and every torus field X, against |d omega|. Control "-2 Lambda" gives relative 2.0 for every
  Lambda != 0 case.
- Dsig: engine divergence against the algebraic sig.
- D2n: two tuples, (K_1..K_m) and (K_2..K_m, Z).
- L3: arbitrary polynomial w. The control (sign of L_Y g flipped) fails at relative 0.03-2.3 in every case.
- eig: |Delta_L H - 2n Lambda H| / max(|Delta_L H|, |H|).
- AL: S = sum K_l.alpha_l; d alpha_l = 2 Lambda (n-1) k! z_l theta; alpha_l(K_i) = k!(z_l kappa_i + delta_il kappa_Z);
  beta_l closed. The 7D AL entries are absolute values against |H| ~ 20-3500.
- min |H(Z)| over all Z and points is >= 0.23. Every H(Z) is nonzero.
- In both Ricci-flat cases the "-2 Lambda" control and the null are meaningless, since Lambda = 0.
- The non-Einstein control is the first draft of the 7D brane with the wrong power m/r^5. Its Einstein residual is 0.32
  relative. It fails D1n, Lemma 3, the eigen-equation and the alpha-structure, while div H stays 0, exactly as Sec 2 predicts.

Engine-copy integrity: `proofH/hjet.py`, `jet_k2copy.py` and `metrics.py` have the sha256 recorded in SEALS-H5.txt. Seat H's
own n = 4, 5, 6 scans (H5.json: dims m at 2n Lambda, nulls at 2n +- 1 empty) are consistent with every row above. I did not
re-run them.

## 7. Fully proved vs gaps

**Proved (one seat, unrefereed):**
- The Theorem for every n >= 4, every signature, every sign of Lambda.
- The n = 4 reduction.
- Lemma 1_n, Lemma 2_n, (I_n) and (Z_n), with their real reason: linearity in Xi, a simple 2-form, and the 3D cross product.
- The mechanism count, the Lambda = 0 local gauge formula, and the Lambda != 0 no-gauge and non-vanishing statements on the
  non-degenerate-orbit region.

**Gaps / for the referee:**
1. Signs. The (-1)^n in D1_n step a and the (-1)^(m-j) relabellings in (D2_n) and (0.1) are hand-derived, then machine-confirmed
   (D1n, D2n, AL). A referee should redo step a in n = 5 by hand.
2. The (Z_n) frame computation: the sign of the sig-term (2(-1)^(k-l) <P, *_4 Q>, then -2[(i_qP)_l + (i_pQ)_l]) was derived by hand
   and is confirmed term by term in `c1b_frame.py`. A hand re-derivation by a second seat is owed.
3. Null or degenerate orbit regions, and neutral signature with totally null K-perp: the non-vanishing lemma is not proved
   there. The Theorem itself holds there.
4. (S1)-(S7) are STANDARD and not re-opened. (S7) is used only in the no-gauge lemma.
5. Prior art for general n was **not searched** by this seat. The twist-constancy ingredient is classical (Emparan-Reall
   generalised Weyl; Harmark; the toric/rod-structure literature; Li-Sun 2610.10425 per PRIOR-ART-K, OPENED there, not by me).
   The identity Delta_L H = 2n Lambda H, and its family H(Z), were found OPEN only for n = 4 (PRIOR-ART-K.md lines 120-124,
   OPENED). A gate with Zenodo is owed for general n.
6. 7D examples are non-compact, or products with hyperbolic factors. No compact Lambda > 0 Einstein 7-manifold with an
   isometric T^5 was found (products of spheres give rank 4 at most). Not searched further.
7. The S^n reading (TT level k = n-1, 2n Lambda = Casimir) is from REFEREE-K2's exploration (REFEREE-K2.md line 125, OPENED). It
   was not re-derived here.

**Gear for the next fight:**
- Lemma 0-4 are a complete toolkit for any tensor built from torus twists.
- (Z_n) says the gauge vector of every alternating twist combination of this shape vanishes pointwise, with no constraint.
- Sec 2: S(Z) is divergence-free on any metric with an (n-2)-torus. That may be useful in Einstein-Maxwell or other
  non-Einstein settings, where REFEREE-K2 found K still TT but not an eigentensor.
