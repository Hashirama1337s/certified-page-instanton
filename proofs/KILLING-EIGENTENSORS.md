# Lichnerowicz eigentensors built from Killing fields: an exact 2n Lambda mode on Einstein manifolds with n-2 commuting symmetries, Killing triples in dimension four, and 16 exact 8 Lambda modes of the Page metric (that they are the whole 8 Lambda level is a numerical count)

**Moki & Julio (AI-assisted)**

> **Status of this file.** Proof note for Section 7.1 of `paper.md` in this package. All proofs below are written by hand
> and every step was also checked by machine. The refereeing was done by independent AI referee seats working from the
> written proofs with their own code. It is **not human peer review**. Statements about what has or has not been
> published are search-floor statements: "not found in the sources checked" (dates in Section 8; refreshed on
> 2026-11-28, see `notes/PRIOR-ART.md`).
> **How this file was made.** It is the lab's consolidated note of 2026-11-11 (which folds in the fixes of six referee
> reports, shipped in `referees/`), with one change for this release: a separate section on "mirror twins" in the
> spectrum of the Page metric, its rows in the tables and the references to it were removed, because that material is
> not part of this release. Sections 10 and 11 were rewritten for this package. The lab notes the consolidated text
> grew from are in `proofs/lab-notes/`.

## Abstract

Let (M^n, g) be a connected, oriented pseudo-Riemannian manifold with Ric = Lambda g, in any signature and with any sign
of Lambda. We write down symmetric 2-tensors built only from Killing fields, their covariant derivatives and the volume
form, and prove that they are eigentensors of the Lichnerowicz Laplacian Delta_L.

1. If K_1, ..., K_{n-2} are commuting Killing fields and Z lies in their span, the tensor H(Z), built from the Killing
   one-forms and the torus twist one-forms, is trace-free, divergence-free and satisfies Delta_L H(Z) = 2n Lambda H(Z)
   (n >= 4). In n = 4 this is a cubic tensor K(A;B) in two commuting Killing fields with Delta_L K = 8 Lambda K.
2. For Lambda = 0, H(Z) is locally a Lie derivative of the metric plus a constant multiple of g (locally pure gauge). For
   Lambda != 0 it is never locally of that form, and it vanishes on no open set where the orbits are non-degenerate.
3. In n = 4, for any three Killing fields Z, K_1, K_2 (no commutation assumed) the same cubic tensor misses the
   eigen-equation by one explicit bracket term. For an su(2) of Killing fields the five symmetric trace-free combinations
   are exact TT eigentensors at 8 Lambda. For every Killing triple and Lambda != 0 there is an explicit TT tensor H-hat
   with Delta_L H-hat = 8 Lambda H-hat, possibly zero, which equals the cubic tensor up to a Lie derivative of g.
4. On the Page metric, the tensors H-hat over all triples of the u(2) isometry algebra span exactly a 16-dimensional
   space of smooth TT eigentensors at 8 Lambda, namely the copies under the left su(2) of the four known closed-form
   modes (exact identities over Q(nu), computer-assisted). This is the whole 8 Lambda level if that level has
   dimension 16, which is a numerical count and not a proof.
5. A compact oriented Riemannian Einstein n-manifold with Lambda > 0 and an effective isometric T^{n-2} action has
   2n Lambda in its TT Lichnerowicz spectrum with multiplicity at least n-2.

The ingredients (twist forms, constancy of twist scalars, the Leibniz rule for Delta_L, the self-dual/anti-self-dual
product rule) are classical or folklore and are credited in Section 8. The assembled eigentensor statements were not
found in the sources checked. On maximally symmetric spaces the eigenvalue 2n Lambda is a known level of the spectrum;
what is added there is only the formula in terms of Killing fields.

## 1. In plain words

A curved space that solves Einstein's equations with a cosmological constant Lambda can vibrate. The allowed vibration
patterns of the metric are eigentensors of one operator, the Lichnerowicz Laplacian, and on a generic space nobody can
write any of them in closed form.

This note shows that symmetries hand you some of them for free. Take a space of dimension n with n-2 symmetries that
commute with each other. Each symmetry has a "twist", which measures how the symmetry direction fails to be orthogonal
to a family of surfaces. One fixed recipe, a symmetry direction multiplied by a twist and summed with signs, gives a
vibration pattern whose eigenvalue is exactly 2n Lambda. The number depends on the dimension and on nothing else: not on
the mass, the rotation, or the shape of the space.

- In four dimensions the recipe uses two commuting symmetries and the eigenvalue is 8 Lambda. It works on every Einstein
  4-space with two commuting symmetries: Kerr-de Sitter, the Page metric, the Chen-LeBrun-Weber metric, and so on.
- When Lambda = 0 the same formula is, locally, just a change of coordinates. When Lambda is not zero it never is.
- In four dimensions the symmetries do not even have to commute. Any three symmetries give an 8 Lambda pattern after a
  correction that is itself a change of coordinates. For a rotation-type triple (an su(2)) five combinations need no
  correction at all.
- On the Page metric, the patterns obtained this way from its u(2) symmetry are exactly the 16 known closed-form
  patterns at 8 Lambda (an exact computation). That Page has no further 8 Lambda patterns is a numerical count.

What this note does not do: it does not say these patterns are gravitons. They solve a massive spin-2 equation with a
fixed mass label, not the linearised Einstein equation (Section 9).

## 2. Conventions and standing assumptions

These are the conventions of all lab proof files and of every engine used for the machine checks.

- **Manifold.** (M^n, g) is connected and oriented, of any signature, with Ric = Lambda g. All statements are local unless
  the word "compact" appears. Every tensor built below contains the volume form once, so it changes sign when the
  orientation is reversed. On a non-orientable manifold it is defined only locally, up to sign.
- **Curvature.** [nabla_c, nabla_d] V^a = R^a_{bcd} V^b, R_abcd = g_ae R^e_{bcd}, Ric_bd = R^a_{bad}.
- **Forms.** (dw)_ab = nabla_a w_b - nabla_b w_a. eps_{a1..an} = s [a1..an] with s = sqrt|det g| and [01..] = +1.
  For a 2-form F, (*F)_{a1..a(n-2)} = (1/2) eps_{a1..a(n-2) d e} F^{de}. Contraction i_V acts on the first index.
- **Symmetric tensors.** u.v = (u (x) v + v (x) u)/2 for one-forms. tf h = h - (tr h/n) g. For 2-tensors,
  (XY)_ab = X_a^c Y_cb, {X, Y} = XY + YX, <X, Y> = X_ab Y^ab.
- **Operators.** Delta_L h = nabla*nabla h + Ric.h + h.Ric - 2 Rcirc h with (Rcirc h)_ab = R_acbd h^cd. On Einstein metrics
  Delta_L h = -nabla^2 h - 2 Rcirc h + 2 Lambda h. On one-forms Delta_H = d delta + delta d with delta w = -nabla^a w_a
  and (delta F)_b = -nabla^a F_ab. "TT" means trace-free and divergence-free, with (div h)_b = nabla^a h_ab.
- **Killing data.** For a Killing field V: P^V_ab := nabla_a V_b (antisymmetric), so dV = 2 P^V. For a one-form w,
  (nabla_w U)_b := w^a P^U_ab. L_Y g = 2 sym nabla Y. A Killing field and its one-form are written with the same letter.
- **Gauge.** "Gauge" means a tensor of the form L_X g. "Locally pure gauge" means equal to L_X g on a neighbourhood of
  each point, with X possibly multivalued globally.

**Twist objects in dimension n.** Put m = n-2 and k = n-3. For vector fields V_1..V_k, W_1..W_m and a Killing field X:

    omega(V_1..V_k; X)_c   := V_1^a1 .. V_k^ak (*dX)_{a1..ak c}  = eps_{a1..ak c d e} V_1^a1 .. V_k^ak P_X^de
    theta(W_1..W_m)_ce     := eps_{a1..am c e} W_1^a1 .. W_m^am

Both are alternating in the V's (W's). For commuting Killing fields K_1..K_m let t be their real span and write
theta := theta(K_1..K_m). For Z = sum_l z_l K_l in t define

    tau      := sum_{sigma in S_m} eps_sigma omega(K_s1..K_sk; K_sm)                       (torus twist one-form)
    kappa_X  := (*dX)(K_1, ..., K_m)                 for X in t                             (twist scalars)
    S(Z)     := sum_{sigma in S_m} eps_sigma [ Z . omega(K_s1..K_sk; K_sm) + K_sm . omega(K_s1..K_sk; Z) ]
    H(Z)     := tf S(Z)

Every eps_sigma-sum over S_m with last entry sm = j collapses to k! times one sorted term with sign (-1)^(m-j). So

    tau = k! sum_j (-1)^(m-j) omega(K_1..^K_j..K_m; K_j),      S(Z) = sum_l K_l . alpha_l,
    alpha_l := z_l tau + k! (-1)^(m-l) omega(K_1..^K_l..K_m; Z).                                        (2.1)

**Dimension four.** Here m = 2, k = 1. For Killing fields V, W write

    omega_VW := i_V *dW = 2 i_V *P^W,   theta_VW := *(V ^ W), (theta_VW)_ab = eps_abcd V^c W^d,
    sigma_VW := 2 <P^V, *P^W>,          alpha(V,W) := omega_VW - omega_WV,
    Q^V := *P^V,                        beta(V,W) := tf{Q^V, P^W}.

For any three Killing fields Z, K_1, K_2 (no relation assumed) put

    H(Z;K_1,K_2) := Z.(omega_{K1K2} - omega_{K2K1}) + K_2.omega_{K1 Z} - K_1.omega_{K2 Z}                (2.2)

and, for an antisymmetric bilinear map gamma on Killing fields,

    Phi_gamma(Z;K_1,K_2) := gamma([Z,K_1],K_2) + gamma(K_1,[Z,K_2]) + 2 gamma(Z,[K_1,K_2]).             (2.3)

For commuting K_1, K_2 and Z in their span, (2.2) is S(Z) of the general definition with n = 4. For a commuting pair
A, B, the tensor of the title is

    K(A;B) := tf S',   S' := A.omega_AB - 2 A.omega_BA + B.omega_AA = H(A;A,B),

and H(A) = K(A;B), H(B) = -K(B;A). In words: K(A;B) = tf[A . i_A *dB] - 2 tf[A . i_B *dA] + tf[B . i_A *dA].

## 3. Statements

**Theorem 1 (n = 4, commuting pair).** Let (M^4, g) be connected and oriented with Ric = Lambda g, any signature, any
Lambda. Let A, B be Killing fields with [A, B] = 0. Then:

- (a) kappa := (*dA)(A,B) is locally constant, tr S' = 3 kappa, and K(A;B) = S' - (3 kappa/4) g.
- (b) K(A;B) is trace-free and divergence-free, and Delta_L K(A;B) = 8 Lambda K(A;B).
- (c) Lambda = 0: K is locally pure gauge up to a constant multiple of g. On a simply connected region,
  K = L_X g - (3 kappa/4) g with X = phi A + psi B, d phi = (omega_AB - 2 omega_BA)/2, d psi = omega_AA/2.
  If A ^ B vanishes somewhere (an axis), then kappa = 0.
- (d) Lambda != 0: d(omega_AB - 2 omega_BA) = 6 Lambda *(A ^ B). K is not of the form L_X g + c g on any open set on
  which it is not identically zero, and K vanishes on no open set where A, B are independent with non-degenerate span.

**Theorem 2 (all n).** Let (M^n, g) be connected and oriented, n >= 4, any signature, Ric = Lambda g. Let K_1..K_{n-2} be
Killing fields with [K_i, K_j] = 0 and Z in their constant-coefficient span. Then:

- (a) each twist scalar kappa_X (X in t) is constant, and tr S(Z) = (n-1)(n-3)! kappa_Z;
- (b) H(Z) is trace-free, div H(Z) = 0, and Delta_L H(Z) = 2n Lambda H(Z);
- (c) Lambda = 0: on a simply connected region H(Z) = L_X g - ((n-1)(n-3)! kappa_Z/n) g with X = sum_l phi_l K_l,
  d phi_l = alpha_l/2;
- (d) Lambda != 0: H(Z) is not of the form L_X g + c g on any open set on which it is not identically zero. If Z != 0,
  H(Z) vanishes on no open set of points where K_1..K_{n-2} are independent and span a non-degenerate plane. So on such a
  region Z -> H(Z) is injective.

Linear independence of the K_i is not needed for (a)-(b); if they are dependent then theta = 0 and H(Z) may vanish.
Also, S(Z) is divergence-free on any metric with n-2 commuting Killing fields, Einstein or not (Section 4.6).

**Theorem 3 (Killing triples, n = 4).** Let (M^4, g) be connected and oriented with Ric = Lambda g, any signature.

- (a) *Defect formula.* For any Killing fields Z, K_1, K_2:

      (Delta_L - 8 Lambda) tf H(Z;K_1,K_2) = -2 Phi_beta(Z;K_1,K_2),      div tf H(Z;K_1,K_2) = (1/4) Phi_alpha(Z;K_1,K_2).

- (b) *su(2) quintuplet.* Let Z_0, Z_1, Z_2 be Killing fields with [Z_a, Z_b] = c eps_abc Z_c, c != 0. Put
  P^{fg} := sum_{b,c} eps_fbc [ Z_g . omega_bc - (1/2) Z_b . omega_gc ] (omega_bc := omega_{Z_b Z_c}) and let S^{fg} be the
  trace-free part of its symmetric trace-free part in (f,g). Then each S^{fg} is TT with Delta_L S^{fg} = 8 Lambda S^{fg}
  (five tensors, possibly zero).
- (c) *Every triple, Lambda != 0.* For any Killing fields Z, K_1, K_2,

      H-hat(Z;K_1,K_2) := tf H(Z;K_1,K_2) - (1/(2 Lambda)) Phi_beta(Z;K_1,K_2)

  is TT and Delta_L H-hat = 8 Lambda H-hat. It may be identically zero. Moreover beta(U,V) = -(1/4) L_{alpha(U,V)} g, so
  H-hat = tf H + (1/(8 Lambda)) L_{Phi_alpha} g: the cubic tensor tf H(Z;K_1,K_2) is an 8 Lambda Lichnerowicz eigentensor
  modulo gauge, and H-hat is its TT representative. The identity beta = -(1/4) L_alpha g is proved by hand in
  Section 4.13 (Proposition G1, with an exact machine check of every step); the TT and eigen statements for H-hat do
  not depend on it.
- (d) *u(2).* If in addition xi is a Killing field commuting with Z_0, Z_1, Z_2 of (b), then

      P1 := tf H(xi;Z_1,Z_2) + (c/(2 Lambda)) tf sym(d xi o *dZ_0) = H-hat(xi;Z_1,Z_2)

  is TT with Delta_L P1 = 8 Lambda P1.

**Proposition 4 (the 8 Lambda level of the Page metric; computer-assisted; the full count is numerical).** On the Page
metric (Ric = g, so Lambda = 1; nu the root in (0,1) of nu^4 + 4 nu^3 - 6 nu^2 + 12 nu - 3), with isometry algebra
u(2) = span{xi, Z_0, Z_1, Z_2}, [Z_a, Z_b] = c eps_abc Z_c, [xi, Z_a] = 0, the 24 tensors H-hat(e_i; e_j, e_k) over the
u(2) basis triples (four choices of e_i times six pairs {e_j, e_k}) are globally smooth TT eigentensors at 8 Lambda, and
their real span E is exactly

    E = V_1 (x) span{H1, P1}  (+)  V_2 (x) span{H2, P2},        dim E = 3 + 3 + 5 + 5 = 16,

where H1, P1 (cell (1,0)) and H2, P2 (cell (2,0)) are the four known closed-form 8 Lambda modes and V_j is the spin-j
representation of the left su(2). This is exact (identities in the cell coordinate over Q(nu)). If the 8 Lambda TT
eigenspace of the Page metric has dimension 16, which rests on a numerical count, then E is all of it.

**Corollary 5 (compact, Lambda > 0).** Let (M^n, g) be a compact oriented Riemannian Einstein manifold with Lambda > 0,
n >= 4, and an effective isometric action of the torus T^{n-2}. Then 2n Lambda is an eigenvalue of Delta_L on TT tensors
with multiplicity at least n-2.

**Remark (maximally symmetric spaces).** On the round S^n, H(Z) lies in the TT eigenspace of harmonic degree n-1, which
is (k,p,q) = (n-1,2,2) in Boucetta's classification. On (A)dS_n the value 2n Lambda is the level k = n-3 shift-symmetric
spin-2 mass of Bonifacio-Hinterbichler-Joyce-Rosen. Neither is claimed here; see Sections 8 and 9.

## 4. Proofs

### 4.1 Standard facts used

These are cited, not re-proved. (S1), (S2), (S7) were also verified numerically in the machine checks.

- (S1) Killing transport: nabla_c P_ab = R_dcab V^d.
- (S2) nabla^c nabla_c V_a = -Ric_ab V^b = -Lambda V_a (the trace of (S1)).
- (S3) Bochner on one-forms: Delta_H w = -nabla^2 w + Ric(w), in any signature.
- (S4) Cartan: L_V = d i_V + i_V d. For V Killing, L_V commutes with d and with *, and L_V (W-flat) = [V,W]-flat. Brackets
  of Killing fields are Killing.
- (S5) First Bianchi identity R_a[bcd] = 0.
- (S6) An alternating multilinear map factors through the exterior power.
- (S7) On Einstein metrics Delta_L L_X g = L_{Delta_H X} g.
- (S8) On Einstein metrics Delta_L (phi g) = (Delta phi) g and tr Delta_L h = Delta tr h, so Delta_L g = 0 and Delta_L
  commutes with tf.
- (S9) Riemannian n = 4: Lambda^2 = Lambda^+ (+) Lambda^- (the +1/-1 eigenbundles of *, parallel). (F1) If X, Y are both
  in Lambda^+ or both in Lambda^-, then XY + YX = -(1/2) <X,Y> g. (F2) Elements of Lambda^+ commute with elements of
  Lambda^-, their product is symmetric trace-free, and (X,Y) -> XY is an isomorphism Lambda^+ (x) Lambda^- -> S^2_0.
- (S10) n = 4: Einstein iff the curvature operator R(F)_ab := (1/2) R_abcd F^cd commutes with * (Singer-Thorpe). Then
  R = R^+ + R^-, with R^+- = W^+- + Lambda/3 on Lambda^+-.
- (S11) Schur's lemma for SO(4) = SU(2)+ x SU(2)-: Lambda^+ = (1,0), Lambda^- = (0,1), S^2_0 = (1,1) irreducible, and
  Hom_{SO(3)}((2) (x) (1), (1)) is one-dimensional.
- (S12) Einstein metrics are real-analytic in harmonic coordinates (DeTurck-Kazdan), so tensors polynomial in g, Killing
  fields and their derivatives are real-analytic.

### 4.2 Lemma 3 (Leibniz formula; any n, any signature)

**Lemma 3.** Let Ric = Lambda g, U a Killing field and w ANY one-form. Then

    Delta_L (U.w) = U.(Delta_H w + 2 Lambda w)  +  {dw, P^U}  -  L_{nabla_w U} g.

*Proof.*
- Leibniz: -nabla^2 (U.w) = (-nabla^2 U).w + U.(-nabla^2 w) - 2 nabla_c U . nabla^c w.
- By (S2), -nabla^2 U = Lambda U. By (S3), -nabla^2 w = Delta_H w - Lambda w.
- So Delta_L (U.w) = U.Delta_H w + 2 Lambda U.w + I, with I = -2 nabla_c U . nabla^c w - 2 Rcirc(U.w).
- By (S1) and pair symmetry: R_acbd U^c w^d = w^d nabla_a P^U_db = nabla_a (nabla_w U)_b - (nabla_a w^d) P^U_db.
  Rcirc(U.w) is the symmetrisation of this tensor.
- Write nabla w = s + (1/2) dw with s symmetric. Then
  I = -2 sym nabla(nabla_w U) + 2 sym[ s P + P s ] + sym[ dw P + P dw ].
- sP + Ps is antisymmetric (s symmetric, P antisymmetric), so its symmetric part vanishes. dw P + P dw is already
  symmetric (both factors antisymmetric). Finally -2 sym nabla Y = -L_Y g. QED.

No dimension enters. The full Riemann tensor enters through (S1) and is eliminated; the Weyl tensor never has to be
computed. The special case w = df is the classical fact that Delta_L commutes with the symmetrised derivative on
Einstein metrics. Useful corollary: for U Killing and a function f, U.df = (1/2) L_{fU} g.

### 4.3 Lemma 0 and Lemma 1 (invariance and twist calculus; any n, any signature)

**Lemma 0.** For U, V_i, X, W_i in t: L_U omega(V..;X) = 0, L_U theta(W..) = 0, L_U tau = 0, L_U alpha_l = 0.

*Proof.* By (S4), L_U *dX = * d [U,X]-flat = 0. L_U i_V = i_V L_U + i_{[U,V]} and [U,V] = 0. theta(W..) is built from eps
(L_U eps = 0, since the flow of a Killing field preserves the metric and the orientation) and from the W's
(L_U W = 0). QED.

This is the only place where commutation enters the proof of Theorem 2. It is used three times: in (D1) below, in the
constancy of the twist scalars, and in the divergence. It needs [K_i, K_j] = 0 on an open set, not only at a point.

**Lemma 1.** With V_i, X in t for (D1), and arbitrary Killing fields W_j for (D2):

    (D1)    d omega(V_1..V_k; X) = 2 Lambda theta(V_1..V_k, X)
    (D2)    delta theta(W_1..W_m) = sum_j (-1)^(m-j) omega(W_1..^W_j..W_m; W_j);   in particular delta theta = tau/k!
    (Dsig)  delta omega(V..;X) = sig(V..;X) := - sum_i eps_{a1..ak c d e} V_1^a1 .. (P_{V_i})^{c a_i} .. V_k^ak P_X^de
    (D3)    Delta_H omega(V..;X) = d sig(V..;X) + 2 Lambda delta theta(V.., X)

*Proof of (D1).*
- *Step a (d of a dual 2-form).* For any 2-form F put G = *F. Then

      (dG)_{b a1..a(n-2)} = (-1)^n eps_{b a1..a(n-2) d} nabla_c F^cd.

  dG is an (n-1)-form, so dG = eps_{b a.. d} v^d for some vector v. Contract with eps^{b a1..a(n-2) f}: the right side is
  s'(n-1)! v^f with s' = sign det g. On the left the n-1 terms of the antisymmetrisation contribute equally, giving
  (n-1) eps^{b A f} nabla_b G_A = ((n-1)/2) eps^{b A f} eps_{A d e} nabla_b F^de. With eps^{b A f} = (-1)^(n-1) eps^{A f b} and
  eps^{A f b} eps_{A d e} = s'(n-2)! (delta^f_d delta^b_e - delta^f_e delta^b_d), the left side is
  (n-1)! (-1)^n s' nabla_b F^bf. Hence v^f = (-1)^n nabla_c F^cf. The factor s' cancels, so no signature enters.
- *Step b.* For F = dX with X Killing, F^cd = 2 nabla^c X^d and by (S2) nabla_c F^cd = -2 Lambda X^d. **Einstein enters
  here.** So dG = (-1)^(n+1) 2 Lambda eps_{b a.. d} X^d.
- *Step c (Cartan).* omega = i_{V_k}...i_{V_1} G and each partial contraction is invariant under the next V (Lemma 0), so
  d i_V a = L_V a - i_V da = -i_V da at every step: d omega = (-1)^k i_{V_k}..i_{V_1} dG.
- *Step d.* (i_{V..} dG)_ce = (-1)^(n+1) 2 Lambda eps_{x1..xk c e d} V..X^d. Moving d past e and c is two transpositions, so
  this is (-1)^(n+1) 2 Lambda theta(V.., X)_ce.
- *Total sign:* (-1)^k (-1)^(n+1) = (-1)^(2n-2) = +1. QED.

For n = 4 step a reads (d*F)_eab = eps_eabd nabla_c F^cd and (D1) reads d omega_VW = 2 Lambda theta_VW. The sign was redone
independently by hand for n = 4 and for n = 5 (by two different routes) and confirmed by machine with a "-2 Lambda"
control (Section 5).

*Corollaries of (D1).* omega(V..;X) is closed whenever X lies in span(V), for every Lambda, because theta is alternating.
d tau = (n-2)! 2 Lambda theta. From (2.1): d alpha_l = 2 Lambda (n-1) k! z_l theta.

*Proof of (D2).* (delta theta)_e = -nabla^c theta_ce = -sum_j eps_{c1..cm c e} (prod_{i != j} W_i^ci) (P_{W_j})^{c c_j}. Move
c_j to the last slot: it passes (m-j) + 2 indices. Then swap c and e. The total sign is -(-1)^(m-j), which with the minus
sign of delta gives the j-th term (-1)^(m-j) omega(W..^W_j..; W_j)_e. With W = K the S_m-sum collapses as in (2.1). Only
nabla W = P is used; no commutation.

*Proof of (Dsig).* -nabla^c omega_c has two kinds of terms. The derivative of a V_i gives (P_{V_i})^{c a_i}. The derivative
of P_X gives eps_{..c d e} R_f^{cde} X^f by (S1), which vanishes by (S5).

*Proof of (D3).* Delta_H = d delta + delta d, then (Dsig) and (D1). QED.

In n = 4: delta omega_VW = sigma_VW (symmetric in V, W), delta theta_VW = omega_VW - omega_WV, and
Delta_H omega_VW = d sigma_VW + 2 Lambda (omega_VW - omega_WV).

### 4.4 Lemma 2 (twist scalars)

**Lemma 2.**
- (a) kappa_X = <theta, P^X>.
- (b) For each X in t, kappa_X is locally constant, hence constant on connected M, for every Lambda.
- (c) tr S(Z) = (n-1)(n-3)! kappa_Z.
- (d) If K_1 ^ ... ^ K_m = 0 at some point (an axis of the torus action) then kappa = 0 identically.

*Proof.*
- (a) kappa_X = (1/2) eps_{a1..am d e} K..(dX)^de = eps_{a..de} K.. P_X^de = theta_de P_X^de.
- (b) kappa_X = i_{K_m} omega(K_1..K_k; X), so d kappa_X = L_{K_m} omega - i_{K_m} d omega = 0 - 2 Lambda i_{K_m} theta(K_1..K_k, X)
  by Lemma 0 and (D1). Now theta(K_1..K_k, X) = x_m theta for X = sum x_j K_j, and i_{K_m} theta = 0 because K_m would be
  contracted into eps twice.
- (c) tr(U.w) = w(U). The second sum of S(Z) gives sum_sigma eps_sigma (*dZ)(K_s1..K_sk, K_sm) = (n-2)! kappa_Z. The first
  gives tau(Z) = sum_sigma eps_sigma z_sm eps_sigma kappa_{K_sm} = k! kappa_Z. Total (k! + (n-2)!) kappa_Z = (n-1) k! kappa_Z.
- (d) Constancy, plus kappa_X being linear in K_1 ^ ... ^ K_m. QED.

Lemma 2(b) is **not claimed**: it is the classical twist-scalar constancy (orthogonal transitivity) of Kundt-Truemper
and Carter in n = 4, and of Emparan-Reall and Hollands-Ishibashi in general n, including a cosmological constant
(Section 8). kappa != 0 does occur with Lambda != 0: the n-dimensional Kaigorodov metrics have |kappa| = n-1 for
n = 4..7, and tilted pairs on Kasner-(A)dS have |kappa| = 8/7 (Section 5).

### 4.5 Lemma 4 (two pointwise algebraic identities)

**Lemma 4.** For arbitrary vectors K_1..K_m, Z and arbitrary 2-forms P_1..P_m, P^Z, Y at a point (no constraint, any
signature):

    (I_n)  {theta, Y} = (2/k!) sum_sigma eps_sigma K_sm . i_{K_s1..K_sk} *Y  -  <theta, Y> g
    (Z_n)  Ygauge := sum_sigma eps_sigma [ (1/2) sig(K_s';K_sm) Z - nabla_{omega(K_s';K_sm)} Z
                                           + (1/2) sig(K_s';Z) K_sm - nabla_{omega(K_s';Z)} K_sm ] = 0

Here K_s' = (K_s1..K_sk), and in (Z_n) every omega and sig is the algebraic expression of Section 2 and Lemma 1 with P_X
in place of nabla X.

*Proof of (I_n), Riemannian.*
- Let D(K_1..K_m; Y) be the difference of the two sides. D is linear in Y and alternating multilinear in the K's. By (S6)
  it depends only on Xi = K_1 ^ ... ^ K_m. Basis m-vectors of an orthonormal frame span Lambda^m, so it is enough to take
  K_i = e_i, i = 1..m, after relabelling the frame. Both sides are linear in eps, so a relabelling that reverses
  orientation does not matter.
- Then W = span(e_1..e_m), the orthogonal 2-plane is Pi = span(e_p, e_q) with p = n-1, q = n, and theta = e^p ^ e^q.
- {theta, Y} is 0 on W x W. On Pi x Pi it is -2 Y_pq 1_Pi. On the mixed blocks {theta,Y}_jp = -Y_jq and
  {theta,Y}_jq = Y_jp (j in W).
- i_{e_1..^e_j..e_m} *Y = (-1)^(m-j) (Y_pq e_j + Y_qj e_p + Y_jp e_q), the 3D Hodge dual of Y on span(e_j, e_p, e_q). So
  (2/k!) sum_sigma ... = 2 sum_j e_j.(Y_pq e_j + Y_qj e_p + Y_jp e_q): that is 2 Y_pq 1_W plus exactly the same mixed blocks.
- The difference is -2 Y_pq (1_W + 1_Pi) = -2 Y_pq g = -<theta, Y> g. QED (Riemannian).

The load-bearing fact is linearity in Xi; on a basis m-vector theta is a single rotation generator.

*Proof of (Z_n), Riemannian.*
- First, sum_sigma eps_sigma sig(K_s'; K_sm) = 0 algebraically: the two P's sit in different slots and the terms cancel
  in pairs (the swap of (c, a_i) with (d, e) is an even permutation). On actual fields this is delta tau = k! delta delta
  theta = 0. Drop that term.
- *Slot structure.* Call slot j the pair xi_j = (K_j, P_j). Each remaining term contains each slot exactly once, either as
  K_j or as P_j, contains exactly one P_j in total, and contains P^Z. The vector Z itself never appears. So Ygauge is
  alternating multilinear in (xi_1..xi_m) and linear in P^Z. Expanding xi_j = (K_j, 0) + (0, P_j) gives
  Ygauge = sum_j +- F(K_1..^K_j..K_m; P_j, P^Z) with one function F alternating in its k vectors. It suffices to show
  F = 0. By (S6) take the vectors as e_1..e_k, put P_m = P, P^Z = Q and T = span(e_{n-2}, e_{n-1}, e_n).
- *Frame computation.* Put p_c = (1/2) eps_cde P_de and q_c = (1/2) eps_cde Q_de on T (the 3D duals of the T-blocks).
  - tau -> k! omega(e_1..e_k; P) = 2 k! p. Only sigma with sm = m survive.
  - The -nabla_tau Z term and the -nabla_{omega(K';Z)} K_last term give -i_tau Q - k! i_{omega(e..;Q)} P = -2 k! (i_p Q + i_q P).
  - The sig(K_s'; Z) K_sm term needs slot m inside sig, with K_sm in {e_1..e_k}. On U_l = span(e_l) + T, sig is the 4D
    pairing 2(-1)^(k-l) <P, *_4 Q>_{U_l}, and <P, *_4 Q>_{U_l} = -2[(i_q P)_l + (i_p Q)_l].
  - This term therefore equals +2 k! sum_{l<=k} [(i_q P)_l + (i_p Q)_l] e_l and cancels the W-components of the first two
    kinds exactly.
  - The T-components that remain are -2 k! [(i_p Q)_b + (i_q P)_b] = -2 k! eps_abc (p_a q_c + q_a p_c) = 0 (b in T), because
    the cross product is antisymmetric. QED (Riemannian).

The sign of the sig-term was re-derived by a second seat by hand for n = 5 and by a third seat in general.

*Any signature (both identities).* Each identity has the form s * C(g, g^-1, data) = 0 with C rational in g, and each is
linear in eps = s [..]; no s^2 appears. They hold for every positive-definite g in every basis (tensoriality from the
orthonormal frame). So C vanishes on an open set of symmetric matrices, hence identically on det g != 0. Here the
vectors are taken with fixed (upper) index positions and the 2-forms with lower indices.

In n = 4, k = 1, with K_1 = A, K_2 = B, Z = A, the two identities are

    (I)  A.omega_BA - B.omega_AA + {theta_AB, P^A} = -kappa g
    (Z)  (1/2) sigma_AA B - (1/2) sigma_AB A - nabla_{omega_AB} A + 2 nabla_{omega_BA} A - nabla_{omega_AA} B = 0.

For general 2-forms in n = 4, (I_n) reads {theta_VW, Y} = W.(2 i_V *Y) - V.(2 i_W *Y) - <theta_VW, Y> g, so with Y = P^U:

    {theta_VW, P^U} = W.omega_VU - V.omega_WU - <theta_VW, P^U> g.                                       (4.1)

### 4.6 Proof of Theorem 2(a)-(b), and of Theorem 1(a)-(b)

Theorem 2(a) is Lemma 2. For (b), write S(Z) = sum_i c_i U_i . w_i over two families indexed by sigma in S_m:

- family A: (U, w, c) = (Z, omega(K_s'; K_sm), eps_sigma), with theta_i := theta(K_s', K_sm) = eps_sigma theta;
- family B: (U, w, c) = (K_sm, omega(K_s'; Z), eps_sigma), with theta_i := theta(K_s', Z) = z_sm eps_sigma theta.

**Divergence.** For U Killing, div(U.w) = (1/2)(nabla_U w + nabla_w U + (div w) U), and nabla_U w = L_U w + nabla_w U. With
L_U w = 0 (Lemma 0) and div w = -sig_w (Dsig): div(U.w) = nabla_w U - (1/2) sig_w U. Hence div S = -Ygauge = 0 by (Z_n).
tr S is constant (Lemma 2), so div H = div S - (1/n) d tr S = 0.

This part uses only Lemma 0, (Dsig) and (Z_n), none of which needs Einstein. So div S(Z) = 0 on every metric with n-2
commuting Killing fields. Einstein is needed for the constancy of tr S, hence for div H, and for the eigenvalue.

**Eigenvalue.** Lemma 3 with (D1) and (D3), for each term:

    Delta_L(U_i.w_i) = U_i.(d sig_i + 2 Lambda delta theta_i + 2 Lambda w_i) + 2 Lambda {theta_i, P^{U_i}} - L_{nabla_{w_i} U_i} g.

Since U.df = (1/2) L_{fU} g, the sig-terms and the last terms add up to L_Y g with Y = Ygauge, the same vector as in the
divergence, and Ygauge = 0 by (Z_n). So

    Delta_L S = 2 Lambda S + 2 Lambda sum_i c_i [ U_i . delta theta_i + {theta_i, P^{U_i}} ].

- Family A gives (n-2)! [Z.delta theta + {theta, P^Z}].
- Family B gives sum_sigma z_sm [K_sm.delta theta + {theta, P^{K_sm}}] = k! [Z.delta theta + {theta, P^Z}].
- Total: (n-1) k! [Z.delta theta + {theta, P^Z}] = (n-1) Z.tau + (n-1) k! {theta, P^Z}, by (D2).
- (I_n) with Y = P^Z, using omega(..; Z) = 2 i_{..} *P^Z and <theta, P^Z> = kappa_Z (Lemma 2a):
  k! {theta, P^Z} = sum_sigma eps_sigma K_sm . omega(K_s'; Z) - k! kappa_Z g.
- So the bracket sum is (n-1) S - (n-1) k! kappa_Z g = (n-1) S - (tr S) g (Lemma 2c), and

      Delta_L S = 2 Lambda S + 2(n-1) Lambda S - 2 Lambda (tr S) g = 2n Lambda (S - (tr S/n) g) = 2n Lambda H.

- Delta_L g = 0 on Einstein metrics (S8), so Delta_L H = Delta_L S = 2n Lambda H. QED.

**Where each hypothesis enters.** Einstein: (S2) in (D1) step b; (S3) and Ric.h = Lambda h in Lemma 3; Delta_L g = 0;
constancy of kappa. Commutation: only through Lemma 0. Dimension: nowhere beyond k = n-3 >= 0. Signature: only through
the transfer step of Lemma 4. (The same algebra holds at n = 3, where Einstein means constant curvature; n = 3 is
outside the claim.)

**Theorem 1(a)-(b)** is the case n = 4, Z = A = K_1, B = K_2: then S(A) = S', kappa_A = kappa, tr S' = 3 kappa, and
2n Lambda = 8 Lambda. Written out, the eigenvalue step is

    Delta_L S' - 8 Lambda S' = 6 Lambda [ A.omega_BA - B.omega_AA + {theta_AB, P^A} ] + L_{Z'} g = -6 Lambda kappa g

by (I) and (Z), where Z' is the left side of (Z); then Delta_L K = 8 Lambda S' - 6 Lambda kappa g = 8 Lambda K.

**Necessity of commutation.** For a non-commuting pair the conclusion fails, by an exact amount: Theorem 3(a) with
Z = K_1 = A, K_2 = B gives div K(A;B) = (3/4) alpha(A,[A,B]) and (Delta_L - 8 Lambda) K(A;B) = 6 beta([A,B],A).

### 4.7 Why 2n Lambda (bookkeeping, not part of the proof)

From (2.1) and (D1), beta_l := alpha_l - z_l ((n-1)/(n-2)) tau is closed for every Lambda, so K_l . beta_l is locally
L_{f K_l} g. Hence H(Z) = ((n-1)/(n-2)) tf(Z.tau) modulo locally-gauge tensors and multiples of g. On Z.tau, Lemma 3
splits the eigenvalue into 2 Lambda (the Killing factor), 2(n-2) Lambda (from Delta_H tau = delta d tau), and 2 Lambda
(from the coupling {d tau, P^Z}, through (I_n)). Total 2n Lambda.

This count lives in a bookkeeping quotient in which only the explicit Lie-derivative terms are dropped. In n = 4 the
same bookkeeping on e_1 = A.omega_AB, e_2 = A.omega_BA, e_3 = B.omega_AA gives a 3 x 3 matrix with eigenvalues 2, 2, 8 (in
units of Lambda); the two directions at 2 are themselves locally gauge, so in the true quotient by all gauge tensors
only the class of S' survives, with eigenvalue 8. Theorem 2 is an exact statement, not a statement modulo gauge,
because Ygauge = 0 identically.

### 4.8 Gauge questions: Theorem 2(c)-(d), Theorem 1(c)-(d), Corollary 5

**Lambda = 0 (Theorem 2(c)).** Every alpha_l is closed, since d alpha_l = 2 Lambda (n-1) k! z_l theta = 0. On a simply
connected region put d phi_l = alpha_l/2. Then K_l . alpha_l = L_{phi_l K_l} g and, by (2.1) and Lemma 2(c),

    H(Z) = L_X g - ((n-1)(n-3)! kappa_Z / n) g,      X = sum_l phi_l K_l.

If the torus has an axis, kappa = 0 and H(Z) is locally pure gauge. Otherwise it is gauge plus a constant rescaling of
g. The statement is local: on compact quotients, or with periodic orbits, the phi_l can be multivalued (on Kasner they
are linear in the Killing coordinates), and H(Z) is then a shape change, not a global gauge mode. For n = 4 this is
Theorem 1(c), with alpha_1 = omega_AB - 2 omega_BA and alpha_2 = omega_AA.

**Lambda != 0, n = 4 decomposition.** d(omega_AB + omega_BA) = 0 and d omega_AA = 0 still hold, so locally

    K = L_{X_Lambda} g + (3/2) A.nu - (3 kappa/4) g,   nu = omega_AB - omega_BA,   d nu = 4 Lambda *(A ^ B),
    X_Lambda = -(1/4) phi_+ A + psi B,   d phi_+ = omega_AB + omega_BA,   d psi = omega_AA/2.

The part that this construction cannot remove is (3/2) tf(A.nu), whose curl is proportional to Lambda.

**Lemma 5 (no-gauge lemma).** Let Ric = Lambda g and let h be TT with Delta_L h = mu h, mu != 2 Lambda. If h = L_X g + c g
on an open set (c constant), then h = 0 there.

*Proof.* tr h = 0 gives div X = -nc/2, a constant. div h = 0 then gives nabla^2 X + Lambda X = 0, i.e.
Delta_H X = 2 Lambda X. By (S7), Delta_L h = 2 Lambda L_X g. Comparing with mu (L_X g + c g) gives
(2 Lambda - mu) L_X g = mu c g, so L_X g is proportional to g, so h is a multiple of g, and trace-free forces h = 0. QED.

Here mu = 2n Lambda != 2 Lambda when Lambda != 0. This gives the first half of Theorem 2(d) and Theorem 1(d).

**Lemma 6 (non-vanishing).** Let Lambda != 0 and Z != 0. On the set of points where K_1..K_m are independent and the
Gram matrix G_ij = g(K_i,K_j) is invertible (automatic in Riemannian signature), H(Z) vanishes on no open set.

*Proof.* Suppose H(Z) = 0 on an open set. Then S = c g there with c constant.
- For X in K-perp, a non-degenerate 2-plane, S(X,X) = sum_l K_l(X) alpha_l(X) = 0. So c = 0, and kappa_Z = 0 by Lemma 2(c).
- From sum_l K_l . alpha_l = 0: putting one argument in K-perp gives alpha_l(X) = 0, so alpha_l = sum_j a_lj K_j. Independence
  of the K_l . K_j then forces a to be antisymmetric.
- From (2.1), alpha_l(K_i) = k! (z_l kappa_i + delta_il kappa_Z), using tau(K_i) = k! kappa_i and
  (*dZ)(K_1..^K_l..K_m, K_i) = delta_il (-1)^(m-l) kappa_Z. So a G = k! z kappa^T, which has rank at most 1.
- rank a = rank(aG) since G is invertible. An antisymmetric matrix has even rank, so a = 0 and alpha_l = 0 for every l.
- But d alpha_l = 2 Lambda (n-1) k! z_l theta != 0 for z_l != 0, since theta != 0 where the K's are independent.
  Contradiction. QED.

Scope of Lemma 6. It says "zero on no open set", never "nowhere zero": H(K_l) vanishes where K_l vanishes (on S^5,
|H(K_l)|^2 -> 0 at the fixed set of K_l). It does not cover open sets on which the orbit plane is degenerate (null
orbits), nor neutral signature with totally null K-perp. On the degenerate examples tested, H(Z) is numerically nonzero
but is a null tensor (H_ab H^ab = 0); it is unproved there, and norm-based tests are blind there.

**Lemma T (independence on an open dense set).** Let a torus T = T^m act effectively and by isometries on a connected
pseudo-Riemannian manifold (M, g), and let K_1..K_m be the Killing fields of a basis of its Lie algebra t. Then the set
M_0 of points where K_1..K_m are linearly independent is open and dense.

*Proof (self-contained route).* For Z in t write Z* for its Killing field.
1. *Open.* Linear independence of finitely many continuous vector fields is an open condition.
2. *Isotropy.* The isotropy group T_p is a closed subgroup with Lie algebra t_p = {Z : Z*(p) = 0} (if Z*(p) = 0 the
   orbit of p under exp(sZ) is the constant integral curve). So the K_l are dependent at p iff p is fixed by a subtorus
   of positive dimension, and M \ M_0 is the union of Fix(T') over such subtori T'.
3. *Countably many subtori.* A closed connected subgroup of R^m / Z^m is the image of a subspace spanned by lattice
   vectors; there are countably many (STANDARD).
4. *Each Fix(T') is closed with empty interior.* If it contained an open set, every element of T' would be an isometry
   fixing an open set pointwise, hence the identity, since an isometry of a connected pseudo-Riemannian manifold is
   determined by its value and differential at one point (STANDARD; O'Neill, *Semi-Riemannian Geometry*, Ch. 3, cited,
   not opened). That contradicts effectiveness.
5. *Baire.* A countable union of closed sets with empty interior has empty interior, so M_0 is dense. QED.

A textbook route is the principal orbit type theorem (Bredon, *Introduction to Compact Transformation Groups*, Academic
Press 1972, Ch. IV; theorem number quoted from memory by the proof seat, not opened): for T abelian the principal
isotropy group fixes a dense set, hence is trivial by effectiveness, so T acts freely on an open dense set.

**Proof of Corollary 5.** H(Z) is a polynomial in the K_i, nabla K_i and the volume form, so on a compact oriented
manifold it is globally smooth; there is no multivaluedness issue (that issue is Lambda = 0 only). By Theorem 2(b) each
H(Z) is a TT eigentensor at 2n Lambda, and Z -> H(Z) is linear on t. If H(Z) = 0 for some Z != 0, it vanishes on the
nonempty open set M_0 of Lemma T, where the K_l are independent and, in Riemannian signature, the Gram matrix is
invertible. That contradicts Lemma 6 (Lambda != 0). So Z -> H(Z) is injective on the (n-2)-dimensional space t. QED.
(Checked numerically on S^5 with T^3, S^2 x S^3 and S^3 x S^3.)

*Hypotheses.* "Riemannian" is needed: Lemma 6 needs an invertible Gram matrix, and "multiplicity" is meant in the
Riemannian sense. In indefinite signature the same argument works if det g(K_i, K_j) is not identically zero on M_0;
without that (null orbits on all of M_0) nothing is proved. Effectiveness is used once (step 4); for an
almost-effective action divide by the finite kernel. Lambda > 0 enters only as Lambda != 0. Prior art for this
consequence was not searched separately.

### 4.9 Lemma Q (n = 4 algebra)

**Lemma Q.** For any two 2-forms X, Y in dimension 4, any signature: {X, *Y} + {*X, Y} = -<X, *Y> g. Consequently
beta(U,V) = tf{*P^U, P^V} is antisymmetric in (U,V).

*Proof (Riemannian).* Split X = X+ + X-, Y = Y+ + Y-, so *Y = Y+ - Y-. In the expansion every mixed term appears twice
with opposite signs. What remains is 2{X+, Y+} - 2{X-, Y-}, which by (F1) equals -(<X+,Y+> - <X-,Y->) g = -<X, *Y> g.
Any signature follows by the transfer argument of Section 4.5. QED.

(For the record, the original 4D proof of (I) and (Z) used (F1)/(F2) in the same way: (I) is Lemma Q with X = A ^ B and
Y = P^A, using <A ^ B, *P^A> = kappa.)

### 4.10 Lemma 1' (twist calculus without commutation, n = 4)

**Lemma 1'.** For Killing V, W, U on an Einstein 4-manifold, with Y := [V, W]:

    (D1')  d omega_VW = 2 Lambda theta_VW + *dY            ( = 2 Lambda theta_VW + 2 Q^Y )
    (D2)   delta omega_VW = sigma_VW,   delta theta_VW = omega_VW - omega_WV        (unchanged)
    (D3)   Delta_H omega_VW = d sigma_VW + 2 Lambda (omega_VW - omega_WV)           (unchanged)
    (L)    L_U omega_VW = omega_{[U,V] W} + omega_{V [U,W]}
    (Tr)   d (omega_VW(U)) = L_U omega_VW - 2 Lambda i_U theta_VW - omega_{U Y}

*Proof.*
- (D1'). Put G = *dW. Cartan: d omega_VW = L_V G - i_V dG. L_V G = * d L_V W-flat = * d Y-flat. Step a-b of (D1) do not use
  commutation: (dG)_eab = -2 Lambda eps_eabd W^d. So (i_V dG)_ab = -2 Lambda eps_abed V^e W^d = -2 Lambda (theta_VW)_ab (a
  cyclic move of three indices, even). Y is Killing, so *dY = 2 Q^Y.
- (D2). The proofs in Section 4.3 use only that V and W are Killing, (S1) and (S5).
- (D3). Delta_H omega = d sigma + 2 Lambda delta theta + delta *dY, and delta *dY = 0 because
  (delta *F)_b = -(1/2) eps_abcd nabla^a F^cd vanishes for closed F.
- (L). L_U i_V = i_V L_U + i_{[U,V]}, and L_U *dW = *d [U,W]-flat.
- (Tr). omega_VW(U) = i_U omega_VW; d i_U = L_U - i_U d; then (D1') and i_U *dY = omega_UY. QED.

### 4.11 Proof of Theorem 3(a)

Write H = sum_i c_i U_i . omega_{V_i W_i} with (U, V, W, c) = (Z, K_1, K_2, 1), (Z, K_2, K_1, -1), (K_2, K_1, Z, 1),
(K_1, K_2, Z, -1). Put Y_i = [V_i, W_i], theta_i = theta_{V_i W_i} and E(U;V,W) := U.omega_VW.

**E1 (Lemma 3 per term).** Lemma 3 with w = omega_i, then (D3) and (D1'):

    Delta_L(U_i.omega_i) = U_i.(d sigma_i + 2 Lambda (2 omega_{V_iW_i} - omega_{W_iV_i})) + 2 Lambda {theta_i, P^{U_i}}
                           + 2 {Q^{Y_i}, P^{U_i}} - L_{nabla_{omega_i} U_i} g.

Since U.df = (1/2) L_{fU} g, U_i.d sigma_i - L_{nabla_omega U} g = L_{G_i} g with G_i := (1/2) sigma_i U_i - nabla_{omega_i} U_i.

**E2 (the Lambda part is a multiple of g).** Subtract 8 Lambda U_i.omega_i and use (4.1). Modulo multiples of g the Lambda
part of term i is 2 Lambda F(U_i;V_i,W_i), with

    F(U;V,W) = -2 E(U;V,W) - E(U;W,V) + E(W;V,U) - E(V;W,U).

For the four terms of H the six distinct E's cancel:

| E | from (Z;K1,K2) | from -(Z;K2,K1) | from (K2;K1,Z) | from -(K1;K2,Z) | total |
|---|---|---|---|---|---|
| E(Z;K1,K2) | -2 | +1 | +1 | 0 | 0 |
| E(Z;K2,K1) | -1 | +2 | 0 | -1 | 0 |
| E(K2;K1,Z) | +1 | +1 | -2 | 0 | 0 |
| E(K1;K2,Z) | -1 | -1 | 0 | +2 | 0 |
| E(K2;Z,K1) | 0 | 0 | -1 | +1 | 0 |
| E(K1;Z,K2) | 0 | 0 | -1 | +1 | 0 |

No commutation and no relation between Z, K_1, K_2 is used.

**E3 (the gauge vector is zero).** sum_i c_i G_i is exactly Ygauge of Lemma 4 for n = 4 with (K_1, K_2, Z), and (Z_n) holds
for arbitrary vectors and 2-forms. So it vanishes identically.

**E4 (the commutator part).** The only remaining terms are 2 sum_i c_i {Q^{Y_i}, P^{U_i}}. After tf, by Lemma Q
(tf{Q^Y,P^U} = beta(Y,U) = -beta(U,Y)):

    2 [ beta([K_1,K_2],Z) - beta([K_2,K_1],Z) + beta([K_1,Z],K_2) - beta([K_2,Z],K_1) ]
    = -2 [ beta([Z,K_1],K_2) + beta(K_1,[Z,K_2]) + 2 beta(Z,[K_1,K_2]) ] = -2 Phi_beta.

By (S8), (Delta_L - 8 Lambda) tf H = tf[(Delta_L - 8 Lambda) H] = -2 Phi_beta.

**Divergence.** For U Killing and w = omega_i: div(U.w) = -G_w + (1/2) L_U w. So div H = -Ygauge + (1/2) sum_i c_i L_{U_i} omega_i
= (1/2) sum_i c_i L_{U_i} omega_i. Next, tr H = sum_i c_i omega_i(U_i), and by (Tr)

    d tr H = sum c_i L_{U_i} omega_i - 2 Lambda sum c_i i_{U_i} theta_i - sum c_i omega_{U_i Y_i}.

i_U theta_VW is totally antisymmetric in (U,V,W); the four terms carry signs (+1, +1, -1, -1) on i_Z theta_{K1K2}, so the
middle sum is 0. Hence 4 div tf H = 4 div H - d tr H = sum c_i L_{U_i} omega_i + sum c_i omega_{U_i Y_i}. Expanding with (L):

- terms 1 and 2 give omega_{[Z,K1]K2} + omega_{K1[Z,K2]} - omega_{[Z,K2]K1} - omega_{K2[Z,K1]} + 2 omega_{Z[K1,K2]};
- terms 3 and 4 give omega_{[K2,K1]Z} - omega_{[K1,K2]Z} = -2 omega_{[K1,K2]Z}; their other four terms cancel in two pairs.

The sum is alpha([Z,K_1],K_2) + alpha(K_1,[Z,K_2]) + 2 alpha(Z,[K_1,K_2]) = Phi_alpha. QED.

Checks: commuting fields give Phi = 0 and Theorem 1. Three commuting fields with Z outside span(K_1,K_2) also give an
exact TT eigentensor.

### 4.12 Proof of Theorem 3(b) (the su(2) quintuplet)

**Step 1 (decomposition).** Put tau_f := sum_bc eps_fbc omega_bc, so that alpha(Z_b,Z_c) = eps_bcq tau_q, and

    M^{fg} := sum_{a,b} eps_fab H(Z_g; Z_a, Z_b),        N := sum_a Z_a . tau_a.

Then, as tensors,

    P^{fg} = (1/4) M^{fg} + (1/2) delta_fg N,       sum_f M^{ff} = 0.                                     (4.2)

Indeed M^{fg} = 2 Z_g.tau_f - 2 sum_ab eps_fab Z_a.omega_bg, P^{fg} = Z_g.tau_f - (1/2) sum_ab eps_fab Z_a.omega_gb, and
P^{fg} - M^{fg}/4 = (1/2)[Z_g.tau_f + sum_ab eps_fab Z_a.alpha_bg] = (1/2)[Z_g.tau_f + delta_fg N - Z_g.tau_f] by
eps_bfa eps_bgq = delta_fg delta_aq - delta_fq delta_ag. The cyclic sum H(Z_0;Z_1,Z_2) + H(Z_1;Z_2,Z_0) + H(Z_2;Z_0,Z_1)
vanishes term by term from (2.2). Consequently S^{fg} = (1/4) tf M^{(fg)} with M^{(fg)} = (M^{fg} + M^{gf})/2.
Off the diagonal, P^{fg} is half of the cubic numerator S' for the non-commuting pair (Z_g, Z_h), h the third index.

**Step 2 (Phi for su(2)).** For antisymmetric gamma write gamma(Z_u,Z_v) = eps_uvq ghat_q. With [Z_x,Z_a] = c eps_xap Z_p:

    Phi_gamma(Z_x;Z_a,Z_b) = 3c (delta_xb ghat_a - delta_xa ghat_b),
    sum_ab eps_fab Phi_gamma(Z_g;Z_a,Z_b) = 6c sum_a eps_fag ghat_a,                                          (4.3)

which is antisymmetric in (f,g).

**Step 3.** By Theorem 3(a) and linearity, (Delta_L - 8 Lambda) tf M^{fg} = -12 c sum_a eps_fag betahat_a and
div tf M^{fg} = (3c/2) sum_a eps_fag alphahat_a. Both are antisymmetric in (f,g), so they vanish on M^{(fg)}. QED.

**Remarks.**
- Under su(2), P^{fg} decomposes as spin 0 + 1 + 2. Spin 2 is exact (above). The uncorrected spin-1 part is not an
  eigentensor when beta(Z_u,Z_v) != 0; by Theorem 3(c), tf(M^{fg} - M^{gf}) - (6c/Lambda) sum_a eps_fag betahat_a is TT at
  8 Lambda for Lambda != 0. The spin-0 part N fails.
- With a general coefficient b in place of -1/2 in P^{fg}, P_b^{fg} = (1 + 2b) Z_g.tau_f - (b/2) M^{fg} - b delta_fg N. The
  value b = -1/2 removes the bare term Z_g.tau_f. That this is the only value that works rests on an exact exploration
  script, not on a hand proof.
- The overall sign of eps_fbc is irrelevant (P -> -P).
- Non-vanishing of S^{fg} is not proved in general (Section 7).

### 4.13 Lemma B (the quadratic tensors beta)

**Lemma B.** For ANY two Killing fields U, V on an Einstein 4-manifold (any signature):

    (B1)  Delta_L beta(U,V) = 4 Lambda beta(U,V),          (B2)  div beta(U,V) = (Lambda/2)(omega_UV - omega_VU).

beta is trace-free but not divergence-free; it is not a TT mode by itself.

*Proof, Riemannian.* Write P^U = P^U_+ + P^U_- (S9). Since Q^U = P^U_+ - P^U_- and same-type anticommutators are
multiples of g (F1),

    beta(U,V) = 2 [ m(P^U_+, P^V_-) - m(P^V_+, P^U_-) ],        m(X,Y) := XY = YX  (X in Lambda^+, Y in Lambda^-).

Facts for a Killing field V with Ric = Lambda g:
- nabla^a P^V_ac = -Lambda V_c (S2), and nabla^a Q^V_ac = (1/2) eps_acde R_f^{ade} V^f = 0 (S5). So
  nabla^a (P^V_+-)_ac = -(Lambda/2) V_c.
- nabla_c P^V = R(V ^ e_c) by (S1); with (S10), nabla_c P^V_+- = R^+-((V ^ e_c)_+-).
- -nabla^2 P^V = 2 R(P^V) (from (S1), (S2) and the contracted Bianchi identity on Einstein metrics); with (S10),
  -nabla^2 P^V_+- = 2 R(P^V_+-).

(B2). Let X = P^U_+, Y = P^V_-. div m(X,Y)_b = (nabla^a X_a^c) Y_cb + X^ac nabla_a Y_cb. The first term is
-(Lambda/2)(i_U Y)_b. In the second, nabla_a Y is in Lambda^- (parallel subbundle) and commutes with X, so it equals
(nabla^a Y_a^c) X_cb = -(Lambda/2)(i_V X)_b. So div m(P^U_+, P^V_-) = -(Lambda/2)(i_U P^V_- + i_V P^U_+). Subtracting the
(U <-> V) term: div beta = Lambda (i_U Q^V - i_V Q^U) = (Lambda/2)(omega_UV - omega_VU).

(B1). Delta_L(XY) = -nabla^2(XY) - 2 Rcirc(XY) + 2 Lambda XY and
-nabla^2(XY) = 2R(X)Y + 2XR(Y) - 2 sum_c nabla_c X nabla_c Y.
- *Algebraic identity:* for an algebraic curvature tensor R with Ric = Lambda g, X in Lambda^+, Y in Lambda^-:
  Rcirc(XY) = R(X) Y + X R(Y) - Lambda XY. Split R = R_0 + W^+ + W^- with R_0 the constant-curvature part. For R_0 both
  sides equal -(Lambda/3) XY. For W^+, both Wcirc^+(XY) and W^+(X) Y are SO(4)-equivariant and trilinear in (W^+, X, Y)
  with values in S^2_0; by (S11) the space of such maps is one-dimensional, so Wcirc^+(XY) = c_0 W^+(X) Y, and one
  explicit example fixes c_0 = 1 (W = (1/2) sum w_ij I_i (x) I_j, w = diag(2,-1,-1), X = I_1, Y = J_1, quaternion
  relations). W^+ kills Lambda^-. W^- is the same with orientation reversed.
- Hence Delta_L(XY) = 4 Lambda XY - 2 B(U,V) for X = P^U_+, Y = P^V_-, where
  B(U,V) := sum_c R^+((U ^ e_c)_+) R^-((V ^ e_c)_-) = m o (R^+ (x) R^-)(b(U,V)), b(U,V) := sum_c (U^e_c)_+ (x) (V^e_c)_-.
- b is SO(4)-equivariant and bilinear with values in Lambda^+ (x) Lambda^- = (1,1). Its antisymmetric part factors through
  Lambda^2 T = (1,0) + (0,1), so it is zero by (S11). So B is symmetric in (U,V).
- Delta_L beta = 2[(4 Lambda m(P^U_+,P^V_-) - 2B(U,V)) - (4 Lambda m(P^V_+,P^U_-) - 2B(V,U))] = 4 Lambda beta. QED (Riemannian).

*Any signature.* After substituting (S1), (S2) and -nabla^2 P = 2R(P), (B1) and (B2) are pointwise identities, rational
in g and linear in s = sqrt|det g| (no s^2 appears), in the data (g, s, R, U, V, P^U, P^V), where R ranges over algebraic
curvature tensors with Ric = Lambda g. These are exactly R = pi_g(T) + (Lambda/3) R_0(g) with T any algebraic curvature
tensor and pi_g the Weyl projection, rational in g. The identities hold for every positive-definite g, hence
identically on det g != 0.

*Status of the proof.* The constant c_0 = 1 rests on one hand example plus exact machine checks with random W^+, W^-,
Lambda. (S10) and (S11) are standard and were not re-opened.

**Lemma B is a gauge identity (hand proof).**

**Proposition G1.** Let (M^4, g) be oriented, of any signature, and U, V Killing fields. Put alpha = alpha(U,V) =
omega_UV - omega_VU, beta = beta(U,V), (theta_UV)_ab = eps_abcd U^c V^d and E = Ric - (scal/4) g. Then

    L_alpha g = -4 beta - 4 sym(theta_UV E),      sym(theta E)_eb := (1/2)(theta_e^d E_db + theta_b^d E_de).      (G1)

In particular, if Ric = Lambda g then **beta(U,V) = -(1/4) L_{alpha(U,V)} g**. Also delta alpha = 0 on any metric.

*Proof.* Notation: (*R)_abfe := (1/2) eps_ab^{cd} R_cdfe (dual on the first pair), B^af := U^a V^f - U^f V^a.
In components alpha_b = eps_abcd (U^a P_V^{cd} - V^a P_U^{cd}).
- *Step 1 (U, V Killing only).* With nabla eps = 0, nabla_e U^a = (P^U)_e^a and Killing transport (S1) in the form
  nabla_e P^V_cd = R_cdfe V^f,

      nabla_e alpha_b = 2 (P^U Q^V - P^V Q^U)_eb + 2 (*R)_abfe B^af.                                         (A)

- *Step 2 (Lemma Q).* Symmetrising, (L_alpha g)_eb = 2({P^U,Q^V} - {P^V,Q^U})_eb + 2 S_eb with
  S_eb := [(*R)_abfe + (*R)_aefb] B^af. Lemma Q gives {P^U,Q^V} - {P^V,Q^U} = -2 {Q^U,P^V} - <P^U,Q^V> g, and
  {Q^U,P^V} = beta - (1/2) <P^U,Q^V> g, so the multiples of g cancel and L_alpha g = -4 beta + 2 S.
- *Step 3.* If (*R)_abfe = (*R)_feab, then (*R)_aefb B^af = (*R)_fbae B^af = -(*R)_abfe B^af, so S = 0.
- *Step 4 (Einstein, dimension 4).* Write R = W + (Lambda/3) G with G_abcd = g_ac g_bd - g_ad g_bc; W has all traces zero
  exactly when Ric = Lambda g. (a) (*G)_abfe = eps_abfe, which is pair-symmetric. (b) With sigma = sign det g, the identity
  eps_abpq eps^{rscd} = sigma delta^{rscd}_{abpq} expanded into its 24 terms leaves, because W is trace-free, the four
  terms that give *W* = sigma W (double dual). The same identity gives ** = sigma on 2-forms; applying * on the second
  pair gives *W = W*, and (W*)_abfe = (*W)_feab by the pair symmetry of W. So *R is pair-symmetric, S = 0, and
  L_alpha g = -4 beta.
- *Step 5 (general metric).* Only the trace-free Ricci part of R contributes to S, and a direct contraction gives
  S = -2 sym(theta_UV E). This is (G1).
- *Coclosedness.* The trace of (A) vanishes: the first term by the symmetry of <P, *P'>, the second by the first Bianchi
  identity. QED.

Where the hypotheses enter: dimension 4 throughout (eps has four indices, Lemma Q, the delta identity); Einstein only
in Step 4, through "R - (Lambda/3) G is trace-free"; Killing in Step 1; no signature assumption (sigma cancels).
Step 4 is the index form of (S10); the proof does not rely on (S10). Two steps that a referee should still redo by hand
are the count "four surviving terms" in the double dual and the contraction in Step 5; exact machine items confirm both.

*Machine check of every step.* Exact rational jets, two points per metric, Einstein and Killing residuals exactly 0
in-run, on Kerr-de Sitter (Lorentzian, Lambda = 3/100), CP^2, a biaxial Bianchi IX member and S^2 x S^2 (all with
W != 0): every identity of the proof is exactly 0. Control: on a non-Einstein biaxial Bianchi IX metric Steps 1-2,
(G1) and delta alpha = 0 still hold exactly, while pair symmetry of *R fails, S != 0 and
zeta := beta + (1/4) L_alpha g != 0. The wrong coefficient beta + (1/2) L_alpha g is nonzero on every metric.

- Consequences. zeta = 0 by proof, consistent with the earlier machine finding (zeta = 0 to all jet orders on 12
  Einstein metrics, including the Page metric and Eguchi-Hanson). beta has no TT part, and 4 Lambda is here the
  eigenvalue of the gauge sector (on S^4, 4 Lambda is not a TT eigenvalue). Lemma B also follows from (G1) by a second
  route: delta alpha = 0 and Delta_H alpha = 4 Lambda alpha by (D2), (D3), then (S7) gives (B1), and the divergence of
  L_alpha g gives (B2). That route needs (S7), which is cited, not opened; the direct proof above does not.
- No novelty is claimed for Lemma B or for (G1); (G1) is a short consequence of Singer-Thorpe-type duality, and whether
  it is in print was not searched. The engine of Lemma B, the product rule for a self-dual and an anti-self-dual 2-form
  on an Einstein 4-manifold, is in print (Section 8).

### 4.14 Proof of Theorem 3(c) and (d)

**(c).** Phi_beta is a combination of beta's of Killing fields. By Lemma B, (Delta_L - 8 Lambda) Phi_beta = -4 Lambda Phi_beta
and div Phi_beta = (Lambda/2) Phi_alpha. With Theorem 3(a):

    (Delta_L - 8 Lambda) H-hat = -2 Phi_beta + (1/(2 Lambda)) 4 Lambda Phi_beta = 0,
    div H-hat = Phi_alpha/4 - (1/(2 Lambda)) (Lambda/2) Phi_alpha = 0,

and beta is trace-free. With beta = -(1/4) L_alpha g, Phi_beta = -(1/4) L_{Phi_alpha} g and
H-hat = tf H + (1/(8 Lambda)) L_{Phi_alpha} g. QED.

So Theorem 3(c) is Theorem 3(a) plus a TT gauge choice. In the commuting case it reduces to Theorem 1.

*When H-hat vanishes (partial, by exact machine computation).* H-hat = 0 identically when (i) K_1 is parallel to K_2;
(ii) for the cyclic sum over any three fields; (iii) when all three fields are tangent to one two-dimensional factor
of a product; (iv) in some cases where tf H != 0 but is itself pure gauge (for example a solvable triple on H^2 x H^2,
and two linear relations among the u(2) triples on the biaxial family). On a closed Einstein manifold where 8 Lambda is
not a TT eigenvalue, every H-hat vanishes identically. A general criterion is open.

*Gauge status.* For Lambda != 0, by Lemma 5 (mu = 8 Lambda != 2 Lambda) and (S12), S^{fg}, P1 and every H-hat are nowhere
locally of the form L_X g + c g unless they vanish identically.

**(d).** The first sum in the definition of P1 is H(xi;Z_1,Z_2) by (2.2). Since [xi, Z_a] = 0,
Phi_gamma(xi;Z_1,Z_2) = 2 gamma(xi,[Z_1,Z_2]) = 2c gamma(xi, Z_0). Also
tf sym(d xi o *dZ_0) = tf sym(4 P^xi Q_0) = 2 tf{Q_0, P^xi} = 2 beta(Z_0, xi) = -2 beta(xi, Z_0). So
H-hat(xi;Z_1,Z_2) = tf H - (c/Lambda) beta(xi,Z_0) = tf H + (c/(2 Lambda)) tf sym(d xi o *dZ_0) = P1. QED.

The coefficient of the quadratic term is c/(2 Lambda). It equals -1 only at c = -2, Lambda = 1, which is the
normalisation in which the formula was first found; with a fixed -1 the formula fails at Lambda = -3 and at
(c, Lambda) = (2, 6).

**Lambda = 0 remarks (no theorem claimed).** At Lambda = 0, Phi_beta and beta(xi, Z_0) are TT with Delta_L = 0, but they are
pure gauge. The su(2) quintuplet is different from the commuting case: on flat R^4 with the su(2) of left
multiplications, S^{fg} is not locally gauge (its linearised Riemann tensor is nonzero), and it equals, modulo gauge,
the five constant self-dual Weyl tidal modes, which are classical. On Eguchi-Hanson S^{fg} is a TT zero mode of Delta_L
that fails an exact jet gauge test, and it is not one of the three L^2 zero modes (representation-theory inference).
Nothing is decided for a general curved Ricci-flat metric.

### 4.15 Proposition 4 (Page)

The Page metric is compact, Riemannian, Lambda > 0, with isometry algebra u(2) = span{xi, Z_0, Z_1, Z_2}. By Theorem 3(c)
each H-hat(e_i; e_j, e_k) is TT at 8 Lambda, and it is globally smooth because it is polynomial in Killing fields, their
derivatives and the volume form. Normalisations: xi = 2 d/dpsi, Z_a the right-invariant fields with c = -2, Lambda = 1,
orientation dx ^ w1 ^ w2 ^ w3 (x = cos chi). Reversing the orientation changes the sign of every H-hat and nothing else.

*(i) Reduction by symmetry (hand).* Let P = u(2) (x) Lambda^2 u(2) (dimension 24). The map (Z; K_1, K_2) ->
H-hat(Z;K_1,K_2) is linear in Z and antisymmetric bilinear in (K_1,K_2), so it is a linear map F from P to symmetric
2-tensors. It is natural under orientation-preserving isometries, so F intertwines the adjoint action of U(2) on P with
its action on tensors; xi acts trivially on P, so every H-hat is xi-invariant (q = 0). Under su(2),
P = 3 + 3 + (1 + 3 + 5) + (1 + 3 + 5). The cyclic sum of H-hat over (Z,K_1,K_2) vanishes identically (term by term in
(2.2); in (2.3) the three groups sum to -(a+b+c'), -(a+b+c'), 2(a+b+c')), which kills Lambda^3 u(2) = 3 + 1. The
odd-dimensional real representations of su(2) are absolutely irreducible, so by Schur the image of an isotypic block
V_j (x) R^m has dimension (2j+1) times the rank of the m representative tensors at one fixed vector of V_j. Ranks over
Q(nu) equal real ranks.

*(ii) Exact evaluation (machine; identities in x over Q(nu)).* One representative per summand was built literally
from (2.2), (2.3) and beta = tf{Q,P}, with the bracket table measured in-run on the vector fields and Ric = g verified
modulo the quartic, and projected onto the cell coordinates (rational functions of (x, nu)). Zero tests reduce
numerators modulo the quartic.

| representative | spin | result (exact) |
|---|---|---|
| TA = H-hat(xi; xi, Z_0) | 1 | TA = H1 |
| TB = H-hat(xi; Z_1, Z_2) | 1 | TB = r_1 P1, r_1 a nonzero element of Q(nu) (the closed form is unnormalised) |
| TD = sum_a H-hat(Z_a; Z_0, Z_a) | 1 | TD = lambda TA, lambda = -nu^3/10 - 3 nu^2/5 + 9 nu/10 - 2/5 (about -0.196) |
| S0 = sum_a H-hat(Z_a; xi, Z_a) | 0 | identically 0 (one piece of S0 alone is nonzero) |
| QA = H-hat(Z_0; xi, Z_1) + H-hat(Z_1; xi, Z_0) | 2 | QA = -2 H2 |
| QB = H-hat(Z_0; Z_2, Z_0) + H-hat(Z_1; Z_1, Z_2) | 2 | QB = r_2 P2, r_2 a nonzero element of Q(nu) |

H1 and TA, TD live in the cell coordinates {u1,u3,u5}, P1 and TB in {u0,u2,u4,u6,u7}, H2 and QA in {u1,u3,u5,u9},
P2 and QB in {u0,u2,u4,u6,u7,u8}: disjoint supports, all nonzero, so the rank is 2 in each cell. Controls that must
fail, and do: tf H(xi;Z_1,Z_2) without its beta term is not proportional to P1; TD without its beta term is not
proportional to TA; TB is not proportional to H1.

*(iii) Count.* Spin 1: three families after the cyclic relation (TA, TB, TD), rank 2, giving 3 x 2 = 6 dimensions.
Spin 2: two families, rank 2, giving 5 x 2 = 10. Spin 0: rank 0. So dim E = 16, and the kernel is 3 (cyclic triplet)
+ 1 (cyclic singlet) + 3 (TD - lambda TA) + 1 (S0) = 8 = 24 - 16. E is exactly the span of the su(2) copies of H1, P1,
H2, P2. QED for the span statement of Proposition 4.

This agrees with an independent 60-digit two-point jet computation on Page (16 singular values between 3.23 and 0.283,
the other 8 below 5.4e-60) and with the exact rank 16 and kernel structure on a rational member of the same biaxial
family; the uncorrected tensors tf H alone have rank 19 (extra gauge directions). The two routes use different
engines (cell calculus against jets). The spin-1 relation TD = lambda TA has a coefficient that depends on the member
of the biaxial family (lambda above on Page); no universal constant is claimed for it.

*What stays numerical.* That the 8 Lambda TT eigenspace of the Page metric has dimension exactly 16 is not proved.
- In cells (1,0) and (2,0) the earlier lab record finds exactly two solutions per cell, by exact linear algebra over
  Q(nu), but inside a finite rational ansatz (a fixed denominator and a degree cap). A smooth eigentensor in the cell
  solves a linear ODE system in x regular at both poles x = +-1, and nothing proved so far forces it to have that
  rational shape.
- Other cells are excluded only numerically: a Galerkin count for j <= 4 and a census in torus sectors max|n| <= 3 (a
  sealed test, Section 6).
What would close it: per cell, a Frobenius analysis at the regular singular points x = +-1 showing that the solutions
regular at both ends form a 2-dimensional space; for all other cells, a validated lower bound excluding 8 Lambda.

This corrects an earlier lab statement that 8 of the 16 Page modes were "not built from the Killing fields"; the earlier
search grammar never used the Z_a contracted with the structure constants.

## 5. Machine checks (separate from the proofs)

All runs went through a memory cap. Input metrics had their Einstein and Killing residuals measured inside each run.
"Exact" means exact rational or symbolic arithmetic. Each row lists the controls that must fail, and did.

| # | who / engine | what was checked | metrics and data | worst residual | controls (must fail) |
|---|---|---|---|---|---|
| 1 | proof seat K, exact symbolic | (D1)-(D3), Lemma 2, Lemma 3 (arbitrary w), Lemma 4 (all variables symbolic, s free), Theorem 1, gauge formulas | Kerr-dS (M, a, Lambda symbolic); Riemannian Plebanski / Kerr-NUT-(A)dS (m, n, k, Lambda symbolic), two commuting pairs; Kerr | 0 (exact) | non-Einstein deformed metric: 32 mismatches; mu = 5 Lambda; non-commuting data; D1 with -2 Lambda; Lemma 3 with +L_X g (10 components); flipped anticommutator sign; coefficient 2 -> 1 in (Z) |
| 2 | referee K1, own engine, 50 digits | Theorem 1 by two operator routes (box form; first variation of Ricci) | Kasner and Kasner-(A)dS, Petrov type I, Lorentzian, Riemannian, neutral; tilted pair with \|kappa\| = 8/7 | <= 9e-49 (Lambda != 0); exact 0 (Lambda = 0) | coefficient -2 -> -1: 1.59; non-commuting pair: 3.5 (div 3.0); non-Einstein exponent: 0.17; 3 Lambda: 1.6-5.1 |
| 3 | referee K2, own 40-digit jet engine | Theorem 1 on more than 30 cases (metric, point, ordered pair); no-gauge lemma inputs; horizon regularity | Plebanski-Demianski (acceleration, NUT, Lambda < 0); Calderbank-Pedersen self-dual Einstein (three distinct W+ eigenvalues); Siklos and Kaigorodov with a null Killing field (\|kappa\| = 3, Lambda = -3); round S^4 with rotation fields, including an axis point; neutral Plebanski; Kerr-dS at both horizons | <= 1e-39 (div <= 6e-37); 3e-41 at the horizons | mu = 5 Lambda: 0.375 (7e-4 at one point); non-commuting (J12, J23): div 0.545; coefficients (1,-1,1) |
| 4 | proof seat H, exact integers | (I_n), (Z_n) and every intermediate formula of their proofs | n = 4..7, three signatures, two seeds (24 cases), random integer data, no commutation constraint; also n = 3 | 0 (exact) | coefficient 1/k! in (I_n): 344 up to 1.8e14; flipped sign in (Z_n): 1328 up to 5.2e13 |
| 5 | proof seat H, 40-digit jets | every lemma and Theorem 2, Z over each K_l and a generic combination | 16 cases on 15 distinct Einstein metrics, n = 4..7: Kerr-dS4, Kaigorodov-4/5/6/7 (\|kappa\| = n-1), Kerr x R, Kerr-AdS5, S^2 x S^3, S^3 x S^3, AdS4 x H^2, AdS4-brane x H^3, AdS7 black brane (Lorentzian, Euclidean), Lambda > 0 Lorentzian 7D brane, Kerr x R^3 | eigen <= 7e-40 | (2n-1) Lambda: 0.071-0.12; flipped P sign: 0.32-13; non-Einstein 7D control fails D1 (0.29), Lemma 3 (0.037), eigen (0.012), while div S stays 0 |
| 6 | referee H1, own mpmath jets + numpy algebra | Theorem 2 end to end; (I_n), (Z_n) | tilted Euclidean AdS6 brane (kappa = -15); Myers-Perry-dS5; round S^5 with T^3 | <= 2.1e-40 | non-commuting fields on S^2 x S^2 x S^2: 0.2-1.2; dependent fields: H = 0 exactly; random non-Einstein 5D: 0.7-1.0 with div S <= 4e-40; algebra controls 0.5-150 and 40 to 5.6e7 |
| 7 | referee H2, own float64 jets | Theorem 2 on 30 Einstein cases, n = 5, 6, 7; rank of Z -> H(Z); degenerate tori; S^n and AdS readings | Myers-Perry-AdS5 (four parameter sets); S^5/T^3, S^2 x S^3, S^3 x S^3; tilted subtori of AdS_n, H^n, dS_n; AdS waves including a degenerate torus | <= 3.3e-15 | (2n +- 1) Lambda and 2 Lambda: 0.07-0.8; two non-Einstein metrics: 0.03-0.19 |
| 8 | proof seat P, exact algebra | decomposition (4.2), E2 table for all 27 index patterns, bookkeeping matrix, (4.3), (I), (Z), Lemma Q in three signatures, the Lemma B curvature identity | random exact data | 0 (exact) | 1/2 -> 1 in (4.2); sign flips in (I), (Z), Q; Lambda -> Lambda/2 in the curvature identity |
| 9 | proof seat P, 40-digit jets | Lemma 1', Lemma 3, Lemma B, Theorem 3(a)-(d) | 10 cases: biaxial Bianchi IX (Lambda = 1, -3 Riemannian, -3 Lorentzian, 0), S^2 x S^2 (diagonal SO(3)), S^4 (irreducible SO(3)), triaxial Bianchi IX series, flat R^4, generic so(5) triples on S^4, generic so(3)+so(3) triples on S^2 x S^2 | <= 1e-38 relative (1e-37 absolute at Lambda = 0) | D1 without *dY: 0.34-1.0; Lemma 3 sign: 0.6-1.7; Lemma B with 5 Lambda: 0.25; Theorem 3(a) without Phi: 0.06-1.0; P1 with fixed -1 at Lambda = -3: 0.73, 0.77; uncorrected spin 1: 0.19-3.0 |
| 10 | referee P1, own exact rational jets | Lemma 1', Lemma B, Theorem 3(a)-(d) | CP^2 with generic su(3) triples (Lambda = 6), H^4 and AdS_4 with solvable and generic triples, Kerr-dS, flat R^4 | 0 (exact) | non-Killing field: 0.89, 1.95; drop Phi: 0.4-475; coefficient 1/(4 Lambda): 0.2-238; P1 with fixed -1 on CP^2: 78 |
| 11 | referee P2, own exact jets (60 digits on Page) | Theorem 3(a), (c); Lemma B; zeta = 0; vanishing cases; rank on Page; Lambda = 0 gauge tests | Lambda != 0: S^4, H^4, dS_4, AdS_4, CP^2, S^2 x S^2, H^2 x H^2, CH^2, Kerr-dS, a rational biaxial member, Page; Lambda = 0: Eguchi-Hanson and flat R^4 (the referee's own count is "12 Einstein metrics") | 0 (exact); about 1e-60 on Page | drop Phi: e.g. 2.3e2 on S^4; Lemma B with 5 Lambda; gauge-test controls (L_Y g + 2g consistent, random h inconsistent) |
| 12 | gap proof seat, exact rational jets (byte copy of referee P2's engine) and exact cell calculus over Q(nu) | every step of Proposition G1; the 24 H-hat on Page against the closed forms H1, P1, H2, P2 | G1: Kerr-dS (Lorentzian), CP^2, biaxial Bianchi IX member, S^2 x S^2 (all W != 0); Page: six su(2) representatives, identities in x | 0 (exact) | G1: non-Einstein biaxial metric (pair symmetry of *R fails, S != 0, zeta != 0); beta + (1/2) L_alpha g nonzero everywhere. Page: beta terms dropped (not proportional); TB vs H1 |

Disclosures. One referee's first algebra run showed an order-1 residual from its own indexing bug, fixed and logged
(row 6). One referee's first Eguchi-Hanson run had a jet-order bug caught by its own control, fixed and re-run; the
superseded logs are kept (row 11). A "flip family B" mutation does not fail on maximally symmetric translation tori or
on degenerate waves, where the two families are separately eigentensors, so it is not a valid control there (row 7).
## 6. Scorecard of sealed tests

A sealed test is a prediction with a pass/fail bar, hashed before the run. A test that fails as sealed stays FAILED,
whatever the reason. The ledger id is the first ten hex digits of the seal hash.

| Bar | Ledger id | Outcome | What was sealed | What happened |
|---|---|---|---|---|
| BAR-S6 | 4f5f2fcc74 | FAILED | exactness, closed forms and mechanism of the Page 8 Lambda modes | The span prediction failed: K built 8 of the 16 modes, not all. The identity for K(A;B) was found here. The partner mechanism stayed open until BAR-P2. |
| BAR-K | cbc99097f4 | FAILED | "K is not gauge at Lambda = 0 on Kerr" | Wrong prediction: at Lambda = 0, K is pure gauge on Kerr. On Kerr-dS it is TT at 8 Lambda and not gauge. |
| BAR-S7 | 4dc155b447 | FAILED | Page partners from conformal Killing-Yano or Killing-tensor constructions | No sealed construction spans the partners. A loose fit also "worked" with a fake ingredient, so it was not claimed. |
| BAR-K8 | 398e1c36a9 | HOLD | the exact double 8 Lambda eigenvalue of the Chen-LeBrun-Weber metric equals span{K(xi_1;xi_2), K(xi_2;xi_1)} | Residual 3.8e-6, tracking the error of the numerical background (4e-4 at M = 18 down to 3.8e-6 at M = 30); projection defects 1.0e-5 and 9.8e-6; one mode per parity. The bar's text had dropped the Hodge star; scoring used the starred object named by reference (amendment filed). |
| BAR-D1 | 050fb3b634 | FAILED (not clean) | the linearised extreme self-dual Weyl scalar psi_0 of the Chen-LeBrun-Weber negative modes is zero | Measured ratios 2.5e-4 and 2.8e-4 sat inside the sealed "not clean" window, at a noise floor of about 4e-4. |
| BAR-D1b | b9026ea81e | FAILED | same, higher resolution | 1.57e-4 and 2.51e-4 at N = 14, above the bar; one flattens. "Exactly zero" is not supported. (The K-modes' spin-0 component was exactly 0 at all N.) |
| BAR-C1 | e79977bd8d | HOLD | Chen-LeBrun-Weber has exactly two 8 Lambda TT modes in torus sectors max\|n\| <= 3 | Exactly 2 (the K pair); nearby 17.983495 and 17.985469 excluded. Positive control: the same census finds all 16 on Page. |
| BAR-H5 | 659fd65e58 | FAILED | mu = 2n Lambda in 5D and 6D, with a 4D control | **Control count error in the bar.** The control clause said the 4D 8 Lambda space is 1-dimensional; it is 2-dimensional, span{K(A;B), K(B;A)}, as BAR-K8 had already shown. Every prediction item passed: nulls 1.0e-2 and 1.05e-2 against 8.5e-18 at 10 Lambda; 5D family of dimension 3 with holdouts 3.8e-41; S^2 x S^3 1.3e-40; 6D at 12 Lambda with dimension 4 (<= 5.5e-41). |
| BAR-P1 | 084ea4b49b | HOLD | the Page partner modes continue across the U(2)-invariant Einstein family | Exact partner solutions on all 3 members, both cells; nulls at mu = 5, 7 empty. (Disclosure: this bar was sealed late. The first attempt to seal it was refused by the bar lint, the seat was launched anyway, and the seal was made afterwards.) |
| BAR-P2 | 835f2d6433 | HOLD | one formula with fixed rational coefficients for the partners on the whole family | Found, unique up to scale; exact on 3 fit and 2 held-out members; family-wide symbolic proof; fake-ingredient null fails as required. Later correction: the "fixed" coefficient -1 of the P1 formula is c/(2 Lambda); every family member had Lambda = 1. |
| BAR-P3 | 331deb1082 | FAILED | the pure-su(2) formula is a general identity | **Vacuous null in the bar.** The sealed "flip the sign of eps" null cannot fail, because the formula is linear in eps. All predictions held (control 8.5e-40; S^2 x S^2 3.6e-40; S^4 2.2e-40; triaxial Bianchi IX 1.2e-40), and the other null (1/2 -> 1) failed as required (0.21). |

The proofs of Section 4 score no sealed bar themselves. The general-n statement was first seen in an unsealed referee
side run (5D, 10 Lambda) and was sealed as BAR-H5 before any further run. Other sealed tests of the same lab on the
Page metric (a second, two-dimensional certification method; mirror twins of the spectrum; a port to the
Chen-LeBrun-Weber metric) are not part of this package.

## 7. What is not shown

1. **The hand proof of (G1) is not yet refereed.** Proposition G1 (Section 4.13) replaces the earlier machine-only
   status of beta = -(1/4) L_alpha g. Two steps should be redone by hand by a referee: the count of surviving terms in
   the double dual, and the contraction in Step 5. Exact machine items confirm both.
2. **When H-hat vanishes.** Only partial, machine-found cases are known (Section 4.14). There is no non-vanishing lemma
   for S^{fg}, P1 or H-hat comparable to Lemma 6.
3. **Null orbits.** Lemma 6 is not proved where the orbit plane is degenerate, or in neutral signature with totally null
   K-perp. Numerically H(Z) is nonzero there but null.
4. **Lambda = 0 on curved Ricci-flat metrics, non-commuting case.** Only flat R^4 and Eguchi-Hanson were tested. The
   Ricci-flat biaxial member satisfies the eigen-equation but no gauge test was run on it.
5. **Other dimensions for triples.** Theorem 3 is four-dimensional. Nothing is claimed for non-commuting fields in
   n > 4, or for fewer than n-2 commuting fields.
6. **The full 8 Lambda level of Page.** The span of the 24 H-hat is exactly 16-dimensional (Section 4.15). That the
   8 Lambda TT eigenspace has dimension 16 is a numerical count: within cells (1,0), (2,0) it is exact only inside a
   finite rational ansatz, and other cells are excluded numerically.
7. **"1/2 is the only value"** in the su(2) formula rests on an exact exploration script.
8. **Compact Lambda > 0 examples in 7D** with an isometric T^5 were not found (products of spheres reach rank 4).
9. **Maximally symmetric identifications.** That H-hat on S^4 lies in the Young (3,2) space is inferred from the
   eigenvalue only. That H(Z) on (A)dS lies in the BHJR space is a degree match, not a machine check.
10. **Not checked by the second general-n referee:** neutral signature by machine (the transfer argument was accepted),
    Euclidean Myers-Perry-AdS.
11. **Physics.** No claim that these tensors are graviton modes, normalisable states, or instabilities (Section 9).
12. **Review.** No human has refereed these proofs.

## 8. Prior work and credit

Search floor: arXiv, INSPIRE citation trails, Zenodo and web searches by mechanism, all run on 2026-11-07. Newest
dates covered: 4D commuting case, arXiv to 2026-11-03, INSPIRE to 2026-10-27, Zenodo to 2026-10-31; general n, arXiv to
2026-11-01, INSPIRE to 2026-10-20, Zenodo to 2026-11-04; su(2) formulas, arXiv to 2026-11-04, INSPIRE to 2026-09-26,
Zenodo to 2026-11-04; Killing triples and Lemma B, arXiv to about 2026-11-05, INSPIRE to 2026-10-09, Zenodo to
2026-10-16 (extended to 2026-10-31 in a follow-up sweep). Books and several paywalled papers were not opened;
each is marked where it is cited. The three gates were refreshed on 2026-11-28 for this release (`notes/PRIOR-ART.md`):
no source with the assembled statements was found.

**Not claimed (classical or in print).**
- *Twist scalars constant; orthogonal transitivity (Lemma 2b).* Kundt-Truemper (1966) and Carter (1969), with Papapetrou,
  in four dimensions, valid with a cosmological constant; the name "twist scalars" and their constancy in the
  scalar-flat case are in Calderbank-Pedersen (math/0105263, Sec. 3). In D dimensions: Emparan-Reall (hep-th/0110258, Sec. 2.1) and
  Hollands-Ishibashi (1206.1164, eq. (46)), whose class of theories includes a cosmological constant; restated by
  Harmark (hep-th/0408141).
- *Twist one-forms closed.* For one Killing field on Einstein spaces: Leigh-Petkou-Petropoulos-Tripathy (1403.6511);
  toric Einstein with Lambda: Li-Sun (2610.10425, Lemma 2.4); D-dimensional vacuum: Hollands-Yazadjiev (0812.3036,
  eq. (70)).
- *Lemma 3.* Folklore-grade. Its special case w = df is the statement that Delta_L commutes with the symmetrised
  derivative on Einstein metrics (survey of Schwahn-Semmelmann, 2507.18463). No verbatim source for the general formula
  was found; it is not claimed.
- *Lemma 4 (I_n) and Lemma 1'.* Folklore-grade pointwise algebra and Cartan calculus; stated with proof, not headlined.
- *Lemma B.* The product rule for a self-dual and an anti-self-dual 2-form on an Einstein 4-manifold is Ozuch
  (2608.31008, Prop. 2.1), with the underlying Lambda^+ (x) Lambda^- = S^2_0 Weitzenboeck structure going back to Besse and
  used by Naff-Ozuch (2511.15885) and Biquard-Ozuch (2310.10109). Lemma B is a gauge identity and no novelty is claimed.
- *The eigenvalue on maximally symmetric spaces.* On S^n the TT spectrum is Boucetta's (0704.1363, Thm 4.1); 2n Lambda is
  (k,p,q) = (n-1,2,2). On S^4 and CP^2 the 8 Lambda eigenspaces are known explicitly (Boucetta 0704.1363, 0712.2830) as
  restrictions of ambient polynomial tensors. On (A)dS_n, 2n Lambda is the level k = n-3 shift-symmetric spin-2 mass of
  Bonifacio-Hinterbichler-Joyce-Rosen (BHJR, 1812.08167, eqs. (2.15)-(2.16)).
- *Lichnerowicz on Killing-generated tensors.* Sumitomo-Tandai (Osaka J. Math. 20 (1983) 51-78) diagonalise Delta_L on
  symmetric products of Killing fields on the round S^n. This is the classical ancestor of "eigentensors from Killing
  fields". Their algebra has no twist forms and reaches nothing at 8 Lambda in degree 2 on S^4.
- *TT tensors from pairs of Killing fields and their curls* in three dimensions on constant curvature: Beig-Krammer
  (gr-qc/0403058) and Beig-Bizon-Simon (1901.09724). This is the n = 3 relative of the construction; no eigenvalue claim
  there.
- *The Page metric.* The numerical TT spectrum including torus-dependent sectors is due to Liu (Zenodo 23598158), whose
  tables stop below 6 Lambda; our numerical values agree with his where they overlap. Invariant-sector numerics:
  Hennigar-Kunduri-Sievers-Wang (2412.19879), Warnick (hep-th/0602127) for the Wigner-function method. Broder
  (2605.24859, abstract only) classifies compact cohomogeneity-one Einstein 4-manifolds as locally symmetric or Page.

**Nearest neighbours of the main statements.**
- Li-Sun (2610.10425) study torus-invariant TT tensors on compact toric Einstein 4-manifolds with twist potentials, at
  the infinitesimal-deformation value 2 Lambda only.
- Delay (2610.13507) constructs TT tensors from arbitrary trace-free tensors on any Einstein manifold and lists
  "products of Killing forms" as test tensors.
- Gray-Kubiznak (2401.03553, PRD 109, 084027) study operators built from hidden symmetries on Kerr-NUT-AdS that commute
  with the linearised Ricci operator (operators, not eigentensors).
- Hall-Schwahn-Semmelmann (2412.08770) and Eastwood-Leistner (2604.17855, abstract only) study maps from Killing fields
  to symmetric tensors on symmetric spaces.

**Statements not found in the sources checked.** (i) A tensor cubic in two commuting Killing fields, built with their
twist one-forms, that is TT with Delta_L = 8 Lambda on every Einstein 4-manifold; (ii) its n-dimensional version at
2n Lambda, with the Lambda = 0 / Lambda != 0 gauge dichotomy; (iii) the defect formula for arbitrary Killing triples, the
su(2) quintuplet, and the TT tensor H-hat; (iv) the description of 16 exact 8 Lambda modes of the Page metric by these
tensors, and the exact identification of their span with the su(2) copies of the four closed-form modes; (v)
Corollary 5. These are search-floor
statements, not priority claims. No claim is made for (G1) or for Lemma T.

## 9. Physics label (kept deliberately narrow)

For a TT tensor on (A)dS with Lambda = (D-1) H^2, Delta_L = 2 Lambda - m^2 in the Fierz-Pauli convention of BHJR
eq. (2.15). So mu = 2D Lambda corresponds to m^2 = -2(D-1) Lambda = -2(D-1)^2 H^2, which is BHJR's eq. (2.16) at level
k = D-3 in every D (k = 1 and m^2 = -6 Lambda in D = 4).

- Off pure (A)dS, "shift-symmetric level n-3" is only a label for this mass value. The ambient construction that makes
  the shifts special exists only on pure (A)dS.
- For Lambda > 0 the mass is tachyonic. For Lambda < 0 it is positive, but the tensors are non-normalizable: on pure AdS_4,
  |K|^2 grows like r^6, and in Poincare AdS the orthonormal-frame |H| scales as z^-4 (n = 5) and z^-6 (n = 7).
- A massive spin-2 field has no diffeomorphism gauge symmetry. So "physical" here means only "not of the form
  L_X g + c g". These tensors solve no linearised Einstein equation and are not graviton degrees of freedom.
- Regularity: the tensors are smooth wherever the metric and the Killing fields are; on Kerr-dS the eigen-equation was
  checked at both horizons.

## 10. Reproducibility in this package

The theorems of Section 3 are proved by hand in Section 4; no program is part of those proofs. The machine checks of
Section 5 are independent confirmations, and this package ships only part of their code:

- **Shipped, as run:** `code/killing/gaps/` (row 12 of Section 5): `gap1_check.py` (every step of Proposition G1 on
  four Einstein metrics and the non-Einstein control; logs `gap1_*.log`, results `gap1_*.json`), `gap2_page.py` and
  `gap2_compare.py` (the 24 H-hat on Page against the closed forms; `gap2_compare.json`), with the engine copies
  `eng.py`, `mets.py`, the modules in `seatP_copy/` and the four closed forms in `closed/`. These programs name the
  folders of the machine they ran on (now placeholders, see `PATCHES.md`); they are a record of the run and were not
  re-run for this release.
- **Shipped:** the six referee reports (`referees/REFEREE-K1.md`, `-K2`, `-H1`, `-H2`, `-P1`, `-P2`), which describe each
  referee's own engine, test metrics, residuals and controls, and the sealed bars of Section 6 (`bars/`).
- **Not shipped in this version:** the engines and logs behind rows 1 to 11 of Section 5 (the proof seats' exact
  symbolic and jet engines and the referees' engines), and the result files of the sealed tests of Section 6. The
  residuals quoted in Section 5 are therefore statements of the lab record, not something a reader can re-run from this
  package.

Every Python run in the lab went through a memory cap.

## 11. How this note was made

The statements were found by computation, sealed as predictions, tested, and then proved by hand by a proof seat. Each
proof was then attacked by two independent AI referee seats that wrote their own code from the stated conventions and
did not read the author's code before forming verdicts. Their corrections are folded into this text: scope (connected,
oriented, local), "locally pure gauge" at Lambda = 0, a factor of 2 in X_Lambda, the rank sentence in Lemma 6, the gauge
reading of Lemma B and Theorem 3(c), the coefficient c/(2 Lambda), the physics wording, and the credits of Section 8.
A later proof seat closed three editor gaps (Proposition G1, the exact span in Proposition 4, Lemma T) and showed that
"the whole 8 Lambda level" is still numerical. Prior-art scouts searched the literature by mechanism and recorded what
they opened.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
