# REFEREE-H2: second hostile referee of PROOF-H (all-dimensions hidden symmetry)

Referee seat H2, 2026-11-07. I did not read REFEREE-H1.md or refereeH1/. I imported nothing from proofH/ or seatH/.
My own engine and logs are in `v14_hidden/refereeH2/` (`SHA256SUMS.txt`). Every Python run went through memcap, with a
peak of 0.41 GB. The engine (`jet2.py`) uses exact bivariate Taylor jets in float64, with no finite differences. It is
written from the PROOF-H Sec 0 definitions only.

## In plain words

I attacked the theorem with my own engine, using metrics the author did not use: Myers-Perry-AdS5 with unequal
rotations, round S^5 with its T^3, null and degenerate tori in n = 5, 6, 7, and tilted subtori of AdS, H^n and dS.
It survived every test to ~1e-15. The two signs the author asked a second seat to redo by hand come out right in n = 5.
At degenerate orbits the proof's lemma does not apply, but H(Z) is still nonzero there. It becomes a null tensor
(|H|^2 = 0). On compact manifolds H(Z) is globally smooth. On S^n it lands in a single known eigenspace. In physics
terms it is BHJR's shift-symmetric mass at level k = D-3 in every dimension, not only in D = 4. I found no mathematical
error. The fixes are wording and novelty claims.

## Verdicts

**C1. Theorem (TT, Delta_L H = 2n Lambda H, n >= 4, any signature): CORRECT** (machine level; the hand proof checked in its two flagged steps).
- Evidence (`h2_summary.txt`): 30 Einstein cases with n = 5, 6, 7. Max eig residual 3.3e-15, max |div H|/|H| 3.3e-15,
  Einstein residual <= 1e-15. The cases include:
  - MP-AdS5 with (a, b) = (0.3, 0.1), (0.5, -0.2), (0.2, 0.2), (0.4, 0);
  - round S^5 / T^3, S^2xS^3 / T^3, S^3xS^3 / T^4;
  - random tilted subtori of the translation algebra of AdS_n, H^n and dS_n (Lorentzian and Riemannian, Lambda of both signs);
  - AdS waves with fields (d_u, x), (d_u + 0.5 d_v, x) and the degenerate (d_v, x).
- Controls fire:
  - neighbouring eigenvalues (2n +- 1) Lambda and 2 Lambda give residuals 0.07-0.8;
  - two non-Einstein metrics (MP-AdS5 with g_rr*(1 + 0.1r); AdS waves with power n-2) fail at 0.03-0.19;
  - on the non-Einstein MP-AdS5 div H stays 0, as PROOF-H Sec 2 predicts.
- Engine normalisation is pinned by a known spectrum: on unit S^5 the residual is 4e-16 at mu = 40, which is the
  Boucetta value (C6).
- Rank of Z -> H(Z) = m in every case (`h2_extra.log`). The trace identity tr S = (n-1)(n-3)! kappa_Z checks with
  kappa != 0: AdS-wave5 gives kappa = -5.2 and tr S = -41.6 = 8 x (-5.2); AdS-wave7 gives kappa = -7.8 and
  tr S = -1123.2 = 144 x (-7.8).
- Instrument caveat (mine): my "flip family B" mutation does NOT fail on maximally symmetric translation tori or on
  degenerate waves (residual ~1e-16). There the two families are separately eigen. It fails 0.02-1 on MP-AdS5, the
  spheres and non-degenerate waves. Do not use that flip as a control on flat-orbit examples.

**C2. D1_n sign (-1)^n (author's gap 1): CORRECT.**
- Hand, n = 5, flat test. Take F_12 = f(x^1). Then G = *F has G_345 = eps_34512 f = +f, so (dG)_1345 = f'.
- The formula gives (-1)^5 eps_13452 f' = (-1)(-1) f' = +f'. These agree.
- Steps b-d for n = 5:
  - nabla_c F^cd = -2 Lambda X^d gives dG = +2 Lambda eps X;
  - the Cartan step gives (-1)^k = +1 for k = 2;
  - moving d past c and e gives +1;
  - so d omega = +2 Lambda theta.
- Machine, MP-AdS5: relative error 3e-16 for +2 Lambda and 2.0 for -2 Lambda, on 3 triples (`h2_d1.log`).

**C3. (Z_n) sig-term sign (author's gap 2): CORRECT.**
- Hand, n = 5, k = 2. Frame e1, e2, with T = span(e3, e4, e5), slot 3 = (0, P) and P^Z = Q.
- The two nabla-terms give -4(i_p Q + i_q P).
- The sig-term gets contributions from sm = 1 (sigma = 231, 321) and sm = 2 (132, 312):
  - coefficient of e_1 = -eps_{2acde} P^ca Q^de = +4[(i_q P)_1 + (i_p Q)_1];
  - coefficient of e_2 = +eps_{1acde} P^ca Q^de = +4[(i_q P)_2 + (i_p Q)_2].
- Both use the 4D expansion eps_cade P^ca Q^de = 4(P_1a q_a + Q_1a p_a) = -4[(i_q P)_1 + (i_p Q)_1]. This is exactly
  the author's +2k! sum_l [...] e_l.
- The W-components cancel. The T-components are -4 p_a q_c (eps_abc + eps_cba) = 0.

**C4. Lambda != 0 non-vanishing lemma (non-degenerate orbits): CORRECT WITH FIXES.**
- Each step re-checked: c = 0, then alpha_l in span(K), then a antisymmetric, then aG = k! z kappa^T with rank <= 1.
- One step should be written out. It is rank a = rank(aG) because G is invertible, so a has rank <= 1 and is zero. The
  text jumps from "aG has rank <= 1" to "an antisymmetric matrix of rank <= 1 is zero". But aG is not antisymmetric;
  only a is, so the sentence rank a = rank(aG) must be inserted.
- Degenerate edge, tested (`h2_extra.log`). AdS_n Poincare with null subtorus (d_t + d_x1, x2, ...) and AdS-wave
  (d_v, x), for n = 5, 6, 7, have Gram det = 0 on the whole space. In all of them:
  - H(Z) != 0;
  - rank = m;
  - the theorem holds to 3e-15;
  - but |H|^2 = H_ab H^ab = 0 exactly, so H is a null tensor.
- Fix: add "numerically nonzero (null tensor) on degenerate examples; unproved there". Also warn that a norm-based
  "nonzero" test is blind there.
- H(Z) does vanish on axes. On S^5, |H(K_l)|^2 -> 0 at the fixed set of K_l, like the squared distance to it. So keep
  "on no open set", never "nowhere zero".

**C5. Global: CORRECT, and the text should state it.**
- H(Z) is a polynomial in K, nabla K and the volume form. So on a compact oriented M it is globally smooth, with no
  quotient or multivaluedness issue (that issue is Lambda = 0 only).
- S^5 / T^3 near all three axis types (theta -> 0, pi/2; psi -> 0): |H|^2 stays finite (`h2_axis.log`).
- Consequence worth stating, and gating: every compact oriented Einstein manifold with Lambda > 0 and an effective
  T^{n-2} isometric action has 2n Lambda in its TT Lichnerowicz spectrum, with multiplicity >= n-2. Prior art is not
  searched.

**C6. S^n reading (author's gap 7): CORRECT.**
- Boucetta 0704.1363, OPENED (PDF p.16, Thm 4.1): "Delta_{S^n} i*T = ((k + p)(n + p + k - 2q - 1) + 2q(q - 1)) i*T".
  It is on the unit sphere, and its p = 0 case is k(n+k-1), so it uses the standard positive normalisation.
- With p = 2, the eigenvalue 2n Lambda = 2n(n-1) occurs at (k, p, q) = (n-1, 2, 2):
  (n+1)(2n-4) + 4 = 2n(n-1). This is the TT sector, with harmonic degree n-1.
- Using the eigenvalue set of Thm 4.2(2a), it is the only (k, l, q) giving 40 on S^5 and 24 on S^4.
- n = 3: 12 = (2, 2, 2) value, matches the S^3 remark (residual 1e-16, also with tilted K = d_f1 + 0.4 d_f2).

**C7. Physics label: CORRECT; give the formula.**
- BHJR 1812.08167, OPENED, PDF p.9:
  - eq (2.15): "(box - H^2[s+D-2-(s-1)(s+D-4)] - m^2) phi = 0". For s = 2 this is (box - 2H^2 - m^2) h = 0.
  - eq (2.16): "m^2_{s,k} = -(k+2)(k+D-3+2s)H^2".
- With R_abcd = H^2(gg - gg), Lambda = (D-1)H^2 and Delta_L = -box + 2D H^2 on TT, we get
  Delta_L = 2 Lambda - m^2.
- So mu = 2D Lambda gives **m^2 = -2(D-1) Lambda = -2(D-1)^2 H^2**. That is (2.16) at **k = D-3 in every D**:
  (D-1)(2D-2) = 2(D-1)^2. Then D = 4 gives k = 1 (matching PROOF-K-FIXES item 10), and D = 5, 6, 7 give k = 2, 3, 4.
- It is tachyonic for Lambda > 0. In AdS, Delta(Delta-d) = 2d^2, so Delta_+ = 2(n-1) and Delta_- = -(n-1).
- Measured in Poincare AdS: the orthonormal-frame |H| scales as z^-4 (n = 5) and z^-6 (n = 7), i.e. z^{Delta_-}.
  This confirms "non-normalizable, source-type".
- As in item 10, "shift-symmetric" is only a mass label away from pure (A)dS.

**C8. Novelty wording: WRONG as written.**
- The scorecard says "(Z_n) ... PROVED (new: nobody had written it)", and the text says "This part is new". But gap 5
  admits that prior art for general n was not searched.
- Fix: write "not found in sources checked; general-n gate (with Zenodo) owed". Apply it to (Z_n), the non-vanishing
  lemma and the global spectral consequence in C5.

**NOT CHECKED:** neutral (2, n-2) signature by me (the transfer argument is accepted). Euclidean MP-AdS. A compact
7D example.

## Blocks release

Two things block it:
1. The novelty wording (C8).
2. The general-n prior-art gate, including Zenodo, and especially for the global spectral consequence in C5.

The mathematics is not blocking. The fixes for C4 (rank sentence, degenerate-orbit remark) and C5/C7 (formulas) are
small edits.

## Single next strike

Run the general-n prior-art gate on the global statement. The statement is: "T^{n-2}-symmetric compact Einstein,
Lambda > 0, implies 2n Lambda in the TT spectrum". Search Lichnerowicz spectrum, toric/cohomogeneity-two Einstein
manifolds, Killing-built TT tensors and stability of Einstein metrics, with S^2xS^3 and S^3xS^3 as test cases. That is
where a scoop or a headline lives.
