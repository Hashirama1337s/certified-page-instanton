# REFEREE-H1: hostile referee of PROOF-H (all-n theorem Delta_L H(Z) = 2n Lambda H(Z))

Referee seat, 2026-11-07. Scripts, logs and hashes are in `v14_hidden/refereeH1/` (`SHA256SUMS.txt`). Every Python run went
through memcap (peak 0.42 GB; longest run 21 s). My code is independent: a new mpmath jet engine (`rjet.py`) and a numpy
algebra check (`alg.py`). I read no proofH/ or seatH/ module before forming the verdicts. Afterwards I opened only
`c2_metrics.py` line 200, to read one control column.

## In plain words
I re-derived every lemma by hand and found no mathematical error. That covers the n = 5 sign in D1_n, the slot reduction
and the sigma-term sign in (Z_n), the rank argument and Lemma 3. Independent code confirms the theorem to about 1e-40 on
three Einstein metrics the author did not use:
- a tilted, non-orthogonally-transitive Riemannian 6D brane, where kappa = -15 is not zero;
- Myers-Perry-de Sitter 5D (Lambda > 0, Lorentzian);
- round S^5 with its T^3.

Both controls fail as they should: non-commuting Killing fields on S^2 x S^2 x S^2, and a random non-Einstein metric. The
side result (div S = 0 without Einstein) also holds on a random metric with off-diagonal cross terms. What remains is
wording, credit and the prior-art gate for general n. None of it is mathematical.

## Verdicts

**Lemma 0 (invariance): CORRECT.** L_U *dX = *d[U,X] = 0, L_U i_V = i_V L_U + i_[U,V], and L_U eps = 0 (flows of Killing
fields are connected to the identity, so they preserve orientation).

**D1_n: CORRECT.** Step a, redone: eps^{bAf} = (-1)^(n-1) eps^{Afb}. The contraction gives (1/2)(nabla_b F^fb - nabla_b F^bf)
= -nabla_b F^bf, so v^f = (-1)^n nabla_c F^cf. Explicitly at n = 5 (k = 2):
- v = -nabla_c F^cf = +2 Lambda X.
- Step c gives sign (-1)^2 = +1.
- dG_{x1 x2 c e} = eps_{x1 x2 c e d} 2 Lambda X^d = eps_{x1 x2 d c e} 2 Lambda X^d.
- So d omega = +2 Lambda theta(V, X).

For general n the total sign is (-1)^k (-1)^(n+1) = +1. The Cartan step needs the convention pair d = (p+1) antisym nabla and
i_V = first-slot contraction with no factor. That is the stated convention.

Machine check: |d omega - 2 Lambda theta| <= 1.4e-38 on every case. The -2 Lambda control gives 3.3 (S^5), 412 (brane6E) and
0.77 (MP-dS5) at generic Z.

**D2_n, Dsig, D3_n: CORRECT.**
- D2_n: moving a_j to the end costs (m-j)+2 transpositions, and swapping c,e gives one more sign. Together with the minus in
  delta, this gives +(-1)^(m-j). D2_n needs no commutation.
- Collapse to tau = k! delta theta: CORRECT. The sign of (rest, j) is (-1)^(m-j).
- Dsig: the curvature term is eps R_{f[cde]} = 0. I checked (S1) in the form nabla_c P_ab = R_dcab V^d against the Ricci
  identity, using Bianchi.

**Lemma 2_n: CORRECT.**
- (a) and (b) check out: theta(K_1..K_k, X) = x_m theta, and i_{K_m} theta = 0.
- (c): tau(Z) = k! kappa_Z and the second sum is (n-2)! kappa_Z, so the total is (n-1) k! kappa_Z.
- (d) follows.
- Machine check: brane6E has kappa = (-15, 0, -15, 0), with gradients <= 1.5e-39, and tr S = (n-1)k! kappa_Z to 8e-38.
- On the non-Einstein control, kappa has gradient about 3, so constancy really needs Einstein.

**Lemma 3, general n: CORRECT** (re-derived by hand). -nabla^2(U.w) = U.Delta_H w minus the cross terms. The cross terms equal
{dw, P^U} - L_{nabla_w U} g after the P_ca nabla_b w^c terms cancel. The curvature terms match through pair symmetry of
R_dacb. No dimension enters.

**(I_n): CORRECT.**
- Multilinearity: the right side is multilinear (each K appears once per term) and alternating (relabel sigma). Both sides
  are linear in eps, so the reduction to basis m-vectors, with frame relabelling, is valid.
- Block computation, redone:
  - {theta,Y} = -2Y_pq on Pi; the mixed blocks are -Y_jq and Y_jp.
  - i_{..^e_j..} *Y = (-1)^(m-j)(Y_pq e_j + Y_qj e_p + Y_jp e_q).
  - <theta,Y> = 2Y_pq.
- The phrase "theta is simple" is incidental: the load-bearing fact is linearity in Xi.
- Numerical check (`alg.py`, n = 4..7, three signatures, random data): relative residual <= 6e-13. The 1/k! control gives
  0.5-150.

**(Z_n): CORRECT.**
- Slot reduction: each of the three remaining terms has degree exactly 1 in every slot xi_j = (K_j, P_j), with exactly one
  P_j plus P^Z. So the sum is alternating multilinear, it splits into sum_j +-F, and F is alternating in k vectors and linear
  in eps. The reduction is valid.
- The dropped term sum eps sig(K'; K_last) cancels pairwise. I checked this: swapping (c,a_i) and (d,e) is an even
  permutation.
- Frame computation, redone: tau = 2k! p, and T2+T4 = -2k!(i_p Q + i_q P).
- The sig-term on U_l is 2(-1)^(k-l)<P, *_4 Q>, and <P, *_4 Q> = 2(P_la q_a + p_a Q_la) = -2[(i_qP)_l + (i_pQ)_l].
- With the sign (-1)^(m-l) of sigma and (-1)^(m+k) = -1, T3 = +2k! sum_l [...]_l e_l. This cancels the W-part, and the
  T-part is eps_abc(p_a q_c + q_a p_c) = 0.
- Numerical check: relative residual <= 4e-10 (double precision; worst case n = 6 Riemannian). The flipped-sign control gives
  |Y| from 40 up to 5.6e7.
- Disclosure: my first run showed a residual of order 1. The cause was my own bug (I forgot to raise omega before
  contracting it with P). Fixed and logged.

**Signature transfer: CORRECT** (rational identity vanishing on an open set).

**Assembly (div, eigenvalue): CORRECT.**
- div(U.w) = nabla_w U - (1/2) sig U, so div S = -Ygauge.
- Family weights: (n-2)! for family A and k! for family B (theta(K', Z) = z_sm eps_sigma theta).
- (I_n) gives (n-1)S - (tr S) g, hence 2n Lambda (S - tr S/n g).
- n = 4 reduction: matches S' (PROOF-K.md line 56).
- Independent end-to-end results (out_*.json):

| case (n, sig, Lambda) | new? | kappa | eig resid (rel) | (2n-1)Lambda null | div H |
|---|---|---|---|---|---|
| brane6E: Euclidean AdS6 brane, tilted 4-plane in a 5-dim abelian algebra (6, R, -5) | yes | -15 (non-OT) | <= 2.5e-41 | 0.083 | <= 1.2e-37 abs, |H| ~ 1e4 |
| mpds5: Myers-Perry-dS5, a != b (5, L, +4) | yes | 0 | <= 1.3e-40 | 0.10 | <= 9e-42 |
| s5: round S^5, T^3 (5, R, +4), compact | yes | 0 | <= 2.1e-40 | 0.10 | <= 1.1e-39 |
| s2cube_nc CONTROL: [J_x1, J_z1] != 0 | - | - | **0.2-1.2 FAILS** | - | **up to 3.3** |
| s2cube_dep CONTROL: 3 commuting fields padded with a dependent fourth | - | 0 | H == 0 exactly (theta = 0), as the Theorem says | - | - |
| rand5 CONTROL: non-Einstein, off-diagonal (5, R) | - | not constant | **0.7-1.0 FAILS** | - | div H ~ 5, **div S <= 4e-40** |

Every input passed in-run checks: Einstein residual <= 2e-38 and Killing residual <= 1e-40.
- S^2 x S^2 x S^2 has only 3 commuting fields, so the construction degenerates (H = 0) or needs non-commuting fields. Then it
  fails. The commutation hypothesis is load-bearing.

**Sec 2 side result (div S = 0 on any metric with n-2 commuting Killing fields): CORRECT.** It uses only Lemma 0, (S1),
Bianchi and the algebraic (Z_n). rand5 confirms it on a non-orthogonally-transitive, non-Einstein metric. The
non-commuting control shows the hypothesis matters.

**Lemma 2 credit / mechanism count (Sec 4): CORRECT.** I checked the 2(n-2)Lambda/(n-2) = 2 Lambda step: the sum of
eps K.omega(;Z) equals sum K_l.beta_l + Z.tau/(n-2). Keep the "bookkeeping quotient" label.

**Lambda = 0 gauge formula: CORRECT.** d alpha_l = 2 Lambda(n-1)k! z_l theta, U.(2 d phi) = L_{phi U} g, and the constant
is (n-1)(n-3)! kappa_Z / n. "Local only" stays.

**Lambda != 0 no-gauge lemma: CORRECT.** tr gives div X constant. div gives Delta_H X = 2 Lambda X. (S7) then gives
(2 Lambda - mu) L_X g = mu c g. With mu = 2n Lambda != 2 Lambda, h is proportional to g, hence h = 0.

**Non-vanishing lemma (rank argument): CORRECT.**
- S(X,X) = 0 on K-perp gives c = 0 and kappa_Z = 0.
- alpha_l lies in span K, with a antisymmetric.
- alpha_l(K_i) = k!(z_l kappa_i + delta_il kappa_Z), which I re-derived.
- a = k! z kappa^T G^-1 has rank <= 1. An antisymmetric matrix has even rank, so a = 0. This contradicts
  d alpha_l != 0.
- Hypotheses as stated: independence and a non-degenerate orbit plane.

**Machine-check claims: CORRECT WITH FIXES (wording).** I spot-checked kaig7: tr S = -864 = 6 x 24 x (-6). The P-sign
column is relative eig (summarize.py line 26). Fixes:
- "16 Einstein metrics" is 16 cases but 15 distinct metrics (kaig7null is kaig7 with other fields).
- "6 genuine 7D Einstein metrics" counts Kerr x R^3 or the brane variants inconsistently between line 23 and line 43.

**Novelty wording: CORRECT WITH FIXES.**
- Scorecard line 37 says "(new: nobody had written it)". No general-n search was done (gap 5). Replace it with "not found;
  gate owed".
- The n = 3 remark (Sec 3) should cite Beig-Bizon-Simon 1901.09724 as the 3D relative. Per PRIOR-ART-K.md line 47 (OPENED
  there; I did not open the paper): "For a pair of general (but possibly parallel) KVs there is a generalisation of (5),
  which still yields a TT tensor provided (M, g_ij) is of constant curvature".
- My two web searches (SNIPPET level) found no general-n source. That is a floor, not a gate.
- Optional addition: compact Lambda > 0 examples exist at n = 5 (S^5 with T^3, verified here) and at n = 6 (S^3 x S^3).

## What blocks release
No mathematical blocker. Two things block release:
1. The general-n prior-art gate (arXiv + Zenodo, doctrine) is not done.
2. The two wording fixes above (the "nobody had written it" claim; the metric counts) are not made.

## Single next strike
Run the general-n prior-art gate. Use mechanism queries ("Lichnerowicz" with "torus action" or "commuting Killing", "TT"
with "twist", generalised Weyl/toric Einstein deformations), plus Zenodo with a positive control. Then fix the
scorecard wording.
