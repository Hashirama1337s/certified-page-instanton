# PROOF-SAT: when do Killing-built tensors fill the 2n Lambda TT level? Yes on S^4, S^5, CP^2; no on products of spheres

**Status: PROOF DRAFT, one seat, unrefereed.** (Lane lead, raid lane K, 2026-11-27.) No novelty is claimed anywhere in
this file: the prior-art gate (PRIOR-ART-SAT.md, run by the overall lead's scout) reports the level dimensions as in
print and the saturation question as PARTIAL; I did not open those sources myself (labels at the end).
Sealed test: BAR-SAT, seal 3f5f227ff8 (+ amendment d8608c9614). Exact computations: `level_result.json`,
`span_result.json`, `controls_span.json`, `null_n1b.json`; POST HOC: `posthoc_kahler2.json`.

## In plain words
A drum has tones; some of them can be written down from the drum's symmetries alone. We had a formula that makes such
tones at one special pitch (2n Lambda). The question was whether, at that pitch, the formula makes ALL the tones.
- On the round 4- and 5-sphere and on CP^2: yes, all of them (105, 729, 70).
- On products of spheres: no. S^2xS^2 has 90 tones at the pitch and the symmetry formulas make exactly 30. S^2xS^3: 135 of
  315. S^3xS^3: 540 of 1102.
- Why: on a product each "type" of tone comes in two or three copies, and the formula, being built from one maximal set of
  commuting symmetries, can only ever land on one copy. Some tones are also flipped by a mirror map that leaves every
  symmetry untouched, so nothing built from symmetries alone can produce them.
- What the missing tones need (found after the sealed test, so labelled POST HOC): on S^2xS^2, the two area forms of the
  two spheres used separately. With them, two more explicit families appear and the three families together give all 90.

Magic-trick line: count the symmetries and you have counted the modes - on spheres and CP^2; on a product the count
comes up short by an exact, predictable amount, and the missing modes are found by letting each factor keep its own
orientation.

## Scorecard
| claim | status | basis |
|---|---|---|
| Lemma N: the Killing-built span is invariant under every isometry | PROVED (hand, unrefereed) | Sec 1 |
| Level structure at 2n Lambda on the six spaces (irreducibles, multiplicities) | COMPUTED exactly (branching); Diophantine steps Lean-checked | Sec 2; `level_dim.py`; Lean b37adc2a24 |
| Theorem 1: saturation on S^4, S^5, CP^2 | PROVED given Sec 2 (hand) + exact rank certificate | Sec 3; ranks 105, 729, 70 over F_p = level dimension |
| Theorem 2: on S^2xS^2, S^2xS^3, S^3xS^3 the span of all H(Z) is exactly one copy of each irreducible lambda_l: 30, 135, 540 | PROVED given Sec 2 (hand) + exact lower bound by machine | Sec 4 |
| Theorem 2': on S^2xS^2 the Killing triples H-hat add nothing (still 30) | PROVED given Sec 2 (Schur count) + machine | Sec 4 |
| Proposition 3: on the products, modes of the wrong sign under factor antipodal maps cannot be produced by ANY natural construction from Killing fields, metric and orientation | PROVED (hand) for the statement; which modes have which sign is hand-derived, machine-consistent only | Sec 5 |
| S^2xS^2: H, T_oo, T_ee (Killing fields + the two factor area forms) span all 90 | POST HOC, exact machine check, unsealed, one seat | Sec 6 |
| Page 16 of 16; CLW 2 of 2 | NOT PROVED: conditional on numerical counts | Sec 7 |

## 0. Setting
(M^n, g) compact oriented Einstein, Lambda > 0, n >= 4. H(Z) is PROOF-H's tensor (v14_hidden/PROOF-H.md:59-71) for
commuting Killing K_1..K_m, m = n - 2, Z in their span; for n = 4, H-hat(Z;K1,K2) is PROOF-P's (v15_partners/PROOF-P.md:69,
:75, :308) for any three Killing fields. E := the TT eigenspace of Delta_L at 2n Lambda. KB := span of all H(Z) (over all
commuting m-tuples), KB' := KB + span of all H-hat (n = 4). By PROOF-H Theorem (:244-246) and PROOF-P Theorem C (:306-313),
KB and KB' lie in E. Used as proved: H(Z) is not identically zero for Z != 0 when the K_i are independent (PROOF-H.md:321-334;
PROOF-H-FIXES.md:8-10).

## 1. Lemma N (naturality)
For an isometry phi of (M, g): phi^* [H_(K_1..K_m)(Z)] = or(phi) H_(phi^*K_1..phi^*K_m)(phi^* Z), with or(phi) = +1 or -1 as phi
preserves or reverses the orientation; the same for H-hat.
*Proof.* H and H-hat are polynomial in the Killing fields, their covariant derivatives, g, g^-1 and the volume form, with
the volume form entering exactly once in every term (through one Hodge star: PROOF-H.md:59; PROOF-P.md:60-61, where beta
also contains one star). phi^* commutes with nabla and with contractions, fixes g, and sends eps to or(phi) eps. QED.
*Corollaries.* (i) KB and KB' are invariant under the full isometry group (pull-backs of commuting Killing tuples are
commuting Killing tuples). (ii) If c is an isometry that commutes with the identity component (so phi^* fixes every
Killing field), then c^* = or(c) on KB'. (iii) Under a change of basis K -> A K of the tuple with Z fixed, H is multiplied
by det A (the sums in :65 are alternating in the K's); so the contribution of a torus t to KB is the m-dimensional space
{H(Z) : Z in t}, whatever basis is used.

## 2. The level, computed without the formula
On a symmetric space G/K with metric -B/(2 Lambda) on p, Delta_L acts on sections of every tensor bundle as the Casimir
operator, so Delta_L/Lambda = 2 sum_f Cas_{B_f} with Cas_B(adjoint) = 1 on each simple ideal (STANDARD, not opened; checked
here in three ways: the engine reproduces the closed S^n multiplicity formula at 8 levels; it reproduces the data in hand
105, 70, 90; and the Casimir so normalised returns exactly 2n Lambda on H at two values of Lambda on all seven spaces).
The lambda-part of the sections of Sym^2 T^* is V_lambda (x) Hom_K(V_lambda, Sym^2 p) (Frobenius), and TT is the orthogonal
complement of Im delta^* + C^inf g, which gives m_TT = m_Sym2 - (m_p - m_Killing) - (m_1 - m_ckv) (STANDARD, not opened).
Result (`level_result.json`, exact integers; spins j for su(2) ideals, l for S^2):

| space | irreducibles at 2n Lambda (dimension x TT multiplicity) | dim E |
|---|---|---|
| S^4 | so(5) (3,2): 105 x 1 | 105 |
| S^5 | so(6) (4,2,0): 729 x 1 | 729 |
| CP^2 | su(3) (4,1): 35 x 1, (1,4): 35 x 1 | 70 |
| S^2xS^2 | (l1,l2) = (1,2): 15 x 3, (2,1): 15 x 3 | 90 |
| S^2xS^3 | (l; j1,j2) = (2;1,1): 45 x 3, (1;2,1): 45 x 2, (1;1,2): 45 x 2 | 315 |
| S^3xS^3 | (2,2;0,0), (0,0;2,2): 25 x 1 each; (2,1;1,1) and its 3 permutations: 135 x 1 each; (3/2,3/2;3/2,1/2) and its 3 permutations: 128 x 1 each | 1102 |

The finite arithmetic that selects the irreducibles is checked in Lean 4 (Mathlib), file
<LEAN>/k3lean/SatLevel2.lean, sha256 acb2a603bbdccfe1, lab check b37adc2a24: p^2+q^2+pq+3p+3q = 36 over the naturals
only for (4,1), (1,4) (CP^2); k(k+m) + 2m = 2(m+1)m only for k = m = n-1 (S^n); l1(l1+1) + l2(l2+1) = 8 only for (1,2), (2,1)
(S^2xS^2). Control SatLevel2Teeth.lean (one solution dropped) FAILS as it must. The multiplicities themselves are
computed, not Lean-checked.

## 3. Theorem 1 (saturation on S^4, S^5, CP^2)
On S^4, S^5 and CP^2: KB = E.
*Proof.* By Sec 2, E is an irreducible real G-module: one irreducible so(n+1)-module on S^n; on CP^2,
E (x) C = V_(4,1) + V_(1,4) with the two summands complex conjugate and not isomorphic, so a real invariant subspace has a
conjugation-invariant complexification, which is 0 or everything. KB is G-invariant (Lemma N) and nonzero (the rank of
SO(5), SO(6), SU(3) is 2, 3, 2 = n-2, so a maximal torus gives an independent commuting tuple, and H(Z) != 0). QED.
*Independent machine certificate.* Prime-field ranks of the sampled span (rigorous lower bounds): 105, 729, 70, in two
runs each (two primes, two sample sets); already the orbit of the single tensor H(K_1) gives 105, 729, 70. In n = 4 the
triples alone also give 105 and 70.
*Remark (spheres with n >= 6).* so(n+1) has rank floor((n+1)/2) < n-2, every commuting (n-2)-tuple is dependent and
H(Z) = 0 (PROOF-H.md:246). The level is still there (S^6: one module of dimension 4312), so the formula H cannot be what
spans it; conjecture 3's S^6 line is outside its own hypothesis. Same for S^2xS^2xS^2 (level dimension 492, torus rank 3).

## 4. Theorem 2 (products: exact deficit)
Let M be S^2xS^2, S^2xS^3 or S^3xS^3 with a common Lambda. Write g = a_1 + ... + a_m as the sum of its simple ideals (each
su(2); m = 2, 3, 4 = n-2), and lambda_l for the irreducible with spin 2 on a_l and spin 1 on every other ideal. Then
KB = sum_l V_{lambda_l} (x) mu_l with mu_l a LINE in the multiplicity space of lambda_l; dim KB = 30, 135, 540, while
dim E = 90, 315, 1102.
*Proof.*
1. Every independent commuting m-tuple spans a maximal torus (rank g = m), all maximal tori are conjugate under the
   identity component, and by Lemma N (iii) the torus t contributes {H(Z) : Z in t}. Choose the basis K_l in t with K_l in
   a_l (one generator per ideal). So KB is the G-span of H(K_1), ..., H(K_m).
2. As a function of the tuple, H(K_l) is homogeneous of degree 2 in K_l and of degree 1 in each other K_j (in :65 every
   term contains each K once and Z once). The same formula with arbitrary Killing arguments is a G-equivariant
   multilinear map, so H(K_l) lies in the image of Sym^2(a_l) (x) prod_{j != l} a_j, i.e. in the isotypic parts with spin
   0 or 2 on a_l and spin 1 on the others. Delta_L/Lambda is the sum of j(j+1) over the ideals: 6 + 2(m-1) = 2n for
   spin 2, and 2(m-1) != 2n for spin 0. Since H(K_l) is in E (the theorem), H(K_l) lies in V_{lambda_l} (x) M_l, M_l the
   multiplicity space.
3. H(K_l) is invariant under the torus T = exp t (Lemma N with phi in T: phi^* fixes each K_j). The zero-weight space of
   V_{lambda_l} is a line (each su(2) factor of integer spin has a one-dimensional zero-weight space). So
   H(K_l) = v_0 (x) mu_l, and its G-orbit spans V_{lambda_l} (x) mu_l because V_{lambda_l} is irreducible. H(K_l) != 0, so
   mu_l != 0. The lambda_l are pairwise different. QED.
By Sec 2 the multiplicity of lambda_l is 3 (S^2xS^2), 3, 2, 2 (S^2xS^3), 1 (S^3xS^3), and on S^3xS^3 the level also
contains the eight irreducibles of dimension 25 and 128 that are not of the form lambda_l. Hence the deficits.
*Machine.* Ranks 30, 135, 540 in both runs, with more fields and more sample columns than dim E in each run (so a larger
span would have been seen); single generator H(K_1): 15, 45, 270 (270 because the instrument's first torus generator on
S^3 is a sum of the two ideals' generators).

**Theorem 2' (n = 4, triples).** On S^2xS^2, KB' = KB (dimension 30).
*Proof.* H-hat is linear in Z, antisymmetric in (K1,K2), and the correction term is determined by the same arguments, so
H-hat is a G-equivariant linear map from g (x) Lambda^2 g to E. With g = a + b: Lambda^2 g = Lambda^2 a + Lambda^2 b + a (x) b
= (1,0) + (0,1) + (1,1). The irreducible (2,1) occurs in g (x) Lambda^2 g exactly once, inside a (x) (a (x) b); (1,2) likewise.
So the image meets each isotypic part of E in at most one copy; it contains KB (H(A;A,B) = S'(A;B), PROOF-P.md:73), which
is already one copy of each. QED. *Machine.* rank T = 30, rank (H and T together) = 30, both runs.
On S^4 and CP^2 the triples give 105 and 70 (all of E).

## 5. Proposition 3 (what no symmetry formula can reach)
Let c be an isometry commuting with the identity component of the isometry group. Any tensor field obtained from the
Killing fields, g and the orientation by a construction that is equivariant under isometries (any degree, any number
of derivatives) and contains the volume form an odd (even) number of times satisfies c^* T = or(c) T (c^* T = T).
*Proof.* As Lemma N. QED.
- S^3xS^3: c = the antipodal map of one S^3 factor is orientation-preserving and central, so every such T is c-even. The
  four irreducibles (3/2,3/2;3/2,1/2) etc. (512 dimensions) are c-odd for one of the two factors (c acts on (j1,j2) by
  (-1)^(2 j1)). They are out of reach of any Killing construction.
- S^2xS^2: c_1, c_2 = the antipodal maps of the two factors are orientation-reversing and central. A construction with
  one volume form is odd under both. Hand derivation (not machine-checked as such): the three TT copies of (2,1) have
  (c_1, c_2) signs (-,-), (-,+), (+,-); only the first is reachable with the volume form, none without it. This matches
  Theorem 2 (one copy) and Sec 6 (the other two copies need the factor area forms w1, w2, which have signs (-,+), (+,-)).

## 6. POST HOC (unsealed; run after the verdict; one seat): the missing 60 on S^2xS^2
With w1, w2 the area forms of the factors, mu_X := <nabla X, w> for a Killing field X of a factor (its height function, up
to a constant), A, A' Killing on one factor and B on the other:
- T_oo(A,A';B) = sym[(mu_A A' + mu_A' A) (x) B];
- T_ee(A,A';B) = mu_B [2 A.A' - (1/2) g(A,A') (g1 + g2) - mu_A mu_A' (g1 - g2)] - (1/2) d g(A,A') . (i_B w2)
  (coefficients found by solving trace = divergence = 0 in the instrument's normalisation at Lambda = 1; the solution is
  unique up to an identically vanishing combination; the Lambda-dependence of the coefficients was NOT worked out);
and the mirror images. Exact checks (`posthoc_kahler2.py`, importing the sealed `span_rank.py`): each is nonzero,
trace-free, divergence-free and a Casimir eigentensor at 8 Lambda. Ranks on common sample points: H 30, T_oo 30, T_ee 30,
H + T_oo 60, all three 90 = dim E. So on S^2xS^2 the level is spanned by tensors built from Killing fields AND the two
parallel area forms. This is exploration: it must be sealed as its own bar and replicated before it is used (doctrine #106).
Hand check of T_oo: xi = mu_A A' + mu_A' A is a coclosed 1-form with l = 2 on the first sphere, B is Killing on the second,
and for a product xi . B has Delta_L = (6 + 2) Lambda, trace 0 and divergence 0.

## 7. Page and CLW (not proved here)
- Page: the Killing-built span has dimension exactly 16 (release/paper.md:180-191, exact, refereed); that the level has
  dimension 16 is a numerical count (paper.md:191, :843, :921). On Page the two irreducible types (spin 1 and spin 2 of
  su(2)) each occur twice and BOTH copies are reached, because u(2) has the central field xi as an extra ingredient. So
  "multiplicity > 1" alone does not decide saturation; Theorem 2's mechanism is the zero-weight line of one torus.
- CLW: 2 Killing-built modes; a numerical census found 2 modes at 8 Lambda in torus sectors max |n| <= 3 (ledger
  e79977bd8d). OPEN beyond that window; not attempted (scope guard from the overall lead).

## 8. What is proved, and the gaps
Proved (one seat, unrefereed): Lemma N; Theorem 1; Theorem 2; Theorem 2'; Proposition 3 as stated. All rest on Sec 2.
Gaps / for the referee:
1. Sec 2 rests on two STANDARD facts not opened by me (Delta_L = Casimir on symmetric spaces with this normalisation; the
   TT multiplicity formula). They are checked numerically-exactly in three ways but a referee should open a source
   (leads from the gate, not opened by me: Koiso; Boucetta 0704.1363, 0712.2830; Rubin-Ordonez via hep-th/0205062 Table 2;
   Volkov-Wipf hep-th/0003081 eq. 4.22 for S^2xS^2 "d = 9(2j+1)" style counts).
2. The multiplicities in Sec 2 are machine-computed (Freudenthal + branching); only the Diophantine selection is in Lean.
3. Sec 4 step 2 uses that the formula for H extends to a multilinear equivariant map on non-commuting arguments (true
   by inspection of :65; the extension is not an eigentensor, which is not needed).
4. Sec 5: the (c_1, c_2) signs of the three TT copies on S^2xS^2 are hand-derived only.
5. Sec 6 is POST HOC and at Lambda = 1 only.
6. The rank certificates are lower bounds over a prime field; the upper bounds 30, 135, 540 are the hand proof of Sec 4.
7. Page and CLW level dimensions remain numerical.
What conjecture 3 becomes: FALSE as stated (hypothesis "T^(n-2) in the isometry group"): S^2xS^2 is a counterexample
(30 of 90). TRUE on S^4, S^5, CP^2 by irreducibility. A corrected statement worth testing next: "E is spanned by tensors
built from Killing fields and the parallel forms of the holonomy reduction" (true on S^2xS^2 post hoc; cannot be true on
S^3xS^3 by Proposition 3, where the unreachable 512 involve the factor's first spherical harmonics).
