# REFEREE-PROOF: second hostile referee (fresh eyes) on PROOF-PAGE.md

Referee: hostile-referee seat, 2026-11-06. Scripts and logs: v11_proof/referee/ (ref_lemmaS_einstein.py + .log, teeth_restart.log,
seatcopy/ = byte copy of seat/ so that no seat file was written). Every Python run was under memcap 4 GB, peak 0.45 GB.

## In plain words
I found no hole in the mathematics. The cells add up, no cell is missing, and no eigenvalue can sit on a threshold edge. The gauge
argument is sound, and I re-derived Lemma S, the Einstein normalisation (Lambda = 1) and lambda_1 independently. What is wrong is the
crediting. The summary says "everyone so far computed it numerically", but three groups have rigorously proved N >= 1, and Liu
numerically found N = 1 across torus sectors and already wrote "real and positive, as conjectured". Lemma S's bound lambda_1 < 1.89
is Hall-Murphy's Theorem 1.1. The headline also needs its pending caveat attached to the Theorem itself.

## 1. Assembly (Sec. 3): CORRECT
- The cell list is complete. j = 0 gives 5 cells, j = 1/2 gives 6, j = 1 gives 7: 18 in all. Removing (0,0), (1/2,+-1/2) and (1,0)
  leaves exactly the 14 that BAR-T certifies. j >= 4 is the closed form (j(j+1) >= 20 > 8.6986/0.5358 = 16.24). j = 3/2..7/2 are the
  five Arb cells.
- No edge hiding. The counts are N(<=-33/20)=0, N(<-13/8)>=1, N(<=-7/20)<=1, N(<-11/100)>=2 and N(<=0)<=2. They force exactly
  mu_a in (-33/20,-13/8) and mu_b in (-7/20,-11/100), both simple. The other 17 cells exclude everything <= 0 (L1 at 3/10, L2 at
  1/10, BAR-T > 0). Every threshold is now exact.
- Step 6 is right. Hess_0 u_1 is U(2)-invariant, so it lies in cell (0,0). Its eigenvalue lambda_1 - 2 lies in (-2/3, 0), so it is
  <= 0 and above mu_a. It must therefore be mu_b, and simplicity gives eigenspace = gauge, which is orthogonal to TT.
- Real vs complex counts: L is real, so the count is the same. Multiplicity (2j+1) = 1 for (0,0). The total is 1.

## 2. Analytic lemmas
- **A3: CORRECT.** Page p. 5 (sources/0912.4922v1.txt l. 306: "j,k either both even or both odd") makes the orbits SU(2), so every
  half-integer j occurs. Left SU(2) and right exp(t xi_1) are isometries that extend across the bolts. The helicity count 3+2+2+1+1 = 9
  is right.
- **A4: CORRECT.** With E_i = xi_i/a_i, nabla_{E0} E_i = 0 holds for a diagonal cohomogeneity-one metric. The weights follow from
  F a1 = K, which I checked numerically (0 to 40 digits). One informational gap remains: the diagonality of T_1 is never checked
  inside the ball arithmetic (REFEREE-T item 4). It is already disclosed (Sec. 6.1).
- **A5: CORRECT.** The Cauchy-Schwarz limit argument is valid. I re-derived the sign of the boundary term in A6:
  J_c = S(c+) - S(c-), which matches `sub(S_at(right), S_at(left))` in cert_exact.py.
- **H1: CORRECT.** The log cutoff has capacity -> 0 in codimension 2, and the trial tensors are bounded. Their kernel component has
  W1 = 0 identically (asserted in rr.py), so the energies are finite.
- **G4-G5: CORRECT.** I re-derived 2||delta* eta||^2 = <Delta_H eta, eta> - 2||eta||^2 and L delta*_0 = delta*_0 (Delta_H - 2).
  w is orthogonal to Killing fields, so a Killing coclosed part vanishes. b_1 = 0 holds.
- **Lemma S: CORRECT WITH FIXES.**
  - The trial function is orthogonal to constants with the right weight: int x dvol = 0, because dvol ∝ F a1 b^2 = K b^2 is even.
  - Raw quadrature from the definitions (not the polynomial shortcut) gives RQ = 1.883019172698916993094627. The closed form agrees
    to 5e-41.
  - A Legendre Galerkin gives lambda_1 = 1.88300373, stable for N = 6..24, which is > 4/3. The null gives Ric - g = 8.4e-3 at
    nu x 1.01. At the true nu, |Ric - g| < 7e-41 at 3 points, so Lambda = 1 is confirmed.
  - **Fix:** this bound is prior art. Hall-Murphy, AGAG 46 (2014) 87, arXiv:1206.5489 (OPENED, PDF text), Theorem 1.1:
    "4/3 < lambda_1 <= 1.89 Lambda" for the Page metric, proved by a Rayleigh quotient on a test function. Relabel the lemma
    "re-derived (bound first proved by Hall-Murphy Thm 1.1; our closed form is an independent check)". The lab's own
    PRIOR-ART-B1.md l. 57 already lists it.

## 3. Computer-assisted parts: CORRECT WITH FIXES
- The log matches the table line for line: leaves 284/284, 388/388, 1561/1561, 3994/3994, 4 restart pieces; jump eigenvalues
  0.547, 0.234, 0.056, -82.6, -64.4/0.05/0.05; RR at -13/8, -11/100 and -1/10.
- All 39 hashes in SHA256SUMS-v11.txt verify. The copies equal v9's originals (I checked 10 files).
- Float use is harmless:
  - The jumps use float `eigh` only to choose the subspace U+. Positive definiteness of U+* J U+ is proved in Arb (`inertia_le`).
  - Cut points and S coefficients are dyadic and therefore exact.
  - RR integrals are rigorous (width x Arb enclosure on 8000 pieces).
  - mu0 is now an exact fmpq ball.
- **New tooth (mine, POST HOC):** the restart certificates themselves can fail. The ctrl-b certificate at -1/10, where the true count
  is 2 against its claim of 1, gives NOT CERTIFIED. The ctrl-a certificate at -13/8, true count 1, gives NOT CERTIFIED
  (referee/teeth_restart.log).
- **Fixes:**
  - (a) Ledger row A7 says ctrl-a/b/c were "refereed CORRECT (REFEREE-L)". But REFEREE-L Sec. 3 says "I did not replicate the (0,0)
    restart certificates at -0.35 and 0". Write: "code refereed; ctrl-b/c not independently replicated; v10 pending".
  - (b) "These nulls fail at the first leaf" is inaccurate. They fail on the first leaf popped, after bisecting to depth 34 next to
    pi/2. Say that.

## 4. Citations: CORRECT (spot-checked 6 in refs/)
- Each of these quotes is present and supports the sentence it is attached to:
  - ST l. 1773: "reasonable to conjecture that the Page geometry has a single negative mode"
  - ST (2.16) l. 328
  - ST (3.18), whose hypothesis "connected and M ≠ S^D" was garbled in extraction (l. 751)
  - GH (11) l. 279
  - SS Def. 2.19 l. 571-575 ("elliptic ... discrete spectrum"; "If g is Einstein ... commutes with delta ... preserves tt")
  - SS (2.2) l. 290
  - Obata Thm 1 with (1.5)-(1.6), p. 335 (scan p3.png)
- Each STANDARD-not-opened item (Peter-Weyl, Berger-Ebin, elliptic regularity) is genuinely textbook.
- **Fix:** "the one known Einstein metric ... on CP^2 # -CP^2" (l. 7) is unsourced. Either mark it [SOURCE NEEDED] or say "Page's
  Einstein metric".

## 5. Overclaims and credit: WRONG as written (easy fixes)
- (a) "Everyone so far computed it numerically, in one symmetry sector or in a few sectors" (l. 10) is false in two ways:
  - N >= 1 is rigorous: Hall-Haslhofer-Siepmann, Biquard-Ozuch, and Nifa (Zenodo 22851442, which is missing from the document).
  - Liu (sources/liu2026/main.txt, OPENED) writes: "We compute N, including perturbations that depend on the torus angles, for the
    Page ... metrics", "The Page saddle is real and positive, as conjectured", with sectors |n_i| <= 3.
  - **Required text, in the summary and above the Theorem:** "Liu (Zenodo 23598158) found N = 1 numerically, including torus sectors
    |n_i| <= 3; HHS, Biquard-Ozuch and Nifa proved N >= 1. New here: the upper bound, hence the exact count, as a computer-assisted
    proof."
- (b) Liu's date: the Zenodo API gives created "2026-10-23T13:51Z" and publication_date "2026-05-23". The version opened cites
  arXiv 2610.* papers. Cite both dates; do not write "May 2026" alone.
- (c) The heading "## Theorem" must read "Theorem (computer-assisted)". It must carry the v10 caveat inline, not only in Sec. 6.2.
- Scope is fine: Page only, TT, Delta_L - 2Lambda = ST's Delta_2 at D = 4, and the phase is quoted, not claimed. Authorship is
  "Moki & Julio (AI-assisted)" and grep finds no product names.

## Overall
Once v10_blindcert independently certifies ctrl-b (-7/20, <= 1) and ctrl-c (0, <= 2) and the credit fixes 5(a)-(c) are made,
"Theorem (computer-assisted)" is honest.

**Blocks release:**
- v10 results/ is empty.
- Fixes 5(a)-(c), Lemma S credit, ledger A7.
- A fresh Zenodo/arXiv gate covering Oct-Nov 2026, including Nifa's later preprints and citers of Liu. The B1 gate predates Liu's
  deposit, and doctrine #9 applies.

**Single next strike:** finish v10_blindcert: certify (0,0) at mu0 = -7/20 and 0, with restarts, from the written spec.
