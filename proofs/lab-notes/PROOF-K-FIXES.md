# PROOF-K fixes (lead, 2026-11-07, from REFEREE-K1 + REFEREE-K2; PROOF-K.md itself left unedited)

Status of T1 after two independent referees: PROVED (AI-refereed, two seats; no mathematical error found), prior art OPEN at
search floor (PRIOR-ART-K.md). Not released.

1. Scope: M connected and oriented (K flips sign with orientation); all statements local. kappa is locally constant.
2. Lambda = 0 gauge statement: "locally pure gauge" (on compact quotients X can be multivalued: K is then a shape change).
3. Section 4: X_Lambda = -(1/4) phi_+ A + psi B (not (1/2) psi B) under d psi = omega_AA / 2 (both referees, independently).
4. Section 3 wording: the eigenvalues 2, 2 belong to a bookkeeping quotient (those directions are locally gauge); in the true
   quotient by all gauge tensors only [S'] survives, eigenvalue 8.
5. "Weyl never appears": the full Riemann tensor enters and is eliminated via (S1) and the first Bianchi identity.
6. Credits: Lemma 2 = classical twist scalar / orthogonal transitivity (Kundt-Truemper 1966, Carter 1969; Calderbank-Pedersen
   math/0105263 Sec 3); single-field twist closed (Leigh-Petkou-Petropoulos-Tripathy 1403.6511, Li-Sun 2610.10425 Lemma 2.4);
   Lemma 3 folklore-grade (w = df case: Delta_L commutes with delta* on Einstein metrics, Schwahn-Semmelmann 2507.18463).
7. NEW (REFEREE-K2): no-gauge lemma for Lambda != 0: a TT eigentensor with mu != 2 Lambda that equals L_X g + c g on an open
   set vanishes; since d alpha = 6 Lambda *(A^B) != 0, K is nowhere-locally gauge unless A, B dependent. Supersedes RESULT-K's
   ansatz-limited argument. Gauge-invariant witness on Kerr-dS: K(d_phi; d_t) has dPsi0 = 0.170 - 1.533i (Kerr: 0).
8. Tests beyond the draft: kappa != 0 with Lambda != 0 (Kaigorodov, kappa = 3, Lambda = -3); non-type-D (Calderbank-Pedersen
   with three distinct W+ eigenvalues; Kasner-(A)dS Petrov I, all signatures); null Killing fields (Siklos, Kaigorodov).
9. Regularity: K smooth wherever the metric is (horizons r_+, r_c verified); in AdS K is non-normalizable (|K|^2 ~ r^6).
10. Physics wording (replaces RESULT-K's): m^2 = -6 Lambda conversion correct (BHJR 1812.08167 eq 2.15-2.16); "shift-symmetric" is
    only a mass label off pure (A)dS; tachyonic for Lambda > 0; "physical" means only "not L_X g + c g", not a graviton mode.
    Delete "exactly -3 Lambda of it becomes real".
