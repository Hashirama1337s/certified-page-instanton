# Prior art: what we searched, what we found, and how the claims are worded

Moki & Julio (AI-assisted) · search date 2026-11-28

## In plain words

Before saying that something is new we search for it, under every name the object goes by and by mechanism, and we
write down what we opened. This page is the public summary of that search for this release. It is a search with a
date, not a guarantee: a paper we did not find may exist.

- **Claim 1, the exact count for the Page metric: not found.** Others proved "at least one" and computed "exactly
  one". We found no proof of "at most one" in any source up to 2026-11-28. The closest work names the upper bound as
  open.
- **Framing of claim 1.** A computer-assisted proof of "exactly one unstable mode" exists for a *different* object
  (Choptuik's critical spacetime). So we say "the first rigorous count for the Page instanton as far as our dated
  search found", and not "the first such count in gravity".
- **Claim 2, the two coefficient slips in a printed equation: not found**, but a different slip in the same paper,
  and the fact of a disagreement, were already public and are credited.
- **Claim 3, eigentensors built from Killing fields: not found** as assembled statements; the ingredients are
  classical and credited. The saturation map is partly in print (the dimensions of the levels are known; on spheres
  saturation follows from irreducibility).

Labels: OPENED = full text read at the place cited. ABSTRACT = abstract, record description or metadata only.

## What was found, source by source

| Item | Verdict | Source | Label | What it says (paraphrase; short quote where marked) | Where |
|---|---|---|---|---|---|
| Rigorous upper bound $`N\le1`$ for the Page metric | not found | Liu, Zenodo 23598158 (one version; no citing work found) | OPENED | computes $`N=1`$ numerically in all torus sectors $`\lvert n_i\rvert\le3`$; calls the upper bound $`N\le b_2^-`$ "the open mathematical statement" | main text, p. 3 |
| "At least one" | proved by others | Hall-Haslhofer-Siepmann arXiv:1111.4981; Biquard-Ozuch arXiv:2310.10109; Nifa, Zenodo 22851442 | OPENED | Theorem 1.6; Theorem 7 and Example 9; Theorem A | as cited |
| "Exactly one", numerically, invariant sector | found by others | Young 1983; Hennigar-Kunduri-Sievers-Wang arXiv:2412.19879 | Young not opened; HKSW OPENED | one negative mode in the $`U(2)`$-invariant sector | HKSW Section 3 |
| Conjecture of a single negative mode; phase formula | by others | Shi-Turiaci arXiv:2504.00900 | OPENED | conjecture in Section 4.4.5; $`Z_M=(-i)^{N_2-1}\lvert Z_M\rvert`$ is their eq. (3.18) | as cited |
| Torus-invariant index $`\iota(g)`$; stability asked as a question | neighbour, no count | Li-Sun arXiv:2610.10425 (v2) | OPENED | define $`\iota(g)`$; prove Page has no invariant zero mode (Theorem 7.4); ask "Which compact toric Einstein metrics are stable?" (Question 10.1); never evaluate $`\iota`$ | Section 4; Theorem 7.4; Section 10 |
| Instability of new metrics on $`\#k(S^2\times S^2)`$ | no overlap (lower bound, other metrics) | Ozuch arXiv:2610.08052 | OPENED | Proposition 6.3; conjectures instability for the rest; Conjecture 8.1 proposes deformations of the Page metric | Sections 6, 8 |
| Uniqueness of the $`T^2`$-invariant Einstein metric on $`\mathbb{CP}^2\#\overline{\mathbb{CP}^2}`$ | no overlap (no spectral content) | Broder-Lafuente arXiv:2610.18219 | OPENED | Theorem 3.6: it is the Page metric, up to scaling and isometry | Theorem 3.6 |
| Citers of the three October 2026 papers, to 2026-11-24 | no count found | Kim-Ozuch arXiv:2611.00139 and the other citers found (eleven in all, from overlapping lists) | OPENED (Kim-Ozuch introduction); full text of seven more searched for "Page", "Lichnerowicz", "negative", "unstable"; the rest by title or abstract | Kim-Ozuch restate that the known positive Einstein metrics other than $`S^4`$, $`\mathbb{CP}^2`$ are unstable | introduction |
| Mode stability of the Teukolsky operator on Hermitian instantons | no overlap (not a TT count) | Andersson-Araneda-Dahl arXiv:2410.21210 | ABSTRACT | positivity of the Teukolsky operator; discusses compatibility with negative modes | abstract |
| Computer-assisted "exactly one unstable mode" in gravity, other object | **framing caution** | Gonçalves, Zenodo 23270506, data 23222363 | ABSTRACT (record description) | Choptuik's critical spacetime, spherically symmetric perturbations, modulo gauge | record description |
| Computer-assisted work on a toric Einstein metric | method neighbour | Buttsworth-Hadden-Heyes-Platt-Wiseman arXiv:2609.32655 | ABSTRACT | approximate metric with proved closeness, bounds on an invariant Laplace eigenvalue; no TT count | abstract |
| Erratum or second version of HKSW | none exists | arXiv (v1 only), Crossref (no update record), published J. Phys. A text | OPENED / metadata | the published version prints the same equation and the same table | eqs. (3.4)-(3.10), Table 2 |
| A slip in HKSW found by someone else | **credit due** | Liu, Zenodo 23598158, supplement S8 | OPENED | a different slip (power of $`B(x)`$ in the volume element, affecting scalar eigenvalues); flags that the tensor value disagrees with his; did not redo the tensor calculation | supplement, Section S8 |
| Tensor cubic in two commuting Killing fields with $`\Delta_L=8\Lambda`$; its $`n`$-dimensional version; Killing triples | not found | nearest: Ozuch arXiv:2608.31008 (Prop. 2.1, Thm 2.3); Delay arXiv:2611.09303, 2611.30754; Sumitomo-Tandai, Osaka J. Math. 20 (1983) 51-78 | OPENED (Ozuch, Sumitomo-Tandai); full text searched for the key words (Delay 2611.09303); ABSTRACT (Delay 2611.30754) | Ozuch: products of self-dual and anti-self-dual forms as test tensors, not eigentensors; Sumitomo-Tandai: symmetric products of Killing fields on round spheres, no twist forms | as cited |
| Level dimensions on symmetric spaces; saturation on spheres | **partly in print** | Rubin-Ordóñez as cited in arXiv:0906.3845, Appendix A; Volkov-Wipf arXiv:hep-th/0003081; Boucetta arXiv:0704.1363 | OPENED (in the saturation gate and by the saturation referee) | TT multiplicities on $`S^n`$ and on $`S^2\times S^2`$ | as cited |

## Normalisations checked before writing "no overlap"

- Ours: $`\mu_0/\Lambda`$ for $`L=\Delta_L-2\Lambda`$ on TT tensors.
- Liu: $`P=(\Delta_L-2\Lambda)/2`$ at $`\Lambda=3`$, so $`\mu/\Lambda=2P/3`$. His Table S3 value $`P=-2.4448514`$ gives
  $`-1.62990093`$, which agrees with ours to 8 digits.
- HKSW: $`\tilde\lambda=S\mu`$ with $`S=3(1+\nu^2)`$. Their $`-6.4414`$ is $`-1.98928\,\Lambda`$; our corrected
  $`-5.2777`$ is $`-1.62990\,\Lambda`$.
- Li-Sun: $`L_g=\tfrac12(\nabla^*\nabla-2\mathring R)`$ on invariant TT tensors with $`\mathrm{Ric}=3g`$, which is
  $`L/2`$. Signs and counts are unaffected by the factor.

## Searches run on 2026-11-28

- **arXiv** (API, submissions to 2026-11-24): the object under all its names; negative modes with instanton or
  Einstein; Lichnerowicz with negative, Killing, eigenvalue; Chen-LeBrun-Weber; conformally Kähler; linearly unstable;
  transverse traceless with Killing; computer-assisted or interval arithmetic with Einstein; de Sitter saddles;
  one-loop phase; author listings of the groups named above. A control query with known hits was run on the same
  interface.
- **INSPIRE and OpenAlex** citation trails of HKSW, Shi-Turiaci, Biquard-Ozuch, Page 1978, Liu's record and the three
  October 2026 papers (the mathematics papers are not indexed by INSPIRE, so their citers come from OpenAlex).
- **Zenodo** (API, records to 2026-11-28): the object under all its names; Lichnerowicz; computer-assisted with
  Einstein; certified with instanton; Choptuik; the record lists of the two most active authors on this class of
  metrics.
- **Web search:** six queries; the control query returns HKSW and Shi-Turiaci.

**Not covered.** Semantic Scholar; the full text of Zenodo PDFs other than those marked OPENED (descriptions only);
Young's 1983 paper (paywalled, not opened); books (Besse) and Berger-Ebin 1969.

## Earlier searches this one extends

2026-11-06 (count, master equation, first symmetry formula), 2026-11-07 (four-dimensional, all-dimensional and
Killing-triple statements) and 2026-11-27 (saturation). The 2026-11-06 search is the one that found Liu's record
under the name "toric de Sitter saddles" after a first search under "Page metric" had missed it; an early draft
sentence of ours calling our numerical all-sector count the "first" was withdrawn the same day for that reason.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
