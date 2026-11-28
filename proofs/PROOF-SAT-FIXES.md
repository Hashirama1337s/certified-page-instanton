# PROOF-SAT fixes (from the referee report REFEREE-SAT-1; PROOF-SAT.md itself is shipped as written)

Moki & Julio (AI-assisted) · written by the editor from REFEREE-SAT-1; to be checked by the release referee · 2026-11-28

## In plain words

[PROOF-SAT.md](PROOF-SAT.md) is the lab's proof note on the question "do the symmetry-built tensors fill the whole
$`2n\Lambda`$ level?". One hostile referee seat read it and re-computed its key numbers with its own code
([../referees/REFEREE-SAT-1.md](../referees/REFEREE-SAT-1.md)). The referee found no mathematical error and asked for
the changes below. The lab keeps proof notes as written and files corrections next to them, so read PROOF-SAT.md
together with this list. Section 7.2 of [../paper.md](../paper.md) already states the results in the corrected form.

Status after these fixes: **proof draft, one referee round (correct with fixes), blind replication of all six
(level dimension, rank) pairs.** A second referee round has not been run on the corrected text.

## Fixes

1. **Header (status line).** PROOF-SAT.md says "Status: PROOF DRAFT, one seat, unrefereed" and cites the sealed test
   without its verdict. Correct reading: the sealed test BAR-SAT (ledger id `3f5f227ff8`) is **settled FAILED**, on one
   item only: the null N1, which was vacuous on products because Killing fields of different factors always commute
   (our error in writing the bar). The amendment (`d8608c9614`), sealed before the main run, replaced it by a null N1b,
   which held. Every prediction item held. FAILED stays FAILED.
2. **Theorem 2' (one missing line).** Before the count of copies in $`\mathfrak g\otimes\Lambda^2\mathfrak g`$, insert:
   for 2-forms $`F,G`$ on an oriented 4-manifold, $`\mathrm{tf}\{{*F},G\}=2(F^+G^--F^-G^+)`$, which is antisymmetric
   under $`F\leftrightarrow G`$. Hence $`\beta(U,V)`$ is antisymmetric in $`(U,V)`$ and $`\hat H`$ is a linear map on
   $`\mathfrak g\otimes\Lambda^2\mathfrak g`$. Without this line the count would have to run in
   $`\mathfrak g\otimes\mathfrak g\otimes\mathfrak g`$, where the irreducible $`(2,1)`$ occurs three times.
3. **Proposition 3 (define the class).** "Any natural construction from Killing fields, metric and orientation" must
   be read as the following class: tensor fields $`T=\mathcal F(K_1,\dots,K_N,g,\epsilon)`$ that are natural under
   isometries and homogeneous in the volume form $`\epsilon`$. The area or volume forms of the factors of a product
   and the factor metrics are **not** in this class. That is why the constructions of Section 6 of the note, which
   use the two factor area forms, can reach modes that Proposition 3 excludes.
4. **Proposition 3 on $`S^3\times S^3`$ (wording).** Each of the four irreducibles of dimension 128 is odd under
   **both** factor antipodal maps (the note says "for one of the two factors"). The conclusion is unchanged, and the
   referee's argument strengthens it: each such map is central in the identity component, so it fixes every Killing
   field and every parallel tensor, and the 512 dimensions stay out of reach even if parallel forms are allowed.
5. **Theorem 1, remark on spheres of dimension 6 and more (citation).** The remark cites line 246 of the lab note
   PROOF-H.md for "$`H(Z)=0`$ on dependent tuples"; that line says "may vanish". The correct reason is that the sums
   defining $`H`$ are alternating in the Killing fields (PROOF-H.md, lines 60 to 65), so $`H`$ vanishes on dependent
   tuples.
6. **Section 2 (sources).** "STANDARD, not opened" for the identification of $`\Delta_L`$ with the Casimir operator
   on symmetric spaces is replaced by an opened source: Semmelmann and Weingart, arXiv:2012.07328, Section 2 (the text
   before their eq. (12), and Remark 2.3). The multiplicity formula for TT tensors stays "standard, re-derived, not
   found in an opened source".
7. **Section 6 (the post hoc 90).** State the convention $`\mu_X=a\cdot x`$ for the height function of a Killing field
   of a round 2-sphere. The referee replicated rank 90 for $`H`$ plus the two area-form families; the blind seat's
   independent build reached 60 of 90. **Unresolved**; see Section 7.3 of the paper. The section stays POST HOC and
   unsealed.
8. **The "corrected statement worth testing" at the end of the note** ("spanned by tensors built from Killing fields
   and the parallel forms of the holonomy reduction") is false on $`S^3\times S^3`$ (at most 590 of 1102 dimensions),
   as the note itself half-says, and where it is true it probably follows from homogeneity alone (the referee's
   sketch, untested). It should not be quoted as a conjecture.
9. **Lean.** The statements of `lean/SatLevel2.lean` match Section 2 of the note. The referee could not re-run the
   Lean kernel (no build tool on its path); the lab check is recorded under ledger id `b37adc2a24`. The file's
   docstrings still carry an older file name.

## What the referee re-computed

Own floating-point code, written from the text of the lab note PROOF-H.md in a different formulation: ranks 105
($`S^4`$), 30, 135 and 540 (the three products), "triples add nothing" on $`S^2\times S^2`$, the sign table of
Proposition 3, and the post hoc 90. Not re-computed by the referee: the ranks 729 ($`S^5`$) and 70
($`\mathbb{CP}^2`$); both were reproduced by the blind seat ([../referees/BLIND-SAT-1.md](../referees/BLIND-SAT-1.md)).

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
