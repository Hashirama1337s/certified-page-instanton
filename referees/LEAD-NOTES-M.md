# Lead notes on RESULT-M (2026-11-06; fixes from REFEREE-M applied here, RESULT-M left as the seat wrote it)

Read RESULT-M with these corrections:
1. "Exactly two slips" means the two smallest single-symbol edits that reconcile the printed equation with the true one, not the
   only possible edits.
2. Not "the F slip creates an extra singular point at x = 0". The true equation is also singular at x = 0, but harmlessly
   (exponents 0, 3). The F slip turns that into a genuine branch point (exponents 0, 2.948).
3. Origin story = INFERENCE, Young 1983 unopened. Supported: HKSW computed with the slipped F (Table 2 to all digits; their p+-
   follow from it). Young's own stated bolt behaviour h00 ~ 1/(1±x) (quoted in HKSW) needs the TRUE F, which is independent
   support that Young's F was right. The D-fixed-only value landing in Young's 0.01-wide window is good evidence, not proof.
   Equally possible: Young's printed paper carries the F typo while his computation did not, and HKSW coded the printed text
   faithfully. Who introduced which slip is UNDETERMINED until Young 1983 (doi:10.1103/PhysRevD.28.2436, Crossref-verified
   2026-11-06) is read.
4. Status: the corrected master equation and the four eigenvalues are refereed (REFEREE-M, independent coordinate-basis derivation
   and solver; full-tensor check of the two unused components to 1e-13). Validated numerics, not interval-certified.
5. CREDIT (PRIOR-ART-FINAL, 2026-11-06): Liu (Zenodo 23598158, supplement Sec. S8) already found a DIFFERENT HKSW slip (the volume
   element has the wrong power of B(x), corrupting HKSW's scalar eigenvalues) and flagged that HKSW's tensor value -5.97/R^2 differs
   from his -4.8897/R^2, without redoing the tensor calculation. Our (3.6)/(3.9) coefficient diagnosis is new at the search floor;
   any write-up must cite Liu S8 alongside it. No HKSW erratum or v2 exists (arXiv v1 only; Crossref no update).
