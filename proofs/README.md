# proofs/

Moki & Julio (AI-assisted)

## In plain words

The paper ([../paper.md](../paper.md)) is the current text of every result. This folder holds the longer proof notes
behind it. Some are lab notes shipped exactly as they were written, so that the referee reports, which quote them by
line, can be followed. Where a note was later corrected, the corrections are in a file next to it, not edited in.

| File | What it is | How to read it |
|---|---|---|
| `PROOF-PAGE.md` | The lab's proof note for Theorem 1 (the count), with every lemma written out | Lab copy, unchanged. Several of its lines are stale or imprecise (status line, a plain-words sentence about the closed form, "PENDING", bounds rounded to nearest); the erratum list is in `../paper.md`, Section 4.4 item 6, and in `../PATCHES.md`. The paper is current. |
| `KILLING-EIGENTENSORS.md` | Statements and hand proofs for the symmetry-built eigentensors (Section 7.1 of the paper) | Consolidated note with all referee fixes folded in; edited for this release (its first lines say how). |
| `PROOF-SAT.md` | The lab's proof note for the saturation map (Section 7.2) | Lab copy, unchanged. **Read with `PROOF-SAT-FIXES.md`.** Its status line predates the referee round. |
| `PROOF-SAT-FIXES.md` | The referee's fixes to `PROOF-SAT.md` | Written for this release from `../referees/REFEREE-SAT-1.md`. |
| `lab-notes/PROOF-K.md`, `PROOF-H.md`, `PROOF-P.md` | The three first proof notes (dimension four, all dimensions, Killing triples) | Lab copies, unchanged, each marked "one seat, unrefereed" at the time of writing. Superseded by `KILLING-EIGENTENSORS.md`. Kept because the saturation note and the sealed bars cite them by line. |
| `lab-notes/PROOF-K-FIXES.md`, `PROOF-H-FIXES.md`, `PROOF-P-FIXES.md` | The fixes the two referees per note asked for | Lab copies. `PROOF-P-FIXES.md` corrects the framing of `PROOF-P.md` (its Lemma B is a gauge identity). |

Words used in these notes: a *seat* is one independent worker of the lab (a proof seat writes a proof, a referee seat
attacks it with its own code, a blind seat re-derives a result without seeing the first seat's work); the *lead* is
the seat that coordinates and scores sealed tests; a *bar* is a test written and hashed before its run.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
