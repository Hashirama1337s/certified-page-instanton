# referees/

Moki & Julio (AI-assisted)

## In plain words

These are the reports of the lab's own checking seats, shipped as they were written (two short passages were removed
for privacy, see [../PATCHES.md](../PATCHES.md)). A referee seat is told to look hard for errors in a result and writes its own code. A
blind seat re-derives a result from a written specification without opening the first seat's files. **None of this is
human peer review.** The reports are records of their date: several list "blocks release" items that were closed
afterwards, and the table says where.

| Report | On | Verdict in one line | Closed afterwards |
|---|---|---|---|
| `RESULT-T.md` | the tail certificate (first seat's own report) | every cell with spin 3/2 or more is positive; the sealed null was vacuous (disclosed) | |
| `REFEREE-T.md` | the same | no error; cell matrix rebuilt independently; nulls with teeth added | its "not established" items are what `RESULT-L.md` then did |
| `RESULT-L.md` | the low cells (first seat's own report) | cell (0,0) has exactly two negative trace-free eigenvalues; the other three cells none | says "nothing here has been refereed" (true when written) |
| `REFEREE-L.md` | the same | no error; own independent certificate for three of the bounds; asked for exact thresholds, written-out lemmas, a Lichnerowicz argument, a blind replication | all four done in `../proofs/PROOF-PAGE.md` and `RESULT-BL.md` |
| `REFEREE-PROOF.md` | the whole proof note | no mathematical hole; credit to earlier work was wrong as written; blind certificate pending | credit fixed in the note and the paper; blind certificate returned; prior-art search refreshed 2026-11-28 |
| `RESULT-BL.md` | the blind second certificate | all counts and enclosures agree; discloses that its brief stated the targets and that it read an earlier numerical seat's notes | its code was read by the release referee; four fixes applied to the shipped programs and the certificate re-run (`../PATCHES.md`) |
| `REFEREE-RELEASE-1.md` | this package as staged before the fixes (its line numbers refer to that state) | ready after fixes, no mathematical blocker; one instrument error in the blind certificate (harmless for every printed digit) | all listed fixes applied; the written operator-domain lemma (paper, H2) was refereed in release round 2 (correct) |
| `RESULT-M.md` | the master equation (seat's report) | two slips located | **read with `LEAD-NOTES-M.md`:** its story of who made which slip is an inference and is withdrawn as a statement |
| `REFEREE-M.md` | the same | algebra and numbers reproduced independently; two sentences too strong | wording fixed in `LEAD-NOTES-M.md` and in the paper |
| `REFEREE-K1.md`, `-K2.md` | Theorem K1 (dimension four) | no error; scope and wording fixes | folded into `../proofs/KILLING-EIGENTENSORS.md` |
| `REFEREE-H1.md`, `-H2.md` | Theorem K2 (all dimensions) | no error; novelty wording and credits fixed | folded in |
| `REFEREE-P1.md`, `-P2.md` | Theorem K3 (Killing triples) | mathematics correct; framing corrected (a "new" tensor is a gauge term) | folded in |
| `REFEREE-SAT-1.md` | the saturation note | no error; fixes requested | `../proofs/PROOF-SAT-FIXES.md`; the Lean kernel was not re-run by the referee |
| `BLIND-SAT-1.md` | the saturation numbers, blind | all six pairs agree; its wider build reaches 60 of 90 on $`S^2\times S^2`$ | the 60-versus-90 tension is **unresolved** |

**Lab shorthand in these reports.** A *boss* or *raid* is one research target worked through with a fixed sequence of seats; a *bar* is a test written and hashed before its run; *lead* is the coordinating seat; strings such as "seat c3875a2e" are internal run labels. One report (REFEREE-H2) uses the word "scoop" for "a result that would be new"; that is the referee's shorthand. We are not in a race, and the fairness section of the README says what others did first.

`code/` holds the referees' own programs and logs for the tail, the low cells, the proof note and the master equation,
as run (they name lab folders through placeholders and were not re-run for this release). The two saturation reports
were saved from the seats' hand-back messages; the seats' own files are not shipped.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
