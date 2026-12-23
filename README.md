# The Page instanton has exactly one unstable direction

**A curved four-dimensional space that Don Page found in 1978 is proved to have exactly one way to slide downhill. Earlier work had proved "at least one" and computed "exactly one"; we prove that there is no second.**

![The Page instanton: A curved space found in 1978 has just one way to roll downhill. Exactly one, unstable direction, every sector counted.](brand/header.svg)

[![DOI 10.5281/zenodo.24638248](brand/doi.svg)](https://doi.org/10.5281/zenodo.24638248) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio (AI-assisted) · 2026 · version 1.0

**Read** [paper.md](paper.md) · **PDF** [paper.pdf](paper.pdf) · **Re-run** [code/README.md](code/README.md) · **Check** [SCORECARD.md](SCORECARD.md) and the [referee reports](referees/README.md)

> Infinitely many ways to bend a space, sorted into boxes. One formula empties every box of spin 4 or more, which leaves 68. A computer with guaranteed error bars empties 67 of them. The last box holds two candidates, and a sphere theorem from 1962 shows that one of them is only a change of coordinates.

## At a glance

| | |
|---|---|
| **What we found** | Page's 1978 space has exactly one unstable direction, counted over every sector. |
| **How sure we are** | Proved. Two separately written certificates agree on the four hardest cases, though they are not fully independent. Not yet reviewed by a human expert. |
| **Still open** | The same count for the next space of this kind, the Chen-LeBrun-Weber metric. |

## In plain words

**The question.** To understand the quantum behaviour of a universe whose empty space pushes outward, physicists add up contributions from every possible closed four-dimensional shape. A few balance points dominate the sum, and in 1978 Don Page found a lumpy one. In how many ways can it be bent so that it slides downhill?

**The analogy.** Think of a marble resting on a horse's saddle. Forward and back the leather rises; to the sides it falls away. Page's shape is a saddle too, but with infinitely many directions to nudge. We sort the nudges into boxes by symmetry, and check every box.

**The surprise.** One formula empties all but 68 boxes. A computer with guaranteed error bars empties 67 more. The last box holds two candidates. A theorem about spheres from 1962 shows that the deeper one is real, and a formula shows that the other is a fake: it only relabels the coordinates.

**What nobody knew.** Computers have said "one" since 1983, and "at least one" was proved in 2011. As far as our dated search found, nobody had proved "at most one".

**Where we are.** Proved, with the finite arithmetic steps also checked in Lean. Of twenty sealed tests, 9 held and 11 failed, and the failures stay on the page.

**Why it matters.** In a formula published by Shi and Turiaci, this count decides whether Page's shape adds a positive, negative or imaginary amount to the sum. With exactly one, the amount is real and positive.

**Magic-trick line.** Infinitely many ways to bend a space, a finite list of checks, and one impostor caught by a 1962 theorem.

**Ceiling line.** This settles one shape. For the next one, only "at least two" is proved.

<details>
<summary><b>The longer story: credits, exact numbers and every miss</b></summary>

**The claim in full.** A curved four-dimensional space found by Don Page in 1978, one of the special shapes that enter the quantum sum over universes with a positive cosmological constant, is proved to have exactly one way to slide downhill. Earlier work proved "at least one" and computed "exactly one"; the missing half, that there is no second, is proved here, with two separately written certificates (the second covers the four hardest cells; limits on their independence below) that anyone can re-run in minutes.

**The question.** To work out the quantum behaviour of a universe like ours, whose empty space carries a built-in outward push (a positive cosmological constant), physicists add up contributions from every possible closed four-dimensional shape. A few balance points, called saddles, dominate that sum. In 1978 Don Page found a lumpy one. So: **in how many ways can Page's shape be bent so that it slides downhill?**

**The analogy.** A marble resting on a horse's saddle. Forward and back the leather rises; to the sides it falls away. The only way off is sideways: one way down. Page's shape is a saddle of this kind, but with infinitely many directions to nudge instead of two, so we sort the nudges into boxes by symmetry and check every box. A formula empties all but 68 boxes, and a computer with guaranteed error bars empties 67 of those. The last box holds two candidates, and one of them is a fake: it does not bend the shape at all, it only relabels the coordinates, like calling the saddle's left side "right". New name tags, not a real nudge. Where the picture breaks: "downhill" for a shape has a precise mathematical meaning ([paper.md](paper.md), Section 2), not a literal slope.

**The surprise.** The fake is unmasked by a theorem about spheres from 1962 (Lichnerowicz, Obata): any pure relabelling must sit above a fixed level (-2/3 in the paper's units), so the deeper candidate is real. An explicit formula then builds a relabelling in that box that sits higher up, so it must be the other one. A second surprise on the way: the equation printed for this problem in arXiv:2412.19879 differs from the correct one by two one-symbol slips. Their conclusion for that sector, one downhill direction, is correct; only the value changes, from -1.98928 to -1.62990 (in units of the cosmological constant).

**What nobody knew.** Computers have said "one" since 1983, and "at least one" was proved in 2011 (Hall, Haslhofer and Siepmann) and 2023 (Biquard and Ozuch). Shi and Turiaci conjectured "a single negative mode", and Liu named what was missing: "the open mathematical statement is the upper bound". As far as our dated search of 28 November 2026 found, nobody had proved "at most one", and no computer search can: it only tries some of the infinitely many bends.

**Where we are.** **Exactly one: PROVED.** Two separately written certificates (programs that track every rounding error) agree on the four hardest boxes; their independence has limits, listed below. The finite arithmetic steps are also checked in Lean, a program that checks proofs line by line; the count as a whole is not formalised. Of twenty sealed tests (each written down before its run and scored without moving the bar), 9 held, 11 FAILED and 0 were VOID. Six predictions were simply wrong: for example, the boundary condition as printed gives no downhill direction at all, and our first symmetry formula builds 8 of Page's 16 exact patterns, not all. Four tests were badly written by us and stay FAILED although what they measured came out as predicted. Every referee was a seat of our own lab: this is not human peer review.

**Why it matters.** In Shi and Turiaci's published bookkeeping, this count decides whether the Page saddle adds a positive, a negative or an imaginary number to the sum; with one, their formula gives a real and positive contribution. That consequence is theirs; the count it needs is now proved. A 2026 partition-function paper already uses "one negative mode" for the Page metric as an input, and the invariant index of Li and Sun equals 1 for the Page metric (by our reading of their definition). On the way, a recipe built from symmetries alone gives exact vibration patterns of curved spaces, with a map of where it gives all of them.

**Magic-trick line.** Infinitely many ways to bend a space, a finite list of checks with guaranteed error bars, and a 1962 theorem about spheres that unmasks the one impostor: exactly one way down.

**Ceiling line.** One shape. The next one, the Chen-LeBrun-Weber metric, is still open (numerical work finds two downhill directions; the proved bound is "at least two"). The two certificates are not fully independent, and the proof is not yet reviewed by a human expert.

</details>

If you want to build on this, re-run the main certificate yourself (about 6 minutes, under 1 GB of memory): `python tools/replay.py lowcells` ends with `PASS`.

![For each group of cells, a grey bar shows the range certified to contain no eigenvalue; every group is empty below zero except cell (0,0), which holds exactly one eigenvalue in a narrow green window near -1.63 and exactly one gauge eigenvalue in a blue window near -0.12](figures/one-way-down.svg)

*Figure 1. Where the certificates say there is nothing. Every way of deforming the space belongs to one "cell" (a box labelled by two spins). Grey marks the range of the downhill-uphill number (the eigenvalue of the operator, in units of the cosmological constant) that is certified to contain no mode of that cell. All cells are empty below zero, except cell (0,0): it holds exactly one eigenvalue between -33/20 and -13/8 (green; the tick is the tight enclosure near -1.6299 from the second certificate) and exactly one between -7/20 and -11/100 (blue), which is a relabelling of coordinates and does not count. Sources of every number: [figures/CAPTIONS.md](figures/CAPTIONS.md).*

## Start here

1. Read the results table below, then [paper.md](paper.md) (Sections 3 and 4 are the proof; "In plain words" opens it).
2. Check that the files are the ones we shipped: `python tools/check_pins.py` ends with `check_pins: ALL MATCH`.
3. Re-run the two certificates (about 6 minutes each, under 1 GB; the stored data of the Page certificates are read from plain-text JSON, not from pickles): `python tools/replay.py lowcells` and `python tools/replay.py blind`. Each prints one line per check and ends with `PASS`. The tail (all cells of spin 3/2 and more; 9 to 13 minutes, 4 GB): `python tools/replay.py tail`. Requirements, expected lines and what they mean: [code/README.md](code/README.md).
4. The sealed tests, failures included: [SCORECARD.md](SCORECARD.md). The referee reports: [referees/](referees/README.md).

## Results

| Result | Status | Where |
|---|---|---|
| **The count.** The Page metric on $`\mathbb{CP}^2\#\overline{\mathbb{CP}^2}`$ has exactly one negative transverse-traceless mode of $`\Delta_L-2\Lambda`$, counting all sectors. It is simple and $`U(2)`$-invariant, with $`\mu_0/\Lambda`$ between $`-33/20`$ and $`-13/8`$ | `PROVED (computer-assisted; finite arithmetic steps kernel-checked in Lean; interval certificates replayable)`; two independent certificates; refereed by our own referee seats; **not human peer review** | [paper.md](paper.md) Sections 3-4; `certificates/`, `results/` |
| **The value.** $`\mu_0/\Lambda\in[-1.6299009178729902,\,-1.6299009178729897]`$ | `CERTIFIED` by the second (blind) certificate only; inside the window of the first | `results/blind/BL.json` |
| **A printed equation corrected.** The master equation printed in arXiv:2412.19879 differs from the correct one by two one-symbol edits. As printed it reproduces the published table; with one of the two edits it lands in the range quoted from 1983; with both it gives the value of the count above | Algebra `REFEREED` (independent re-derivation); eigenvalues are `VALIDATED NUMERICS`, not certified; origin of the slips `UNDETERMINED` | paper.md Section 6; `code/master/`, `referees/REFEREE-M.md` |
| **Vibration patterns from symmetries.** On every Einstein space of dimension $`n`$ with $`n-2`$ commuting symmetries, one formula gives exact patterns at the pitch $`2n\Lambda`$; in dimension four any three symmetries do; on the Page metric this gives 16 exact patterns | `PROVED` by hand, machine-checked, two referee seats per theorem; one later gauge identity `NOT YET REFEREED`; "these 16 are all of them" is a `NUMERICAL COUNT` | paper.md Section 7.1; [proofs/KILLING-EIGENTENSORS.md](proofs/KILLING-EIGENTENSORS.md) |
| **Where the recipe gives everything.** All patterns at that pitch on $`S^4`$, $`S^5`$, $`\mathbb{CP}^2`$; exactly 30 of 90, 135 of 315, 540 of 1102 on three products of spheres | `PROOF DRAFT`, one referee round (correct with fixes), blind-replicated; its sealed test is scored `FAILED` on one null item (our error in writing the test) | paper.md Section 7.2; `proofs/PROOF-SAT.md` with `proofs/PROOF-SAT-FIXES.md` |
| **A tension we could not resolve.** On $`S^2\times S^2`$ with the two area forms added, one construction reaches 90 of 90 and a blind build reaches 60 of 90 | `UNRESOLVED`, unsealed; neither number is claimed | paper.md Section 7.3 |

### How the count is proved, in five steps

1. **Sort.** The space has a $`U(2)`$ symmetry. Every deformation splits into cells labelled by two spins $`(j,q)`$; each cell is an ordinary differential problem on an interval, and a cell of spin $`j`$ counts $`2j+1`$ times.
2. **Tail.** For spin $`j\ge4`$ one inequality in closed form shows that nothing is downhill. For spins $`3/2`$ to $`7/2`$, and for 14 of the 18 cells with spin at most 1, an interval computation shows the same.
3. **Three hard cells.** In cells $`(\tfrac12,\pm\tfrac12)`$ and $`(1,0)`$ a matrix inequality along the interval, checked in ball arithmetic, shows there is no eigenvalue at or below $`3/10`$, respectively $`1/10`$.
4. **The one cell that matters.** In cell $`(0,0)`$ five certified counts pin exactly two negative eigenvalues among trace-free deformations, one in $`(-33/20,-13/8)`$ and one in $`(-7/20,-11/100)`$.
5. **Unmask the impostor.** A classical theorem (Lichnerowicz, Obata 1962) shows that any coordinate relabelling has eigenvalue above $`-2/3`$, so the lower of the two is real. An explicit function gives a coordinate relabelling in this cell with a negative eigenvalue above $`-2/3`$; it must be the upper one. One real downhill direction remains.

Each computer-checked step has a control that must fail and does (thresholds pushed past a true eigenvalue are refused; a mutated certificate is refused). One exception is disclosed: the sealed "must fail" check of the tail turned out to be vacuous, and a referee seat supplied working ones afterwards. They are listed in paper.md, Section 4.

### The printed equation

![Number line with four points: the printed equation gives -6.4414, the value in the published table; editing only eq. (3.6) gives -6.0010; editing only eq. (3.9) gives -5.7474, inside the range quoted from Young 1983; editing both gives -5.2777, the value derived here](figures/two-edits.svg)

*Figure 2. One equation, four versions. The lowest eigenvalue of the master equation as printed in arXiv:2412.19879 reproduces that paper's table to every digit. Editing one symbol in its eq. (3.9) lands in the range that paper quotes from Young (1983). Editing eq. (3.6) as well gives the value we derive independently, which matches the certified count. Points are validated numerical values, not certified intervals. Sources: [figures/CAPTIONS.md](figures/CAPTIONS.md).*

### The symmetry recipe, and where it stops

![Six bars: on the 4-sphere, 5-sphere and complex projective plane the symmetry recipe produces all patterns at the special pitch (105 of 105, 729 of 729, 70 of 70); on three products of spheres it produces 30 of 90, 135 of 315 and 540 of 1102](figures/saturation.svg)

*Figure 3. How much of one vibration level the symmetries alone can build. On three spaces the recipe produces every pattern at its pitch. On products of spheres it provably produces only part: each type of pattern comes in several copies there, and one maximal set of commuting symmetries can land on one copy only. Counts are exact; sources: [figures/CAPTIONS.md](figures/CAPTIONS.md).*

## Scorecard (pre-registered tests)

Every test was written before its run and scored afterwards without moving the bar; all but two, noted below, were also hashed before their runs. Failures are kept. The table generated from the lab ledger, with notes, is [SCORECARD.md](SCORECARD.md).

![Scorecard: of twenty sealed tests, nine held and eleven failed](SCORECARD.svg)

9 `HOLD` · 11 `FAILED` · 0 `VOID`. In plain terms:

- **Six predictions were wrong**, and each taught us something: the gap in the printed equation needs two edits, not one; the boundary condition as printed gives no negative mode at all (it carries a sign misprint that the original computation did not have); our first symmetry formula builds 8 of Page's 16 exact patterns, not all; a second construction does not build the other 8; at zero cosmological constant the formula is only a change of coordinates on the Kerr black hole; and a quantity we predicted to vanish on another metric is small but not zero (two tests).
- **Four of our tests were badly written**, and stay `FAILED` although what they measured came out as predicted: a condition written the wrong way round, a control that asserted a wrong dimension, and two "must fail" checks that could not fail.
- One held test (PAGE-B8-P1) was sealed late, after its run had been launched. We count it as weaker. Another (PAGE-L3, the second-method check of the torus-invariant index) had its programs hashed after the run and not before, and its scorer was written after the data.
- The two certificates behind the main theorem were run as replications of a test that had already held; they are not separate rows.
- Programs of the second certificate and of the tail were corrected for this release after the release referee read them (an error constant too small by a factor 9, a missing rounding margin, floats not rounded outward, a missing coverage check). The re-run reproduces every enclosure. Details: [PATCHES.md](PATCHES.md).

## Fairness

**What others did first.**
- *At least one downhill direction* was proved by Hall, Haslhofer and Siepmann (arXiv:1111.4981), by Biquard and Ozuch (arXiv:2310.10109), and with explicit bounds by Nifa (Zenodo 22851442).
- *Exactly one, numerically:* Young (1983) and Hennigar, Kunduri, Sievers and Wang (arXiv:2412.19879) in the symmetric sector; D. Z. Liu (Zenodo 23598158) in all torus sectors he computed. Liu also named what was missing: for metrics of this type, "the open mathematical statement is the upper bound". We prove that upper bound for the Page metric. For the Chen-LeBrun-Weber metric it stays open.
- *The conjecture and the phase formula* are Shi and Turiaci's (arXiv:2504.00900): they wrote that it is reasonable to conjecture that "the Page geometry has a single negative mode", and their formula turns the count into a phase. We prove the count. The consequence for the phase, a real and positive contribution, is theirs.
- *The October 2026 papers.* Li and Sun (arXiv:2610.10425) define an index for torus-invariant deformations and ask, in their Question 10.1, "Which compact toric Einstein metrics are stable?". That the Page metric is unstable was known; our contribution to that question is a refinement, the exact index 1. Their index counts only torus-invariant modes, so the corollary needs our downhill mode to be torus-invariant. It is: the negative eigenvalue is simple and $`L`$ commutes with isometries, so the identity component of the isometry group acts on the real eigenline by a continuous character to $`\{+1,-1\}`$, hence trivially; the mode is invariant under every isometric torus action. A separate sealed test of ours with a different, two-dimensional method (PAGE-L3, held, refereed by one of our seats, programs not shipped here) certified index 1 on the torus-invariant sector directly, which supports the corollary. Ozuch (arXiv:2610.08052) proves instability for new metrics and conjectures it for others. Broder and Lafuente (arXiv:2610.18219) prove that the Page metric is the only torus-invariant Einstein metric on its manifold, a different kind of statement.
- *The plan of the proof.* Naff and Ozuch (arXiv:2509.05470, September 2025) had already used a close relative of our strategy on another space, the blowdown Ricci shrinker: split by symmetry, bound the high frequencies, settle the low blocks with a positive comparison function. We missed it in the first version and credit it here (added 2026-12-23).
- *Not first in gravity.* Gonçalves (Zenodo 23270506) reports a computer-assisted proof of exactly one unstable mode for Choptuik's critical spacetime under spherically symmetric perturbations, a different object. Our own earlier release on the Evans-Coleman critical solution is of the same shape. The claim here is only: the first rigorous count for the Page instanton, as far as our dated search found.

**The printed equation of Hennigar, Kunduri, Sievers and Wang.** We compared their printed equation with one we derived, term by term. Two single-symbol edits reconcile them: in their eq. (3.9), $`(3+\nu^2+x^2)`$ should read $`(3+\nu^2x^2)`$, and in (3.6) the term $`3EB'/(2B)`$ should read $`3EB'/B`$. Caveats, plainly:
- "Two edits" means the two smallest edits that work, not the only possible ones.
- **We do not know who introduced which slip.** Their computation used the equation as printed, with both slips (their table follows from it to every digit). Young's 1983 numbers are consistent with the second slip alone. Young's paper is paywalled and we did not open it, so the history is undetermined.
- Liu had already found a *different* slip in the same paper (in the volume element, affecting scalar eigenvalues) and had flagged that its tensor value disagrees with his. That credit is his; the diagnosis of (3.6) and (3.9) is ours.
- We have not contacted the authors. No erratum existed at our search date.
- Their main conclusion for this sector, one negative mode, is correct, and so is the reduction to a single equation. Only the value changes, from $`-1.98928\,\Lambda`$ to $`-1.62990\,\Lambda`$. Our eigenvalues for the four versions are careful numerics, not certified intervals.

**The symmetry recipe.** Its ingredients (twist forms, their constancy, a Leibniz rule for the Lichnerowicz Laplacian) are classical or folklore and are credited in the proof note. On round spheres and (anti-)de Sitter space the pitch $`2n\Lambda`$ is a known level; only the formula is added. The dimensions of the levels in the saturation map are in print, and on spheres "the recipe gives everything" follows from a standard irreducibility argument, so the content there is $`\mathbb{CP}^2`$ and the products. Sources and what we opened: [notes/PRIOR-ART.md](notes/PRIOR-ART.md).

## What we do not claim

- **Human peer review.** Every referee was a seat of our own lab. The reports are shipped so that you can judge them.
- Full independence of the two certificates. They agree on the four hardest cells; the tail and the other low cells rest on the first program plus a referee's re-derivation. The second seat did read an earlier numerical seat's notes and geometry file, and its brief stated the target values (paper.md, Section 4.3).
- Novelty beyond a dated search. "First rigorous count for the Page instanton" is as far as our search of 28 November 2026 found, a search floor, not a clearance.
- The phase of the Page saddle as our result, the size of its contribution, or which saddle dominates.
- A count for any other metric.
- A proof free of cited inputs. Three standard facts were used without re-opening a source (the Peter-Weyl theorem, elliptic regularity as in Besse's book, the Berger-Ebin decomposition); Page's original 1978 letter was not opened (the metric is taken from his 1978 talk, arXiv:0912.4922).
- That the tight enclosure has two independent sources: it comes from the second certificate, whose code was read by one referee seat (one error-constant fix, after which the re-run gives the same enclosure). The window $`(-33/20,-13/8)`$ comes from the first.
- A formal (Lean) proof of the count as a whole. Lean checks its finite arithmetic steps (`lean/PageArith.lean`, lab check id `a194e46997`; a control file that must fail does fail) and the integer selection steps of the saturation map. The interval certificates and the analytic lemmas are not formalised; that the Lean statements match the steps of the paper was checked by two seats (the editor and the release referee).
- Certified eigenvalues for the master-equation versions, or the origin of either slip.
- That the symmetry-built patterns are graviton modes, or that Page's $`8\Lambda`$ level is proved to be 16-dimensional.
- Either number in the $`S^2\times S^2`$ tension.
- That every program here was re-run for this release: the two certificates, the tail and the figures were; the master-equation, saturation and symmetry-recipe programs are shipped as run ([code/README.md](code/README.md), last section).
- The lab programs read pickled data. Every pickle the Page certificates need is also shipped as plain-text JSON, and the replay tool rebuilds the data from it and loads no shipped pickle by default. Two plain facts: the JSON route is inspectable, not sandboxed (`cellop.py`, line 23, calls Python `eval` on the formula strings of `sym.json`); and the $`S^2\times S^2`$ control of the second certificate is not re-run by default, because it needs one shipped pickle (opt in with `--with-s2s2-control`). See code/README.md.

## How we would attack the next level

**The next count: the Chen-LeBrun-Weber metric, where numerical work finds two downhill directions and the proved bound is "at least two".** The Page proof leans on a large symmetry that turns the problem into one-dimensional ones. That metric has only a torus of symmetries and no formula.

- **Engine and lemmas to reuse:** the gauge argument (Lemma G of the paper) carries over word for word; the jump-count certificate (`code/lowcells/cert_core.py`) and the Lehmann-Maehly enclosures (`code/blind/lehmann.py`) carry over in principle to two-dimensional cells; a certified approximation of the metric itself is in our companion release, [certified-chen-lebrun-weber](https://github.com/Hashirama1337s/certified-chen-lebrun-weber).
- **What we already know does not work:** our direct two-dimensional attempts did not close; two of them are rows TT0 and TT1P of the companion release's scorecard.
- **First test:** a control with a known answer exists: a second method of ours that uses only the torus symmetry re-obtained the index 1 of the Page metric (test PAGE-L3 in the scorecard; held; its programs are not in this package). The first test on the new metric is the same method on its torus-invariant sector (numerical work finds 2 downhill directions for that metric overall).

**The partner mechanism.** On the Page metric the symmetry recipe reaches both copies of each pattern type; on products of spheres it reaches one. We have no statement that predicts the number of reachable copies from the symmetry algebra. First test: the same question on a Kähler-Einstein space that is not a product.

Open collaboration, inbound only: if you take any of this further, we would be glad to see it built on.

## Open doors

What this work leaves open, and what we noticed along the way but did not follow up.

- **The same count for the other toric saddles.** Numerical work finds 2 downhill directions for the Chen-LeBrun-Weber metric and 3 for the Kähler-Einstein metric on the third del Pezzo surface; only lower bounds are proved. *Status:* open according to Liu 2026 (Zenodo 23598158, main text p. 3: the upper bound is the open statement). *Start here:* "How we would attack the next level" (README, and paper.md Section 11); paper.md Section 4 for the certificate method; `code/lowcells/cert_core.py`, `code/blind/lehmann.py`. *Ceiling:* a second rigorous count, and the first for a metric that has no formula.
- **Who introduced which slip.** The printed equation needs two edits, and one of them alone reproduces the 1983 range. *Status:* UNTESTED observation from this work (Young's paper, Phys. Rev. D 28, 2436, was not opened). *Start here:* paper.md Section 6 and `referees/REFEREE-M.md`, item 5: read the printed $`F`$ and $`D`$ of the 1983 paper. *Ceiling:* one page settles a piece of history; no new mathematics.
- **The 60-versus-90 tension on $`S^2\times S^2`$.** Do the symmetries together with the two area forms build every pattern of that level, and with exactly which ingredients? *Status:* UNTESTED observation from this work (unsealed; two seats disagree). *Start here:* `results/saturation/posthoc_kahler2.json`, `code/saturation/posthoc_kahler2.py`, `referees/BLIND-SAT-1.md`. *Ceiling:* an exact description of that level, or a located error in one of the two builds.
- **One recipe with a Kähler form.** Is there a single fixed formula in symmetries and a parallel 2-form that gives patterns at $`2n\Lambda`$ on every Einstein space carrying them? *Status:* UNTESTED observation from this work (proposed by the saturation referee; not attempted). *Start here:* `referees/REFEREE-SAT-1.md`, last two sections; test on a Kähler-Einstein space that is not a product. *Ceiling:* a second general theorem in this family.
- **Is Page's $`8\Lambda`$ level exactly 16-dimensional.** The symmetry-built span is exactly 16 (proved); that nothing else sits at that pitch is a numerical count. *Status:* UNTESTED observation from this work (numerical count in cells up to spin 4). *Start here:* `code/killing/gaps/` and Section 4.15 of `proofs/KILLING-EIGENTENSORS.md`; the certificate method of paper.md Section 4 bounds counts below a threshold and could be adapted to a window. *Ceiling:* a proof that one whole vibration level of a non-symmetric Einstein space is built from its symmetries.

## How to cite

Moki & Julio, "The Page instanton has exactly one unstable direction", version 1.0, 2026. Zenodo. https://doi.org/10.5281/zenodo.24638248 (all versions; version 1.0: https://doi.org/10.5281/zenodo.24638249). See [CITATION.cff](CITATION.cff).

## Related projects

- [certified-chen-lebrun-weber](https://github.com/Hashirama1337s/certified-chen-lebrun-weber): a certified approximation of the Chen-LeBrun-Weber Einstein metric, the next member of the family the Page metric belongs to, and the input a count for it would need (DOI 10.5281/zenodo.24188065).
- [certified-evans-coleman](https://github.com/Hashirama1337s/certified-evans-coleman): a certified critical solution of radiation collapse with exactly one growing spherical mode; the same kind of count for a different object.
- [certified-page-time](https://github.com/Hashirama1337s/certified-page-time): a certified number in Don Page's model of black-hole evaporation; same author behind the object, unrelated mathematics, same release tools.
- [certified-kummer-k3](https://github.com/Hashirama1337s/certified-kummer-k3): a computer-certified closeness bound for a Ricci-flat metric on a Kummer K3 surface.
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s).

## Licence and assistance

Text, data, certificates, proofs, reports and figures: CC BY 4.0 ([LICENSE](LICENSE)). Code: MIT ([LICENSE-CODE](LICENSE-CODE)). File list: [FILELIST.md](FILELIST.md); every change made to a copied file: [PATCHES.md](PATCHES.md); checksums: MANIFEST.sha256 (`python tools/check_pins.py`).

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
