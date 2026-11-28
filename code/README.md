# code/ : how to re-run the computer-assisted parts

Moki & Julio (AI-assisted)

## In plain words

Theorem 1 rests on a list of inequalities that a computer checked with guaranteed error bars. This page says how to
check them again on your own machine. Three commands re-run everything the proof uses; each prints one line per
check and ends with `PASS`.

## What you need

Python 3.11 with `python-flint`, `sympy`, `numpy`, `scipy` and `mpmath`. Versions used for the shipped outputs and for
our clean-room re-run: python-flint 0.9.0, sympy 1.14.0, numpy 2.4.4, scipy 1.17.1, mpmath 1.3.0 (Python 3.11.9,
Windows 11). The largest job needs about 4 GB of memory.

**Stored data: JSON by default, pickles optional.** The lab programs read their stored data with `pickle.load`: the
stored certificates (`lowcells/S_*.pkl`), the exact frame data (`lowcells/sym.pkl`, `tail/sym.pkl`) and the exact cell
operators of the blind seat (`blind/cells/prep_*.pkl`). Loading a pickle can run code, and a pickle cannot be read by
eye. So each of these files is also shipped as plain-text JSON in a `json/` folder next to it (17 files;
written by `tools/pkljson.py export`, which also checks
that the JSON decodes to an object equal to the pickle). By default `tools/replay.py` deletes every `*.pkl` from its
work copy and rebuilds the ones the programs read from the JSON files, with a decoder that can only build numbers,
strings, lists, tuples, dictionaries and arrays; the unchanged lab programs then load the rebuilt files. By default no
shipped pickle is loaded. `python tools/replay.py <target> --pickles` uses the shipped pickles instead (the original lab
bytes, covered by `MANIFEST.sha256` and `tools/pins.json`). Two plain facts. First, the JSON route is inspectable, not sandboxed: `sym.json` holds formulas as
text, and `lowcells/cellop.py` and `tail/cellop.py` (line 23 in both) call Python `eval` on those strings, so read
`sym.json` before you run if you do not trust it. Second, the $`S^2\times S^2`$ control of the blind seat reads exact
symbolic data (sympy matrices, `blind/cells/tri2_j0_qNone_m0.pkl`) for which we have no plain-text form; it is
therefore opt-in (`python tools/replay.py blind --with-s2s2-control`, which loads that one shipped pickle). By
default the control is not re-run, its shipped result file is used when `BL.json` is assembled, and the replay
prints "control not re-run". The control touches no claim about the Page metric. The pickles that
have no JSON form (`lowcells/s2s2_sym*.pkl`, the intermediate files in `blind/cells/`, `killing/gaps/`) are not read
by any replay.

## The three replays

Run from the repository root. Nothing in the repository is modified: the programs are copied into `work/` first.

| Command | What it re-runs | Time (ours) | Last line |
|---|---|---|---|
| `python tools/replay.py lowcells` | Certificate 1 (paper, Section 4.1): the six Riccati-Picone certificates with exact thresholds 3/10, 3/10, 1/10, -33/20, -7/20, 0; the two controls at 1/2 and 1/4 that must not certify; the Rayleigh-Ritz lower counts at -13/8, -11/100, -1/10 and the control at -163/100; Lemma S | about 6 min, 0.9 GB | `[replay] lowcells: PASS` |
| `python tools/replay.py blind` | Certificate 2 (Section 4.3): the blind seat's index certificates and Lehmann-Maehly enclosures for cells (0,0) (tensor and scalar), (1/2,+1/2), (1/2,-1/2), (1,0); assembly of `BL.json`. The $`S^2\times S^2`$ control is opt-in (`--with-s2s2-control`) | about 5 min, 0.9 GB | `[replay] blind: PASS` |
| `python tools/replay.py tail` | The tail (Section 4.2): interval certificates for all 81 cells with spin up to 4, the three tail constants, the closed-form bound, the scalar bounds | 9 to 13 min, 4 GB | `[replay] tail: PASS` |

`python tools/replay.py all` runs the three in turn. The comparison rules are in the first lines of
[../tools/replay.py](../tools/replay.py): verdicts, counts, exact thresholds, cover sizes and jump inertias must be
equal to the shipped ones; numbers that come out of floating-point linear algebra must agree to a stated tolerance
(they can depend on the linear-algebra library and thread count, and none of them is a proof step).

### What the key lines mean

- `S_0_0_-0.35.pkl at -7/20: at most 1 eigenvalues <= threshold`: in cell (0,0) the operator has at most one trace-free
  eigenvalue at or below -7/20. Together with the other four counts of that cell this pins exactly two negative
  eigenvalues (paper, Section 3.3, step 4).
- `certified = False (expected False)`: a control. The threshold was put above a true eigenvalue, and the program
  must refuse.
- `TT mode enclosure [-1.6299009178729902, -1.6299009178729897]`: the tight enclosure of the one downhill eigenvalue,
  from the blind certificate, with a check that it lies inside the window (-33/20, -13/8) of certificate 1.
- `tail: the certified bound is positive in every cell with j <= 4 except (0,0), (1/2,+-1/2), (1,0)`: the four cells
  the tail method cannot settle are exactly the four that the other two certificates treat.

### Running one piece by hand

The replay only automates these commands (run inside a copy of the folder; outputs are written next to the programs):

```
cd code/lowcells
python cert_exact.py S_0_0_-1.65.pkl -33/20      # expect: ... is at most 0 ... (no "NOT CERTIFIED")
python cert_exact.py S_0_0_-0.35.pkl -7/20       # expect: ... is at most 1
python cert_exact.py S_0_0_0.pkl 0/1             # expect: ... is at most 2
python cert_exact.py S_0.5_0.5_0.3.pkl 1/2       # control, expect: (NOT CERTIFIED)
python rr_exact.py                               # expect: => #eig < b >= 1 at -13/8; >= 2 at -11/100 and -1/10; False at -163/100
python rq_x.py                                   # expect: certified RQ(x) < 2 : True
```

The shipped outputs of these commands are in `../certificates/lowcells/` (`run_all_exact.log` is the lab's own log of
the whole run). The blind programs write to `../results`, so run them in the layout `X/seat/` with an empty
`X/results/` next to it, as `tools/replay.py` does.

## What is in each folder

- `lowcells/`: certificate 1. `cert_exact.py` (driver, exact thresholds), `cert_core.py` (ball-arithmetic certifier),
  `halfdata.py` (the cancelled bolt terms), `cellop.py`, `sym.py`, `nuball.py`, `geom.py`, `spec.py` (operator and
  metric), `rr.py`, `rr_exact.py` (Rayleigh-Ritz), `rq_x.py` (Lemma S). Construction only, not part of the proof:
  `fl.py`, `ric.py`, `build.py`. Controls of the first run: `s2s2.py`, `s2_run.py`, `s2_clean.py`, `chk_ghat.py`,
  `chk_mdm.py`. `run_all_exact.sh` is the lab's run script, kept as a record (it names lab folders through
  placeholders and is not what you run).
- `blind/`: certificate 2, the blind seat's whole program folder: `cert_cell.py` (driver), `ric2.py`, `ric3.py`,
  `riccati.py`, `riccati_verify.py` (index certificate), `lehmann.py`, `galf.py` (enclosures), `cellsym.py`,
  `cellbuild.py`, `prep2.py`, `ratfun.py`, `evalr.py`, `metrics.py`, `nu.py` (exact operator), `s2s2_run.py`,
  `prep_s2s2.py` (control), `make_json.py`. Files named `*_pre_s2s2.py` and `patch_s2s2*.py` record how the seat
  extended its own programs for the $`S^2\times S^2`$ control; `*_slow.py` and the logs marked SUPERSEDED in
  `../certificates/blind/` are earlier attempts, kept.
- `tail/`: the tail certificate: `cert.py`, `tailconst.py`, `check1.py`, `make_T.py`, and its own copies of the
  operator files.
- `master/`: the master-equation derivation and spectra of Section 6 (`generic_M.py`, `verify_M.py`, `run_M.py`,
  `spectrum_M.py`, `m4_M.py`), with logs in `../results/master/`. Not re-run for this release; the referee's
  independent programs are in `../referees/code/master/`.
- `saturation/`: the instruments of Section 7.2 (`level_dim.py`, `span_rank.py`, `null_n1b.py`) and the two unsealed
  explorations (`posthoc_kahler.py`, `posthoc_kahler2.py`), with results in `../results/saturation/`. Not re-run for
  this release.
- `killing/gaps/`: exact checks for the proof note of Section 7.1 (see its Section 10). As run; not re-run.

## What was and was not re-run for this release

Re-run in a clean copy of the package, with the documented commands only: `tools/check_pins.py`,
`tools/replay.py lowcells`, `tools/replay.py blind`, `tools/replay.py tail`, `tools/check_numbers.py`,
`figures/make_figures.py`. The replays ran in the default mode (data rebuilt from JSON, no shipped pickle loaded, the
$`S^2\times S^2`$ control not re-run). Five programs were corrected after the release referee read them (`../PATCHES.md`); the
second certificate was then re-run in full from the corrected programs, control included, and those outputs are the
ones shipped in `../results/blind/` (the lab outputs of the uncorrected programs are in `../results/blind/lab-run/`).
The shipped `../certificates/tail/cert_out.json` is the lab output; the corrected `tail/cert.py` reproduces it up to
one unit in the last place of two stored floats. The Lean files
`lean/PageArith.lean` and `lean/PageArithTeeth.lean` were checked in the lab's Lean project (ids in paper.md,
Section 4.5); `lean/SatLevel2.lean` was checked earlier. Not re-run: `master/`, `saturation/`, `killing/gaps/`, the
referees' programs, and the lab builders that produced the stored data.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
