# Figures: captions and sources

Moki & Julio (AI-assisted)

## In plain words

Three figures, all drawn by `figures/make_figures.py` from files in this package. No number is typed into a plot: the
script reads each value from a result file and stops with an error if a value is not what the caption says (for
example, if a certificate file does not say "certified"). The only values not computed by us are three numbers printed
by other authors, kept in `figures/literature_values.json` with their sources. Re-draw: `python figures/make_figures.py`.

## Figure 1: `one-way-down.svg` (hero figure of the README)

**Point:** every group of cells is certified empty of downhill modes, except one cell, which holds exactly one real
downhill mode and one coordinate relabelling.

**Caption (as in the README):** Where the certificates say there is nothing. Every way of deforming the space belongs
to one "cell" (a box labelled by two spins). Grey marks the range of the downhill-uphill number (the eigenvalue of the
operator, in units of the cosmological constant) that is certified to contain no mode of that cell. All cells are
empty below zero, except cell (0,0): it holds exactly one eigenvalue between -33/20 and -13/8 (green; the tick is the
tight enclosure near -1.6299 from the second certificate) and exactly one between -7/20 and -11/100 (blue), which is a
relabelling of coordinates and does not count.

**Alt text:** For each group of cells, a grey bar shows the range certified to contain no eigenvalue; every group is
empty below zero except cell (0,0), which holds exactly one eigenvalue in a narrow green window near -1.63 and exactly
one gauge eigenvalue in a blue window near -0.12.

| Drawn or printed | Value | File and field |
|---|---|---|
| cell (0,0): no eigenvalue at or below | -33/20 | `certificates/lowcells/S_0_0_-1.65_exact_-33_20_cert.json`: `mu0_exact`, `count_le` = 0, `ok` |
| cell (0,0): at most one at or below | -7/20 | `certificates/lowcells/S_0_0_-0.35_exact_-7_20_cert.json`: `count_le` = 1 |
| cell (0,0): at most two at or below | 0 | `certificates/lowcells/S_0_0_0_exact_0_1_cert.json`: `count_le` = 2 |
| cell (0,0): at least one below, at least two below | -13/8, -11/100 | `certificates/lowcells/rr_exact.json`: `tests` with `ok` true |
| green and blue ticks (tight enclosures) | [-1.6299009178729902, -1.6299009178729897], [-0.116996273994213, -0.11699627399421297] | `results/blind/BL.json`: `c00_enclosures` |
| cells (1/2, ±1/2): none at or below | 3/10 | `certificates/lowcells/S_0.5_0.5_0.3_exact_3_10_cert.json`, `S_0.5_-0.5_0.3_exact_3_10_cert.json` |
| cell (1,0): none at or below | 1/10 | `certificates/lowcells/S_1_0_0.1_exact_1_10_cert.json` |
| 14 other cells with spin at most 1: none below | 1.769 (smallest certified bound, rounded down) | `certificates/tail/cert_out.json`: `cells[].f_tt` for j ≤ 1 outside the four cells above |
| spin 3/2 to 7/2 (50 cells): none below | 2.163 (smallest certified bound, rounded down) | `certificates/tail/cert_out.json`: `cells[].f_tt` for 3/2 ≤ j ≤ 7/2 |
| spin 4 and more: none below | 2.017 (closed form at j = 4, rounded down) | `certificates/tail/cert_out.json`: `tail.alpha_lower` × 20 − `tail.c0_upper` |

The grey bars are drawn from the left edge of the plot; the certified statements have no lower limit (nothing at all
below the stated number in that group of cells). The windows are intervals and are drawn as intervals.

## Figure 2: `two-edits.svg`

**Point:** the printed equation and its three edited versions give four different lowest eigenvalues, and three of
them coincide with known numbers.

**Caption (as in the README):** One equation, four versions. The lowest eigenvalue of the master equation as printed
in arXiv:2412.19879 reproduces that paper's table to every digit. Editing one symbol in its eq. (3.9) lands in the
range that paper quotes from Young (1983). Editing eq. (3.6) as well gives the value we derive independently, which
matches the certified count. Points are validated numerical values, not certified intervals.

**Alt text:** Number line with four points: the printed equation gives -6.4414, the value in the published table;
editing only eq. (3.6) gives -6.0010; editing only eq. (3.9) gives -5.7474, inside the range quoted from Young 1983;
editing both gives -5.2777, the value derived here.

| Drawn or printed | Value | File and field |
|---|---|---|
| as printed | -6.4414 | `results/master/run_M.json`: `PRINTED.even_mp["30"][0]` |
| only (3.6) edited | -6.0010 | same file: `PRINTED_Dfix.even_mp["30"][0]` |
| only (3.9) edited | -5.7474 | same file: `PRINTED_Ffix.even_mp["30"][0]` |
| both edited | -5.2777 | same file: `PRINTED_Ffix_Dfix.even_mp["30"][0]`; equal to `OURS_a` (the equation derived here) |
| value printed in the published table | -6.44142027579817 | `figures/literature_values.json`: `hksw_table2` (arXiv:2412.19879, Table 2) |
| range quoted from Young | -5.75 to -5.74 | `figures/literature_values.json`: `young_low`, `young_high` (as quoted in arXiv:2412.19879, Section 3; Young's paper not opened) |

The four values are printed to four decimals (rounded to nearest; they are numerical values, not bounds). The script
checks that the two resolutions stored in the file agree to all digits, that the printed-equation value equals the
table value, and that the (3.9)-only value lies inside the quoted range.

## Figure 3: `saturation.svg`

**Point:** the symmetry recipe produces the whole level on three spaces and a fixed, exact fraction on three
products.

**Caption (as in the README):** How much of one vibration level the symmetries alone can build. On three spaces the
recipe produces every pattern at its pitch. On products of spheres it provably produces only part: each type of
pattern comes in several copies there, and one maximal set of commuting symmetries can land on one copy only. Counts
are exact.

**Alt text:** Six bars: on the 4-sphere, 5-sphere and complex projective plane the symmetry recipe produces all
patterns at the special pitch (105 of 105, 729 of 729, 70 of 70); on three products of spheres it produces 30 of 90,
135 of 315 and 540 of 1102.

| Drawn or printed | Value | File and field |
|---|---|---|
| level dimensions | 105, 729, 70, 90, 315, 1102 | `results/saturation/level_result.json`: `objects.*.dim_TT_level` |
| rank of the symmetry-built span | 105, 729, 70, 30, 135, 540 | `results/saturation/span_result.json`: `objects.*.H_run0.rank` and `H_run1.rank` (two primes, must agree); in dimension four `combined_run*.rank_H_and_T` (triples included) |

"Exact" for the ranks means: prime-field ranks of sampled spans are rigorous lower bounds, and the upper bounds are
the hand proof (paper, Section 7.2). The sealed test behind these numbers is scored FAILED on one null item (our bar
error); every prediction item held.

## The scorecard image

`SCORECARD.svg` at the repository root is not drawn by `make_figures.py`. It is assembled from the output of the lab's
scorecard tool, one call per test, like `SCORECARD.md`.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
