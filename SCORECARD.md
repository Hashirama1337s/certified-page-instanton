# Scorecard: the Page instanton count and the symmetry-built eigentensors

Written from the lab ledger by the lab's scorecard tool (one call per test, rows joined in sealing order); nothing in the table is typed by hand.

| Test | Verdict | Measured | Sealed |
|---|---|---|---|
| PAGE-B3-C: Page cell (0,0) control + count; hidden targets; scorer | 🔴 FAILED | C0 PASS; C1 FAILED (bar error: TARGETS-C required the enclosure to CONTAIN the 1 | 2026-11-06 `d926ae5413` |
| PAGE-B3-T0: BO pair: can two downhill directions exist? | 🟢 HOLD | T0-ctrl PASS (m11=-102.836107359461229 +/- 3e-28), T0-null PASS, T0-indep fails  | 2026-11-06 `5a4073f7ed` |
| PAGE-B3b-Y: tension: printed master eq vs our operator | 🔴 FAILED | Y1 FAILED as sealed: printed Robin (3.16) gives no negative eigenvalue (29.936,  | 2026-11-06 `fbb3ac7608` |
| PAGE-B4-N: first all-sector numerical count, exact controls S4/CP2/S2xS2 | 🟢 HOLD | BAR-N: K1-K4 PASS both seats (S4 0, CP2 0, S2xS2 1 at -2 to 4e-11; Weyl 1.085; ( | 2026-11-06 `b1787b6d89` |
| PAGE-B3c-M: own invariant master equation; locate Young's error | 🔴 FAILED | M3 FAILED as worded (two slips needed, not one). M1 HOLDS, M2 HOLDS, M4 done. Lo | 2026-11-06 `a1ec5e1ad3` |
| PAGE-S6: hidden symmetry: exact mu=6 TT eigenspace | 🔴 FAILED | S1 HOLDS (40-digit weak-form Rayleigh quotients, kappa-independent; method devia | 2026-11-06 `4f5f2fcc74` |
| PAGE-B5-T: certified tail bound + scalar gap | 🟢 HOLD | T-ctrl PASS (0 violations, 81 cells, both seats); T-null PASS BUT VACUOUS (hones | 2026-11-06 `7727c75c65` |
| PAGE-B5-L: certify the last 3 cells: completes N_TT = 1 | 🟢 HOLD | L-ctrl PASS ((0,0) trace-free exactly 2: [-1.65,-1.625), (-0.35,-0.11)); L-null  | 2026-11-06 `fc1fe80164` |
| PAGE-S7: second hidden structure: partner modes | 🔴 FAILED | S7a HOLDS: Page has CKY 2-forms Y+ = (nu x - 1) omega+, Y- = (nu x + 1) omega- ( | 2026-11-06 `4dc155b447` |
| PAGE-SK: is K(A;B) linearised Kerr in disguise? | 🔴 FAILED | K0 HOLDS (nonzero on all 8 metrics, exact norms). K1 HOLDS (Kerr symbolic M,a: T | 2026-11-06 `cbc99097f4` |
| PAGE-B6-K8: CLW 8Lambda double eigenvalue = K(A;B)? | 🟢 HOLD | K8-ctrl S2xS2 4.0e-10, CP2 5.0e-10; null 17.4/18.0/15.8; K8a CLW resid 3.8e-6 tr | 2026-11-07 `398e1c36a9` |
| PAGE-B6-D1: psi_0 of CLW negative modes (Teukolsky structural route) | 🔴 FAILED | D-ctrl PASS (gauge psi0 3e-12); D-null PASS (4.428 mode 0.01315); D1 ratios 2.53 | 2026-11-07 `050fb3b634` |
| PAGE-B6-D1b: psi_0 zero or small: spectral derivatives, N up to 14 | 🔴 FAILED | ctrl PASS (gauge 1e-13; 4.428 0.013153); null PASS (4.428 converged 0.013153; 5. | 2026-11-07 `b9026ea81e` |
| PAGE-B7-C1: 8Lambda census on CLW: partners need U(2)? | 🟢 HOLD | CLW: exactly 2 TT eigenvalues at F=18 in all sectors max\|n\|<=3 (K pair in (0,0): | 2026-11-07 `e79977bd8d` |
| PAGE-B7-H5: hidden symmetry in n dims: mu = 2n Lambda | 🔴 FAILED | H5-ctrl count clause wrong by LEAD BAR ERROR: 8Lambda space on Kerr-dS4 is 2-dim | 2026-11-07 `659fd65e58` |
| PAGE-B8-P1: partners local or global? family continuation | 🟢 HOLD | Partners LOCAL: exact mu=6 partner-sector solutions on all 3 family members, bot | 2026-11-07 `084ea4b49b` |
| PAGE-B8-P2: universal Killing-built formula for the partner | 🟢 HOLD | Universal formula found: P1 = sum eps_0bc[tf(xi.i_Zb*dZc) - tf(Zb.i_Zc*dxi)] - t | 2026-11-07 `835f2d6433` |
| PAGE-B8-P3: pure-su(2) partner formula a general identity? | 🔴 FAILED | Predictions all HOLD: ctrl 8.5e-40; P3a S2xS2 diagonal SO(3) 3.6e-40; P3b S4 irr | 2026-11-07 `331deb1082` |
| PAGE-L3: certified index 1 on Page invariant TF sector, 2D method | 🟢 HOLD | Certified index 1 on Page's torus-invariant trace-free sector by the 2D projecti | 2026-11-11 `9123af52c5` |
| PAGE-SAT: Killing saturation of the 2n Lambda TT level: level dimension vs Killing-built s<br>↳ amended: N1 vacuous on products (lead bar error); replacement null N1 `d8608c9614`<br>⚠ disclosed slip: N1 sealed with a tuple that still commutes on products (fields of different factors always commute)  | 🔴 FAILED<br>🟢 C-L 🟢 C-S 🟢 C-D 🔴 N1 🟢 N1b 🟢 N2 🟢 N3 🟢 N4 🟢 N5 🟢 P1 🟢 P2 🟢 P3 🟢 P4 🟢 P5 🟢 P6 🟢 P7 🟢 INSTR | Sealed scorer OVERALL FAILED on one item only: N1 (lead bar error: the null was  | 2026-11-28 `3f5f227ff8` |

9 HOLD · 11 FAILED · 0 VOID. Every row was sealed; PAGE-B8-P1 was sealed after its launch and PAGE-L3's programs were hashed after its run (notes below). FAILED rows are results, not deletions.

Amendments sealed under their own ledger ids (listed by the same tool; they carry no verdict of their own): PAGE-B3-C-amend1 `8111853fa4` (of PAGE-B3-C); PAGE-B3-C-amend1-raw `6e8ce65dc6` (of PAGE-B3-C); PAGE-B3-C-amend2 `cd150dddba` (of PAGE-B3-C); PAGE-B6-K8-amend `f53329aca2` (of PAGE-B6-K8).

## Notes added by hand (not from the ledger)

The rows above are the ledger's own words, written when each test was sealed and scored, in lab shorthand. Read them with these notes.

- **Words.** "Lead" is the seat of the lab that writes and scores the bars; "lead bar error" means the error was in how we wrote the test, not in the result. CLW is the Chen-LeBrun-Weber metric; BO is Biquard-Ozuch; "mu = 6" is the level 8 Lambda of the Lichnerowicz Laplacian (mu is the eigenvalue of the Laplacian minus 2 Lambda, in units of Lambda).
- **PAGE-B4-N.** The sealed label says "first all-sector numerical count". The word "first" is withdrawn: Liu's numerical count (Zenodo 23598158) is earlier. The result of the test stands.
- **PAGE-B3c-M.** The sealed label says "locate Young's error". Who introduced which of the two slips is undetermined (paper, Section 6); Young's paper was not opened.
- **PAGE-B3-C.** FAILED on our bar error (a containment condition written the wrong way round). The certified enclosures it measured are correct and are used only as consistency checks.
- **PAGE-B8-P1.** Sealed late: the first attempt to seal the bar was refused by the bar lint, the seat was launched anyway, and the seal was made afterwards. Its verdict is kept as scored; treat it as weaker than a test sealed before launch.
- **PAGE-L3.** A second, two-dimensional method applied to the torus-invariant sector of the Page metric; listed because it supports the corollary on the Li-Sun index (paper, Section 5.4). Its programs and result files are not in this package. Its instrument scripts were hashed after the runs and its scorer was written after the data (found by its referee, disclosed); the referee re-computed the key step independently and the verdict stands.
- **PAGE-B6-K8.** The bar's text had dropped a Hodge star from the formula; scoring used the starred object, as recorded in the amendment.
- **PAGE-B6-D1, PAGE-B6-D1b.** These two concern the Chen-LeBrun-Weber metric (run on a numerical approximation of it) and are listed because they belong to the same search for symmetry-built modes; nothing in this package rests on them.
- **Not in this table.** The exact-threshold re-run of the low-cell certificate and the blind second certificate (paper, Sections 4.1 and 4.3) were run after PAGE-B5-L was settled, as replications; they are not sealed tests of their own. Other sealed tests of the lab that carry the tag PAGE (a port to the Chen-LeBrun-Weber metric, the other tests of the two-dimensional certification method, mirror twins of the spectrum) belong to other work and are not listed here; the Chen-LeBrun-Weber tests are scored in the certified-chen-lebrun-weber release.
