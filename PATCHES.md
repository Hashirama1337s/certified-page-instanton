# PATCHES

Moki & Julio (AI-assisted) · version 1.0 (staged)

## In plain words

Most files in this package are byte-for-byte copies of the files our computations and seats produced. This page lists every copy that was changed, and how. There are four kinds of change. (1) **Path placeholders:** 27 text files named folders of the machine they ran on; each such folder name is replaced by a placeholder such as `<LAB>`. This is exactly reversible, and `python tools/check_pins.py` restores each file in memory and checks it against the hash of the original. (2) **Redactions:** 2 files had a short passage removed for privacy; this is not reversible, and the pin of such a file can be checked only against the lab copy. (3) **One edited document:** the proof note `proofs/KILLING-EIGENTENSORS.md` was cut and partly rewritten from a lab draft. (4) **Five programs corrected** after the release referee read them (listed below with the hash of the lab original); every other `.py` and `.sh` file is either byte-identical to the lab file or differs only by path placeholders. Sources stay untouched in the working folder: everything was copied, nothing moved or deleted.

## Programs

Apart from the five corrected programs of the next section, no program was changed by hand. The programs that carry placeholders (the lab run scripts `*.sh`, two referee programs, and the programs under `code/killing/gaps/`) name lab folders and will not run as shipped; they are records of the runs. The programs that `tools/replay.py` runs (`code/lowcells/`, `code/blind/`, `code/tail/`, without the `*.sh` scripts) carry no placeholder and, apart from the five corrected ones, are byte-identical to the lab files.

## Programs corrected for this release (referee round 1, 2026-11-28)

The release referee read the programs of the second (blind) certificate and of the tail and asked for the changes below. They are made in the shipped copies only; the lab files are untouched, and the lab outputs of the uncorrected programs are kept (`results/blind/lab-run/`, `certificates/blind/log_*.txt`, `certificates/tail/`). These five files are not pinned (`tools/pins.json`), because they no longer equal the lab files; `MANIFEST.sha256` covers the shipped bytes. Every change is marked in the file by a comment starting with RELEASE FIX.

| shipped file | sha256 of the lab original | sha256 as shipped | change |
|---|---|---|---|
| `code/blind/cert_cell.py` | `9315a0fb73f43198e1e0269ed31d80457020c2c5d2ea39ee906803488642efef` | `744c5ae9132630b7d1d492d6338e17d33e9e9524544a1898bbe965f5bab241f6` | per-cell enclosure floats rounded outward at the source |
| `code/blind/lehmann.py` | `49aff5a5bd5b71374af962faa3cebd2f68632f0eee3763afa94119c712825ad3` | `a88d92eb476bb29fb818f8bf2ad4e33eb89c3901bc7598c1ac8c37ce092c74e0` | quadrature error constant: exponent -2(nq-1) in place of -2 nq (the bound was a factor 9 too small); docstring corrected |
| `code/blind/make_json.py` | `fbd3c55e651b21575dd6342c017929be18efd0dc8c93bb8eaf3290cdb747e7eb` | `41a22fef84d601ab8e7c9532eeb9506bffce43d853df63888f316e47a73ee6f3` | no second outward step for the cell enclosures (now done at the source); the control file is still stepped |
| `code/blind/ric3.py` | `7ef35fed643df4989fe06730dceb6e8569d397032ace7670bd3041cb466a994a` | `d97e39ccb84060d32adedcb6c9d8933b3351a0e297df6b5ff0d5e546f669b05f` | slack factor (1 + 1e-9) in one float comparison; assertions that the verified panels tile (0, pi) without a gap |
| `code/tail/cert.py` | `467dca529d34252ef0e3e5b98f6517831005d345371bccf087f07e3478a30d5d` | `71d35dea98475baec96537813796f12eb882244d01447bcc1596b7a6765eab66` | the stored floats alpha_lower and c0_upper rounded outward |

**Why.** (1) `lehmann.py`: the Gauss-Legendre error bound used is Trefethen, SIAM Review 50 (2008), Theorem 4.5, eq. (4.14), stated for the (n+1)-point rule with rho^(-2n). The program uses nq = 40 nodes, so the exponent is -2(nq-1) = -78; the lab version had -80, which made the error bound a factor rho^2 = 9 too small. (2) `ric3.py`: one comparison of a certified lower bound with a float sum had no rounding margin (smallest relative margin measured by the referee: 0.0159); a factor (1 + 1e-9) is added. The verifier now also asserts that the verified segments tile each run without a gap and that the two runs meet, so that the panels cover all of (0, pi). (3) `cert_cell.py` wrote the per-cell enclosure floats rounded to nearest (so a file could show a point that does not contain the value); they are now rounded outward, and `make_json.py` no longer steps them a second time. (4) `tail/cert.py` stored `alpha_lower` and `c0_upper` rounded to nearest; they are now rounded outward. The printed bounds 0.535788318 and 8.698550677 were already rounded the safe way and do not change.

**Re-run.** The blind certificate was re-run from the shipped, corrected programs for all five cells and the control (`results/blind/`, logs in `certificates/blind/release-run/`). The certified balls of the one negative mode are unchanged to every printed digit (lower `[-1.62990091787298998 +/- 3.54e-18]`, upper `[-1.62990091787298998 +/- 4.09e-18]`), the new `results/blind/BL.json` is identical to the lab one up to line endings, and the printed window [-1.6299009178729902, -1.6299009178729897] contains the new balls. The coverage assertions pass in every cell. The tail was re-run with the corrected `cert.py` in the clean room (`tools/replay.py tail`, PASS); the shipped `certificates/tail/cert_out.json` is still the lab output, whose two stored floats are the nearest-rounded ones.

## An edited document

`proofs/KILLING-EIGENTENSORS.md` was made from the lab draft `release/paper-v2.md` (sha256 `fbdd1c80dae26d6bbd9a6b5a36783b5dbf7f525c17c0438612d9dcd58c3f7f77`) by a script. Removed: the title block and status lines of the draft (replaced by a new status block), a paragraph of the abstract and a bullet of the plain-words section about "mirror twins", rows 13 to 18 of the machine-check table and the two sentences of its disclosure paragraph that refer to them, six rows of the scorecard table (tests T1, T2, Q1, Q2, E1, S1), items 13 to 17 of "What is not shown", the whole of Section 10 (mirror twins), and sentences that pointed to it or to lab-internal files. Rewritten: the reproducibility section (now Section 10) and the closing section (now Section 11); one sentence on the date of the prior-art search; one sentence disclosing that a bar was sealed late; four absolute-value bars inside table rows escaped so that the tables render. Nothing in Sections 2 to 4 (conventions, statements, proofs) was changed.

## Path placeholders (text copies)

Applied in this order; restored in reverse order.

| id | placeholder | stands for |
|---|---|---|
| R1 | `<MEMCAP>` | the lab's memory-cap launcher (run scripts, usage lines, logs) (38 characters) |
| R2 | `<LAB-JSON>` | lab project root, JSON-escaped Windows form (15 characters) |
| R3 | `<LAB-WIN>` | lab project root, Windows form (13 characters) |
| R4 | `<LAB>` | lab project root, forward-slash form (13 characters) |
| R5 | `<LAB-SH>` | lab project root, shell form (13 characters) |
| R6 | `<lab>` | lab project root, lower-case form (13 characters) |
| R7 | `<TOOLS>` | the lab's tool folder (18 characters) |
| R8 | `<LEAN>` | the lab's Lean project folder (13 characters) |
| R9 | `<REPOS>` | the folder holding the lab's staged public repositories (24 characters) |
| R10 | `<LIVE>` | the lab's working drive folder (other projects) (8 characters) |

| File | Pinned | Original sha256 | Patched sha256 | Entries (count) |
|---|---|---|---|---|
| code/lowcells/run_all_exact.sh | yes | `17c6e00badc0c0b04f67f5f66d13d2372a7af06698d3748c502e997d1346ffd7` | `b00c8ed3c4ca03bc80a88982f0f43c201c7d10d9138fe6a3d858f3e53e9c611d` | R1 x1, R4 x1 |
| referees/code/tail/ref_indep.py | yes | `c60d6b1872447b39cea8f5c14eb47dcd628f8ff091cb29b5b0fd978a562f08f7` | `10db555234d3b02801714120ad1c7332a2e1a85b8137327e74f1202fd83c36fe` | R4 x1 |
| referees/code/tail/ref_tail_sound.py | yes | `c40a85c0667f315440d448cb25bc93a366ae7df108433565cc605da67698efd6` | `011edc4b60cc0d9bfb2ecae7d8d3a569768dc39b793168006cbc48d1a40420ed` | R4 x2 |
| code/blind/batch1.sh | yes | `247394d4b1412bf4ffd8d928d7d844c8212c1826357d793fb31571381982ce70` | `be496c84aea494ad0a552b872d8abb6f98e586847e24af480f9c2269bcc09236` | R1 x1, R4 x1 |
| code/blind/batchA.sh | yes | `aa7274c8b7f32b5d4bae03df64d0fde9d2beab09e92c97859cf2c2086b952f6f` | `f249fb55b82b9121b2f5364757eda6e0a5f209e86ebc6359dc6d53649c2a8462` | R1 x1, R4 x1 |
| code/blind/batchB.sh | yes | `a8100b039dbf53e1330e20e22a67185ebc265e60fca73053a934d8fa5a5b7b66` | `5c10210116eee3b659da3f5dfd4a5e8eeaa9684849e5057937da5c9cf6599973` | R1 x1, R4 x1 |
| code/blind/batchC.sh | yes | `a576a5d25a7d21df12a04e1c088b7497b1b97e31d6f3c3af1017a0d09fdec9fa` | `c849a2d30b1889572ea3c668b546eee8ed2215653da932ede6182caaf774e071` | R1 x1, R4 x1 |
| code/blind/ctl_ric.sh | yes | `c7154da8371949c1f87c11e56953befb9d23698960117ab86bac723ff8499d8a` | `ed03922a2625b290abcf89f316eaa2c1b1bc30d3281c299ddd402cae6362863b` | R1 x1, R4 x1 |
| code/blind/prepall.sh | yes | `18a010484426188996c53616c59f47548b79f224b08a2198adf086eee01950d0` | `c71de3dcfc99859efc3d5b61d2cca8b89c1d5efda7e70e914cd6ae416005ff41` | R1 x1, R4 x1 |
| code/blind/runcells.sh | yes | `27b528c5187ab38e78d9cf5394f65d05c149350785149acb46e771f22ac44ae1` | `a0e5efe8c65b6e2a07b3627b299b1c9f05da7d22f02a061f37831351718a5a27` | R1 x1, R4 x1 |
| referees/REFEREE-RELEASE-1.md | yes | `293469ccf1457492fe228001bb333530a0ff9c08c66c981e71f2d607f4474491` | `1e1425eaa5c238a0c608ca3161fec3a335359279dd109bf69007a829e998a932` | R4 x1 |
| bars/BAR-N.md | yes | `92ca97b53155a0416775d54d6007c7f0ba02e23e0c44c043bdc3351094ea6c49` | `19ad79e64b7ee6d3970e771a44ce2e35206342e77f1df3c64f96b704f3d21ad4` | R4 x1 |
| bars/BAR-C.md | yes | `037c712e6cb6419ae15779bf3ea1b72f9a7a6da2c3e096f5a9eefda5f2079cdf` | `b103176611f7655d2ae3a879ce85736401716b290b0b9fa7b3d2dac8c9d458be` | R4 x3 |
| bars/BAR-Y.md | yes | `84d79fcbfa895d0adfa861727b98363ce64dd8ae1765ca905c3f58167fe72582` | `f3ba7aa28cdea7e6b1006b94995b5fbbbe80035d8afd6950d070200bfcee137d` | R4 x2 |
| code/killing/gaps/gap1_check.py | yes | `3a3bf6f1c00acc6a1d0dfc07db697b79a978545920fc54effd1dbfc18252b743` | `2b97953da6beede1356cdfbd62c5c35a61bf22034118dc45ed278e4be9614864` | R4 x1 |
| code/killing/gaps/gap2_compare.py | yes | `08a732afb64b6a4700b0a643328b3082f46b6203c49fa61ec21419ebcb04a9c9` | `89468489c3880dd29e78dd4c34ca9552667d2d37a5f91813a882419cf03e3cab` | R4 x2 |
| code/killing/gaps/gap2_page.py | yes | `d7eeb8dab9388786142d8e493c370cab4f48bd53290313cc866c144ac5f04d55` | `d4dd3b89b8b8b0a1c4b82dac967d7e0703ccd9454609c43c00df13ea06f7dabc` | R4 x2 |
| code/killing/gaps/seatP_copy/cell.py | yes | `5e2d6058fd96177b2c3127ec15e5705c7181f90c9c58d699f5bd0ba9429f25d7` | `682a9f51d28c1b630e790aefb45a96692987aaa0eb534829c99a04a7ed3a2b4b` | R4 x1 |
| code/killing/gaps/seatP_copy/natsearch.py | yes | `800554c2547b5ca0cee3dfd69dffa46ceaa45ddf5a4672a31b168e328a9196cf` | `213f9a556033be98df58a51a670fb28007cf2024570c6e94e93813a226231eb4` | R4 x1 |
| code/killing/gaps/seatP_copy/pipe.py | yes | `153323cb124effd792a8c4e935957f9b8fb0757fe5fa25bc81708811594f962a` | `16e2f3d1b21e5a49ed6d324d570f5ab88ecf257b5c901eb963dc3b57a4c91228` | R4 x1 |
| bars/BAR-SAT.md | yes | `eb44d32f5370ee0466758ac44e2bdbf64f9bec4765316a3324e56ca525b34f71` | `42d4ec4e7c4910eca1e840a88e23e012be60d235139ab34763fab9110e907abd` | R4 x5, R10 x1 |
| bars/BAR-SAT-amend1.md | yes | `864619cf4171192d5c1da06d4b94c1dee2686624b94d8b1fc2dc0dce98476df5` | `72c25a16fb01122492c73f440ab5d3dad825a10c7e61004bc2434c47dc6da660` | R4 x3 |
| proofs/PROOF-SAT.md | yes | `9411923f14f40ffb7c38fcee806767f1b0cd4bc0747b77ea073b4f11e630f755` | `d9d9db9006bf71908cfbc8a9581301130175396661d9e3ee005c8aadc1777099` | R8 x1 |
| referees/REFEREE-SAT-1.md | yes | `d555450bfa42a0b1a71ca6fb18fe0345d8e30ad6c47edebb05edf557e74e8b3a` | `4545f0c48c6228adfc91a4a579b06fb06e6c71d3f9f61eab568ca0f080103318` | R4 x2 |
| referees/BLIND-SAT-1.md | yes | `7ae18acd723e15c6647af509ec0734207797dbebc11f2d041cd0bfed923460d8` | `582742fcdab722f55e93f03eb4776187001658409b9ca0c9cdf668ac53f6eaa2` | R4 x1 |
| lean/SatLevel2.lean | yes | `acb2a603bbdccfe1705c5d1225b5d762f81901e84efa49b4d58ae4f5170633e7` | `6081dc25b06e824451b278c487412b77db02a1bfedbc0d46bf85b1559b019ba9` | R4 x1 |
| bars/BAR-L3.md | yes | `23c0c08435675ede9e9d26e637037a8ca3067216d9ea5c7389b36f5576510afe` | `ae82884ed633396025ab524c54277d9fde3e8a750eaef064d33629d93b526114` | R4 x2 |

## Redacted (irreversible)

Personal details are not encoded anywhere; they were removed, and the removed text cannot be recovered from this package. `tools/check_pins.py` reports these files as REDACTED: their pins are the hashes of the lab copies.

| File | What was removed | How | Lab-original sha256 | sha256 as shipped |
|---|---|---|---|---|
| referees/RESULT-BL.md | the name of a folder of the working machine, inside one sentence of the disclosure paragraph | replaced by "[a folder of the working machine; name removed]" | `549c978264b29d8e2cca3b8ae172fc3428ef11174b670adb8e8130763c2cfb5a` | `c5724f880469f19003210d77d87f31883d80ed417be8d23cd6ff7d20a58940fb` |
| referees/RESULT-M.md | the lab owner's first name, in one sentence of the last section | replaced by "[name removed]" | `856883aea77e5dffc0002aafa3f4d25f59b789e5db745023871399246e6e4041` | `138555c442c4d7db13728f4b7ea17589ebfd98e376e73ad8a89503b8669efee9` |

## Plain-text copies of pickled data

Seventeen pickled data files that the replays read (or, in two cases, sit next to those) are also shipped as JSON in `code/lowcells/json/`, `code/tail/json/` and `code/blind/cells/json/`. They are new files, written by `tools/pkljson.py export`, which checks that each JSON file decodes to an object equal to its pickle (same types, same integers, floats and arrays bit for bit). The pickles themselves are unchanged lab files and stay pinned. `tools/replay.py` reads the JSON form by default and then loads no shipped pickle; the S^2 x S^2 control, which needs `code/blind/cells/tri2_j0_qNone_m0.pkl` (symbolic data with no JSON form), is opt-in (`--with-s2s2-control`).


## Numbers printed differently from a lab note

The lab notes `proofs/PROOF-PAGE.md` and `referees/RESULT-T.md` print two certified lower bounds of the tail rounded to nearest (3.0398 and 12.4352). The stored values are 3.03979... and 12.43517...; `paper.md` prints them rounded down (3.0397, 12.4351), as a lower bound must be. `proofs/PROOF-PAGE.md` (lines 270 to 271) also prints six more certified lower bounds rounded to nearest, some of them upward: 1.770, 13.90, 22.39, 3.485, 14.18, 32.88; `paper.md` quotes only the smallest, as 1.7698, rounded down. Only the sign of these bounds enters the proof. The lab notes are shipped unchanged.

## Erratum note for the lab proof note (2026-11-28)

`proofs/PROOF-PAGE.md` is shipped byte-identical to the lab file. The release referee listed lines in it that are stale or imprecise. They are not edited; they are corrected here and in `paper.md`, Section 4.4, item 6.

| line | as written | correction |
|---|---|---|
| 3 | "Status: PROOF DRAFT" | written before the blind certificate returned and before the release referee round; the status is the one in `paper.md`, Section 1 |
| 22 | "For j >= 3/2 (infinitely many cells) one closed-form inequality" | for j >= 4 one closed-form inequality; j = 3/2 to 7/2 cell by cell |
| 263 | "These nulls fail at the first leaf" | they fail on the first leaf examined, after bisection to depth 34 next to pi/2 |
| 306 | "blind certificate v10 pending" | stale: it returned and agrees |
| 349 to 352 | "PENDING" | stale, same reason |
| 268 to 271 | lower bounds rounded to nearest | see the rounding note above |

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
