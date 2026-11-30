# FILELIST

Moki & Julio (AI-assisted) · version 1.0 (staged)

## In plain words

Every file in this package: what it is for, where it came from in the working folder of the lab (paths relative to the project folder), and whether it was changed on the way ("yes": see PATCHES.md), copied byte for byte ("no"), or written or assembled for this release ("new"). `MANIFEST.sha256` holds the checksum of every file listed here.

398 files listed here (329 copied from the working folder, 69 new), plus `MANIFEST.sha256` itself.

Folders: `paper.md`, `README.md` and `SCORECARD.md` are the documents to read. `proofs/` holds the proof notes, `referees/` the reports of the checking seats and their programs, `bars/` the sealed tests (each written and hashed before its run) with their scoring scripts, `code/` the programs, `certificates/` the outputs of the certificate runs, `results/` the scored result files, `lean/` four Lean 4 files (two checks and their controls that must fail), `figures/` the figures and their script, `notes/` the prior-art summary, `tools/` the checking tools.

| file | purpose | source | changed |
|---|---|---|---|
| `.gitattributes` | keeps line endings byte-exact so that the checksums stay valid | earlier release | new |
| `.zenodo.json` | archive metadata (no DOI yet) | written for this release | new |
| `CITATION.cff` | citation metadata | written for this release | new |
| `FILELIST.md` | this list | written for this release | new |
| `LICENSE` | CC BY 4.0, for everything that is not code | earlier release | new |
| `LICENSE-CODE` | MIT, for the code | earlier release, list of covered files adapted | new |
| `PATCHES.md` | every change made to a copied file | written for this release | new |
| `README.md` | the front page: plain-words guide, results with status words, fairness, limits, open doors | written for this release | new |
| `SCORECARD.md` | every sealed test behind this package, generated from the lab ledger, with notes added by hand | lab ledger, through the lab's scorecard tool | new |
| `SCORECARD.svg` | the same scorecard as an image | lab ledger, through the lab's scorecard tool | new |
| `bars/AMENDMENT-C-format1.md` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/AMENDMENT-C-format1.md` | no |
| `bars/AMENDMENT-C-format2.md` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/AMENDMENT-C-format2.md` | no |
| `bars/AMENDMENT-K8a.md` | amendment of BAR-K8 (the dropped Hodge star) | `vectors/v13_clw/AMENDMENT-K8a.md` | no |
| `bars/BAR-C.md` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/BAR-C.md` | yes (path placeholders) |
| `bars/BAR-C1.md` | sealed bar (hidden-symmetry family) | `vectors/v14_hidden/BAR-C1.md` | no |
| `bars/BAR-D1.md` | sealed bar (a Weyl scalar of the Chen-LeBrun-Weber negative modes) | `vectors/v13_clw/BAR-D1.md` | no |
| `bars/BAR-D1b.md` | sealed bar (the same at higher resolution) | `vectors/v13_clw/BAR-D1b.md` | no |
| `bars/BAR-H5.md` | sealed bar (hidden-symmetry family) | `vectors/v14_hidden/BAR-H5.md` | no |
| `bars/BAR-K.md` | sealed bar (hidden-symmetry hunt) | `vectors/v7_symmetry/BAR-K.md` | no |
| `bars/BAR-K8.md` | sealed bar (the 8 Lambda pair of the Chen-LeBrun-Weber metric) | `vectors/v13_clw/BAR-K8.md` | no |
| `bars/BAR-L.md` | sealed bar (low cells) | `vectors/v9_lowcells/BAR-L.md` | no |
| `bars/BAR-L3.md` | sealed bar (index of the torus-invariant sector by a second, two-dimensional method; its programs are not shipped) | `team2/BAR-L3.md` | yes (path placeholders) |
| `bars/BAR-M.md` | sealed bar (master equation) | `vectors/v6_master/BAR-M.md` | no |
| `bars/BAR-N.md` | sealed bar (numerical all-sector count) | `vectors/v5_allsectors/BAR-N.md` | yes (path placeholders) |
| `bars/BAR-P1.md` | sealed bar (partner modes) | `vectors/v15_partners/BAR-P1.md` | no |
| `bars/BAR-P2.md` | sealed bar (partner modes) | `vectors/v15_partners/BAR-P2.md` | no |
| `bars/BAR-P3.md` | sealed bar (partner modes) | `vectors/v15_partners/BAR-P3.md` | no |
| `bars/BAR-S6.md` | sealed bar (hidden-symmetry hunt) | `vectors/v7_symmetry/BAR-S6.md` | no |
| `bars/BAR-S7.md` | sealed bar (hidden-symmetry hunt) | `vectors/v7_symmetry/BAR-S7.md` | no |
| `bars/BAR-SAT-amend1.md` | sealed bar, amendment, scorer or seal record (saturation) | `vectors/v18_saturation/BAR-SAT-amend1.md` | yes (path placeholders) |
| `bars/BAR-SAT.md` | sealed bar, amendment, scorer or seal record (saturation) | `vectors/v18_saturation/BAR-SAT.md` | yes (path placeholders) |
| `bars/BAR-T.md` | sealed bar (tail) | `vectors/v8_tail/BAR-T.md` | no |
| `bars/BAR-T0.md` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/BAR-T0.md` | no |
| `bars/BAR-Y.md` | sealed bar (tension with the printed master equation) | `vectors/v4_tension/BAR-Y.md` | yes (path placeholders) |
| `bars/SEALS-SAT.txt` | sealed bar, amendment, scorer or seal record (saturation) | `vectors/v18_saturation/SEALS-SAT.txt` | no |
| `bars/TARGETS-C.md` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/TARGETS-C.md` | no |
| `bars/verdict_C.py` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/verdict_C.py` | no |
| `bars/verdict_L.py` | sealed scorer of BAR-L | `vectors/v9_lowcells/verdict_L.py` | no |
| `bars/verdict_N.py` | sealed scorer of BAR-N | `vectors/v5_allsectors/verdict_N.py` | no |
| `bars/verdict_T.py` | sealed scorer of BAR-T | `vectors/v8_tail/verdict_T.py` | no |
| `bars/verdict_T0.py` | sealed bar or scorer (cell (0,0) control) | `vectors/v3_control/verdict_T0.py` | no |
| `bars/verdict_Y.py` | sealed scorer of BAR-Y | `vectors/v4_tension/verdict_Y.py` | no |
| `bars/verdict_sat.py` | sealed bar, amendment, scorer or seal record (saturation) | `vectors/v18_saturation/verdict_sat.py` | no |
| `brand/doi.svg` | DOI badge (added after the Zenodo record was created) | earlier release, DOI changed | new |
| `brand/lab.svg` | badge | earlier release | new |
| `brand/licence.svg` | badge | earlier release | new |
| `certificates/blind/log_batch1_SUPERSEDED_oldbasis.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_batch1_SUPERSEDED_oldbasis.txt` | no |
| `certificates/blind/log_batchA_SUPERSEDED_slow.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_batchA_SUPERSEDED_slow.txt` | no |
| `certificates/blind/log_batchB_SUPERSEDED_slow.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_batchB_SUPERSEDED_slow.txt` | no |
| `certificates/blind/log_batchC.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_batchC.txt` | no |
| `certificates/blind/log_build_00.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_build_00.txt` | no |
| `certificates/blind/log_build_tri.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_build_tri.txt` | no |
| `certificates/blind/log_check_geom.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_check_geom.txt` | no |
| `certificates/blind/log_check_geom2.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_check_geom2.txt` | no |
| `certificates/blind/log_ctl_ric.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_ctl_ric.txt` | no |
| `certificates/blind/log_prec2.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_prec2.txt` | no |
| `certificates/blind/log_prep_00_SUPERSEDED_slow.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_prep_00_SUPERSEDED_slow.txt` | no |
| `certificates/blind/log_prepall.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_prepall.txt` | no |
| `certificates/blind/log_ric2_00_SUPERSEDED_lipschitz.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_ric2_00_SUPERSEDED_lipschitz.txt` | no |
| `certificates/blind/log_ric3_00.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_ric3_00.txt` | no |
| `certificates/blind/log_ric_00.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_ric_00.txt` | no |
| `certificates/blind/log_runcells.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_runcells.txt` | no |
| `certificates/blind/log_runcells_prepatch.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_runcells_prepatch.txt` | no |
| `certificates/blind/log_s2s2_cert.txt` | blind seat: run log | `vectors/v10_blindcert/seat/log_s2s2_cert.txt` | no |
| `certificates/blind/release-run/cert_cell_c00_scalar.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/blind/release-run/cert_cell_c00_tracefree.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/blind/release-run/cert_cell_c_10.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/blind/release-run/cert_cell_c_half_minus.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/blind/release-run/cert_cell_c_half_plus.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/blind/release-run/make_json.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/blind/release-run/s2s2_run.log` | second certificate: console log of the release re-run | release re-run of code/blind (2026-11-28) | new |
| `certificates/lowcells/S_0.5_-0.5_0.3_exact_3_10_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0.5_-0.5_0.3_exact_3_10_cert.json` | no |
| `certificates/lowcells/S_0.5_-0.5_0.3_exact_3_10_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0.5_-0.5_0.3_exact_3_10_cert.log` | no |
| `certificates/lowcells/S_0.5_0.5_0.3_exact_1_2_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0.5_0.5_0.3_exact_1_2_cert.json` | no |
| `certificates/lowcells/S_0.5_0.5_0.3_exact_1_2_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0.5_0.5_0.3_exact_1_2_cert.log` | no |
| `certificates/lowcells/S_0.5_0.5_0.3_exact_3_10_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0.5_0.5_0.3_exact_3_10_cert.json` | no |
| `certificates/lowcells/S_0.5_0.5_0.3_exact_3_10_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0.5_0.5_0.3_exact_3_10_cert.log` | no |
| `certificates/lowcells/S_0_0_-0.35_exact_-7_20_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0_0_-0.35_exact_-7_20_cert.json` | no |
| `certificates/lowcells/S_0_0_-0.35_exact_-7_20_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0_0_-0.35_exact_-7_20_cert.log` | no |
| `certificates/lowcells/S_0_0_-1.65_exact_-33_20_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0_0_-1.65_exact_-33_20_cert.json` | no |
| `certificates/lowcells/S_0_0_-1.65_exact_-33_20_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0_0_-1.65_exact_-33_20_cert.log` | no |
| `certificates/lowcells/S_0_0_0_exact_0_1_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0_0_0_exact_0_1_cert.json` | no |
| `certificates/lowcells/S_0_0_0_exact_0_1_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_0_0_0_exact_0_1_cert.log` | no |
| `certificates/lowcells/S_1_0_0.1_exact_1_10_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_1_0_0.1_exact_1_10_cert.json` | no |
| `certificates/lowcells/S_1_0_0.1_exact_1_10_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_1_0_0.1_exact_1_10_cert.log` | no |
| `certificates/lowcells/S_1_0_0.1_exact_1_4_cert.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_1_0_0.1_exact_1_4_cert.json` | no |
| `certificates/lowcells/S_1_0_0.1_exact_1_4_cert.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/S_1_0_0.1_exact_1_4_cert.log` | no |
| `certificates/lowcells/first-run/S_0.5_-0.5_0.3_cert.json` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0.5_-0.5_0.3_cert.json` | no |
| `certificates/lowcells/first-run/S_0.5_-0.5_0.3_cert.log` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0.5_-0.5_0.3_cert.log` | no |
| `certificates/lowcells/first-run/S_0.5_0.5_0.3_cert.json` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0.5_0.5_0.3_cert.json` | no |
| `certificates/lowcells/first-run/S_0.5_0.5_0.3_cert.log` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0.5_0.5_0.3_cert.log` | no |
| `certificates/lowcells/first-run/S_0_0_-0.35_cert.json` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0_0_-0.35_cert.json` | no |
| `certificates/lowcells/first-run/S_0_0_-0.35_cert.log` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0_0_-0.35_cert.log` | no |
| `certificates/lowcells/first-run/S_0_0_-1.65_cert.json` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0_0_-1.65_cert.json` | no |
| `certificates/lowcells/first-run/S_0_0_-1.65_cert.log` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0_0_-1.65_cert.log` | no |
| `certificates/lowcells/first-run/S_0_0_0_cert.json` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0_0_0_cert.json` | no |
| `certificates/lowcells/first-run/S_0_0_0_cert.log` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_0_0_0_cert.log` | no |
| `certificates/lowcells/first-run/S_1_0_0.1_cert.json` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_1_0_0.1_cert.json` | no |
| `certificates/lowcells/first-run/S_1_0_0.1_cert.log` | output of the first run (binary-float thresholds; superseded by the exact run) | `vectors/v9_lowcells/seat/S_1_0_0.1_cert.log` | no |
| `certificates/lowcells/rq_x.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/rq_x.log` | no |
| `certificates/lowcells/rr_exact.json` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/rr_exact.json` | no |
| `certificates/lowcells/run_all_exact.log` | output of the exact-threshold run (verdict log or JSON) | `vectors/v11_proof/seat/logs_v11/run_all_exact.log` | no |
| `certificates/tail/cert.log` | output of the tail certificate run | `vectors/v8_tail/seat/cert.log` | no |
| `certificates/tail/cert_out.json` | output of the tail certificate run | `vectors/v8_tail/seat/cert_out.json` | no |
| `certificates/tail/cert_out_probe_j0.5.json` | output of the tail certificate run | `vectors/v8_tail/seat/cert_out_probe_j0.5.json` | no |
| `certificates/tail/cert_probe_j0.5.log` | output of the tail certificate run | `vectors/v8_tail/seat/cert_probe_j0.5.log` | no |
| `certificates/tail/cert_run.out` | output of the tail certificate run | `vectors/v8_tail/seat/cert_run.out` | no |
| `certificates/tail/verdict_run.log` | output of the tail certificate run | `vectors/v8_tail/seat/verdict_run.log` | no |
| `code/README.md` | how to re-run the computer-assisted parts; what each program is | written for this release | new |
| `code/blind/batch1.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/batch1.sh` | yes (path placeholders) |
| `code/blind/batchA.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/batchA.sh` | yes (path placeholders) |
| `code/blind/batchB.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/batchB.sh` | yes (path placeholders) |
| `code/blind/batchC.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/batchC.sh` | yes (path placeholders) |
| `code/blind/cellbuild.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/cellbuild.py` | no |
| `code/blind/cellbuild_slow.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/cellbuild_slow.py` | no |
| `code/blind/cells/json/prep_tri2_S2S2.json` | plain-text (JSON) form of `code/blind/cells/prep_tri2_S2S2.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_tri_j0_qNone_m0_S2S2.json` | plain-text (JSON) form of `code/blind/cells/prep_tri_j0_qNone_m0_S2S2.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j0_q0_m0_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j0_q0_m0_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j0_q0_m0_s_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j0_q0_m0_s_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j1_2_q1_2_m1_2_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j1_2_q1_2_m1_2_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j1_2_q1_2_mm1_2_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j1_2_q1_2_mm1_2_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j1_2_qm1_2_m1_2_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j1_2_qm1_2_m1_2_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j1_q0_m0_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j1_q0_m0_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/json/prep_u1_j1_q0_m1_Page.json` | plain-text (JSON) form of `code/blind/cells/prep_u1_j1_q0_m1_Page.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/blind/cells/prep_tri2_S2S2.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_tri2_S2S2.pkl` | no |
| `code/blind/cells/prep_tri_j0_qNone_m0_S2S2.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_tri_j0_qNone_m0_S2S2.pkl` | no |
| `code/blind/cells/prep_u1_j0_q0_m0_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j0_q0_m0_Page.pkl` | no |
| `code/blind/cells/prep_u1_j0_q0_m0_s_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j0_q0_m0_s_Page.pkl` | no |
| `code/blind/cells/prep_u1_j1_2_q1_2_m1_2_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j1_2_q1_2_m1_2_Page.pkl` | no |
| `code/blind/cells/prep_u1_j1_2_q1_2_mm1_2_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j1_2_q1_2_mm1_2_Page.pkl` | no |
| `code/blind/cells/prep_u1_j1_2_qm1_2_m1_2_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j1_2_qm1_2_m1_2_Page.pkl` | no |
| `code/blind/cells/prep_u1_j1_q0_m0_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j1_q0_m0_Page.pkl` | no |
| `code/blind/cells/prep_u1_j1_q0_m1_Page.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/prep_u1_j1_q0_m1_Page.pkl` | no |
| `code/blind/cells/riem_tri.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/riem_tri.pkl` | no |
| `code/blind/cells/riem_u1.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/riem_u1.pkl` | no |
| `code/blind/cells/tri2_j0_qNone_m0.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/tri2_j0_qNone_m0.pkl` | no |
| `code/blind/cells/tri_j0_qNone_m0.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/tri_j0_qNone_m0.pkl` | no |
| `code/blind/cells/u1_j0_q0_m0.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j0_q0_m0.pkl` | no |
| `code/blind/cells/u1_j0_q0_m0_s.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j0_q0_m0_s.pkl` | no |
| `code/blind/cells/u1_j1_2_q1_2_m1_2.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j1_2_q1_2_m1_2.pkl` | no |
| `code/blind/cells/u1_j1_2_q1_2_mm1_2.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j1_2_q1_2_mm1_2.pkl` | no |
| `code/blind/cells/u1_j1_2_qm1_2_m1_2.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j1_2_qm1_2_m1_2.pkl` | no |
| `code/blind/cells/u1_j1_q0_m0.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j1_q0_m0.pkl` | no |
| `code/blind/cells/u1_j1_q0_m1.pkl` | blind seat: exact cell operator data (pickled) read by the certificate | `vectors/v10_blindcert/seat/cells/u1_j1_q0_m1.pkl` | no |
| `code/blind/cellsym.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/cellsym.py` | no |
| `code/blind/cert_cell.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/cert_cell.py` | yes (program corrected for this release) |
| `code/blind/check_geom.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/check_geom.py` | no |
| `code/blind/cmpfast.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/cmpfast.py` | no |
| `code/blind/ctl_ric.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/ctl_ric.sh` | yes (path placeholders) |
| `code/blind/evalr.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/evalr.py` | no |
| `code/blind/explore.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/explore.py` | no |
| `code/blind/galf.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/galf.py` | no |
| `code/blind/lehmann.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/lehmann.py` | yes (program corrected for this release) |
| `code/blind/make_json.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/make_json.py` | yes (program corrected for this release) |
| `code/blind/metrics.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/metrics.py` | no |
| `code/blind/nu.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/nu.py` | no |
| `code/blind/patch_s2s2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/patch_s2s2.py` | no |
| `code/blind/patch_s2s2b.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/patch_s2s2b.py` | no |
| `code/blind/patch_s2s2c.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/patch_s2s2c.py` | no |
| `code/blind/prec2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/prec2.py` | no |
| `code/blind/prep.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/prep.py` | no |
| `code/blind/prep2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/prep2.py` | no |
| `code/blind/prep_s2s2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/prep_s2s2.py` | no |
| `code/blind/prepall.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/prepall.sh` | yes (path placeholders) |
| `code/blind/radial.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/radial.py` | no |
| `code/blind/ratfun.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/ratfun.py` | no |
| `code/blind/ric2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/ric2.py` | no |
| `code/blind/ric2_pre_s2s2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/ric2_pre_s2s2.py` | no |
| `code/blind/ric3.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/ric3.py` | yes (program corrected for this release) |
| `code/blind/ric3_pre_s2s2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/ric3_pre_s2s2.py` | no |
| `code/blind/riccati.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/riccati.py` | no |
| `code/blind/riccati_pre_s2s2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/riccati_pre_s2s2.py` | no |
| `code/blind/riccati_verify.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/riccati_verify.py` | no |
| `code/blind/runcells.sh` | blind seat: lab run script (as run) | `vectors/v10_blindcert/seat/runcells.sh` | yes (path placeholders) |
| `code/blind/s2s2_run.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/s2s2_run.py` | no |
| `code/blind/sweep.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/sweep.py` | no |
| `code/blind/sweep2.py` | blind second certificate: program of the blind seat | `vectors/v10_blindcert/seat/sweep2.py` | no |
| `code/killing/gaps/SHA256SUMS.txt` | hashes recorded by the seat | `release/gaps/SHA256SUMS.txt` | no |
| `code/killing/gaps/closed/closed_PAGE_1_H1.pkl` | closed-form 8 Lambda mode of the Page metric (pickled), input of gap2_compare.py | `vectors/v7_symmetry/seat/closed_PAGE_1_H1.pkl` | no |
| `code/killing/gaps/closed/closed_PAGE_1_P.pkl` | closed-form 8 Lambda mode of the Page metric (pickled), input of gap2_compare.py | `vectors/v7_symmetry/seat/closed_PAGE_1_P.pkl` | no |
| `code/killing/gaps/closed/closed_PAGE_2_H2.pkl` | closed-form 8 Lambda mode of the Page metric (pickled), input of gap2_compare.py | `vectors/v7_symmetry/seat/closed_PAGE_2_H2.pkl` | no |
| `code/killing/gaps/closed/closed_PAGE_2_P.pkl` | closed-form 8 Lambda mode of the Page metric (pickled), input of gap2_compare.py | `vectors/v7_symmetry/seat/closed_PAGE_2_P.pkl` | no |
| `code/killing/gaps/eng.py` | exact checks of Proposition G1 and of the 16-dimensional span on Page (as run) | `release/gaps/eng.py` | no |
| `code/killing/gaps/gap1_biax.json` | result of an exact check (as run) | `release/gaps/gap1_biax.json` | no |
| `code/killing/gaps/gap1_biax.log` | log of an exact check (as run) | `release/gaps/gap1_biax.log` | no |
| `code/killing/gaps/gap1_check.py` | exact checks of Proposition G1 and of the 16-dimensional span on Page (as run) | `release/gaps/gap1_check.py` | yes (path placeholders) |
| `code/killing/gaps/gap1_cp2.json` | result of an exact check (as run) | `release/gaps/gap1_cp2.json` | no |
| `code/killing/gaps/gap1_cp2.log` | log of an exact check (as run) | `release/gaps/gap1_cp2.log` | no |
| `code/killing/gaps/gap1_ctrl_noneinstein.json` | result of an exact check (as run) | `release/gaps/gap1_ctrl_noneinstein.json` | no |
| `code/killing/gaps/gap1_ctrl_noneinstein.log` | log of an exact check (as run) | `release/gaps/gap1_ctrl_noneinstein.log` | no |
| `code/killing/gaps/gap1_kds.json` | result of an exact check (as run) | `release/gaps/gap1_kds.json` | no |
| `code/killing/gaps/gap1_kds.log` | log of an exact check (as run) | `release/gaps/gap1_kds.log` | no |
| `code/killing/gaps/gap1_s2s2.json` | result of an exact check (as run) | `release/gaps/gap1_s2s2.json` | no |
| `code/killing/gaps/gap1_s2s2.log` | log of an exact check (as run) | `release/gaps/gap1_s2s2.log` | no |
| `code/killing/gaps/gap2_QA.log` | log of an exact check (as run) | `release/gaps/gap2_QA.log` | no |
| `code/killing/gaps/gap2_QA.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_QA.pkl` | no |
| `code/killing/gaps/gap2_QB.log` | log of an exact check (as run) | `release/gaps/gap2_QB.log` | no |
| `code/killing/gaps/gap2_QB.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_QB.pkl` | no |
| `code/killing/gaps/gap2_S0.log` | log of an exact check (as run) | `release/gaps/gap2_S0.log` | no |
| `code/killing/gaps/gap2_S0.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_S0.pkl` | no |
| `code/killing/gaps/gap2_S0ctl.log` | log of an exact check (as run) | `release/gaps/gap2_S0ctl.log` | no |
| `code/killing/gaps/gap2_S0ctl.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_S0ctl.pkl` | no |
| `code/killing/gaps/gap2_TA.log` | log of an exact check (as run) | `release/gaps/gap2_TA.log` | no |
| `code/killing/gaps/gap2_TA.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_TA.pkl` | no |
| `code/killing/gaps/gap2_TB.log` | log of an exact check (as run) | `release/gaps/gap2_TB.log` | no |
| `code/killing/gaps/gap2_TB.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_TB.pkl` | no |
| `code/killing/gaps/gap2_TD.log` | log of an exact check (as run) | `release/gaps/gap2_TD.log` | no |
| `code/killing/gaps/gap2_TD.pkl` | intermediate exact data of the Page span check (pickled) | `release/gaps/gap2_TD.pkl` | no |
| `code/killing/gaps/gap2_compare.json` | result of an exact check (as run) | `release/gaps/gap2_compare.json` | no |
| `code/killing/gaps/gap2_compare.log` | log of an exact check (as run) | `release/gaps/gap2_compare.log` | no |
| `code/killing/gaps/gap2_compare.py` | exact checks of Proposition G1 and of the 16-dimensional span on Page (as run) | `release/gaps/gap2_compare.py` | yes (path placeholders) |
| `code/killing/gaps/gap2_page.py` | exact checks of Proposition G1 and of the 16-dimensional span on Page (as run) | `release/gaps/gap2_page.py` | yes (path placeholders) |
| `code/killing/gaps/mets.py` | exact checks of Proposition G1 and of the 16-dimensional span on Page (as run) | `release/gaps/mets.py` | no |
| `code/killing/gaps/seatP_copy/ORIGINAL_SHA256.txt` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/ORIGINAL_SHA256.txt` | no |
| `code/killing/gaps/seatP_copy/cand.py` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/cand.py` | no |
| `code/killing/gaps/seatP_copy/cell.py` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/cell.py` | yes (path placeholders) |
| `code/killing/gaps/seatP_copy/core.py` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/core.py` | no |
| `code/killing/gaps/seatP_copy/natsearch.py` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/natsearch.py` | yes (path placeholders) |
| `code/killing/gaps/seatP_copy/pipe.py` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/pipe.py` | yes (path placeholders) |
| `code/killing/gaps/seatP_copy/verify.py` | modules of the partner seat used by the Page span check | `release/gaps/seatP_copy/verify.py` | no |
| `code/lowcells/SHA256SUMS-v11.txt` | hashes recorded by the proof seat | `vectors/v11_proof/seat/SHA256SUMS-v11.txt` | no |
| `code/lowcells/SHA256SUMS.txt` | hashes recorded by the first seat | `vectors/v11_proof/seat/SHA256SUMS.txt` | no |
| `code/lowcells/S_0.5_-0.5_0.3.pkl` | stored certificate: the piecewise polynomial Riccati matrix S for one cell and threshold | `vectors/v11_proof/seat/S_0.5_-0.5_0.3.pkl` | no |
| `code/lowcells/S_0.5_0.5_0.3.pkl` | stored certificate: the piecewise polynomial Riccati matrix S for one cell and threshold | `vectors/v11_proof/seat/S_0.5_0.5_0.3.pkl` | no |
| `code/lowcells/S_0_0_-0.35.pkl` | stored certificate: the piecewise polynomial Riccati matrix S for one cell and threshold | `vectors/v11_proof/seat/S_0_0_-0.35.pkl` | no |
| `code/lowcells/S_0_0_-1.65.pkl` | stored certificate: the piecewise polynomial Riccati matrix S for one cell and threshold | `vectors/v11_proof/seat/S_0_0_-1.65.pkl` | no |
| `code/lowcells/S_0_0_0.pkl` | stored certificate: the piecewise polynomial Riccati matrix S for one cell and threshold | `vectors/v11_proof/seat/S_0_0_0.pkl` | no |
| `code/lowcells/S_1_0_0.1.pkl` | stored certificate: the piecewise polynomial Riccati matrix S for one cell and threshold | `vectors/v11_proof/seat/S_1_0_0.1.pkl` | no |
| `code/lowcells/assumptions.json` | the analytic inputs as the seat listed them | `vectors/v11_proof/seat/assumptions.json` | no |
| `code/lowcells/build.py` | builds the stored certificates S_*.pkl (construction only) | `vectors/v11_proof/seat/build.py` | no |
| `code/lowcells/cellop.py` | cell operator A(x): float and ball arithmetic (shared with the tail certificate) | `vectors/v11_proof/seat/cellop.py` | no |
| `code/lowcells/cert_core.py` | ball-arithmetic certifier: interval Cholesky on an adaptive cover, jump inertia | `vectors/v11_proof/seat/cert_core.py` | no |
| `code/lowcells/cert_exact.py` | driver with exact rational thresholds (the run the proof uses) | `vectors/v11_proof/seat/cert_exact.py` | no |
| `code/lowcells/cert_run.py` | driver of the first (binary-float threshold) run | `vectors/v11_proof/seat/cert_run.py` | no |
| `code/lowcells/chk_ghat.py` | instrument check: cancelled G/w against its definition | `vectors/v11_proof/seat/chk_ghat.py` | no |
| `code/lowcells/chk_mdm.py` | instrument check: mean-value Chebyshev evaluation | `vectors/v11_proof/seat/chk_mdm.py` | no |
| `code/lowcells/fl.py` | float cell form and Galerkin (construction only) | `vectors/v11_proof/seat/fl.py` | no |
| `code/lowcells/geom.py` | controlled frame engine (copied unedited by the seat) | `vectors/v11_proof/seat/geom.py` | no |
| `code/lowcells/halfdata.py` | per-half pieces of G/w with the bolt singularities cancelled | `vectors/v11_proof/seat/halfdata.py` | no |
| `code/lowcells/json/S_0.5_-0.5_0.3.json` | plain-text (JSON) form of `code/lowcells/S_0.5_-0.5_0.3.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/json/S_0.5_0.5_0.3.json` | plain-text (JSON) form of `code/lowcells/S_0.5_0.5_0.3.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/json/S_0_0_-0.35.json` | plain-text (JSON) form of `code/lowcells/S_0_0_-0.35.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/json/S_0_0_-1.65.json` | plain-text (JSON) form of `code/lowcells/S_0_0_-1.65.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/json/S_0_0_0.json` | plain-text (JSON) form of `code/lowcells/S_0_0_0.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/json/S_1_0_0.1.json` | plain-text (JSON) form of `code/lowcells/S_1_0_0.1.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/json/sym.json` | plain-text (JSON) form of `code/lowcells/sym.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/lowcells/make_L.py` | writes results/lowcells/L.json | `vectors/v11_proof/seat/make_L.py` | no |
| `code/lowcells/nuball.py` | certified ball for the root nu of the quartic | `vectors/v11_proof/seat/nuball.py` | no |
| `code/lowcells/ric.py` | float Riccati solver (construction only) | `vectors/v11_proof/seat/ric.py` | no |
| `code/lowcells/rq_x.py` | Lemma S: closed form and exact bounds of the Rayleigh quotient of x | `vectors/v11_proof/seat/rq_x.py` | no |
| `code/lowcells/rr.py` | rigorous Rayleigh-Ritz lower counts in cell (0,0) | `vectors/v11_proof/seat/rr.py` | no |
| `code/lowcells/rr_00.json` | Rayleigh-Ritz output of the first run | `vectors/v11_proof/seat/rr_00.json` | no |
| `code/lowcells/rr_exact.py` | Rayleigh-Ritz with exact rational thresholds | `vectors/v11_proof/seat/rr_exact.py` | no |
| `code/lowcells/run_all_exact.sh` | the lab run script of the exact-threshold run (as run; see code/README.md for the commands) | `vectors/v11_proof/seat/run_all_exact.sh` | yes (path placeholders) |
| `code/lowcells/s2_clean.py` | Pythagorean reduction of the S^2 x S^2 data | `vectors/v11_proof/seat/s2_clean.py` | no |
| `code/lowcells/s2_result.json` | S^2 x S^2 control result | `vectors/v11_proof/seat/s2_result.json` | no |
| `code/lowcells/s2_run.py` | S^2 x S^2 control run | `vectors/v11_proof/seat/s2_run.py` | no |
| `code/lowcells/s2s2.py` | symbolic data of the S^2 x S^2 control | `vectors/v11_proof/seat/s2s2.py` | no |
| `code/lowcells/s2s2_sym.pkl` | S^2 x S^2 symbolic data (raw) | `vectors/v11_proof/seat/s2s2_sym.pkl` | no |
| `code/lowcells/s2s2_sym_clean.pkl` | S^2 x S^2 symbolic data (reduced) | `vectors/v11_proof/seat/s2s2_sym_clean.pkl` | no |
| `code/lowcells/spec.py` | cell basis and float spectra (copied unedited by the seat) | `vectors/v11_proof/seat/spec.py` | no |
| `code/lowcells/sym.pkl` | exact frame data read by cellop.py (pickled sympy expressions) | `vectors/v11_proof/seat/sym.pkl` | no |
| `code/lowcells/sym.py` | exact frame data of the Page metric (writes sym.pkl) | `vectors/v11_proof/seat/sym.py` | no |
| `code/master/generic_M.py` | master equation: derivation, comparison and spectra (seat) | `vectors/v6_master/seat/generic_M.py` | no |
| `code/master/geom.py` | master equation: derivation, comparison and spectra (seat) | `vectors/v6_master/seat/geom.py` | no |
| `code/master/m4_M.py` | master equation: derivation, comparison and spectra (seat) | `vectors/v6_master/seat/m4_M.py` | no |
| `code/master/run_M.py` | master equation: derivation, comparison and spectra (seat) | `vectors/v6_master/seat/run_M.py` | no |
| `code/master/spectrum_M.py` | master equation: derivation, comparison and spectra (seat) | `vectors/v6_master/seat/spectrum_M.py` | no |
| `code/master/verify_M.py` | master equation: derivation, comparison and spectra (seat) | `vectors/v6_master/seat/verify_M.py` | no |
| `code/saturation/level_dim.py` | saturation: instrument (posthoc_* are unsealed explorations) | `vectors/v18_saturation/level_dim.py` | no |
| `code/saturation/null_n1b.py` | saturation: instrument (posthoc_* are unsealed explorations) | `vectors/v18_saturation/null_n1b.py` | no |
| `code/saturation/posthoc_kahler.py` | saturation: instrument (posthoc_* are unsealed explorations) | `vectors/v18_saturation/posthoc_kahler.py` | no |
| `code/saturation/posthoc_kahler2.py` | saturation: instrument (posthoc_* are unsealed explorations) | `vectors/v18_saturation/posthoc_kahler2.py` | no |
| `code/saturation/span_rank.py` | saturation: instrument (posthoc_* are unsealed explorations) | `vectors/v18_saturation/span_rank.py` | no |
| `code/tail/SHA256SUMS.txt` | hashes recorded by the seat | `vectors/v8_tail/seat/SHA256SUMS.txt` | no |
| `code/tail/cellop.py` | cell operator (same file as in code/lowcells) | `vectors/v8_tail/seat/cellop.py` | no |
| `code/tail/cert.py` | tail certificate: interval Cholesky for all 81 cells with j <= 4 and the tail constants | `vectors/v8_tail/seat/cert.py` | yes (program corrected for this release) |
| `code/tail/check1.py` | instrument controls | `vectors/v8_tail/seat/check1.py` | no |
| `code/tail/explore.py` | exploration script of the seat | `vectors/v8_tail/seat/explore.py` | no |
| `code/tail/geom.py` | frame engine | `vectors/v8_tail/seat/geom.py` | no |
| `code/tail/json/sym.json` | plain-text (JSON) form of `code/tail/sym.pkl`, read by tools/replay.py by default | written by tools/pkljson.py from the pickle; checked equal on decoding | new |
| `code/tail/make_T.py` | writes results/tail/T.json | `vectors/v8_tail/seat/make_T.py` | no |
| `code/tail/nuball.py` | certified ball for nu | `vectors/v8_tail/seat/nuball.py` | no |
| `code/tail/spec.py` | cell basis and float spectra | `vectors/v8_tail/seat/spec.py` | no |
| `code/tail/sym.pkl` | exact frame data (pickled) | `vectors/v8_tail/seat/sym.pkl` | no |
| `code/tail/sym.py` | exact frame data | `vectors/v8_tail/seat/sym.py` | no |
| `code/tail/tailconst.py` | closed-form tail constants | `vectors/v8_tail/seat/tailconst.py` | no |
| `figures/CAPTIONS.md` | captions, alt texts and the source file of every plotted number | written for this release | new |
| `figures/literature_values.json` | three values printed by other authors, shown in figure 2, with sources | written for this release | new |
| `figures/make_figures.py` | draws the three figures from shipped files | written for this release | new |
| `figures/one-way-down.svg` | figure 1 | written for this release | new |
| `figures/saturation.svg` | figure 3 | written for this release | new |
| `figures/two-edits.svg` | figure 2 | written for this release | new |
| `lean/PageArith.lean` | Lean 4 check of the finite arithmetic steps of Theorem 1 (lab check id a194e46997, PASS) | `lean project: k3lean/PageArith.lean` | no |
| `lean/PageArithTeeth.lean` | Lean control that must fail (lab check id 578bbc3442, FAIL) | `lean project: k3lean/PageArithTeeth.lean` | no |
| `lean/SatLevel2.lean` | Lean 4 check of the Diophantine selection steps (saturation) | `lean project: k3lean/SatLevel2.lean` | yes (path placeholders) |
| `lean/SatLevel2Teeth.lean` | Lean control that must fail | `lean project: k3lean/SatLevel2Teeth.lean` | no |
| `notes/PRIOR-ART.md` | the prior-art search: what was found, what was opened, how the claims are worded | written for this release | new |
| `paper.md` | the technical write-up of every result | written for this release | new |
| `paper.pdf` | the paper typeset as a PDF (title page, maths, figures); made from the Markdown by tools/make_pdf.py | new | new |
| `proofs/KILLING-EIGENTENSORS.md` | statements and hand proofs for the symmetry-built eigentensors | release/paper-v2.md (lab draft of 2026-11-11), edited: see PATCHES.md | new |
| `proofs/PROOF-PAGE.md` | the lab proof note of the count (the paper follows it) | `vectors/v11_proof/PROOF-PAGE.md` | no |
| `proofs/PROOF-SAT-FIXES.md` | the referee's fixes to PROOF-SAT.md | written for this release | new |
| `proofs/PROOF-SAT.md` | the lab proof note on saturation, as written (read with proofs/PROOF-SAT-FIXES.md) | `vectors/v18_saturation/PROOF-SAT.md` | yes (path placeholders) |
| `proofs/README.md` | reading order and status of the proof notes | written for this release | new |
| `proofs/lab-notes/PROOF-H-FIXES.md` | lab proof note or its list of referee fixes (the consolidated text is proofs/KILLING-EIGENTENSORS.md) | `vectors/v14_hidden/PROOF-H-FIXES.md` | no |
| `proofs/lab-notes/PROOF-H.md` | lab proof note or its list of referee fixes (the consolidated text is proofs/KILLING-EIGENTENSORS.md) | `vectors/v14_hidden/PROOF-H.md` | no |
| `proofs/lab-notes/PROOF-K-FIXES.md` | lab proof note or its list of referee fixes (the consolidated text is proofs/KILLING-EIGENTENSORS.md) | `vectors/v14_hidden/PROOF-K-FIXES.md` | no |
| `proofs/lab-notes/PROOF-K.md` | lab proof note or its list of referee fixes (the consolidated text is proofs/KILLING-EIGENTENSORS.md) | `vectors/v14_hidden/PROOF-K.md` | no |
| `proofs/lab-notes/PROOF-P-FIXES.md` | lab proof note or its list of referee fixes (the consolidated text is proofs/KILLING-EIGENTENSORS.md) | `vectors/v15_partners/PROOF-P-FIXES.md` | no |
| `proofs/lab-notes/PROOF-P.md` | lab proof note or its list of referee fixes (the consolidated text is proofs/KILLING-EIGENTENSORS.md) | `vectors/v15_partners/PROOF-P.md` | no |
| `referees/BLIND-SAT-1.md` | blind replication report (saturation) | `vectors/v18_saturation/BLIND-SAT-1.md` | yes (path placeholders) |
| `referees/LEAD-NOTES-M.md` | wording corrections that apply to RESULT-M.md | `vectors/v6_master/LEAD-NOTES-M.md` | no |
| `referees/README.md` | what each referee report judged, and what was closed afterwards | written for this release | new |
| `referees/REFEREE-H1.md` | hostile referee report (Killing eigentensors) | `vectors/v14_hidden/REFEREE-H1.md` | no |
| `referees/REFEREE-H2.md` | hostile referee report (Killing eigentensors) | `vectors/v14_hidden/REFEREE-H2.md` | no |
| `referees/REFEREE-K1.md` | hostile referee report (Killing eigentensors) | `vectors/v14_hidden/REFEREE-K1.md` | no |
| `referees/REFEREE-K2.md` | hostile referee report (Killing eigentensors) | `vectors/v14_hidden/REFEREE-K2.md` | no |
| `referees/REFEREE-L.md` | hostile referee report on the low-cell certificate | `vectors/v9_lowcells/REFEREE-L.md` | no |
| `referees/REFEREE-M.md` | hostile referee report on the master-equation diagnosis | `vectors/v6_master/REFEREE-M.md` | no |
| `referees/REFEREE-P1.md` | hostile referee report (Killing triples) | `vectors/v15_partners/REFEREE-P1.md` | no |
| `referees/REFEREE-P2.md` | hostile referee report (Killing triples) | `vectors/v15_partners/REFEREE-P2.md` | no |
| `referees/REFEREE-PROOF.md` | second hostile referee report, on the whole proof | `vectors/v11_proof/REFEREE-PROOF.md` | no |
| `referees/REFEREE-RELEASE-1.md` | release referee, round 1, on the staged package before the fixes | `release-2026-11/REFEREE-RELEASE-1.md` | yes (path placeholders) |
| `referees/REFEREE-SAT-1.md` | hostile referee report on PROOF-SAT | `vectors/v18_saturation/REFEREE-SAT-1.md` | yes (path placeholders) |
| `referees/REFEREE-T.md` | hostile referee report on the tail certificate | `vectors/v8_tail/REFEREE-T.md` | no |
| `referees/RESULT-BL.md` | the blind seat's report | `vectors/v10_blindcert/RESULT-BL.md` | yes (redacted) |
| `referees/RESULT-L.md` | the first seat's report on the low cells | `vectors/v9_lowcells/RESULT-L.md` | no |
| `referees/RESULT-M.md` | the seat's report on the master equation (read with LEAD-NOTES-M.md) | `vectors/v6_master/RESULT-M.md` | yes (redacted) |
| `referees/RESULT-T.md` | the seat's report on the tail | `vectors/v8_tail/RESULT-T.md` | no |
| `referees/code/lowcells/ind_0.5_0.5_0.3.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ind_0.5_0.5_0.3.log` | no |
| `referees/code/lowcells/ind_0_0_-1.62.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ind_0_0_-1.62.log` | no |
| `referees/code/lowcells/ind_0_0_-1.65.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ind_0_0_-1.65.log` | no |
| `referees/code/lowcells/ind_10_0.1.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ind_10_0.1.log` | no |
| `referees/code/lowcells/ind_1_0_0.22.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ind_1_0_0.22.log` | no |
| `referees/code/lowcells/ref_indep_10.py` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ref_indep_10.py` | no |
| `referees/code/lowcells/ref_struct.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ref_struct.log` | no |
| `referees/code/lowcells/ref_struct.py` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ref_struct.py` | no |
| `referees/code/lowcells/ref_teeth.py` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ref_teeth.py` | no |
| `referees/code/lowcells/ref_teeth_N2.log` | the referee's own certificate code and logs | `vectors/v9_lowcells/referee/ref_teeth_N2.log` | no |
| `referees/code/master/check_R.log` | master equation: the referee's log | `vectors/v6_master/referee/check_R.log` | no |
| `referees/code/master/check_R.py` | master equation: the referee's independent derivation and solver | `vectors/v6_master/referee/check_R.py` | no |
| `referees/code/master/derive_R.py` | master equation: the referee's independent derivation and solver | `vectors/v6_master/referee/derive_R.py` | no |
| `referees/code/master/reduce_R.log` | master equation: the referee's log | `vectors/v6_master/referee/reduce_R.log` | no |
| `referees/code/master/reduce_R.py` | master equation: the referee's independent derivation and solver | `vectors/v6_master/referee/reduce_R.py` | no |
| `referees/code/master/solver_R.py` | master equation: the referee's independent derivation and solver | `vectors/v6_master/referee/solver_R.py` | no |
| `referees/code/master/spec_R.json` | master equation: the referee's spectra | `vectors/v6_master/referee/spec_R.json` | no |
| `referees/code/master/spec_R.log` | master equation: the referee's log | `vectors/v6_master/referee/spec_R.log` | no |
| `referees/code/master/spec_R.py` | master equation: the referee's independent derivation and solver | `vectors/v6_master/referee/spec_R.py` | no |
| `referees/code/proof/ref_lemmaS_einstein.log` | the proof referee's own checks | `vectors/v11_proof/referee/ref_lemmaS_einstein.log` | no |
| `referees/code/proof/ref_lemmaS_einstein.py` | the proof referee's own checks | `vectors/v11_proof/referee/ref_lemmaS_einstein.py` | no |
| `referees/code/proof/teeth_restart.log` | the proof referee's own checks | `vectors/v11_proof/referee/teeth_restart.log` | no |
| `referees/code/tail/ref_indep.py` | the referee's own code and logs | `vectors/v8_tail/referee/ref_indep.py` | yes (path placeholders) |
| `referees/code/tail/ref_tail_sound.log` | the referee's own code and logs | `vectors/v8_tail/referee/ref_tail_sound.log` | no |
| `referees/code/tail/ref_tail_sound.py` | the referee's own code and logs | `vectors/v8_tail/referee/ref_tail_sound.py` | yes (path placeholders) |
| `results/allsectors/N_A.json` | numerical all-sector count, seat A (not a proof) | `vectors/v5_allsectors/results/N_A.json` | no |
| `results/allsectors/N_B.json` | numerical all-sector count, seat B (not a proof) | `vectors/v5_allsectors/results/N_B.json` | no |
| `results/blind/BL.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/blind/cell_c00_scalar.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/blind/cell_c00_tracefree.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/blind/cell_c_10.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/blind/cell_c_half_minus.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/blind/cell_c_half_plus.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/blind/lab-run/BL.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/BL.json` | no |
| `results/blind/lab-run/cell_c00_scalar.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/cell_c00_scalar.json` | no |
| `results/blind/lab-run/cell_c00_tracefree.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/cell_c00_tracefree.json` | no |
| `results/blind/lab-run/cell_c_10.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/cell_c_10.json` | no |
| `results/blind/lab-run/cell_c_half_minus.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/cell_c_half_minus.json` | no |
| `results/blind/lab-run/cell_c_half_plus.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/cell_c_half_plus.json` | no |
| `results/blind/lab-run/s2s2_control.json` | blind seat: result file of the lab run (before the release fixes of the instrument; see PATCHES.md) | `vectors/v10_blindcert/results/s2s2_control.json` | no |
| `results/blind/s2s2_control.json` | second certificate: result file of the release re-run from the shipped (corrected) programs | release re-run of code/blind (2026-11-28) | new |
| `results/lowcells/L.json` | scored result of BAR-L | `vectors/v9_lowcells/results/L.json` | no |
| `results/master/derive_M.log` | master equation: seat log | `vectors/v6_master/seat/logs/derive_M.log` | no |
| `results/master/generic_M.log` | master equation: seat log | `vectors/v6_master/seat/logs/generic_M.log` | no |
| `results/master/m4_M.log` | master equation: seat log | `vectors/v6_master/seat/logs/m4_M.log` | no |
| `results/master/run_M.json` | master equation: seat result | `vectors/v6_master/seat/logs/run_M.json` | no |
| `results/master/run_M.log` | master equation: seat log | `vectors/v6_master/seat/logs/run_M.log` | no |
| `results/master/verify_M.log` | master equation: seat log | `vectors/v6_master/seat/logs/verify_M.log` | no |
| `results/saturation/controls_level.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/controls_level.json` | no |
| `results/saturation/controls_span.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/controls_span.json` | no |
| `results/saturation/level_result.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/level_result.json` | no |
| `results/saturation/null_n1b.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/null_n1b.json` | no |
| `results/saturation/posthoc_kahler.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/posthoc_kahler.json` | no |
| `results/saturation/posthoc_kahler2.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/posthoc_kahler2.json` | no |
| `results/saturation/span_result.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/span_result.json` | no |
| `results/saturation/verdict_sat.json` | saturation: result file (posthoc_* are unsealed explorations) | `vectors/v18_saturation/verdict_sat.json` | no |
| `results/tail/T.json` | scored result of BAR-T | `vectors/v8_tail/results/T.json` | no |
| `tools/canon.py` | canonical comparison of logs and JSON (release kit, unchanged; not used by replay.py) | lab release kit | new |
| `tools/check_numbers.py` | checks every printed number of the main results against the shipped result files | written for this release | new |
| `tools/check_pins.py` | verifies pins, path patches and the manifest (release kit, unchanged) | lab release kit | new |
| `tools/make_manifest.py` | writes MANIFEST.sha256 (release kit, unchanged) | lab release kit | new |
| `tools/make_pdf.py` | typesets the paper as paper.pdf (Markdown, KaTeX, print to PDF) | new | new |
| `tools/path_patch.json` | the placeholder table and the list of path-patched files | written for this release | new |
| `tools/pathpatch.py` | the reversible path substitution (the file shipped in our exact-channel-ceilings release) | earlier release | new |
| `tools/pins.json` | sha256 of the lab file behind every copied file | written for this release | new |
| `tools/pkljson.py` | plain-text (JSON) form of the pickled data files: export, rebuild, compare | written for this release | new |
| `tools/privacy_scan.txt` | report of the privacy scan run on this package | written for this release | new |
| `tools/replay.py` | re-runs the two certificates and the tail in a work folder and compares with the shipped outputs | written for this release | new |

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
