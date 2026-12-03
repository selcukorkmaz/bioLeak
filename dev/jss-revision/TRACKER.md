# JSS revision tracker

Source of truth for the revision (CLAUDE.md section 7; workflow in the
`jss-revision` skill). Every change made for the revision has a row here.

Reviewer reports: `paper/submission/comments.rtf` (Reviewers J, K, L).
Changes forced by the 2026-11 package fixes: `dev/paper-updates.md` (P items).

Status: `proposed` -> `agreed` -> `in progress` -> `done` -> `in letter`
Type: `package` / `replication` / `text` / `format`
Sections and pages refer to the submitted manuscript.

## Items

### Reviewer J

| ID | Reviewer's point (short) | Type | Proposed decision + reason | Action | Location | Status |
|---|---|---|---|---|---|---|
| J1 | Mention mlr3resampling (grouped + stratified fold assignment) alongside mlr3 | text | Accept: relevant prior software | Add mlr3resampling to related work | Sec 1 / 2.2 (p. 2) | in letter |
| J2 | Can an mlr3 interface be written, or is there a barrier? Discuss | text | Accept, discussion only: no technical barrier (a `LeakSplits` plan is explicit train/test indices, as `as_rsample()` already exports) | Short paragraph: feasible via a custom resampling; not in this version | Sec 3 or 8 | in letter |
| J3 | Align decimal points and parentheses in Tables 2-5 | format | Accept | `dcolumn`/`siunitx` alignment | Tables 2-5 | in letter |
| J4 | Sec 2.2: note that StratifiedGroupKFold (scikit-learn) and mlr3resampling support grouped fold assignment | text | Accept | One sentence + references | Sec 2.2 | in letter |
| J5 | Software references for Secs 2.1, 2.3-2.5; ideally a table of software x data structure / leakage type | text | Accept: compact table | Add one table (software x leakage type) | Sec 1 or 2 | in letter |
| J6 | p. 3 text runs off the right margin | format | Accept | Fix line break | p. 3 | in letter |
| J7 | Too much code output (pp. 9, 12, 14-17); more discussion between chunks; maybe print less | text + package | Accept: trim printed output to the lines discussed. 2026-11-27 (user): also change the package; the letter said print output was "kept unchanged" without a reason | Shorten listings, add interpretation between them (overlaps K2). Package (0.4.0.9000): `summary(fit)` prints a one-line per-fold audit overview (`folds = TRUE` for the table); `summary(audit)` omits the Mechanism Risk Assessment table (`details = TRUE` for it). Released as 0.4.1 (2026-11-27): fit listings (Secs 4.2-4.3) and audit listing (Sec 4.5) regenerated from 0.4.1 and checked word for word against its output; Sec 4.5 paragraph rewritten for `details = TRUE`; letter reply rewritten | Secs 4.2-4.5; `R/summary.R`; letter | in letter |
| J8 | `subject_grouped` + `stratify = TRUE`: row counts per stratum and fold no better than random (unlike StratifiedGroupKFold, mlr3resampling); explain the algorithm | package + text | Accept: document the algorithm and add a row-balancing option (assign groups largest-first to the fold that keeps class proportions closest) | New option + docs + short paper text | `make_split_plan()`; Sec 3/4 | in letter |
| J9 | Discuss row-level vs group-level stratification goals; which is better when | text | Accept | Short paragraph (follows J8) | Sec 3/4 | in letter |
| J10 | `install.packages("bioLeak")` fails until SummarizedExperiment is installed from Bioconductor | package | Accept: move SummarizedExperiment from Imports to Suggests (8 `::` calls, no NAMESPACE import; only needed for SE input) | DESCRIPTION + `requireNamespace()` guards | DESCRIPTION, `R/utils_se.R`, `R/audit.R` | in letter |

### Reviewer K

| ID | Reviewer's point (short) | Type | Proposed decision + reason | Action | Location | Status |
|---|---|---|---|---|---|---|
| K1 | `perm_refit = "auto"` refits per permutation (expensive); simulations used `perm_refit = FALSE` and accepted ~10% false positives; add a clear warning | package + text | Accept: the fixed-prediction null is now calibrated (type-I 1-4%), so the trade-off text changes; add a message when "auto" selects a refit or falls back | Message in `audit_leakage()`; revise Secs 4.4, 6.2 (overlaps P2) | `R/audit.R`; Secs 4.4, 6.2 | in letter |
| K2 | Too much code; Sec 4.5 repeats 4.1-4.4 and 5 | text | Accept | Replace Sec 4.5 full repeat by a short combined listing | Sec 4.5 | in letter |
| K3 | Tables 2-3 vs figures in 6.3: standardise, prefer figures | text | Partly accept: figure for the main simulation; exact values to a compact table or appendix | Add figure; move/condense Tables 2-3 | Sec 6 | in letter |
| K4 | Features promoted but not available: survival excluded from `tune_resample()`; ΔLSI `by_group` / `within_batch` fall back to iid | text | Accept: state survival limits plainly; ΔLSI now uses one test for every `exchangeability` value, described as such (overlaps P1) | Rewrite Sec 5 and 9.2 statements | Secs 5, 9.2 | in letter |

### Reviewer L

| ID | Reviewer's point (short) | Type | Proposed decision + reason | Action | Location | Status |
|---|---|---|---|---|---|---|
| L1.1 | Batch diagnostic described inconsistently ("fold-batch" vs "batch-outcome") | text + package (docs) | Accept | One consistent description in paper and help page | Sec 4.4 (pp. 11, 13); `?audit_leakage` | in letter |
| L1.2 | Add a direct batch x outcome association test | package | Accept: confounding needs batch linked to outcome | Batch x outcome test reported alongside | `R/audit.R` | in letter |
| L1.3 | Alarm only when batch ~ outcome AND batch spans train/test; exempt blocked designs | package | Accept: current fold x batch rule cannot detect confounding and fires in the safe direction (blocked designs already exempt since 2026-11) | New `confounding_alignment` rule + calibration + fixtures | `R/audit.R` | in letter |
| L2.1 | No demonstration of real subject-overlap leakage: compare row-wise vs subject-grouped CV with identical features/preprocessing, ICC(X) > 0, ICC(Y) > 0 | replication + text | Accept: core motivation not shown | Add ablation to the worked example (also answers L2.2) | Sec 4; `replication.R` | in letter |
| L2.2 | Worked example changes two things (leak feature + preprocessing zscore -> none); clarify `leak_subject` is target-proxy leakage | text + replication | Accept | Same preprocessing in both fits; relabel the leak | Secs 4.2-4.3 | in letter |
| L2.3 | Single-seed leaky AUC 0.92 is ~2 SE above the population AUC (~0.87); report multi-seed or note variability | text | Accept | Note sampling variability (or multi-seed mean) | Sec 4.3 (p. 11) | in letter |
| L3.1 | Toy example: 19 pairs vs ~14 expected by chance in 3-D; flag rule and the "[OK]" reconciliation unspecified | package (done) + text | Accept: already changed (centred columns, distance rule, < 5 features: identical rows only; summary verdict uses the p-value) | Rewrite Sec 4.4 text and listing | Sec 4.4 (pp. 12-13) | in letter |
| L3.2 | Case study: similarities on uncentred genes dominated by the baseline profile | package (done) + replication | Accept: already changed (column centring) | Re-run case study | Sec 7.2 | in letter |
| L3.3 | Sec 7.2 interpretation of cross-fold duplicates under study_loocv is self-contradictory | text | Accept | Rewrite after re-run | Sec 7.2 (p. 30) | in letter |
| L3.4 | Report the expected number of random pairs and the enrichment ratio | package | Accept | Add expected chance count + ratio to the duplicate output | `R/audit.R` | in letter |
| L3.5 | Document the rule that sets `duplicate_overlap = TRUE` and how the interpretation text is derived | text + package (docs) | Accept | Help page + one paper sentence | `?audit_leakage`; Sec 4.4 | in letter |

### Changes forced by the 2026-11 package fixes (`dev/paper-updates.md`)

| ID | Point | Type | Proposed decision | Action | Location | Status |
|---|---|---|---|---|---|---|
| P1 | ΔLSI described as BCa CI + sign-flip test, tiers by repeats, A at 20 repeats | text | Required | Rewrite: corrected t-test, R_eff = folds per repeat, renamed tiers (overlaps K4) | Fig 1, Tab 1, Sec 5, Tab 6, Sec 9 | in letter |
| P2 | Fixed-prediction permutation test called "slightly liberal (5-11%)" | text + replication | Required | Replace with regenerated calibration (overlaps K1) | Secs 1, 6.2, 9 | in letter |
| P3 | `perm_stratify = TRUE` said to respect the grouped split | text | Required | Correct description | Sec 4.4 (l. 494) | in letter |
| P4 | Duplicate detection described as cosine on the expression matrix | text | Required | Describe current rule (overlaps L3.1, L3.5) | Sec 7.2 (ll. 1469-71) | in letter |
| P5 | Simulation, split-mode, target-scan and ΔLSI numbers no longer reproduce | replication | Required | Regenerate (Phase 3) | Tables 2-4, Figs 2-4, Secs 6-7 | in letter |
| P6 | ΔLSI null calibration (Sec 5.3) tests an inline sign-flip, not `delta_lsi()` | replication + text | Required | Rewrite Section 5.3 of `replication.R` to call `delta_lsi()` | `replication.R` Sec 5.3; paper Sec 5 | in letter |
| P7 | `replication.R` comments and arguments stale (repeats = 20 -> tier A; "bit-faithful"; BCa legend; `M_boot`/`M_flip`/`seed`; `perm_stratify` with `perm_refit = FALSE`) | replication | Required | Edit script | `replication.R` | in letter |
| P8 | Listing outputs changed (split hash, AUCs, audit summary, tune, ΔLSI) | replication + text | Required | Re-run listings, update (overlaps J7, K2) | Secs 4-5 | in letter |
| P9 | Package version in the manuscript | text | Required | Set to the frozen version | l. 1902 | in letter (0.4.0, set 2026-11-24) |
| P10 | Case-study duplicate counts (21,435 / 33,885) and "extensive near-duplicate overlap" came from uncentred cosine | replication + text | Required | Re-run; rewrite the conclusion from the new counts (overlaps L3.2, L3.3, P4) | Sec 7.2 (ll. 1467-87, 1529, 1534) | in letter |
| P11 | Text built on the old calibration: "mild liberality" paragraph, "3-13%" range, multivariate null "1 of 10", hard-coded Table 4 none column | text | Required | Rewrite from regenerated values (overlaps P2, P5) | Sec 6 (ll. 1060-83, 1312-15); Table 4 | in letter |
| P12 | Case study: reference matrix (`X_ref`) and the leak PC built with `grep("^[Xx]", ...)`, which keeps only 3 of 2,000 genes (XRCC4, XPO1, XPA); target scan, duplicate detection, multivariate scan and `leak_global_pc1` ran on 3 genes (also in the submitted version) | replication + text | Found 2026-11-24 in Phase 4, reproduced (3 columns matched); required | Use all gene columns in Sections 4 and 5.1; store duplicate chance counts; re-run Sections 4, 5.1, 6, 7; rewrite Sec 7 target-scan and duplicate text. Done 2026-11-24: Sections 1, 4, 5.1, 6, 7 re-run (54 min); AUCs and Delta-LSI unchanged (the lasso never selected the PC feature); guarded multivariate scan p 0.8713 -> 0.0198; leaky duplicate pairs 1,968 (all within study, 0 expected; none with genes only), guarded 0; target-scan top genes NUAK1, BCHE, HSD17B6 | `replication.R` Sec 4, 5.1; paper Sec 7 | in letter |
| P13 | paper-claims-check round 1 (2026-11-24): duplicate explanation false (pairs persist with genes alone; 1,965 of 1,968 in GSE51088); case-study Delta-LSI holds the split fixed (FS + leak features only); LeakTune is S3; five modes incl. combined; regression built-in metric is rmse only; 6.3 refit rationale wrong; default winsorization unmentioned; script comments/prints stale | text + replication | Found by the independent claims check, reproduced; required | Text fixed; script comments, Section 4 print and Table 5 reprint fixed (Section 6 re-run, no number changed) | Secs 3, 4.2, 6.1, 6.3, 7, 8.1; `replication.R` | in letter |

### Independent pre-resubmission review (Gemini, `dev/jss-revision/gemini-review-report.md`, 2026-11-25)

Each finding reproduced before acting. The paper stays on bioLeak 0.4.0 as
released to CRAN (user decision 2026-11-25); package fixes go to the
development version 0.4.0.9000 for 0.4.1 and do not change any result.

| ID | Point | Type | Decision | Action | Location | Status |
|---|---|---|---|---|---|---|
| G1 (F1) | Verbatim lines of 82-90 characters run into the right margin (pp. 13, 15, 19); contradicts J6 | format | Fix | Wrap the long listing lines at a word boundary | Secs 4.5, 4.6, 5 | in letter |
| G2 (F2) | Section 4.5 listing omits the `perm_refit = "auto"` cost message; K1 says it is shown | text | Fix | Add the message (from `listing_outputs_section1.txt`) to the listing | Sec 4.5 | in letter |
| G3 (F3) | Fig. 4(a) clips the x-axis label and the legend's "* synthetic" entry; figure fonts not embedded | replication | Fix | Shorter axis label, legend placed inside the plot; figures drawn with `cairo_pdf()` (fonts embedded) | `replication.R` Sec 7; Fig. 2-4 | in letter |
| G4 (F4) | Table 5 not decimal-aligned (0.00 beside 0.611); J3 claims Tables 3-5 | format | Fix | Three decimals for the shared-study row | Table 5 | in letter |
| G5 (F5) | Letter pairs Delta-metric with the robust estimate's interval; Sec 7.2 does not say whose interval | text | Fix | Letter row is Delta-LSI (0.181 -> new value); Sec 7.2 names the interval | Sec 7.2; letter | in letter |
| G6 (F6) | `?audit_leakage` description still says the batch test checks fold assignment vs batch; value says chi-squared only | package (docs) | Fix in 0.4.0.9000; letter points to Details (correct in 0.4.0) | Rewrite description and value | `R/audit.R` | done in 0.4.0.9000 (uncommitted) |
| G7 (F7) | `summary.LeakDeltaLSI` prints "label kept for compatibility"; NEWS l. 296 says labels unchanged; both false since the rename | package (print) + NEWS | Fix in 0.4.0.9000; p. 19 listing stays as 0.4.0 prints it. 2026-11-27: paper moved to 0.4.1, so the listing now shows the 0.4.1 line | Remove the parenthetical; correct NEWS; Sec 5 listing regenerated from 0.4.1 | `R/delta_lsi.R`, `NEWS.md`, Sec 5 listing | done in 0.4.1 (uncommitted) |
| G8 (F8) | Paper and letter: regression built-in metric is `rmse` only; `cindex` is also accepted (P13 was wrong here) | text | Fix | "`rmse` and `cindex`" | Sec 4.2; letter | in letter |
| G9 (F9) | `audit_report()` never renders calibration (template expects a data frame with other column names); Sec 4.6 lists calibration | package (report) + text | Fix in 0.4.0.9000; paper drops "calibration" (true for 0.4.0) | Template reads `calibration_summary()`'s list; test | `inst/reports/audit_report.Rmd`; Sec 4.6 | done in 0.4.0.9000 (uncommitted) |
| G10 (F10) | Table 1: bioLeak temporal D unscoped (only near-duplicates crossing a time-series split); mlr3 temporal extensions not mentioned | text | Fix | Scoping footnotes | Table 1 | in letter |
| G11 (F11) | Sec 5.1 of `replication.R` passes `dummy_subject` (row index ordered by study) to the leaky fit as a predictor | replication | Fix | Line removed; Sec 5.1, 6, 7 re-run on 0.4.0 | `replication.R` Sec 5.1; Sec 7.2, Fig. 4(b) | in letter |
| G12 (F12) | Reported runtime (3 h 14 min) predates P12 (~3 h 28 min after); editor asked for 1 h | replication + text | User's M4 run after G11 | Update the runtime from the M4 log. Done 2026-11-26 from the G16 re-run (Apple M4 Mac mini, 4 workers): total 3 h 14 min -> 60 min (59 min 48 s), main simulation 1 h 5 min -> 21 min (20 min 30 s); `replication.R` header comments updated | Secs 6.1, 11; letter; `replication.R` header | in letter |
| G13 (F13.2) | `?audit_leakage` says `nn_k` applies for n > 3000; code uses n > 500 or n*p > 1.5e6 | package (docs) | Fix in 0.4.0.9000 | Correct the parameter doc | `R/audit.R` | done in 0.4.0.9000 (uncommitted) |
| G14 (F13.3) | Sec 4.6 cites Sections 4-4.5 for objects defined in 4.1-4.3 | text | Fix (one line) | Cite 4.1-4.3 | Sec 4.6 | in letter |
| G15 (letter) | Page numbers: K2 pp. 14-15; L1.1 and L3.5 text on p. 14 | text | Fix | Correct pages after rebuild | letter | in letter |
| G16 (M4 run) | M4 run (2026-11-26, tr_TR locale) gave 4 case-study values off the stored ones (guarded AUC 0.610 vs 0.611, Delta AUC 0.198 vs 0.197, gap 0.109 vs 0.111, multivariate p 0.0297 vs 0.0198): fold order follows `LC_COLLATE` (BL-26); with `LC_ALL=C` the M4 matched the stored values; worker count ruled out (3 and 4 workers identical) | replication | User: fix in script (2026-11-26); package fix deferred (BL-26) | `replication.R` sets `LC_COLLATE` to C for the session and workers, stops if workers differ; full M4 re-run 2026-11-26 (20:58-21:58, tr_TR shell): 129 of 130 placeholder values identical to the stored ones, `[PLATFORM]` 3 -> 4 workers (not used in the text); logs in `regen-logs/run8_m4_full_locale_2026-11-26/`; Tables 3-5 and the Section 6 printout identical in run6 (Intel) and run8 (M4) logs except `[PLATFORM]`. `replication/session_info.txt` stays the R 4.3.2 record and Computational details names only R 4.3.2 (user, 2026-11-27: the version that produced every stored result and figure; a two-version wording was tried and reverted the same day); the M4 record is in `regen-logs/run8_m4_full_locale_2026-11-26/`. Superseded later on 2026-11-27: the paper now uses the M4 run with 0.4.1 (R 4.5.2; run9), see Decisions log | `replication.R` top; letter | in letter |
| G17 (M4 run) | The M4 run wrote no figure files: `capabilities("cairo")` is TRUE but `cairo_pdf()` fails without XQuartz, so Figures 2-4 went to `Rplots.pdf` (last one kept) while the log said "Figure 2 saved" | replication | User: fix (2026-11-27) | `.bL_pdf()` checks that a device opened and falls back to `quartz(type = "pdf")` on macOS (embeds fonts), then `pdf()` (message says fonts not embedded); stops if no device opens. Reproduced first (no figure, `Rplots.pdf` written); 8 helper checks pass (broken cairo -> quartz with embedded fonts; broken cairo or no cairo without aqua -> `pdf()`; working cairo -> no fallback; unwritable path errors; open device kept; no `Rplots.pdf`). Section 7 re-run on the M4 from the run8 outputs: Figures 2-4 written, same content as the stored R 4.3.2 figures (fonts Arial vs Helvetica) | `replication.R` `.bL_pdf()` | done, not in letter |
| G18 (M4 run) | Section 4.7 tuning listing differs between the Intel run (R 4.3.2; outer accuracy 0.484, AUC 0.469, penalties 0.000/0.063/0.476) and the M4 runs (R 4.5.2; 0.451, 0.485, 0.003/0.838/0.981), under 0.4.0 (run7, run8) and 0.4.1 alike, so not a package change. Likely cause: tune 1.2.1 vs 2.0.1 and dials 1.3.0 vs 1.4.2 in the two session records (not traced). Missed in the 2026-11-26 M4 comparison, which covered placeholders and Section 6 tables but not the Section 1 listings | replication + text | User 2026-11-27: switch the paper to the M4 0.4.1 run (see Decisions log) | Sec 4.7 listing from the 0.4.1 M4 run; text: mean AUC 0.47 -> 0.49, CI 0.36-0.58 -> 0.38-0.59 (exact 0.485126, 0.383936-0.586316 from a six-digit re-run of Section 1), penalties 0.000/0.063/0.476 -> 0.003/0.838/0.981 | Sec 4.7 listing and text | in letter (no letter text needed) |
| G19 (JSS rules) | JSS asks replication scripts to end with `sessionInfo()` and code to be ASCII; `replication.R` had neither (20 em dashes: 18 in comments, 2 in printed strings at Sections 3.1 and 4) | replication | User: fix (2026-12-01) | Em dashes replaced by " - "; `print(sessionInfo())` appended. Full fresh re-run with bioLeak 0.4.1 (shipped tarball 4c47...). run10 (2026-12-01) was interrupted in Section 2 by a worker loss (cause unknown; log in `regen-logs/run11_m4_full_0.4.1_G19_2026-12-01/run10_interrupted.log.gz`). run11 (2026-12-01 21:52:55-22:53:28, 60 min 33 s, M4, 4 workers) completed: 130 of 130 placeholder values, `casestudy_results.rds`, `sim_results_all.rds` and all 2,700 checkpoints identical to run9; the four supplementary `.rds` differ only in their `elapsed_seconds` attribute; figures pixel-identical (only PDF dates differ); console output identical to run9 apart from timings, temp paths and the one printed dash; ends with sessionInfo(). run11 is now the reference run: its outputs and new `session_info.txt` copied to `replication/` and `round2_v4/bioLeak_replication_v4/` (with the G19 `replication.R` and `replication_output.txt` cleaned from run11, 897 lines); zip rebuilt. Manuscript "60 min" and "21 min" (main simulation 20.9 min) hold. Also fixed: the run9 `replication_output.txt` began with a line naming a local scratch path (missed earlier); the run11 output has none | `replication.R`; round2_v4 replication folder | done |
| G20 (test count) | Availability (Section 11) gives "443 tests (1,913 expectations)", counted before the 0.4.1 changes (external review run); the 0.4.1 suite has 467 test blocks and 1,984 passing expectations (`NOT_CRAN=true testthat::test_local(".")`, 2026-12-01: 0 failures, 0 warnings, 0 skips). Missed earlier in paper-claims-check | text | User: fix (2026-12-02) | Numbers replaced in `manuscript_jss.tex`; PDF rebuilt; round2_v4 PDF and sources folder/zip refreshed. Check: the tex diff is that one line; the PDF text differs from the previous build only in that sentence; still 38 pages, every page starts and ends on the same line (so no letter page reference moves), fonts embedded; the zipped sources compile to the same text; reply letter and editor note give no test count | Section 11 (Availability) | done |
| G21 (CRAN references) | CRAN (U. Ligges, 2026-12-02) asked for references in the Description field (Authors (year) <doi:...>) and why 0.4.1 follows 0.4.0 after 6 days | package | User: add Kapoor and Narayanan (2023) and Nadeau and Bengio (2003); rebuild 0.4.1 (2026-12-02) | DESCRIPTION Description gains both references (DOIs resolved at doi.org); NEWS bullet; tarball rebuilt and checked; tarball copies in `paper/submission/`, `round2_v4/` and the replication folder replaced; `session_info.txt` header names the new SHA. Check (2026-12-02): roxygen no change; `R CMD check --as-cran` with incoming checks: 1 NOTE (local HTML Tidy too old), CRAN incoming feasibility OK; new tarball SHA-256 940353b8... vs 4c47...: only DESCRIPTION (references, Packaged date), NEWS and the vignette HTML (build date, four printed fold timings) differ; all three tarball copies replaced; replication zip rebuilt and equal to its folder; log in `regen-logs/check_0.4.1c/`  Revised 2026-12-02 (user): Kapoor and Narayanan replaced by the package preprint Korkmaz (2026) <doi:10.48550/arXiv.2604.10965> (arXiv v1 describes 0.3.6 and the BCa/sign-flip delta_lsi() inference replaced in 0.4.0, so Nadeau and Bengio stays). Rebuild 2: `R CMD check --as-cran` with incoming checks again 1 NOTE (local HTML Tidy), incoming feasibility OK; shipped tarball now SHA-256 860c8834... (replaces 940353b8...); against the run11 build 4c47... only DESCRIPTION, NEWS and the vignette HTML (build date, fold timings) differ; three tarball copies, both `session_info.txt` copies and the replication zip updated; log in `regen-logs/check_0.4.1c/` | DESCRIPTION; NEWS; round2_v4 | done |
| G22 (J8 reply version) | Reply to J8 said `stratify_method = "rows"` was introduced "in the version 0.4.1"; NEWS lists it under 0.4.0 | text | User: fix in the RTF (2026-12-03) | Sentence now reads "I introduced stratify_method = 'rows' in version 0.4.0," (also removed a double space); other version statements in the reply checked against NEWS (Response 6: summary() in 0.4.1, correct; simulations rerun with 0.4.1, correct) | `paper/submission/manuscript/Respose to the Reviewers.rtf` and `round2_v4/response_to_reviewers_v4.rtf` (identical) | done |
| - (F13.1) | Tarball said to lack the CRAN test fixes | - | Not a defect: the release tarball (SHA `e6e01dd1...`) contains them | none | - | closed |
| - (F13.4) | Add the unpaired-comparison caveat again in Sec 5 | - | Declined: already explained a page earlier; repeating lengthens the paper (7.11) | none | - | closed |

G11 re-run (2026-11-25): Sections 5.1, 6 and 7 of `replication.R` re-run on
the 0.4.0 release tarball (scratch library), 27.6 min for Section 5.1. Only
the case-study Delta-LSI changed: delta_metric 0.176 -> 0.175, delta_lsi
0.177 -> 0.176, p 0.0016 -> 0.0017; both intervals, the repeat range
(0.156-0.193) and every other placeholder unchanged. The submitted script had
the same line, so the letter names it under "Smaller corrections". G3: all
three figures now drawn with `cairo_pdf()`; the manuscript PDF has no
unembedded fonts. Figures 2 and 3 checked against the old versions: same
content.
Package fixes (G6, G7, G9, G13) on 0.4.0.9000: report test written first
and seen failing; full suite 0 failures (1,918 expectations, 3 intentional
skips); roxygen clean; R CMD check --as-cran 0 errors, 0 warnings, 3 NOTEs
(dev version number, time verification, HTML Tidy). Commit 1 (CRAN fixes)
dry-run in a temporary index: identical to the 0.4.0 release tarball.

## Phase 1 evidence (package items)

| ID | Change | Evidence |
|---|---|---|
| J10 | SummarizedExperiment to Suggests; SE input without it stops with an install hint (`.bio_is_se()`) | test-utils-se.R; installed copy runs a data.frame workflow without loading SummarizedExperiment |
| J8 | `make_split_plan(stratify_method = c("groups", "rows"))`; "rows" balances class row counts (StratifiedGroupKFold approach); used by refit redraws, nested plans, tune inner splits | test-stratify-rows.R; 200 seeds, 40 groups, 5 folds: mean largest fold deviation of case share 0.022 (rows) vs 0.134 (groups) vs 0.208 (unstratified); 3000 groups in 0.6 s |
| L1.1-L1.3 | `batch_assoc` gains batch-outcome test and `span_frac`; `confounding_alignment` needs both; fold-batch test kept as description | test-batch-confounding.R, test-mechanism-summary-multiplicity.R; probe batch_confounding.R (B = 200): null flag 0.065 / 0.075 / 0.060, clustered (40 subjects x 5 rows) 0.035 (limit 0.096), batch_blocked 0.000, power 0.98 / 0.99 / 1.00 (clustered). Review round 1 found the test counted rows, not subjects (null flag 0.68 with 5 rows per subject); fixed by testing one row per unit. Review round 2 found rsample grouped plans still counted rows (null 0.735) and that collapsing hid within-subject confounding (paired design not tested); fixed: unit from the resolved design, unit-preserving permutation p-value when batch varies within units. After fixes (B = 200): null 0.035-0.075 incl. within-subject 0.070, rsample 0.035 (unequal sizes 0.065); paired power 1.00 **Review round 3 (2026-11-20) found three more L1.2 defects; stopped at the 3-cycle limit (CLAUDE.md 7.10); user approved a fourth cycle ("Fix L1.2 as proposed"):** (a) study_loocv / batch_blocked plans with a recorded `group` test rows (null flag 0.70, reproduced); (b) time_series plans without a group test autocorrelated rows (null 0.36-1.00 for AR 0.3-0.9; reviewer's result, not re-run); (c) unit permutation with unequal subject sizes loses power silently (p = 1, coverage 0, V = 0.80 confound not flagged, reproduced). Cycle 4 fix: unit = recorded group in any mode; time series without group not tested; batch varying within units: unit-level test + within-unit batch permutation, Bonferroni. Probe (B = 200): 9 null designs 0.000-0.075 (limit 0.096), 5 power designs 0.98-1.00; reviewer repros: loocv 0.02, batch_blocked 0.02, ts 0, unequal-size power 1.00. **Review round 4 (2026-11-20) found three more; stopped again, awaiting user decision:** (1) within-subject permutation ignores time order: visits processed in runs by date, AR outcome, null flag 0.175-0.245 (reviewer's result, not re-run); (2) combined plan with the subject as a constraint (not primary axis) tests rows: null flag 0.58 over 60 datasets (reproduced); (3) `print.LeakAuditList` (audit_leakage_by_learner) still shows only fold x batch p and V (reproduced). User chose the contract approach (CLAUDE.md 7.10): unit-level test only, within-unit association reported (`within_unit_effect`), subject constraint axes as units, printout fixed. Final review against the contract: 2 inside findings fixed (alphabetical tie-break biased the per-unit summary: null 0.19-0.25, pairs + singletons 0.78 -> random tie-break; survival printed a wrong reason), 1 doc fix (L3.5 proxy rule; code behaviour logged as BL-25). Probe (B = 200): 14 null designs 0.000-0.080 (limit 0.096), blocked 0.000, power 0.98-1.00, paired confound reported in 50/50, never flagged. Suite 0 failures |
| L3.4-L3.5 | `info$duplicate_null` (observed, expected, enrichment; Gaussian copula null, `duplicate_null_reps`); flag rules documented; summary lists flagged mechanisms | test-duplicate-null.R; 40 clean datasets: observed vs expected 5.1 vs 6.4 (Gaussian), 39.4 vs 44.1 (skewed), 7.1 vs 5.6 (discrete); +32 s at 2015 x 2000 with 3 draws |
| J7 | `summary.LeakFit(folds = FALSE)`, `summary.LeakAudit(details = FALSE)`: one-line per-fold audit overview; mechanism table only with `details = TRUE`; full output unchanged under the new arguments | test-summary-brief.R (22 tests, 55 expectations), test-invariants.R updated; probe `summary_print.R` (28 checks: 4 fits incl. repeats, unequal sizes, two learners; 3 audits incl. flagged and no mechanism table); full-mode output byte-identical to the pre-change code on 6 fixtures (reviewers: 9 fits, 7 audits, positional and partial `digits`). Review round 1: no contract violation; 3 doc errors (table "restates" overclaimed; `?show,LeakFit` and vignette still described the old default), counts printed as 1e+05, NA fold ids counted, factor counts read as codes; fixed with tests. Round 2: no contract violation; `details` broke `summary(audit, d = 2)` (partial match of `digits`) -> new arguments moved after `...`; "prints the table" overstated (5 rows); `show()` still said "full diagnostic report"; missing-size branch untested; fixed with tests. Round 3: no contract violation; "1 features", "first 5 rows" for shorter tables, fold count wording; fixed with tests. Outside the contract, documented as BL-27 (fold column absent / all NA; misspelt argument absorbed by `...`). Round 4: no findings; three branches it ran by hand (partial `d =` for fits, absent count columns) got tests, no code change. Full suite: 466 tests, 1978 expectations, 0 failures, 1 skip (pre-existing: installed splitGraph lacks `min_cut` `k`); roxygen leaves no diff |
| K1 | message with B x folds model fits when "auto" refits; message when it falls back for B > perm_refit_auto_max; "slightly liberal" removed | test-perm-refit-messages.R |

Found in passing, not a reviewer item: BL-24 in `dev/OPEN-ISSUES.md` (fewer groups than folds gives fewer folds without a warning).

## Freeze (Phase 2)

User will bump the version and commit at the end (2026-11-23), so numbers
are regenerated from a checksummed build instead of a commit:
`bioLeak_0.3.8.tar.gz` (DESCRIPTION still 0.3.8; the final commit must
match this build), SHA-256
`6e919f23f49d78120b9b3cee7a268f8d65d0faf7e3cf5fea7379fe7edf891753`, built
2026-11-23 from the working tree, installed into the scratch library
`freeze/lib`. Any package change after this date invalidates the freeze.

Version bump (2026-11-24, user decision 0.4.0): `bioLeak_0.4.0.tar.gz`,
SHA-256 `dfdeffe49615a716f3e7b45111e0d51e6f7f417b46ca2bade01701be082e4736`,
differs from the freeze build only in DESCRIPTION (version, packaging date),
the NEWS heading and README.md (rebuilt 2026-11-24 after a README update);
R code, man pages, tests and vignettes are identical,
so the regenerated outputs apply to 0.4.0 unchanged.

CRAN pre-test fixes (2026-11-25), tests and one example only, package
code unchanged: the CRAN incoming check failed 4 tests that passed locally
(released splitGraph lacked `min_cut`'s `k`; newer recipes rejects
character columns in `step_dummy()`; the censored rpart engine needs `pec`,
absent on CRAN). Fixed with feature-based skips (`engine_available()` helper
asks parsnip for the engine's packages), factor columns, and a `k` check. A
CRAN no-Suggests simulation (all suggested packages made unloadable) then
found 14 tests using the glmnet learner without a skip (added) and one
unguarded glmnet example in `?fit_resample` (guarded). Verified: tests with
Suggests blocked 0 failures (437 tests, 77 skips); examples (incl.
donttest) and vignette knit with Suggests blocked: OK; tests against
splitGraph 0.5.0 and 0.6.0: 0 failures. Release tarball rebuilt after
removing two stray files from the package root (`bioLeak-Ex.pdf`,
`bioLeak-Ex.timings`) and `tests/testthat/testthat-problems.rds`, all left
by verification runs: SHA-256
`e6e01dd1851efc71c4836b6326484dab8511e470260de6961515f73bd2de6604`.

Version 0.4.1 (2026-11-27, user instruction "bump the version ... for 0.4.1"):
DESCRIPTION 0.4.1, NEWS heading `# bioLeak 0.4.1`; README and vignette
name no version (vignette J7 wording already updated). `bioLeak_0.4.1.tar.gz`
built in the scratchpad from the working tree, SHA-256
`77ce0624e5a9e83327875cdc55646d9197f8ee335fee184503842aa10c157171`, copied
to `paper/submission/`. `R CMD check --as-cran` (R 4.5.2, aarch64): 0
errors, 0 warnings, 2 NOTEs (CRAN incoming: "Days since last update: 2";
local HTML Tidy too old); tests, examples incl. donttest, vignette rebuild
and PDF manual OK; log in `regen-logs/check_0.4.1/`. Code diff against
0.4.0 changes printed and report output only (J7, G7, G9, `show()` line).
Full replication re-run under 0.4.1 (M4, 4 workers, 2026-11-27): 129 of 130
placeholder values identical, `[PLATFORM]` 3 -> 4 workers; Section 6
printout identical; Section 1 listings identical to the paper's except the
expected J7/G7 lines and the tuning listing (G18); logs in
`regen-logs/run9_m4_full_0.4.1_2026-11-27/`. Not committed (user commits).
Manuscript: 38 pages (was 39); letter page references re-checked against
anchors in the old and new PDF: only "Sections 4.5 (pp. 14-15)" changed
(to p. 14) and "39 pages" (to 38).

Release gate (2026-11-28): the `_R_CHECK_DEPENDS_ONLY_` check found that
the vignette failed to rebuild (chunks `workflow-example`, `fit-xgboost`,
`audit-by-learner` used `splits` from a chunk that runs only with recipes
and yardstick; present since 0.4.0). User: fix and rebuild. Guards now
require recipes and yardstick; NEWS entry added. Rebuilt
`bioLeak_0.4.1.tar.gz`, SHA-256
`4c47b47ea614497cea0214cc77d267a1e5105203fd0159bae871f52bd6a7e57d`
(replaces the 77ce... build in `paper/submission/`; R code, man pages and
tests identical, checked by unpacking both). `R CMD check --as-cran`: full
0 errors, 0 warnings, 2 NOTEs (days since last update; local HTML Tidy);
depends-only 0 errors, 0 warnings, 1 NOTE (days since last update); logs
in `regen-logs/check_0.4.1b/`. Probes on 0.4.1: inference_calibration
(PROBE_B = 1000), guard_invariants, batch_confounding, summary_print all
0 FAIL, 0 WARN; URLs OK. Contract check (2026-11-28, user: "install latest
splitGraph from CRAN and check splitGraph contract"): splitGraph 0.6.0
(CRAN) installed in the user library (was 0.5.0); bioLeak 0.4.1 from the
shipped tarball in a temporary library. splitGraph 0.6.0's own
`test-bioleak-contract.R`: 6 tests, 33 expectations, 0 failed, 0 skipped;
bioLeak `as-leaksplits`/splitGraph tests: 19 tests, 116 expectations, 0
failed, 0 skipped (the `min_cut` `k` skip under 0.5.0 now runs);
`handoff_e2e.R` probe (pointed at the installed packages): 0 FAIL, 0 WARN.
Every spec field and `sample_data` column bioLeak reads is present in a
0.6.0 spec. Doc lag on the splitGraph side, not a bioLeak defect:
`?as_split_spec` "What downstream consumers read" was verified against
bioLeak 0.3.8 and omits fields 0.4.x reads (`block_vars`,
`ordering_required`, `stratum_var`/`stratum`, site/region/platform/assay
columns); to be updated in splitGraph.
Letter: J8 and K1 now name 0.4.1; no 0.4.0 left in the letter.

Reference run switched to M4 run9 (2026-11-28, user decision): outputs
copied byte for byte from run9 into `replication/` and the manuscript
folder; figures now drawn by the quartz device (fonts Arial; same content
as the Intel cairo figures, checked visually under G17). All six listings
match run9 output word for word (script check). Manuscript stays at 38
pages; every page starts and ends with the same line as the previous
build, so no letter page reference changed. Letter: "regenerated from
`bioLeak` 0.4.1" (intro and final paragraph).

Round-2 submission folder (2026-12-01): `paper/submission/round2_v4/`
(manuscript PDF, user's `Respose to the Reviewers.rtf` copied as
`response_to_reviewers_v4.rtf`, sources and replication zips, bioLeak 0.4.1
tarball, editor comments draft, README with upload types per the JSS
Submission Guide). Zipped sources compile to the same 38-page text; all
copies byte-identical to their originals. Open for the user: five slips in
the RTF reply (J2 "mlr2", "version 0.4.0", "delta_lis()"; J8
`stratify_method = "group"`; K1 "warning message" for a message);
`replication.R` has no `sessionInfo()` call at the end (JSS asks for one;
`session_info.txt` is supplied) and 20 lines with non-ASCII characters.
Found while assembling: round-1 sources compile to 40 pages, so "down from
41" in `response-letter.md` is unverified (missed earlier; the RTF reply
gives no page count).
G19 closed 2026-12-01: the RTF slips were fixed by the user (21:38); `replication.R`
now ends with `sessionInfo()` and is ASCII; reference run is run11 (see G19).

## Replication edits (Phase 3, `paper/submission/replication/`)

| ID | Edit |
|---|---|
| L2.2 | Section 1, 4.3: leaky fit uses the guarded preprocessing (median, z-score); comment names `leak_subject` as target-proxy leakage |
| L2.1, L2.3 | New Section 1b: subject-overlap ablation (row-wise vs subject-grouped CV, ICC(X) 0.7 vs 0, 20 datasets, random forest, identical features and preprocessing) and the worked example over 50 seeds; `sim_results/revision_ablation.rds`; placeholders `[ABL_*]`, `[WE_*]` |
| P6 | Section 5.3 calls `delta_lsi()` on two equally good pipelines (100 datasets, 5 x 5-fold); inline sign-flip removed |
| P7 (run) | `perm_stratify` removed from the four fixed-prediction case-study audits (ignored; re-run of Sections 4-7 gave identical values); Section 3.1 requests `stratify` only for non-time-series modes (ignored for time series; not re-run); header runtime corrected to ~3.5 h |
| P7 | `M_boot`, `M_flip`, `seed` removed from `delta_lsi()` calls; tier / BCa / sign-flip / "bit-faithful" comments corrected; Fig. 4(b) legend "95% CI (corrected t)"; case-study field `r_eff`; `ranger` added to `install_deps.R` |

## L1.2 contract (batch-outcome test and the confounding_alignment flag)

Written 2026-11-20 under CLAUDE.md 7.10; reviews check this list.

Unit of the test: the plan's own independent unit. In order: the recorded
`group`; for combined plans, a constraint axis of type `"subject"`, else the
primary axis; for rsample plans, the group of the inferred design. Each unit
counts once (its most frequent batch; its majority class, or mean outcome;
ties broken at random, separately for batch and class).
Without a unit, rows are the units.

Covered designs (each with a calibration case in
`.claude/skills/verify-change/probes/batch_confounding.R`; null flag rate
<= 0.096 at B = 200, power >= 0.8 under a clear association):

| Design | Null case | Power case |
|---|---|---|
| one row per subject (binary, regression, several batch columns, repeats) | NULL-BIN, NULL-GAUSS, NULL-MULTI | POWER-BIN, POWER-GAUSS |
| repeated rows per subject, subject-level batch | NULL-CLUSTER | POWER-CLUSTER |
| batch varying within subjects (equal and unequal sizes, 1-2 samples per subject, time-ordered runs, pairs mixed with singletons) | NULL-WITHIN, NULL-UNEQUAL, NULL-TIES, NULL-LONGITUDINAL, NULL-PAIRED-MIX | (between-subject part: POWER-CLUSTER) |
| multiclass outcome (test level) | NULL-MULTICLASS | - |
| rsample grouped folds | NULL-RSAMPLE | - |
| leave-study-out with a subject column | NULL-LOOCV-GROUP | - |
| combined plan with the subject as a constraint axis | NULL-COMBINED-SUBJECT | - |
| blocked designs (batch_blocked, study_loocv on the batch) | BLOCKED (never flagged) | - |

Outside the contract, documented, not tested:
- confounding within subjects (batch varying within a subject together with
  the outcome, e.g. paired tumour/normal): the row-level association is
  reported (`within_unit_effect`) with a note; it does not set the flag;
- time-series plans without a group column: not tested (`outcome_method =
  "not_tested"`), rows are autocorrelated;
- survival outcomes: not tested (`outcome_method = "not_tested_survival"`);
- an explicit `perm_mode` passed to `audit_leakage()` sets the design used to
  choose the unit; no calibration case covers overriding the plan's design.

## Changed values

Regenerated 2026-11-23/24 from the frozen build (SHA-256 6e919f23...),
`replication.R` of the working copy; 3 h 14 min. Old = submitted
`bioLeak_replication_v3/placeholder_values.rds`; unchanged values are not
listed. Calibration checked, not only copied: fixed-prediction type-I 6.1%
over 180 datasets (limit 9.9%; by n 5.0 / 8.3 / 5.0%, limit 13.4%);
`delta_lsi()` null 0/100 (limit 11.5%). Not as `dev/paper-updates.md`
predicted from a 10-seed probe: BB_BC and SL_SC stay 0.10. All six listing
outputs change (split hash, AUCs, audit summary, tuning, Delta-LSI); new
text in the scratchpad file `regen/listing_outputs_section1.txt`. Run
warnings: package build versions (benign); `perm_stratify` ignored in
Section 4 and `stratify` ignored for time-series folds in Section 3.1, both
removed from the script; a re-run of Sections 4-7 reproduced every value.
2026-11-24: worked example changed to one batch per subject (user
decision); Sections 1, 1b and 6 re-run: only `[WE_GUARDED_MEAN]` (0.511 ->
0.506), `[WE_GUARDED_SD]` (0.081 -> 0.065) and `[WE_LEAKY_MEAN]` (0.854 ->
0.855) moved; listings regenerated (Section 4.2 guarded AUC 0.600; 4.4
audit batch-outcome p = 0.693, not flagged). Note: `batch` is a numeric
predictor in the worked example (as submitted).

| Placeholder / listing | Old | New | Item ID |
|---|---|---|---|
| `[PLATFORM]` | macOS (4 parallel workers) | macOS (3 parallel workers) | P5 |
| `[TYPE_I_RATE]` | 10.0 | 6.1 | P2, P11 |
| `[TYPE_I_LO]` | 8.3 | 5.0 | P2, P11 |
| `[TYPE_I_HI]` | 11.7 | 8.3 | P2, P11 |
| `[TYPE_I_N100]` | 10.0 | 5.0 | P2, P11 |
| `[TYPE_I_N250]` | 11.7 | 8.3 | P2, P11 |
| `[TYPE_I_N500]` | 8.3 | 5.0 | P2, P11 |
| `[NONE_OVERALL]` | 80.8 | 80.3 | P5 |
| `[NONE_100]` | 0.61 | 0.56 | P5 |
| `[NONE_250]` | 0.82 | 0.85 | P5 |
| `[NONE_500]` | 0.99 | 1.00 | P5 |
| `[SO_100]` | 0.90 | 0.86 | P5 |
| `[BC_100]` | 0.97 | 0.96 | P5 |
| `[TL_100]` | 0.61 | 0.68 | P5 |
| `[TL_250]` | 0.96 | 0.97 | P5 |
| `[S0_SO_100]` | 0.85 | 0.68 | P5 |
| `[S0_TL_100]` | 0.13 | 0.07 | P5 |
| `[S0_TL_250]` | 0.10 | 0.08 | P5 |
| `[S0_TL_500]` | 0.03 | 0.05 | P5 |
| `[CLEAN_AUC]` | 0.74 | 0.72 | P5 |
| `[DELTA_SO]` | 0.089 | 0.102 | P5 |
| `[DELTA_PP]` | 0.253 | 0.263 | P5 |
| `[DELTA_BC]` | 0.096 | 0.107 | P5 |
| `[DELTA_TL]` | 0.024 | 0.031 | P5 |
| `[MULTI_NONE]` | 10 | 0 | P11 |
| `[GUARDED_AUC]` | 0.610 | 0.611 | P5 |
| `[G_SD]` | 0.063 | 0.081 | P5 |
| `[LEAKY_AUC]` | 0.810 | 0.808 | P5 |
| `[L_SD]` | 0.024 | 0.018 | P5 |
| `[DELTA_AUC]` | 0.200 | 0.197 | P5 |
| `[G_GAP]` | 0.101 | 0.111 | P5 |
| `[L_GAP]` | 0.302 | 0.309 | P5 |
| `[L_CRAMER]` | 0.079 | 0.078 | L1.1 (fold-batch, descriptive) |
| `[L_BATCH_P]` | 0.5302 | 0.5762 | L1.1 (fold-batch, descriptive) |
| `[MULTI_P_GUARDED]` | 0.2673 | 0.0198 | P5 |
| `[N_DUPS]` | 33885 | 1968 | P10, L3.2 |
| `[DLSI_METRIC]` | 0.180 | 0.175 | P1, P5, G11 (0.176 before G11) |
| `[DLSI_ROBUST]` | 0.181 | 0.176 | P1, P5, G11 (0.177 before G11) |
| `[DLSI_PVAL]` | < 0.001 | = 0.0017 | P1, P5, G11 (0.0016 before G11) |
| `[DLSI_TIER]` | A_full_inference | C_ttest_3_9_folds | P1, P5 |
| `[DLSI_REFF]` | 20 | 5 | P1, P5 |
| `[DLSI_CI_LO]` | 0.174 | 0.112 | P1, P5 |
| `[DLSI_CI_HI]` | 0.187 | 0.241 | P1, P5 |
| `[DLSI_SIM_ALT_MEAN]` | 0.1935 | 0.1941 | P6 |
| `[DLSI_SIM_NULL_REJECT]` | 10.0 | 0.0 | P6 |
| `[DLSI_SIM_NULL_MEAN]` | 0.0006 | -0.0001 | P6 |
| `[ABL_ICC_ROW_MEAN]` | - | 0.800 | L2.1 |
| `[ABL_ICC_ROW_SD]` | - | 0.037 | L2.1 |
| `[ABL_ICC_GRP_MEAN]` | - | 0.499 | L2.1 |
| `[ABL_ICC_GRP_SD]` | - | 0.098 | L2.1 |
| `[ABL_NOICC_ROW_MEAN]` | - | 0.493 | L2.1 |
| `[ABL_NOICC_ROW_SD]` | - | 0.049 | L2.1 |
| `[ABL_NOICC_GRP_MEAN]` | - | 0.491 | L2.1 |
| `[ABL_NOICC_GRP_SD]` | - | 0.068 | L2.1 |
| `[ABL_N_DATASETS]` | - | 20 | L2.1 |
| `[WE_GUARDED_MEAN]` | - | 0.506 | L2.3 |
| `[WE_GUARDED_SD]` | - | 0.065 | L2.3 |
| `[WE_LEAKY_MEAN]` | - | 0.855 | L2.3 |
| `[WE_LEAKY_SD]` | - | 0.039 | L2.3 |
| `[WE_N_SEEDS]` | - | 50 | L2.3 |
| `[BO_V]` | - | 0.198 | L1.1-L1.3 |
| `[BO_P]` | - | <1e-10 | L1.1-L1.3 |
| `[G_SPAN]` | - | 0.00 | L1.1-L1.3 |
| `[L_SPAN]` | - | 1.00 | L1.1-L1.3 |
| `[G_CONF]` | - | FALSE | L1.1-L1.3 |
| `[L_CONF]` | - | TRUE | L1.1-L1.3 |
| `[DUPS_G_OBS]` | - | 0 | P5 |
| `[DUPS_G_EXP]` | - | 0.0 | P5 |
| `[DUPS_L_OBS]` | - | 1968 | P5 |
| `[DUPS_L_EXP]` | - | 0.0 | P5 |

## Decisions log

| Date | Item | Decision | By |
|---|---|---|---|
| 2026-11-27 | Reference run | Switch from the Intel run (R 4.3.2) to the M4 run with 0.4.1 (R 4.5.2, run9), replacing the 2026-11-27 G16 choice of R 4.3.2: Computational details says R 4.5.2; `replication/session_info.txt` is the run9 record; stored outputs (`placeholder_values.rds`, `casestudy_results.rds`, `sim_results_all.rds`, `sim_results/`, figures) and the manuscript figures come from run9 (Intel outputs archived in `regen-logs/intel_outputs_R4.3.2.tar.gz`); G18 tuning listing from run9 | User |
| 2026-11-27 | 0.4.1 | Bump to 0.4.1 and update package, paper and letter now (user: "bump the version, update everything ... for 0.4.1, create tarball, run R CMD check, and update J7 response"); user submits to CRAN | User |
| 2026-11-27 | Version | The revised paper moves from 0.4.0 to the next release built from the current development code; the user bumps the version and submits to CRAN later. Listings (J7, G7) and Computational details are regenerated and edited after that freeze | User |
| 2026-11-27 | J7 | Change the package so summary() prints less (not only trim the paper); fit: one-line overview by default, `folds = TRUE` for the table; audit: mechanism table only with `details = TRUE` | User |
| 2026-11-27 | G16 | Computational details names only R 4.3.2; `replication/session_info.txt` stays the R 4.3.2 record | User |
| 2026-11-27 | G17 | Fix `.bL_pdf()` so figures are written when cairo fails | User |
| 2026-11-25 | G1-G15 | Fix as proposed; paper stays on 0.4.0 (already resubmitted to CRAN); package fixes to 0.4.0.9000 | User |
| 2026-11-24 | Worked example | One batch per subject (was round-robin over rows), so the batch-outcome test is meaningful in the Section 4.4 listing | User |
| 2026-11-20 | L1.2 | After review round 4: contract approach (CLAUDE.md 7.10 rule added); unit-level test only, within-unit association reported, not flagged | User |
| 2026-11-20 | L1.2 | Fourth fix cycle approved past the 3-cycle limit, as proposed (unit from recorded group; time series without group not tested; within-unit batch permutation + unit-level test) | User |
| 2026-11-19 | All items J1-J10, K1-K4, L1.1-L3.5, P1-P11 | Accepted as proposed. J8: add row-balancing option + document; J10: SummarizedExperiment to Suggests (approved); L1.2/L1.3: new batch x outcome rule; L2.1: ablation in the worked example; K3: partial (figure + compact table); J2: discussion only | User |
