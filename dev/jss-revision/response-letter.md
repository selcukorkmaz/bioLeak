# Response to the Reviewers

*bioLeak: Leakage-Aware Modeling and Diagnostics for Machine Learning in R*

Dear Editor and Reviewers,

We thank the editor and all three reviewers for their careful and constructive feedback. Your comments led to substantive updates in both `bioLeak` (now version 0.4.1) and the manuscript, including a rebuilt batch–outcome confounding diagnostic, a controlled subject-overlap ablation, centred near-duplicate detection with chance counts, row-balanced grouped stratification, optional `SummarizedExperiment`, cost alerts for refit permutations, and corrected resampled *t*-test inference in `delta_lsi()`. All numbers, tables, figures, and listings were regenerated from `bioLeak` 0.4.1. Page numbers below refer to the revised PDF (38 pages, down from 41).

---

## Reviewer J

> The paper presents the bioLeak R package, including adequate review of related work, and good empirical results. There are a few points that could be improved.

Thank you for the positive evaluation and helpful suggestions.

### Comment J1

> Page 2, mlr3 is mentioned, mlr3resampling could also be mentioned, because is provides algorithms to avoid leakage, for the case of data with groups and stratification, like StratifiedGroupKFold in scikit-learn.

**Response:** Added `mlr3resampling` and its reference to the introduction (p. 2).

### Comment J2

> Page 3, interoperability with SummarizedExperiment and tidymodels is mentioned, but not mlr3. Later it is mentioned that a different package, leakr, has interfaces to both tidymodels and mlr3. Can an interface between bioLeak and mlr3 be written, or is there some technical barrier? Please discuss.

**Response:** There is no technical barrier: `LeakSplits` stores explicit training and test indices that `mlr3`'s `ResamplingCustom` accepts. Section 8.4 (p. 32) now notes this and explains that a full bridge is left out of version 0.4.1 because auditing and `delta_lsi()` would also require converting `mlr3` predictions to a `LeakFit` object.

### Comment J3

> Tables 2–5 could be improved by aligning the decimal point and parentheses when reading down each column.

**Response:** Done for all result tables (Tables 3–5 in the revised numbering).

### Comment J4 and J5

> I am particularly interested in the leakage discussed in section 2.2 (grouped data), for which the scikit learn class StratifiedGroupKFold, and the algorithms in mlr3resampling, were proposed. It would be useful to add a comment in section 2.2 that these software packages support fold assignment in that kind of data. More generally, in the other sections 2.1, 2.3–5, I am less knowledgable, so I can not recommend specific packages, but if the author could add some references to relevant software in these sections, it would be useful. Even better, could a table be added which summarizes which software can handle which kind of data structure / leakage?

**Response:** Section 2.2 (p. 4) now cites `GroupKFold`, `StratifiedGroupKFold`, `rsample::group_vfold_cv()`, `caret::groupKFold()`, `mlr3resampling`, and `blockCV`, and Sections 2.1 and 2.3–2.5 (pp. 4–5) name the relevant tools for each mechanism. A new Table 1 (p. 5) summarizes built-in prevention and detection support across eight packages, replacing the earlier table in Section 8.4.

### Comment J6

> Page 3, text going off right margin.

**Response:** Fixed on p. 3 and across all code and output listings; no line runs into the right margin in the revised PDF.

### Comment J7

> Overall the text and example code/output is OK, but sometimes the output is excessive. For example pages 9, 12, 14 are all code and output. Other pages 15–17 are half code/output or more. Can the paper be modified to include more discussion of the output between big output chunks? Maybe the R package needs to be modified to print less output?

**Response:** We agree and changed both the package and the paper. In version 0.4.1, `summary()` prints less by default: for a fit, one line summarizes the per-fold audit (`folds = TRUE` prints up to five rows of the table); for an audit, the Mechanism Risk Assessment table is omitted, because the Interpretation already names any flagged mechanism (`details = TRUE` prints it). The fit listings (Sections 4.2–4.3, pp. 10–12) and the audit listing (Section 4.5, pp. 13–14) show this shorter output; Section 4.6 shows only the new workflow steps, and each remaining output is followed by a short interpretation paragraph.

### Comment J8

> I was interested in leakage from data with groups and stratification. After reading the man pages, I tried running bioLeak::make_split_plan(mode = "subject_grouped",stratify=TRUE), which seemed to me the right function and arguments for my data. I observed that the resulting fold assignments did respect the grouping (no leakage), but not the stratification. In particular, counts of rows per stratum and fold were no better than random, which is very different from other packages (scikit-learn StratifiedGroupKFold and mlr3resampling yield fold assignments much better than random in terms of row counts per stratum and fold). This is the case for example in these medical data https://zenodo.org/records/12954673 in which the patient ID is the grouping variable, and the output (oym = one year mortality) is the stratification variable. Can the algorithm that is used for fold assignment in this case please be explained in the paper? Or at least documented in more detail on the man page? help(make_split_plan) says "For grouped modes, stratification is applied at the group level (by majority class per group) if 'outcome' is provided" but more details about the algorithm would be appreciated.

**Response:** We agree. The default (`stratify_method = "groups"`) assigns each group its majority class and deals groups round-robin across folds, balancing group counts rather than row counts. Version 0.4.1 adds `stratify_method = "rows"`, which places groups largest-first into the fold keeping class row shares most even (the `StratifiedGroupKFold` criterion); both methods are documented on `?make_split_plan` and in Section 4.1 (p. 9). With unequal group sizes (40 groups, 5 folds, 200 datasets), the mean largest fold deviation in case share dropped from 0.134 (`"groups"`) and 0.208 (unstratified) to 0.022 (`"rows"`), as recorded in `NEWS.md`.

### Comment J9

> Also on this point, it seems that there are conflicting goals for the different software for stratification and groups. Goal of scikit-learn and mlr3resampling is to get similar proportions of _rows_ per stratum and fold, whereas goal of bioLeak seems to be similar proportions of _groups_ per stratum and fold. Can this point please be discussed in the paper? Which splitting mechanism would be better in what circumstances?

**Response:** Discussed in Section 4.1 (p. 9): row balance suits metrics computed over rows (such as pooled AUC), group balance suits settings where each group is an evaluation unit, and the two coincide when groups have similar sizes and constant outcomes.

### Comment J10

> Package installation could be improved. I did install.packages("bioLeak") which did not work, error SummarizedExperiment not available. After installing that from BioC, repeating the bioLeak install worked. It would be more user-friendly if the first install.packages() worked, is that possible somehow?

**Response:** Moved `SummarizedExperiment` from `Imports` to `Suggests`, so `install.packages("bioLeak")` now works without Bioconductor; `SummarizedExperiment` input without the package stops with an install hint (Section 8.3, p. 30).

---

## Reviewer K

> Strengths: A major strength of the package is the combination of four types of data leakage within a single tool. The approach relies on the relevant use of S4 objects for each key step of the process (including LeakFit, LeakSplit, LeakAudit, LeakDeltaLSI, and LeakTune). The leakage audit is generated in HTML format, allowing the user to easily understand the output and audit results. The implementation of the Delta_lsi metric allows for an effective comparison between a model with leakage (leak_model) and a leak-aware_model, utilizing the Huber loss function (Huber_loss). The paper presents rigorous experiments, including simulations for each type of leakage, complemented by a case study applied to real-life data.

Thank you for the encouraging remarks and constructive comments. (As a minor clarification now reflected in the text, `LeakTune` is an S3 class rather than S4.)

### Comment K1

> The default setting perm_refit = "auto" triggers a full model retraining for each permutation, which is computationally expensive. In fact, the author had to disable this option (perm_refit = FALSE) for their own simulations to avoid computation times exceeding 30 hours, accepting a slightly inflated false positive rate of 10%. Please implement a clear software warning to alert the user about this issue (Sections 4.4 and 6.2).

**Response:** `audit_leakage()` now prints a message giving the number of model fits (`B × folds`) before refitting under `perm_refit = "auto"`, and also reports when `"auto"` falls back to fixed predictions. The message appears in the Section 4.5 listing (p. 13), and the cost and simulation choice are explained in Sections 4.5 (p. 14) and 6.2 (p. 22). With the updated fixed-prediction null in 0.4.1, its type-I error in the regenerated simulations is 6.1% across 180 null datasets (5.0–8.3% by sample size), within the nominal 5% Monte Carlo limit.

### Comment K2

> The paper contains an excessive amount of code with numerous repetitions. Code is first used to explain each feature individually (Sections 4.1 to 4.4 and Section 5) and is then simply repeated to illustrate the entire workflow together (Section 4.5). Is this repetition really necessary?

**Response:** Agreed. Section 4.6 (p. 15, formerly Section 4.5) now reuses the objects from Sections 4.1–4.3 and shows only the new steps (repeated split plan, audit, `delta_lsi()`, and HTML report).

### Comment K3

> Section 6.2, dedicated to the main simulation, uses a tabular representation (Tables 2 and 3), while Section 6.3, covering supplementary analyses (split-mode and target-scan), favors figures (Figures 2 a, b, c, d). It would be clearer and more relevant to standardize the presentation by prioritizing visual representations (figures) for all results.

**Response:** Partly adopted. The main simulation is shown in Figure 2, and the former Tables 2 and 3 are merged into one compact two-panel Table 3. Table 4 is kept as a table because its 20 cells pool 10 runs each and the text refers to exact cell values; target-scan results remain visual in Figure 3.

### Comment K4

> The paper promotes certain features that are not currently available. For instance, hyperparameter tuning (tune_resample()) currently excludes survival models. Also, regarding the calculation of Delta_LSI, the randomization options by_group and within_batch are not yet implemented and automatically fall back to a basic random method (iid) with a warning (Section 5 and Section 9.2). It will be best if the author highlights implemented features only.

**Response:** Fixed. Survival limits are now stated plainly in Sections 4.2 (p. 11) and 4.7 (p. 17) and Table 6 (p. 33). In `delta_lsi()`, the Nadeau–Bengio corrected *t*-test applies to every `exchangeability` value and the argument is only recorded (Section 5, p. 18; Section 9.2, p. 33); `by_group` and `within_batch` are no longer presented as separate procedures.

---

## Reviewer L

Thank you for these three thorough critiques, each of which identified a genuine issue and materially improved both the package and the manuscript.

### Major Comment 1

> Major 1: The batch-association diagnostic tests fold × batch rather than batch × outcome, and its alarm direction runs opposite to the confounding risk.
>
> Section 4.4 describes this diagnostic in two inconsistent ways. The first paragraph (p. 11) states that it assesses "whether fold assignment is related to batch or study structure," whereas the second paragraph (p. 11, "batch_cols names the column tested for batch–outcome association;") and the summary explanation on p. 13 refer to it as a "batch–outcome χ² test." The reported numerical output confirms that the test evaluates a fold × batch contingency table, not a batch × outcome one. Specifically, the audit summary on p. 12 reports χ² = 6.000, df = 20, p = 0.999, and Cramér's V = 0.1118. With 5 folds and 6 batches, the degrees of freedom compute exactly as (5 − 1)(6 − 1) = 20, and Cramér's V = √(6 / (120 × 4)) = 0.1118. By contrast, for a binary outcome across 6 batches, a real batch × outcome table would yield df = (6 − 1)(2 − 1) = 5.
>
> More critically, a fold × batch independence test cannot detect batch confounding, and its alarm logic operates in the direction opposite to the actual confounding risk. Performance inflation due to batch effects requires two necessary conditions: (i) batch is associated with the outcome; and (ii) the same batch appears in both the training and test partitions. Because the fold × batch table omits the outcome variable entirely, it provides no information about condition (i). Moreover, the low association observed in the toy example (V ≈ 0, p ≈ 1) indicates that batches are uniformly distributed across folds, which means condition (ii) is fully satisfied and batch information crosses fold boundaries. Yet the confounding_alignment diagnostic treats this situation as benign. Conversely, under a batch-blocked design (batch_blocked), where each fold strictly contains distinct batches, a recommended configuration that eliminates condition (ii), the table forms a block-diagonal matrix with V = 1. This safe design would be falsely flagged as dangerous.
>
> Revision suggestions:
> 1. Revise terminology: Unify all descriptions in Section 4.4 (pp. 11, 13) as a "fold–batch association test," clearly state what the diagnostic measures, and explicitly clarify that it does not assess batch–outcome confounding.
> 2. Incorporate an outcome-level test: Provide a direct batch × outcome association test (or report the corresponding contingency table and test statistic) to assess whether batch carries predictive signal for the target variable.
> 3. Restructure the alarm mechanism: Update the confounding_alignment decision rule so that an alarm is triggered only when both necessary conditions co-occur: batch is associated with the outcome, and batch identity spans training and test folds. Ensure that intentionally grouped designs (such as batch_blocked or study_loocv), where V = 1 is expected by construction, are exempt from false alarms.

**Response:** We implemented all three suggestions. The manuscript and the Details section of `?audit_leakage` now distinguish the batch–outcome test from the descriptive fold–batch test, and `summary()` prints both alongside the share of test rows whose batch appears in training (`span_frac`; Section 4.5, pp. 13–14).

The new batch–outcome test counts one observation per independent unit whenever the split plan records a subject or group column (including `study_loocv`, `combined`, and `rsample` grouped plans), using chi-square with Cramér's *V* for classification and Kruskal–Wallis with ε² for regression. Time-series plans without a group column and survival outcomes are not tested, and within-subject batch variation is reported descriptively as an effect size (limits stated in Section 9.2, p. 33, and `?audit_leakage`).

`confounding_alignment` now fires only when the Holm-adjusted batch–outcome test is significant at α = 0.05 with at least a small effect (*V* ≥ 0.1 or ε² ≥ 0.01) and `span_frac > 0`, so blocked designs (`batch_blocked`, `study_loocv`) are never flagged. Across 14 null designs (200 datasets each, nominal 5%), null flag rates were 0.000–0.080 (limit 0.096) and power under a clear association was 0.98–1.00. In the case study (Table 5, p. 28), study is linked to the outcome (*V* = 0.198); study-LOOCV is not flagged (`shared study = 0.000`), while row-wise CV is (`shared study = 1.000`).

### Major Comment 2

> Major 2: The manuscript never empirically demonstrates its core motivating mechanism: real subject overlap leakage under row-wise resampling versus subject-grouped resampling.
>
> Preventing the optimistic bias that arises when repeated measurements are split across training and test folds (Section 2.2, p. 4) is presented in the abstract and introduction as the primary motivation for bioLeak. However, none of the three empirical sections (Sections 4, 6, and 7) actually compares row-wise resampling with subject-grouped resampling on data containing subject-level repeated measurements:
>
> (Sections 4.1–4.3, pp. 7–11) fit_guarded and fit_leaky use exactly the same subject_grouped splits. Section 4.3 does not compare row-wise CV with subject_grouped CV; instead, it creates fit_leaky by injecting an explicit label-derived feature (leak_subject, the per-subject mean of outcome == "case", p. 10) while simultaneously changing the preprocessing specification from zscore to none. In addition, the synthetic predictors x1, x2, and x3 (rnorm(n)) in Section 4.1 (p. 7) are generated independently across all 120 rows, with zero within-subject correlation (ICC(X) = 0), which means that even applying row-wise splitting cannot induce subject-identification leakage in df.
>
> (Section 6.1, p. 22) All main simulation runs fix the resampling design as 5-fold subject_grouped CV. As explicitly acknowledged in the text on p. 22, the subject_target_proxy condition "injects a label-derived subject-level proxy feature; it does not simulate real subject overlap (Section 2.2), which requires splitting repeated observations of the same subject across training and test folds."
>
> (Sections 7.1–7.2, pp. 27–29) The comparison of split designs between Guarded (no FS) and Naive (no leakage) evaluates study_loocv versus 5-fold row-wise CV across 14 studies, which addresses study-level heterogeneity (Section 2.3), not within-subject repeated measurements (Section 2.2).
>
> Revision suggestions:
> 1. Add a clean ablation comparison for real subject overlap: Include a minimal demonstration (in Section 4 or Section 6) that keeps the feature matrix and preprocessing exactly identical while comparing naive row-wise CV with subject_grouped CV on data satisfying the following conditions: (i) predictors carry subject-specific baseline structure (ICC(X) > 0, unrelated to the outcome); (ii) the outcome is correlated or fixed within subjects (ICC(Y) > 0).
> 2. Unify the comparison target in the worked example: In Sections 4.2–4.3, keep the preprocessing settings identical between fit_guarded and fit_leaky so that the comparison isolates a single factor, and clarify in Section 4.3 that leak_subject demonstrates target-proxy leakage (Section 2.5), not subject-overlap leakage (Section 2.2). (As a secondary related issue, the single-seed leaky AUC of 0.92 on p. 11 is roughly two standard errors above the theoretical population AUC of leak_subject alone (approximately 0.872 under the Section 4.1 data-generating process); reporting multi-seed averages or noting sampling variability would prevent overinterpretation.)

**Response:** New Section 4.4 (p. 12; `replication.R` Section 1b) adds the requested ablation with identical features, guarded preprocessing, and random-forest learner (40 subjects × 5 rows, subject-constant outcome independent of 10 predictors). Over 20 datasets with ICC(X) = 0.7, row-wise CV averaged AUC 0.800 (SD 0.037) versus 0.499 (SD 0.098) for subject-grouped CV; with ICC(X) = 0, both were at chance (0.493, SD 0.049 vs. 0.491, SD 0.068).

In Sections 4.2–4.3 (p. 11), `fit_guarded` and `fit_leaky` now use identical splits, preprocessing, and learner, and `leak_subject` is explicitly described as target-proxy leakage (Section 2.5). We also report 50-seed averages alongside the single-seed values: 0.506 (SD 0.065) guarded and 0.855 (SD 0.039) leaky.

### Major Comment 3

> Major 3: The near-duplicate detection lacks null calibration, uses uncentered gene expression profiles, relies on an unspecified flagging rule, and is interpreted self-contradictorily in the case study.
>
> The near-duplicate detection module in audit_leakage() raises four methodological and logical issues in Sections 4.4 and 7.2:
>
> (Section 4.4, pp. 12–13): In the three-dimensional Gaussian toy example (x1, x2, x3 ~ N(0, 1)), the audit flagged 19 cross-fold pairs (Scope: train/test only) with cosine similarity ≥ 0.995. By the Archimedean cap-box theorem, the cosine similarity between independent three-dimensional isotropic Gaussian vectors is uniformly distributed on [−1, 1], so P(cos ≥ 0.995) = (1 − 0.995) / 2 = 0.0025. When n = 120 is split into 5 equal-sized folds of 24 rows, the number of cross-fold pairs is C(120,2) − 5·C(24,2) = 7,140 − 1,380 = 5,760, giving a null expectation of 5,760 × 0.0025 = 14.4 pairs under pure randomness (please clarify whether the 19 pairs are counted under a different pairing scope). The observed 19 pairs therefore represent only a 19 / 14.4 ≈ 1.32-fold enrichment over noise. Although the text on p. 13 acknowledges this as a low-dimensional artifact, the software sets duplicate_overlap = TRUE in the mechanistic risk assessment while printing [OK] Modest non-random signal in the interpretation block. Neither the decision rule that sets flagged = TRUE nor the reconciliation rule that still outputs [OK] is specified.
>
> (Section 7.2, p. 30): In the ovarian cancer case study (N = 2,015 samples, G = 2,000 genes), computing raw cosine similarity (or sample-centered Pearson correlation) without first centering each gene across samples causes the similarity scores to be dominated by the shared gene-level baseline expression profile μ. Moreover, out of C(2015,2) = 2,029,105 total pairs, the flagging rate among cross-fold pairs under row-wise 5-fold CV is 33,885 / [2,029,105 − 5·C(403,2)] = 33,885 / 1,624,090 ≈ 2.09%, whereas under study_loocv it is 21,435 out of approximately 1.86 million cross-study pairs (≈ 1.15%). This indicates that the flagged pairs are highly concentrated within studies, reflecting shared platform/batch baselines rather than cross-study duplicate patients.
>
> Self-contradictory interpretation of cross-fold duplicates under study_loocv (Section 7.2, p. 30): Page 30 states that the 21,435 guarded pairs "were filtered to those spanning training and test partitions in at least one fold," yet two sentences later claims that "the study-LOOCV design already keeps duplicate samples from the same study on the same side of each fold, so duplicates do not inflate the guarded AUC." These two statements contradict each other: under study_loocv, any pair spanning training and test partitions must by definition span two different studies. If these 21,435 cross-study pairs are genuine biological duplicates, study_loocv would not prevent them from inflating the guarded AUC; if they do not inflate the guarded AUC, they are not genuine duplicates.
>
> Revision suggestions:
> (1) Center features by column (gene) and report null enrichment: Before computing pairwise similarities, center (and optionally standardize) each feature column across samples within the reference matrix, and report the expected number of random pairs along with the enrichment ratio relative to the null baseline.
> (2) Document the flagging and aggregation rules: Specify in both the manuscript and the documentation the threshold rule that sets duplicate_overlap = TRUE, and how the interpretation string is derived when individual mechanisms are flagged.

**Response:** Duplicate detection now centres columns before computing similarities, requires similar row norms and a small Euclidean distance, and reports only identical rows with fewer than five features. `audit_leakage()` also computes and prints an expected chance count and enrichment ratio (`info$duplicate_null`) from a Gaussian copula preserving marginal distributions and rank correlations (mean expected counts stayed within ~25% of observed across 40 duplicate-free Gaussian, skewed, and discrete datasets; clustering beyond rank correlation is noted as a limit on `?audit_leakage` and in Section 9.2, p. 33). The Section 4.5 worked example (p. 14) now reports 0 pairs against 0.0 expected. All mechanism-summary and interpretation rules are documented on `?audit_leakage` and summarized in Section 4.5 (p. 14), and flagged mechanisms are now listed directly without conflicting `[OK]` text.

While re-running the case study, we found a bug in our submitted `replication.R`: reference columns were selected by an `"X"` prefix, retaining only 3 of the 2,000 genes (`XRCC4`, `XPO1`, `XPA`) for the target scans, duplicate screen, and first-PC leak feature (so the submitted 21,435 and 33,885 counts came from 3 or 6 columns). Fixing this to use all 2,000 genes did not change case-study AUCs or Delta-LSI, and Section 7.2 (pp. 27–29) reports the corrected results.

With both fixes in place, the Section 7.2 contradiction is resolved (p. 28): study-LOOCV finds 0 cross-fold pairs, while row-wise CV finds 1,968 pairs, all within single studies (1,965 in `GSE51088`, 3 in `GSE8842`, against 0.0 expected; most persist with the 2,000 genes alone). Study holdout keeps these pairs on one side of each fold whereas row-wise CV splits them; because the chance count does not model study clustering, Section 7.2 (pp. 28–29) explicitly notes they are not presented as proof of duplicated patients.

---

## Additional Corrections

We replaced the BCa bootstrap and sign-flip test in `delta_lsi()` with the Nadeau and Bengio (2003) corrected resampled *t*-test using folds per repeat as the effective size (Section 5, pp. 18–20). In the case study, robust Delta-LSI changed from 0.181 (95% interval [0.174, 0.187], *p* < 0.001, tier A) to 0.176 (95% interval [0.112, 0.241], *p* = 0.0017, tier C; Delta-metric = 0.175), and Section 7.2 (p. 29) clarifies that this paired comparison holds the split fixed (measuring feature selection plus leak features: 0.175 vs. 0.074 + 0.091). The null calibration now calls `delta_lsi()` directly (0 of 100 rejected; limit 11.5%).

All simulation values were regenerated under `bioLeak` 0.4.1 and outdated calibration prose was updated. Smaller fixes clarify that `LeakTune` is S3, mention the `combined` split mode, list both `rmse` and `cindex` for regression, note default winsorization, and remove an unintended row-index predictor from Section 5.1 of `replication.R` (which shifted case-study Delta-LSI in the third decimal). The full script ran in 60 min on an Apple M4 Mac mini with four workers (Section 11, p. 34); it now fixes the collation locale, which sets the order of the case-study folds.

Sincerely,

Selçuk Korkmaz
