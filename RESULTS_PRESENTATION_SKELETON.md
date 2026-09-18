# Results — presentation skeleton and defensibility map

Source of truth for content: `RESULTS_six_sections_DRAFT.md` (2026-09-17/18, leakage-corrected rerun).
This file is a navigation layer on top of it, not a replacement — use it to check structure and
defensibility before merging the draft back into `Chapter_3_Methylomics_sex_stratified.md`, whose
results section is currently the *older*, differently-numbered version (3.4.3, 3.4.8–3.4.10, 3.5, 3.6)
and has not yet absorbed the six-section rewrite.

## 1. Outline → section map

| Your outline point | Draft section | Headline to lead with | Primary evidence |
|---|---|---|---|
| Cohort, QC, blood cell composition | 3.4.1 | 689 samples (354 RA/335 Ctrl, 492F/197M); 412,492/485,577 probes retained; composition shift is disease-driven, not sex-driven | Table 3.1–3.3, Fig 3.1–3.4 |
| Sex-stratified DM — no SV | 3.4.2 (first half) | 0 FDR-significant CpGs either sex (inflated, uncorrected); interaction model well-calibrated, 16 CpGs FDR<0.05 | Table 3.4–3.5, Fig 3.5–3.6 |
| Sex-stratified DM — with SV | 3.4.2 (second half) | Female 7 FDR-sig CpGs after SVA; male 0 | Table 3.6, Fig 3.7–3.8 |
| Differentially methylated regions | 3.4.2 (DMR subsection) | 2,654 female / 2,375 male region-FDR<0.05; 550 shared genes | Table 3.7, Fig 3.9 |
| Co-methylation networks + candidate CpG pools | 3.4.3 | Female 10/10 modules RA-associated, male 1/7; top modules cross-preserved (Zsummary 54/44); 864F/733M module×DMR candidate pool | Table 3.8–3.10, Fig 3.10–3.11 |
| Diagnostic panel, unfiltered module×DMR pool (no MR) | 3.4.3b (Pipeline 1) | 84F/54M-CpG panel, nested AUC 0.86/0.84, first panel to clear external validation on ≥1 cohort per sex | Table 3.10b–3.10i, Fig 3.10h–i, 3.11b–d |
| Causal prioritisation: MR + colocalisation | 3.4.4 (Pipeline 2, part 1) | 14F/15M CpGs FDR<0.05, mostly MHC; coloc supports only 3/27, refutes 18/27 | Table 3.11–3.12b, Fig 3.12–3.15 |
| Sex-specific biomarker panels + diagnostic performance | 3.4.5–3.4.6 (Pipeline 2, parts 2–3) | 7F/5M-CpG MR-filtered panel, nested AUC 0.75/0.68, **fails external validation in both sexes**; cell composition alone out-discriminates every panel | Table 3.13–3.19, Fig 3.16–3.22 |
| Diagnostic panel, sex×RA interaction CpGs | 3.4.6b (Pipeline 3) | 16-CpG panel, no better than MR panel, worse than unfiltered pool, in both sexes | Table 3.24 |
| Diagnostic panel, CellDMC cell-type-specific DM | 3.4.6c (Pipeline 4) | 11F/5M-CpG panel still fails externally (male: every algorithm ≤ chance) — rules out cell-composition confounding as the *complete* explanation | Table 3.19b |

Functional enrichment (11_FUNCTIONAL_ENRICHMENT) isn't a numbered outline point but is folded into 3.4.6 as
supporting context — correctly, since it's a property of each panel/pool rather than a standalone result.

## 2. Why this structure is defensible

The draft already does the two things that make a multi-pipeline ML/omics results chapter hold up under
examination, and you should keep both:

- **It reports the null and weak results as prominently as the positive ones** — 0 DMPs without SVA, 0
  RA-associated modules in males (unconsolidated), MR-filtered panels failing external validation in both
  sexes, CellDMC panel failing externally too. Findings 5 and 8 in the Key Findings block exist specifically
  to stop a reader concluding "the panel works" when it doesn't.
- **It runs the same procedure on multiple candidate pools (Pipelines 1–4) instead of reporting only the
  best one.** This pre-empts the obvious cross-examination question ("why this panel and not another") by
  showing you tried the alternatives and comparing them on the same axes (Table 3.16, 3.18b).

## 3. Pre-submission checklist (concrete, verified against the repo)

1. **Merge, don't leave parallel.** `Chapter_3_Methylomics_sex_stratified.md` still carries the old
   section numbers (3.4.3, 3.4.8–3.4.10, 3.5, 3.6) and an older Key Findings block with inline
   `<span style="color:red/blue">` correction notes (e.g. finding 5's GSE228104 mix-up, the "added
   2026-09-17" Pipeline-1 addendum). Until this is replaced with the six-section version, the chapter file
   and the results draft disagree with each other — the single most examiner-visible risk right now.
2. **`METHODS_diagnostic_classifier.md` mixes a superseded panel with the current one.** It documents an
   earlier 12F/9M-CpG combined panel (pre "MR moved before feature selection") with a female Random Forest
   external AUC of 0.791 after granulocyte adjustment — a real number, not an error, but from a design the
   same file later says was superseded by the current 7F/5M MR-prioritised panel (external best only 0.59,
   Table 3.17 in the draft). Anyone quoting "0.791" without that context would misrepresent the current
   panel's validation. Either excise the superseded-panel numbers or move them into a clearly labelled
   "earlier design, superseded" subsection so they can't be cited as the current result.
3. **The LBR (LASSO+Boruta+RFE) ensemble comparison isn't in the six-section draft at all**, even though it
   exists in the data (`09_FEATURE_SELECTION/*_lbr*.csv`, `10_DIAGNOSTIC_CLASSIFICATION/*_lbr*.R`) and even
   appears once in `METHODS_diagnostic_classifier.md` (female module×DMR LBR panel: nested AUC 0.833,
   external SVM AUC 0.773 on GSE111942 — competitive with Pipeline 1's 0.856/0.831). Decide deliberately:
   folding it in as a one-paragraph sensitivity check ("the ensemble choice doesn't drive the result") would
   strengthen defensibility; leaving it out silently invites the question of why it was run but not reported.
4. **Delete the drafting notes before submission** — the draft's own header says so, and there are several
   bracketed `*[...]*` notes and a `[Corrected 2026-09-18: ...]` aside still in the body (e.g. the
   MHC/non-MHC count correction in 3.4.5). Do a final pass once the chapter merge is done, not before,
   since some are still load-bearing corrections.
5. **Keep the other parallel variants (moduledmr_enet, noMHC, lbr_moduledmr, celldmc-capped-at-1000) as
   footnote-level mentions, not full pipelines.** The draft already does this correctly (e.g. the elastic-net
   LASSO substitution in 3.4.3b is one paragraph, not a fifth pipeline). Four fully narrated pipelines is
   already a lot for one results chapter; a fifth or sixth would dilute the argument and invite "why stop
   here" more than it would add rigor.

## 4. If you want a shorter chapter instead

Sections 3.4.6b (Pipeline 3, interaction panel) and 3.4.6c (Pipeline 4, CellDMC panel) are both confirmatory
negative results — they close off follow-up questions rather than advance the main argument. If length is a
concern, these are the two candidates to condense to a half-page "we also checked X and Y; both failed to
validate, for the same reasons" paragraph with the full tables moved to an appendix, rather than kept as
full standalone subsections. Pipelines 1 and 2 (module×DMR unfiltered vs MR-filtered) should stay full-length
in the main text — they carry the chapter's central causal-vs-diagnostic argument (Key Finding 4).

## 5. Blood cell-type coverage: what this deconvolution can and cannot see

Verified directly against `02_CELLTYPE_DECONVOLUTION/TABLE/celltype_fractions.csv` (689 samples), not just
quoted from the draft prose.

**Reference panel.** Cell-type fractions come from EpiDISH's RPC algorithm run against the Reinius et al.
(2012) purified whole-blood reference (`EpiDISH::centDHSbloodDMC.m`, 310 of 333 reference CpGs retained
after probe filtering). That reference resolves exactly **7 cell types**: B cells, NK cells, CD4+ T cells,
CD8+ T cells, monocytes, neutrophils, eosinophils. **Basophils are not part of this reference panel at all**
and are never estimated for any sample — a real, structural limitation of the 7-cell Reinius panel (basophils
are the rarest circulating leukocyte, ~0.5–1%, and are typically the first cell type dropped from purified
methylation references), not a data-quality problem specific to this cohort.

**Present vs. effectively absent, per sample.** Not all 7 modelled cell types are estimated as actually
present with equal reliability — the fraction of the 689 samples where RPC returns *exactly* 0 for a given
cell type is informative on its own:

| Cell type | Cohort mean fraction | % of samples estimated as exactly 0 | Interpretation |
|---|---|---|---|
| Neutro | 0.699 | 0.0% | always present — dominates the mix, as expected for whole blood |
| Mono | 0.064 | 0.0% | always present |
| CD4T | 0.107 | 3.9% | present in the large majority of samples |
| NK | 0.059 | 5.1% | present in the large majority of samples |
| CD8T | 0.052 | 16.7% | present in most samples, but unresolved (returned as absent) in about 1 in 6 |
| B | 0.018 | 26.3% | present in most samples, but unresolved in about 1 in 4 |
| Eosino | 0.001 | 99.1% | **effectively not detected for this cohort** — RPC returns ~0 for almost every sample; treat the mean (0.001) as noise, not a biological estimate |

The B/CD8T/Eosino zero-inflation is a known behaviour of reference-based deconvolution at low true cell
proportions (RPC has no floor that forces a nonzero estimate), not evidence that RA or control samples
specifically lack these cells. Neutro and Mono are the only two cell types estimated as present in literally
every sample.

**Estimated fractions by RA status, within each sex** (mean; reproduces and independently verifies
Table 3.3b of `RESULTS_six_sections_DRAFT.md` — Figure 3.4, `02_CELLTYPE_DECONVOLUTION/FIGURE/celltype_fractions.png`):

| Sex | Group | n | B | NK | CD4T | CD8T | Mono | Neutro | Eosino |
|---|---|---|---|---|---|---|---|---|---|
| Female | Control | 239 | 0.024 | 0.072 | 0.133 | 0.071 | 0.060 | 0.639 | 0.000 |
| Female | RA | 253 | 0.012 | 0.039 | 0.087 | 0.038 | 0.061 | 0.763 | 0.001 |
| Male | Control | 96 | 0.027 | 0.086 | 0.127 | 0.059 | 0.073 | 0.630 | 0.000 |
| Male | RA | 101 | 0.010 | 0.056 | 0.078 | 0.035 | 0.070 | 0.748 | 0.003 |

Neutrophil expansion and reciprocal contraction of every lymphocyte fraction (B, NK, CD4T, CD8T) in RA holds
in **both sexes separately**, each at Wilcoxon p < 2×10⁻⁴ (females p < 1×10⁻¹² for every one of these five
fractions; males p ranges 3.7×10⁻¹¹ to 1.8×10⁻⁴) — independently recomputed here and matching the draft
exactly. Monocytes and eosinophils show no RA-vs-control difference in either sex (female p = 0.94/0.60,
male p = 0.17/0.09). The only fractions that differ *by sex* are monocytes (higher in males, both within
controls, p = 2.1×10⁻⁶, and within RA, p = 5.7×10⁻³) and NK (higher in males within RA, p = 5.1×10⁻⁵) — small
(~1 percentage point) shifts that do not touch the neutrophil/lymphocyte axis carrying the disease signal.
This is the basis for the draft's claim that the composition shift is a disease effect, not a sex effect.
