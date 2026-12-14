# Evidence-to-conclusion rules

Use these rules after the analysis tables and figures have been generated. The aim is to make conclusions traceable to the study design and saved results.

Create a `results_summary.md` (or the project's equivalent report) before finishing. Every numeric statement in it should cite the exported table or figure that produced it. Keep unsupported hypotheses in a separate “next validation” section rather than mixing them into the results.

## Separate the levels of evidence

| Evidence | Supported statement | Unsupported statement |
| --- | --- | --- |
| Taxonomic composition plot | Relative proportions differ visually among samples/groups | A taxon is absolutely more abundant or biologically active |
| Alpha-diversity test | Observed diversity metric differs by group in the analyzed data | Ecosystem function differs or diversity caused a health/outcome change; depth-confounded richness claims without depth control |
| PERMANOVA | Community dissimilarity is associated with the tested grouping/term | Groups have equal dispersion or that the group caused the change |
| PERMDISP | Group dispersions differ | Groups necessarily differ in centroid composition |
| Differential abundance | A feature differs under the chosen model after adjustment | The feature is a universal biomarker or causal agent |
| Environmental ordination/correlation | Environmental variables explain/associate with community variation | Environmental change causally drives the microbial pattern |
| FAPROTAX trait table / functional redundancy | Predicted taxonomic trait coverage or redundancy was summarized | Function abundance was measured, or functional redundancy alone proves group enrichment |
| FAPROTAX abundance-weighted differential test / PICRUSt2 / Tax4Fun2 | Predicted potential for a function differs or is associated under the stated method | Gene expression, enzyme activity, or metabolic flux was measured |

## Required conclusion sequence

1. Restate the study question and the prespecified group/outcome.
2. Report the final number of samples, features, taxonomic rank, filters, normalization, and statistical method.
3. Report alpha diversity with the metric, group direction when applicable, test statistic, raw and adjusted p-value, and sample size.
4. Report community structure with distance metric and ordination, PERMANOVA R2/F/p (adjusted when multiple terms or contrasts are tested), and PERMDISP result. Mention batch or confounding variables when modeled or when not available.
5. Report differential taxa with direction, effect/score, adjusted significance, and consistency across a second defensible method when feasible.
6. If environmental variables are analyzed, state whether they explain community variation and whether the evidence is univariate, multivariate, or model-adjusted.
7. If functions are predicted, label every result as predicted potential and require direct validation before mechanistic claims.
8. End with the supported conclusion, then limitations and the next validation step.

For an alpha-diversity claim, verify that the exported manifest states the rarefaction or normalization choice and report library-size behavior. A significance test on unrarefied richness or Shannon diversity can reflect sequencing depth and must be framed with that limitation.

For FAPROTAX, distinguish the documented outputs:

- `trans_func$cal_func()` produces a binary feature-by-trait prediction table.
- `cal_func_FR(abundance_weighted = FALSE)` summarizes taxon coverage/functional redundancy, not direct function abundance.
- The abundance-weighted `cal_func_FR(abundance_weighted = TRUE)` plus `trans_diff` pattern in `microeco_tutorial/14-Other_examples.Rmd` is a predicted-function group comparison.
- None of these are measurements of gene expression, enzyme activity, or metabolic flux.

## Language patterns

Prefer:

- “Samples from group A showed lower observed richness than group B (median X versus Y; Kruskal-Wallis adjusted p = ...).”
- “Bray-Curtis community structure differed by group (PERMANOVA R2 = ..., p = ..., adjusted when applicable); PERMDISP was/was not significant, so centroid and dispersion interpretations are ... .”
- “Taxon X was enriched in group A under method Y (effect/score ..., adjusted p = ...).”
- “pH was associated with community variation in db-RDA (model p = ...), but the observational design does not establish causality.”
- “FAPROTAX predicts a higher relative potential for function Z in group A; direct measurement is required to test activity.”

Avoid:

- “Taxon X causes ...”
- “Function X increased ...” when only a prediction was run.
- “The communities are identical” after a non-significant test.
- “More diverse means healthier” unless health/disease outcome validation is part of the study.
- “Significant” without naming the test, contrast, correction, and dataset.

## Multi-method differential abundance

Different methods answer related but non-identical questions. Report method agreement as a sensitivity result. If methods disagree:

1. retain the full result tables;
2. explain the design and data features relevant to each method;
3. use a prespecified primary method;
4. do not claim a universal biomarker from one favorable output.

## Automated evidence summary

After `run_workflow.R`, run:

```text
Rscript scripts/summarize_results.R --outdir RESULTS
```

Use the generated `results_summary.md` as the numerical evidence sheet. Each claim must remain tied to the cited exported table or figure. Edit the wording for the biological question, but do not add an effect direction, adjusted p-value, functional mechanism, or causal statement that is absent from those files.

## Controls and scope

Check negative extraction controls, no-template controls, mock communities, batch, DNA input, amplicon region, primer bias, 16S copy-number variation, and taxonomic resolution. If these are unavailable, state the limitation rather than inferring their absence.

For human studies, conclusions should describe associations in the sampled population unless the design supports causal identification. For environmental studies, avoid extrapolating beyond the measured sites, depths, times, and covariates.
