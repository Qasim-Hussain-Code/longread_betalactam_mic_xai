# results

The gate came back a conditional pass. The cohort is real and the rule caller
really does miss a lot of resistance, but the negative controls are not null, so
I cannot yet tell a mechanism from an annotation artefact. The modelling tables
were run to prove the pipeline works end to end, not to make a claim. Do not
quote them.

What I would stand behind:

| file | holds |
| --- | --- |
| `tables/gate0a_cohort_full.csv` | isolate and S/I/R counts per species and drug |
| `tables/gate0b_baseline_discordance_full.csv` | where the rule caller is wrong, per drug |
| `tables/gate0_annotation_confound_full.csv` | annotation richness and age against the MIC |
| `tables/qc_annotation_confound.csv` | the same test on the full cohort |
| `tables/paired_read_subset.csv` | which isolates have both read types |
| `tables/lineage_coverage.csv` | how many isolates got an MLST type |
| `provenance.json` | sources, package versions, annotation dates |

What I would not, until the genomes are annotated again the same way:

| file | why not |
| --- | --- |
| `tables/gate0b_univariate_signal_full.csv` | the housekeeping controls come out significant too |
| `tables/ablation_metrics.csv` | the features carry the annotation with them |
| `tables/shap_*.csv` | explains a model fitted on those features |
| `tables/model_vs_rules.csv` | the comparison is not fair yet |
| `figures/fig2*`, `fig3*`, `fig5*`, `fig6*` | drawn from the tables above |
