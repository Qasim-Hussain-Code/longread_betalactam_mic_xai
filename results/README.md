# results/

## status: Gate 0 only. The modelling tables here are provisional.

Gate 0 returned a **conditional pass**. The cohort is real and the baseline
rule caller really does miss a lot of resistance, but the negative controls are
not null, so the mechanism signal cannot yet be told apart from an annotation
artefact. The ablation and SHAP tables were produced to prove the pipeline runs
end to end, not to support a claim. Do not quote them.

What is safe to quote:

| file | holds |
|---|---|
| `tables/gate0a_cohort_full.csv` | isolate and S/I/R counts per species and drug |
| `tables/gate0b_baseline_discordance_full.csv` | rule-caller false positives and negatives against measured MIC |
| `tables/paired_read_subset.csv` | which isolates have both Illumina and long reads |
| `tables/lineage_coverage.csv` | MLST typing coverage |
| `provenance.json` | sources, package versions, annotation vintages |

What is not, until the genomes are re-annotated uniformly:

| file | why not |
|---|---|
| `tables/gate0b_univariate_signal_full.csv` | the same tests on housekeeping controls come out significant too |
| `tables/ablation_metrics.csv` | features inherit the annotation confound |
| `tables/shap_*.csv` | explains a model fitted on confounded features |
| `tables/model_vs_rules.csv` | the comparison is not yet fair |
| `figures/fig2*`, `fig3*`, `fig5*`, `fig6*` | drawn from the tables above |

## what the provisional modelling showed anyway

Run and kept because it corroborates the gate decision rather than contradicting
it:

- a model given **only** the housekeeping copy counts, which carry no biology at
  all, reaches AUROC 0.77 and resistant-class F1 0.74 for E. coli ertapenem, and
  AUROC 0.64 for K. pneumoniae ceftazidime. A control that cannot work is
  working, which is the clearest statement of the problem
- against the rule caller, the full mechanism model wins on 2 of 6 strata with a
  bootstrap interval clear of zero: K. pneumoniae ceftazidime (+0.042, 0.016 to
  0.072) and piperacillin-tazobactam (+0.079, 0.041 to 0.125). On E. coli
  ertapenem it is worse than the rules (-0.089, -0.169 to -0.022)
- against permuted labels the observed model clears the 95th percentile of the
  null on 3 of 6 strata, empirical p of 0.010 to 0.050; on the other three it
  does not
- essential agreement on the exact MICs runs 0.35 to 0.61, on 10 to 45 isolates
  per drug, which is too few to mean much

So even taken at face value, the mechanism features beat the rule caller on a
minority of drugs, while a model built from pure annotation artefact performs
well above chance. Both point the same way: re-annotate first.

The confound itself is measured in
`tables/gate0_annotation_confound_full.csv` and
`tables/qc_annotation_confound.csv`. The short version: the fraction of CDS an
annotation bothers to name predicts ceftazidime MIC in K. pneumoniae at
rho = -0.70, which is a stronger association than any real mechanism in the
matrix.
