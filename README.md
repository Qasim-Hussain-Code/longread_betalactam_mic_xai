# Long-read beta-lactam MIC XAI

A pipeline that asks whether beta-lactamase gene dosage, upstream insertion sequence context and porin integrity, read off closed genomes, explain the beta-lactam MICs that rule-based genotype callers get wrong in Escherichia coli and Klebsiella pneumoniae. It builds the cohort from public archives, scores a ResFinder-style rule caller against measured MICs, and stops at a feasibility gate before any model is believed.

## Overview

The pipeline:
- keeps every complete-genome assembly whose BioSample carries a quantitative antibiogram
- reads MICs in mg/L, keeps the censoring rather than flattening it, and applies EUCAST v14.0 breakpoints
- assigns each isolate an MLST sequence type, the blocking unit for phylogeny-blocked cross-validation
- counts beta-lactamase copies per family, their replicon, the distance to the nearest upstream insertion sequence and whether the frame is intact
- calls the major porins by protein homology when the annotation does not name them
- scores the rule caller against the measured MIC, drug by drug
- measures how much of the apparent signal is annotation vintage rather than biology
- runs the ablation ladder under both splits, with a label-permutation null and a housekeeping control

## Result

Gate 0 is a conditional pass: the cohort and the rule-caller failures are real, the mechanism signal is not yet separable from artefact.

The cohort is 238 isolates with 966 quantitative MICs on closed genomes, 176 K. pneumoniae and 62 E. coli. The rule caller disagrees with the measured MIC in 3.8 to 25.6 per cent of isolates, and its dangerous errors sit in the carbapenems: it calls 24.0 per cent of ertapenem-resistant E. coli susceptible, 22.5 per cent for ertapenem in K. pneumoniae and 20.5 per cent for meropenem.

The negative controls say that cannot be credited to mechanism yet. Copy number of rpoB, which every one of these genomes carries, predicts the MIC in 9 of the 12 strata, rho -0.31 to -0.60, because 40 genomes never had it named rather than lacking it. The share of coding sequences carrying any gene name runs from 2 to 86 per cent and predicts ceftazidime MIC in K. pneumoniae at rho of -0.70, a stronger association than any mechanism in the matrix. Annotations deposited before 2025 carry 1.06 lost porins, 5.55 beta-lactamase genes and 2.02 insertion-sequence-adjacent genes per isolate, those from 2025 onward 0.18, 3.39 and 1.20, and the resistant isolates are the older depositions. Restricting to the better annotated genomes shrinks the confound without removing it.

A model given only those housekeeping counts, which carry no biology whatever, still reaches an AUROC of 0.77 for ertapenem in E. coli. Every feature is counted off a deposited annotation and inherits this, so the modelling tables show only that the pipeline runs; `results/README.md` lists what is safe to quote.

![Annotation vintage, not biology, tracks the MIC](results/figures/fig7_annotation_confound.png)

The gate criteria and the counts behind them are printed by `scripts/gate0_feasibility.py` and written to `results/tables/`.

## Data

| dataset | what is used | source |
| --- | --- | --- |
| NCBI Datasets | 16,198 complete-genome assemblies for taxa 562 and 573, and their GFF3 annotation | api.ncbi.nlm.nih.gov/datasets |
| NCBI BioSample | antibiogram tables in mg/L, 308 of them on a closed genome | Entrez efetch |
| NCBI SRA | sequencing runs per isolate, to size the paired-read subset | Entrez esearch |
| BV-BRC | MLST sequence types for 228 of the 238 isolates | bv-brc.org/api |
| RefSeq proteins | reference OmpK35, OmpK36, OmpF and OmpC, for the homology porin calls | Entrez efetch |

Antibiogram rows are kept as fetched in `data/raw/antibiograms_raw.csv`, before any breakpoint or censoring rule, so those can be revised without refetching. Isolates dropped at each step are counted by `scripts/01_fetch_cohort.py`, and sources, package versions and annotation vintages are in `results/provenance.json`.

## Directory structure

```text
longread_betalactam_mic_xai/
  configs/    breakpoints, the gene-to-drug rules, target genes
  scripts/    the stages, the gate, the QC and the figures
  src/        the package the stages import
  tests/      MIC parsing, porin calling, leakage-free splits, SHAP alignment
  results/    tables, figures and the provenance record
  data/       fetched archives and the annotation cache, see data/README.md
  logs/       stage times
  run_all.sh  runs every stage in order
```

## Requirements

- python 3.11 or newer, with pandas, numpy, scipy, scikit-learn, shap, matplotlib and biopython, see `environment.yml`
- about 825 MB of free disk, 783 MB of it the cached genome annotation
- internet for the archives, no account or key is needed

The paired short-read audit also needs SPAdes, BLAST+ and sra-tools. Without them it refuses to run rather than report a null result: `python scripts/02b_paired_sr_lr_audit.py --check`.

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/longread_betalactam_mic_xai.git
cd longread_betalactam_mic_xai
bash run_all.sh
```

- this fetches the cohort, annotates it, runs the gate and draws the figures, it took 1 h 27 min on our laptop (Windows 11, 16 GB of memory) with the annotation cache already in place, and the ablation is 1 h 1 min of that
- a first run also downloads the annotation, 783 MB, so allow longer
- the time and exit status of each stage are in `logs/summary.tsv`
- a stage whose output is already there is skipped, `--force` runs it again and `--from 03` starts part way through
- the annotation cache in `data/gff` is what makes a second run cheap, keep it
- the gate can be re-run on comparable annotations alone: `python scripts/gate0_feasibility.py --min-frac-named 0.35 --min-year 2018 --tag restricted`
- every script prints its options with `--help`, and the tests run with `python -m pytest tests -q`

## Output

| folder | what is in it |
| --- | --- |
| `results/tables/` | cohort counts, rule-caller errors per drug, the annotation confound, the paired-read subset, and the provisional modelling tables |
| `results/figures/` | the figures, 300 dpi PNG and SVG |
| `results/provenance.json` | sources, package versions, annotation vintages |
| `logs/summary.tsv` | seconds and exit status per stage |

## Limitations

- 76 per cent of the MICs are censored, so only a quarter carry an exact value a quantitative model could learn from
- the susceptible class is tiny on several drugs, 3 isolates for cefepime and 2 for amoxicillin-clavulanate in K. pneumoniae, which cannot be modelled
- the rule caller reproduces the decision procedure of ResFinder 4, enzyme class to drugs covered, but not its database, so its error rates are not interchangeable with published benchmarks
- the paired short-read audit has not been run, though 114 isolates have both Illumina and long reads and are ready for it
- the annotations are not comparable with each other, so nothing here separates a mechanism from the era its genome was annotated in

## Citation

- Bortolaia V, et al. ResFinder 4.0 for predictions of phenotypes from genotypes. Journal of Antimicrobial Chemotherapy 2020;75(12):3491-3500. doi:10.1093/jac/dkaa345
- Feldgarden M, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. Scientific Reports 2021;11:12728. doi:10.1038/s41598-021-91456-0
- Tatusova T, et al. NCBI prokaryotic genome annotation pipeline. Nucleic Acids Research 2016;44(14):6614-6624. doi:10.1093/nar/gkw569
- Olson RD, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. Nucleic Acids Research 2023;51(D1):D678-D689. doi:10.1093/nar/gkac1003
- Wick RR, Judd LM, Holt KE. Assembling the perfect bacterial genome using Oxford Nanopore and Illumina sequencing. PLOS Computational Biology 2023;19(3):e1010905. doi:10.1371/journal.pcbi.1010905
- Poirel L, Decousser JW, Nordmann P. Insertion sequence ISEcp1B is involved in expression and mobilization of a blaCTX-M beta-lactamase gene. Antimicrobial Agents and Chemotherapy 2003;47(9):2938-2945. doi:10.1128/AAC.47.9.2938-2945.2003
- Hubbard ATM, et al. Piperacillin/tazobactam resistance in a clinical isolate of Escherichia coli due to IS26-mediated amplification of blaTEM-1B. Nature Communications 2020;11:4915. doi:10.1038/s41467-020-18668-2
- Wong JLC, et al. OmpK36-mediated carbapenem resistance attenuates ST258 Klebsiella pneumoniae in vivo. Nature Communications 2019;10:3957. doi:10.1038/s41467-019-11756-y
- Lundberg SM, Lee SI. A unified approach to interpreting model predictions. Advances in Neural Information Processing Systems 2017;30. arXiv:1705.07874

## Licence

The code is under the MIT licence, see `LICENSE`. The assemblies, annotation and antibiograms come from NCBI and are in the public domain; the MLST sequence types come from BV-BRC. The version of every package used for a run is recorded in `results/provenance.json`.
