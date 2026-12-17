# Long-read beta-lactam MIC XAI

A pipeline that asks whether beta-lactamase copy number, the insertion sequence upstream of it and porin integrity, read off closed genomes, explain the beta-lactam MICs that rule-based callers get wrong in Escherichia coli and Klebsiella pneumoniae. It builds the cohort from NCBI, scores a ResFinder-style caller against measured MICs, and stops at a gate before I believe any model.

## Overview

The pipeline:
- keeps every complete genome whose BioSample also carries a quantitative antibiogram
- reads the MICs in mg/L, keeps the censoring instead of flattening it, and applies EUCAST v14.0 breakpoints
- gives each isolate its MLST type, which is what the splits are blocked on
- counts bla copies per family, their replicon, the distance to the nearest upstream insertion sequence and whether the frame is intact
- calls the porins by protein identity, because most Klebsiella files do not name them
- scores the rule caller against the measured MIC, drug by drug
- measures how much of the signal is the annotation rather than the biology
- runs the ablation ladder on both splits, with permuted labels and a housekeeping control

## Result

The gate is a conditional pass. The cohort and the rule caller's failures are real, the mechanism signal is not yet separable from an artefact.

I ended up with 238 isolates and 966 quantitative MICs on closed genomes, 176 K. pneumoniae and 62 E. coli. The rule caller disagrees with the measured MIC in 3.8 to 25.6 per cent of isolates, and its dangerous errors sit in the carbapenems: it calls 24.0 per cent of ertapenem-resistant E. coli susceptible, 22.5 per cent for ertapenem in K. pneumoniae and 20.5 per cent for meropenem. Those are the isolates the mechanism features are supposed to rescue.

The controls say I cannot credit that rescue yet. Copy number of rpoB, which every one of these genomes carries, predicts the MIC in 9 of the 12 strata, rho -0.31 to -0.60, because 40 genomes never had it named rather than lacking it. The share of coding sequences carrying a gene name runs from 2 to 86 per cent and predicts the ceftazidime MIC in K. pneumoniae at rho -0.70, which beats any mechanism in the matrix. Annotations from before 2025 carry 1.06 lost porins and 5.55 bla genes per isolate, those from 2025 onward 0.18 and 3.39, and the resistant isolates are the older ones. A model given only the housekeeping counts, which carry no biology at all, still reaches an AUROC of 0.77 for ertapenem in E. coli.

Every feature is counted off a deposited annotation and carries that with it. The modelling tables show the pipeline runs and nothing more, and `results/README.md` says which files I would stand behind.

![how much of a genome is named predicts the MIC](results/figures/fig7_annotation_confound.png)

## Data

| dataset | what is used | source |
| --- | --- | --- |
| NCBI Datasets | 16,198 complete genomes for taxa 562 and 573, with their GFF3 annotation | api.ncbi.nlm.nih.gov/datasets |
| NCBI BioSample | antibiogram tables in mg/L, 308 of them on a closed genome | Entrez efetch |
| NCBI SRA | the runs per isolate, to size the paired subset | Entrez esearch |
| BV-BRC | MLST types for 228 of the 238 isolates | bv-brc.org/api |
| RefSeq proteins | reference OmpK35, OmpK36, OmpF and OmpC | Entrez efetch |

The antibiogram rows are kept as fetched in `data/raw/antibiograms_raw.csv`, before any breakpoint or censoring rule, so I can change those rules without asking NCBI again. What was dropped at each step is counted by `scripts/01_fetch_cohort.py`, and the sources and versions are in `results/provenance.json`.

## Directory structure

```text
longread_betalactam_mic_xai/
  configs/    breakpoints, the gene to drug rules, target genes
  scripts/    the stages, the gate, the QC and the figures
  src/        the package the stages import
  tests/      MIC parsing, porin calling, leakage-free splits, SHAP alignment
  results/    tables, figures and the provenance record
  data/       what was fetched and the annotation cache, see data/README.md
  logs/       stage times
  run_all.sh  runs every stage in order
```

## Requirements

- python 3.11 or newer with pandas, numpy, scipy, scikit-learn, shap, matplotlib and biopython, see `environment.yml`
- about 825 MB of free disk, 783 MB of it the annotation cache
- internet for the archives, no account or key needed

The paired short-read audit also wants SPAdes, BLAST+ and sra-tools. Without them it refuses to run rather than report a null result: `python scripts/02b_paired_sr_lr_audit.py --check`.

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/longread_betalactam_mic_xai.git
cd longread_betalactam_mic_xai
bash run_all.sh
```

- this fetches the cohort, annotates it, runs the gate and draws the figures, it took 1 h 27 min on my laptop (Windows 11, 16 GB of memory) with the annotation cached, and the ablation is 1 h 1 min of that
- a first run also downloads the annotation, 783 MB, so allow longer
- the time and exit status of each stage go to `logs/summary.tsv`
- a stage whose output is there is skipped, `--force` runs it again and `--from 03` starts part way through
- the gate re-runs on the better annotated genomes alone with `--min-frac-named 0.35 --min-year 2018 --tag restricted`
- every script prints its options with `--help`, and the tests run with `python -m pytest tests -q`

## Output

| folder | what is in it |
| --- | --- |
| `results/tables/` | cohort counts, the rule caller's errors per drug, the confound, and the provisional modelling tables |
| `results/figures/` | the figures, 300 dpi PNG and SVG |
| `results/provenance.json` | sources, package versions, annotation dates |
| `logs/summary.tsv` | seconds and exit status per stage |

## Limitations

- 76 per cent of the MICs are censored, so only a quarter carry an exact value a quantitative model could learn from
- the susceptible class is tiny on several drugs, 3 isolates for cefepime and 2 for amoxicillin-clavulanate in K. pneumoniae, which I could not model
- the rule caller follows the decision procedure of ResFinder 4, enzyme class to drugs covered, but not its database, so its error rates are not interchangeable with published ones
- the paired short-read audit has not been run, though 114 isolates have both read types and are ready for it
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

The code is under the MIT licence, see `LICENSE`. The assemblies, annotation and antibiograms come from NCBI and are in the public domain, and the MLST types come from BV-BRC. The version of every package used for a run is in `results/provenance.json`.
