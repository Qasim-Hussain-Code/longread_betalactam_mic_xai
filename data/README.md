# data

Nothing in this folder is written by hand. Every file is fetched from a public
archive by the scripts in `scripts/`, and the whole folder can be rebuilt from
nothing with `bash run_all.sh`.

## raw

| file | written by | what it holds |
| --- | --- | --- |
| `complete_assembly_inventory.csv` | 01 | every complete genome for taxa 562 and 573, with its BioSample |
| `antibiograms_raw.csv` | 01 | the antibiogram rows exactly as NCBI returned them |
| `cohort_mic_long.csv` | 01 | one row per isolate and drug, MIC in mg/L, censoring, S/I/R |
| `lineage_groups.csv` | 02 | the MLST type used to block the splits |
| `features_isolate.csv` | 03 | the mechanism features, one row per isolate |
| `annotation_completeness.csv` | qc | how much of each annotation carries gene names |
| `porin_references.fasta` | 03 | reference OmpK35, OmpK36, OmpF and OmpC |
| `bvbrc_*.csv` | 00 | the check that ruled BV-BRC out as a source |

I kept `antibiograms_raw.csv` on purpose. I changed the breakpoints and the
censoring rules several times while writing this, and keeping the untouched
rows meant I could apply the new rules without asking NCBI for the same data
again.

## gff

One annotation file per assembly, cached so the features can be rebuilt without
the network. It is 783 MB and not tracked by git, and step 03 downloads it again
if it is missing.

## a warning about these annotations

They were deposited between 2015 and 2026 by more than one centre and they are
not comparable with each other. The share of coding sequences carrying a gene
name runs from 2 to 86 per cent. Anything counted off them, copy number, IS
context, porin state, is inflated in the older files, and the older files are
the resistant isolates. See `results/tables/gate0_annotation_confound_full.csv`.
Deal with that before trusting anything built on this folder.
