# data/

Nothing in here is generated or simulated. Every file is fetched from a public
archive by the scripts in `scripts/`, and can be rebuilt from scratch.

## raw/

| file | written by | what it holds |
|---|---|---|
| `complete_assembly_inventory.csv` | `01_fetch_cohort.py` | every complete-genome assembly for taxa 562 and 573, with its BioSample |
| `antibiograms_raw.csv` | `01_fetch_cohort.py` | antibiogram rows exactly as NCBI BioSample returned them, before any filtering |
| `cohort_mic_long.csv` | `01_fetch_cohort.py` | one row per isolate-drug: MIC in mg/L, censoring flag, log2 MIC, S/I/R |
| `lineage_groups.csv` | `02_lineage_groups.py` | MLST sequence type per isolate, used as the CV blocking unit |
| `features_isolate.csv` | `03_extract_features.py` | the mechanism feature matrix, one row per isolate |
| `annotation_completeness.csv` | `qc_annotation_confound.py` | how much of each genome's annotation carries gene names |
| `porin_references.fasta` | `03_extract_features.py` | reference OmpK35/36 and OmpF/C proteins, fetched once and cached |
| `bvbrc_*.csv` | `00_source_audit_bvbrc.py` | the BV-BRC source audit that ruled BV-BRC out as a cohort source |

`antibiograms_raw.csv` is kept deliberately. The breakpoint logic and the
censoring rules get revised; keeping the untouched source rows means those
revisions can be re-applied without asking NCBI for the same data again.

## gff/

PGAP/RefSeq annotation for each assembly, one `.gff` per accession, cached so
the feature extractor can be re-run offline. Not in version control: it is
several hundred megabytes and `03_extract_features.py` re-downloads it.

## a warning about these annotations

The annotations were deposited between 2015 and 2026 by more than one centre,
and they are not comparable with each other. The share of CDS carrying a gene
name runs from 2 per cent to 86 per cent. Features counted off them (gene copy
number, IS context, porin state) are inflated in the older annotations, and the
older annotations happen to hold the resistant isolates. See
`results/tables/gate0_annotation_confound_full.csv`. Any analysis built on this
directory has to deal with that first.
