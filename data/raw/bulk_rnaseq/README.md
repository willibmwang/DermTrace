# data/raw/bulk_rnaseq

This folder is where the public bulk RNA-seq cohorts are downloaded to. The downloads are not committed, which is why the folder looks empty on GitHub.

**Looking for the Tsao lab's own RNA-seq?** It is not in this folder. The processed matrices are in [`data/processed/tsaolab_o2/`](../../processed/tsaolab_o2/) and [`data/processed/tsaolab_melanoma/`](../../processed/tsaolab_melanoma/), and the raw FASTQs are on the lab Google Drive — see [`data/raw/README.md`](../README.md).

## Get the files

From the repository root:

```bash
bash scripts/fetch_bulk_rnaseq_raw.sh
```

This downloads the three tables below into this folder (14 MB in total) and checks each against its SHA-256.

| File | Cohort | Samples | Source |
|---|---|---|---|
| `GSE158395_exp_fin_geo.csv.gz` | Lesional and non-lesional keloid skin and healthy skin (Wu et al., *Front. Immunol.* 2020) | 13 | [GSE158395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158395) supplementary file |
| `GSE188952_Processed_FPKM.tsv.gz` | Keloid, hypertrophic scar and normotrophic scar | 12 | [GSE188952](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188952) supplementary file |
| `Sun et al Burns.txt` | 17 keloid and 8 normal skin samples from Zunyi, China — the cohort called `Sun_Burns` in this repository | 25 | Zenodo [10.5281/zenodo.13292798](https://doi.org/10.5281/zenodo.13292798) (CC BY 4.0), where the file is named `Keloid_vs_Normal_skin-25-count-2.txt` |

These are the gene-by-sample expression tables the authors deposited, not sequencing reads. The reads for the two GEO series are in SRA ([SRP285028](https://www.ncbi.nlm.nih.gov/sra?term=SRP285028) and [SRP346383](https://www.ncbi.nlm.nih.gov/sra?term=SRP346383)); nothing in this repository uses them.

## Build the processed matrix

```bash
cd keloidbench
python scripts/preprocess_bulk_rnaseq.py
```

This reads the three files and writes the combined 50-sample matrix, sample metadata and gene vocabulary to [`data/processed/bulk_rnaseq/`](../../processed/bulk_rnaseq/). The first run also downloads an Ensembl ID to gene symbol map from BioMart.

If you only need something to load, an earlier build of the same matrix is committed under [`data/processed/archive/2026-07-09/bulk_rnaseq/`](../../processed/archive/2026-07-09/bulk_rnaseq/). It predates the KeloidBench paper — see the [archive README](../../processed/archive/README.md).
