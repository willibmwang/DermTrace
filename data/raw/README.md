# data/raw

This folder holds cohort registries and download manifests, plus the folders that the preprocessing scripts read raw inputs from. **Raw downloads are not committed**, so on GitHub most of the subfolders contain only a `.gitkeep` placeholder. The table says where each kind of raw data actually is.

| Looking for | Where it is |
|---|---|
| Tsao lab oxygen-tension RNA-seq FASTQs (60 samples, about 258 GB) | Lab Google Drive, folders `0013831748-2024 Raw_Data` and `1030390-2025 Raw_Data` — ask William for access. Processed matrices are committed in [`data/processed/tsaolab_o2/`](../processed/tsaolab_o2/). |
| Tsao lab melanoma FFPE RNA-seq FASTQs (48 tumours, about 259 GB) | Lab Google Drive, folder `20088-11 greek melanoma fastq.gz` — ask William for access. Processed matrices are committed in [`data/processed/tsaolab_melanoma/`](../processed/tsaolab_melanoma/). |
| Public bulk RNA-seq: GSE158395, GSE188952, Sun et al. | Run `bash scripts/fetch_bulk_rnaseq_raw.sh`. Details in [`bulk_rnaseq/README.md`](bulk_rnaseq/README.md). |
| Public microarray: GSE7890, GSE92566, GSE90051, GSE44270, GSE3189, GSE145725 | [GEO](https://www.ncbi.nlm.nih.gov/geo/). Save each `<accession>_series_matrix.txt.gz` into `microarray/`; `keloidbench/scripts/preprocess_microarray.py` reads them from there. |
| Public single-cell and spatial: GSE163973, GSE181297, GSE160536, GSE175866 | [GEO](https://www.ncbi.nlm.nih.gov/geo/). Save the supplementary files into `scrna_spatial/`; `keloidbench/scripts/preprocess_scrna_spatial.py` reads them from there. |
| Public keloid cohorts (the development and lockbox accessions in the registry) | `keloidbench/scripts/preprocess_public_keloid.py` downloads them itself into `public_keloid/<accession>/`, from the URLs in [`public_keloid_cohorts.json`](public_keloid_cohorts.json). |

The in-house FASTQs are too large for GitHub. For the public cohorts, what the scripts read is the expression data each study deposited (series matrices and count tables), not sequencing reads.
