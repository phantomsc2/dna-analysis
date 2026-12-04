# dna-analysis

Python workspace for reproducing and extending [Ancient DNA reveals pervasive directional selection across West Eurasia](https://doi.org/10.1038/s41586-026-10358-1) by Akbari et al.

## Setup

Run `uv sync --inexact --group notebook` to install the package in editable mode and set up the notebook kernel. Open the notebooks in PyCharm with the project's `.venv` interpreter.

- `notebooks/directional_selection.ipynb` summarizes the shape, missing values, and basic descriptive statistics of the published selection table.
- `notebooks/sample_locations.ipynb` maps the ancient individuals in Supplementary Table 1 using published coordinates and counts by study region.
- `notebooks/sample_variants.ipynb` previews called alternate variants for a chosen PLINK2 sample ID and can export the complete list as a TSV. On Windows x64, run `./scripts/install_pgenlib_windows.ps1` after `uv sync` to install the reader in `.venv`.
- `notebooks/site_region_timeline.ipynb` compares published genetic sample dates with calibrated EUROEVOL dates by country and site, with links back to the original records and studies.

## Data

Place these files from [Harvard Dataverse V4](https://doi.org/10.7910/DVN/7RVV9N) in `resources/datasets/akbari-et-al-2026-directional-selection/`. The reader uses the compressed TSV directly.

| File | Dataverse file ID | Bytes | MD5 |
| --- | ---: | ---: | --- |
| [README.txt](https://dataverse.harvard.edu/file.xhtml?fileId=13596811&version=4.0) | 13596811 | 10,901 | `7d5fdfe6d1087de7b55f14254ba823eb` |
| [Selection_Summary_Statistics_01OCT2025.tsv.gz](https://dataverse.harvard.edu/file.xhtml?fileId=12126280&version=4.0) | 12126280 | 674,584,607 | `a527fd0b36c741ffe5cc480f1626f666` |

Save the paper's [public supplementary workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-026-10358-1/MediaObjects/41586_2026_10358_MOESM3_ESM.xlsx) as `41586_2026_10358_MOESM3_ESM.xlsx` in that dataset folder. The map uses the public-domain [Natural Earth 1:110m land layer](https://github.com/nvkelso/natural-earth-vector/blob/v5.1.2/geojson/ne_110m_land.geojson) in `resources/maps/natural-earth/`.

### PLINK2 genotypes

Keep the three files together in `AncientDNA_plus_EUR1KG_plink2/` inside the dataset folder, using the original filename prefix `AncientDNA_plus_EUR1KG_AllVariants_NoQC_GRCh37_autosomes`. The fileset contains 16,339 samples and 52,382,872 autosomal sites.

| File extension | Dataverse file ID | Bytes | MD5 |
| --- | ---: | ---: | --- |
| [`.pgen`](https://dataverse.harvard.edu/file.xhtml?fileId=13415552&version=4.0) | 13415552 | 26,300,030,448 | `c9e587230d9bdc8ace0ca1b043294a7c` |
| [`.psam`](https://dataverse.harvard.edu/file.xhtml?fileId=13415494&version=4.0) | 13415494 | 221,391 | `787717246189699bec4b12a34884992a` |
| [`.pvar`](https://dataverse.harvard.edu/file.xhtml?fileId=13415518&version=4.0) | 13415518 | 1,700,215,110 | `766f95a7311f7dee4a47b86f01038ec8` |

### Timeline sources

- `resources/datasets/allen-ancient-dna-resource-v66-p1/` holds the [AADR v66.p1 1240K annotation](https://dataverse.harvard.edu/file.xhtml?fileId=13994515).
- `resources/datasets/akbari-et-al-2026-directional-selection/ancestry/` holds the V4 [three-way](https://dataverse.harvard.edu/file.xhtml?fileId=13596744&version=4.0) and [four-way](https://dataverse.harvard.edu/file.xhtml?fileId=13596745&version=4.0) qpAdm tables.
- `resources/datasets/euroevol-neolithic-europe/` holds the original [EUROEVOL CSVs and field definitions](https://discovery.ucl.ac.uk/id/eprint/1469811/). The timeline combines `CommonSites`, `CommonPhases`, and `C14Samples` and uses the IntCal20 curve bundled with [IOSACal](https://c14.iosa.it/en/stable/).
