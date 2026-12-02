# metadata

Files that describe the raw data. They are small, written by hand and committed.

## sources.tsv

Where each raw file comes from. One row per source.

| Column | Meaning |
|--------|---------|
| name | short name of the source; also the folder under `data/raw/` and the name used in `config/config.yaml` |
| url | download link |
| md5 | checksum published by the provider; empty when the provider's value has not been recorded yet |
| unpack | `tar` = unpack the archive (folders inside it are dropped), `none` = keep the file as is |
| dest | where it goes in the project |
| identifier | DOI or the provider's dataset name |
| license | license of the data, as stated by the provider |

Only the sources listed under `sources` in `config/config.yaml` are
downloaded. The others are planned for later tasks.

## checksums.sha256

SHA-256 checksum of every raw file we keep. `pixi run record-checksums` adds
the sums of a source the first time it is used; review and commit the file.
Check with `sha256sum -c metadata/checksums.sha256`
(older macOS: `shasum -a 256 -c metadata/checksums.sha256`).

## The datasets

**pbmc3k**: 2,700 peripheral blood mononuclear cells from a healthy donor,
10x Genomics, "3k PBMCs from a Healthy Donor" (Cell Ranger 1.1.0, filtered
gene-barcode matrices, hg19). Files `matrix.mtx` (genes x cells counts),
`genes.tsv` (Ensembl id, gene symbol) and `barcodes.tsv`. License: CC BY 4.0
(10x Genomics datasets).

**pancreas** (clustering, label transfer, batch correction): human pancreas
integration task of the scIB benchmark, file
`human_pancreas_norm_complexBatch.h5ad`. Luecken et al. 2022, *Nature
Methods* 19:41-50, <https://doi.org/10.1038/s41592-021-01336-8>; data at
<https://doi.org/10.6084/m9.figshare.12420968> (316 MB). License: CC BY 4.0.
The md5 in `sources.tsv` was copied from the figshare record on 2026-11-29.

**norman2019** (perturbation strength, detection and prediction): CRISPRa Perturb-seq of Norman
et al. 2019, *Science* 365:786-793, as harmonised by scPerturb (Peidli et
al. 2024, *Nature Methods* 21:531-540,
<https://doi.org/10.1038/s41592-023-02144-y>), file
`NormanWeissman2019_filtered.h5ad` (699 MB) in
<https://doi.org/10.5281/zenodo.13350497>. License: CC BY 4.0. The md5 in
`sources.tsv` was copied from the Zenodo record on 2026-11-29.
