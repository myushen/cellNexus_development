# Ingesting a new single-cell database into cellNexus

- Use this guide to prepare a human single-cell database for cellNexus.
- The worked examples are the prostate atlas (`prostate_2026/0.3.4`) and human scTME (`scTME_2026/0.1.0`).
- A release contains a cell-level metadata Parquet and expression files for each sample.

## 1. Harmonise cell metadata before HPCell

### Required fields to harmonise

```r
required_harmonised_fields <- c(
  "sample_id",
  "dataset_id",
  "cell_type",
  "original_cell_id",
  "cell_id",
  "feature_count",
  "is_primary_data",
  "tissue",
  "atlas_id"
)
```

- Make one metadata row per cell. 
- `sample_id` identifies one sample within the release. Prostate uses its existing `sample_id`. scTME renames `sample` to `sample_id`.
- `dataset_id` identifies the study or dataset. Each sample should map to one dataset. Prostate uses `study_id` or a CELLxGENE dataset UUID. scTME renames `study`  to `dataset_id`.
- `cell_type` holds the source label. Use `Unknown` for missing or blank labels. Prostate uses `annotation_manual_fine` and groups labels starting with `macrophage` or `unidentified` (This needs to confirm with metadata generator if unclear which label to use. Heuristically use the finest level of cell type). scTME uses `cellType_fine`.
- `original_cell_id` holds the original barcode. Order barcodes within each sample and assign an integer `cell_id` starting at `1`. Keep this mapping in the working metadata.
- `feature_count` is the number of genes for a dataset_id level before Ensembl mapping. Repeat this integer across the cells from that matrix. Prostate counts gene rows by study. scTME counts rows in the deposited human HDF5 matrix.
- `is_primary_data` is a logical flag. Set it to `FALSE` for secondary copies of cells already represented by the primary source. Prostate uses `FALSE` for CELLxGENE-linked copies. scTME uses `TRUE` throughout as its working assumption. 
- `tissue` holds the harmonised tissue label. Review the source labels before mapping them. scTME renames `organ`. Prostate uses `sample_location` with `prostate` as its fallback.
- Choose a versioned `atlas_id` before processing, such as `prostate_2026/0.3.4`. Use it as the assay directory path and add it to the final metadata with the file IDs.

### Optional annotation vector

Annotations that are not required for harmonisation are considered as optional annotations. For example:

```r
optional_annotation_vector <- c(
  "donor_id",
  "collection_id",
  "sex",
  "age_days",
  "assay",
  "disease",
  "title",
  "self_reported_ethnicity",
  "cancer",
  "site",
  "sorting",
  "clinical_stage",
  "treatment_response"
)
```

- When a source field has an equivalent in this vector, use the cellNexus name and harmonise its values.
- For a field that exists in the source, use `Unknown` for `NA` or blank values. Omit the column if the source has no equivalent field.
- Prostate carries `donor_id`, sets known `collection_id` and `sex` values, and multiplies `sample_age_years` by `365` to get `age_days`.
- Prostate maps `sample_technology_platform` to `assay`, `sample_disease` to `disease`, and `study_name` to `title`. You should explore the label and make your own judgement when harmonising this field.
- Prostate maps `sample_ethnicity` to `self_reported_ethnicity`. Use `Unknown` for missing values in new ingestions.
- scTME carries `cancer`, `site`, `sorting`, `clinical_stage`, and `treatment_response` under their source names.

## 2. Build the inputs for HPCell

### Required labels for HPCell

```r
required_hpcell_labels <- c("sample_id", "dataset_id", "cell_type")
```

These are the per-cell metadata columns. Store `cell_id` as the cell name. Keep `original_cell_id`, `feature_count`, and `is_primary_data` in the harmonised working metadata.

1. **Extract and split raw RNA counts**

   - Prepare one count matrix per sample, whether the source is an RDS or an AnnData file. Split multi-sample inputs by `sample_id`.
   - Put the raw RNA counts in the `counts` assay of each `SingleCellExperiment` (SCE) or `SummarizedExperiment` (SE).
   - Add `sample_id`, `dataset_id`, and `cell_type` to `colData` in the SCE or SE, to cell metadata in Seurat, or to `obs` in AnnData. Use one row per cell in the same order as the matrix.
   - Keep the source cell name as `original_cell_id`. Sort it within each sample and assign the new integer `cell_id`.
   - Use the new ID as the matrix column name and the `colData` row name in R. In AnnData, use it as the observation name (`obs_names`).
   - **Prostate example**
     - Read the Seurat RDS and align the metadata to the original barcodes.
     - Split the Seurat object by `sample_id`, then rename the cells within each sample using `cell_id`.
     - Take the raw `counts` layer from `RNA`. Build one SCE per sample with the three required labels in `colData`.
   - **scTME example**
     - Verify the downloads and reassembled archive with checksums, then decompress the archive.
     - Use the source metadata CSV row order to identify HDF5 matrix columns. Combine all blocks for the same sample in source order.

2. **Standardise genes and write sample files**

   - Use human Ensembl gene IDs (`ENSG…`) as feature names.
   - If the rows use gene symbols, convert them with `HPCell::convert_gene_names()` (Keep the first mapping per symbol and the first row per Ensembl ID, as in both examples. Drop unmapped rows).
   - Write one raw-count `.h5ad` file per sample. Calculate and save CPM in a separate file for cellNexus.

3. **Create the sample manifest and choose count settings**

   - List one `sample_id` and one full count-file path per sample. Name the path vector with the sample IDs.
   - Keep the per-sample settings in the same order as the paths.
   - Run `initialise_hpc()` with `species = "human"`, `gene_nomenclature = "ensembl"`, and `data_container_type = "anndata"` for these `.h5ad` files.
   - Set the RNA feature threshold in expressed genes per cell. Use `200` as the default.
   - Check the count distribution and choose a transform for each sample.
   - Run `identify_*_sample_counts_distribution.qmd` to write `sample_distribution_summary.parquet`. 
     - scTME ran `identify_sctme_sample_counts_distribution.qmd`  and write `sample_distribution_summary.parquet`. `sample_distribution_summary.parquet` is passed to HPCell::impute_x_approximate_distribution, and eventually creates `method_to_apply` field. `method_to_apply` is one of the inputs for HPCell quality control pipeline.
     - Prostate is known to have raw counts (communicated with the researcher), so the identification step is ommited. Hardcoded `method_to_apply` to `identity`.
   - Set `count_upper_bound` to `10` by default.

4. **Set up the cell-type map and references**

   - Make a two-column lookup with `cell_type` and `cell_type_unified`. `cell_type` is from your harmonised metadata. `cell_type_unified` is from LLM (pass the existing curated annotatios in `HPCell::celltype_unification_maps` to LLM). For unknown or unidentified `cell_type`, hardcoded `cell_type_unified` to `other`
   - Replace the `cellxgene` map in a copy of `HPCell::celltype_unification_maps`. Pass the maps to `celltype_consensus_constructor()`.
   - Both prostate and scTME examples use Azimuth `pbmcref` and the Blueprint and Monaco SingleR references. The mapped source label is the fourth vote, weight 2.

## 3. Run HPCell and join its results

- Set the input, cache, and store paths. Both examples run with R `targets` and `crew` Slurm workers.
- `sample_names` is a named vector, its values are sample file path which is read from your filesystem
- `my_store` is the specified target store
- `default_controller` uses default resources.
- `update`: never means `cue = tar_cue(mode = "never")`.
- `error`: continue pipeline when errored.
-  `species`: either human or mouse of the input data
-  `gene_nomenclature` : either "ensembl" or "symbol" of the input data.
- `transform_assay(...)` : run this when any sample `method_to_apply` label gives non-identity. Otherwise, it can be skipped.
- `sanity_check_transform_samples` Run count sanity checks.  By default, the sanity check report is saved to target_store/external/sanity_checked_sample_stats_report.html. \
- `remove_empty_threshold(...)`: Call empty droplets using the RNA feature threshold.
- `annotate_cell_type(...)` : annotate referenced cell types.
- `celltype_consensus_constructor(...)`:  Transfer cell-type labels and build the consensus. 
  - By default, HCA doesnt pass celltype_unification_maps
  - scTME uses  celltype_unification_maps = sctme_maps, which is a replaced map mention in section 2.4 
- `remove_dead_scuttle(...)`: Call viable cells with scuttle 
- `remove_doublets_scDblFinder(...)`: Call doublets with scDblFinder.
- `normalise_abundance_seurat_SCT(...)`: Run quality controlled  SCTransform, and set mitochondrial and ribosomal percentages as regressors.
- `calculate_pseudobulk(...)`:  Compute quality controlled pseudobulk by `cell_type_unified_ensemble` within each sample. 
- `ligand_receptor_cellchat(...)`: Run CellChat.

- Check that the HPCell branches have finished before assembling the release metadata.
- Read `empty_tbl`, `cell_type_concensus_tbl`, `alive_tbl`, and `doublet_tbl`. Convert `.cell` to integer.
- Left-join each table on **both** `sample_id` and `cell_id` (`.cell` in HPCell).
- Keep the value from the prepared metadata if a column also appears in HPCell output. Both examples keep `original_cell_id` in the working metadata and drop it during final assembly.
- Check that the joins preserve the row count and the set of `(sample_id, cell_id)` keys. Keep all prepared cell rows and record the QC calls on those rows.

## 4. Check the final metadata columns

### Required labels after HPCell

Use this vector to check the final cell-level Parquet before release.

```r
required_final_metadata <- c(
  # Identifiers and harmonised metadata
  "cell_id", "sample_id", "dataset_id", "cell_type", "feature_count",
  "is_primary_data", "tissue",
  # Release and file IDs
  "atlas_id", "file_id_cellNexus_single_cell", "file_id_cellNexus_pseudobulk",
  # QC calls and measurements
  "empty_droplet", "alive", "scDblFinder.class",
  "nFeature_expressed_in_sample", "nfeature_expressed_thresh",
  "count_upper_bound", "inferred_distribution",
  "inversed_inferred_distribution", "nCount_RNA",
  "subsets_Mito_percent", "subsets_Ribo_percent",
  "high_mitochondrion", "high_ribosome", 
  # Cell-type labels
  "cell_annotation_blueprint_singler", "cell_annotation_monaco_singler",
  "cell_annotation_azimuth_l2",
  "cell_type_unified_ensemble", "is_immune",
  # Pseudobulk group size and count sanity flags
  ".aggregated_cells", "max_lt_10,min_lt_0,rounding_error"
)
```

- Both file ID columns hold `<sample_id>.h5ad` in these releases. `atlas_id` includes the release version.
- Record the count settings for each sample. Prostate uses `raw`, `identity`, `200`, and `10`. scTME joins the settings from its sample manifest by `sample_id`.
- Keep the published `cell_annotation_*` labels and `cell_type_unified_ensemble`. Both scripts drop `blueprint`, `monaco`, `azimuth`, `data_driven_ensemble`, `subsets_Mito_detected`, and `subsets_Mito_sum` during assembly.
- `.aggregated_cells` counts cells that are non-empty, alive, and have a doublet call other than `doublet`. Count by `sample_id` and `cell_type_unified_ensemble`. Groups with zero eligible cells have a missing count after the join.
- `max_lt_10,min_lt_0,rounding_error` is one column with three comma-separated flags per sample. Both examples fill missing flags with `0`.


## 5. Write files and test locally

```text
<cache_root>/
  <release_metadata>.parquet
  <atlas_id>/
    counts/<sample_id>.h5ad
    cpm/<sample_id>.h5ad
    rank/<sample_id>.h5ad
    sct/<sample_id>.h5ad
    pseudobulk/counts/<sample_id>.h5ad
```

- Keep the counts and CPM files from preparation. Compute gene ranks per cell from counts. Export HPCell's SCT and pseudobulk outputs where available.
- scTME also writes `sctme_lr_signaling_pathway_strength.parquet` from CellChat.
- Check files by sample and layer. The scTME diagnostics show five samples with null SCT, including one sample with zero cells after QC and null pseudobulk.
- Read the Parquet with `get_metadata(local_metadata = ..., cloud_metadata = NULL)`.
- Test a few samples with `get_single_cell_experiment()` and `get_pseudobulk()`. For local checks, set `cache_directory` to the cache root and `repository = NULL`.
- Single-cell lookup uses `atlas_id`, `file_id_cellNexus_single_cell`, and `cell_id`.
- Pseudobulk lookup uses `atlas_id`, `file_id_cellNexus_pseudobulk`, `cell_id`, `sample_id`, and `cell_type_unified_ensemble`.
## 6. Upload to Nectar Research Cloud

Start after `get_metadata()` and `get_single_cell_experiment()` pass locally. Check `get_pseudobulk()` for samples with a pseudobulk file.

### 6.1 Download the project's OpenStack RC file

- Sign in to the [Nectar Dashboard](https://dashboard.rc.nectar.org.au/) and select the `harmonised_human_cell_atlas` project. Open the menu under your email address and choose **OpenStack RC File**. Use the RC file for the project that owns the two cellNexus containers. [Nectar credentials guide](https://tutorials.rc.nectar.org.au/openstack-cli/04-credentials)
- Transfer the file to your HPC home directory. The commands below assume it is named `harmonised_human_cell_atlas-openrc.sh`.

### 6.2 Install Swift on the HPC

- Open an HPC terminal. Load Python 3.11 and install Swift and Keystone in a virtual environment. For later sessions, load the module and activate the existing environment. [Nectar Swift setup](https://tutorials.rc.nectar.org.au/object-storage/03-object-storage-cli)

```bash
module load python/3.11
python -m venv ~/cellnexus-swift
source ~/cellnexus-swift/bin/activate
python -m pip install python-swiftclient
python -m pip install python-keystoneclient
```

### 6.3 Sign in and check the connection

- On your Mac, open **Passwords** and search for the saved Nectar OpenStack entry by account name. Select it and hover over the password dots to reveal the password. [Apple Passwords guide](https://support.apple.com/guide/passwords/find-a-password-mchl9e425295/mac)
- Source the RC file in the HPC terminal. Enter the saved **OpenStack CLI password** at the prompt. If you need a new CLI password, generate it under **Settings → Reset Password** in the Nectar Dashboard. [Nectar credentials guide](https://tutorials.rc.nectar.org.au/openstack-cli/04-credentials)

```bash
source ~/harmonised_human_cell_atlas-openrc.sh
swift --help
swift list
swift list --help
```

- Confirm that `swift list` shows `cellNexus-metadata` and `cellNexus-anndata` before uploading.

### 6.4 Upload the final metadata

- Run this from the atlas cache root. Upload the final release Parquet to `cellNexus-metadata` using its versioned filename. [Swift upload reference](https://docs.openstack.org/python-swiftclient/latest/cli/index.html#swift-upload)

```bash
cd /vast/projects/cellxgene_curated/prostate_atlas/ &&
  swift upload cellNexus-metadata prostate_metadata.v0.3.4.parquet
```

### 6.5 Upload counts and other assay files

- Run this from the same cache root. Upload the full version directory to `cellNexus-anndata` so Swift keeps the `atlas_id` prefix. For example, a counts object should be named `prostate_2026/0.3.4/counts/<sample_id>.h5ad`. [Swift upload reference](https://docs.openstack.org/python-swiftclient/latest/cli/index.html#swift-upload)
- The directory includes `counts`, `cpm`, `rank`, `sct`, and `pseudobulk/counts` where the files are available.

```bash
cd /vast/projects/cellxgene_curated/prostate_atlas/ &&
  swift upload cellNexus-anndata prostate_2026/0.3.4/
```

- For scTME, use its cache root, `scTME_metadata.v0.1.0.parquet`, and `scTME_2026/0.1.0/` with the same container names.

### 6.6 Verify the cloud release

- Check the metadata object and list the objects under the version prefix. Compare the listing with the files you intended to upload. [Swift CLI reference](https://docs.openstack.org/python-swiftclient/latest/cli/index.html#cli-commands)

```bash
swift stat cellNexus-metadata prostate_metadata.v0.3.4.parquet
swift list cellNexus-anndata --prefix prostate_2026/0.3.4/
```

- In R, repeat the local checks with the hosted metadata and a new cache. Use a sample that passed the local checks. The example reads one prostate sample from Nectar.

```r
cloud_cache <- tempfile("cellnexus-cloud-check-")
dir.create(cloud_cache)

metadata <- cellNexus::get_metadata(
  cloud_metadata = cellNexus::get_metadata_url("prostate_metadata.v0.3.4.parquet"),
  cache_directory = cloud_cache
) |>
  dplyr::filter(sample_id == "SCG-PCA6-T-HG")

sce <- cellNexus::get_single_cell_experiment(
  metadata,
  assays = c("counts", "cpm"),
  cache_directory = cloud_cache
)
stopifnot(ncol(sce) > 0L)
```

## Script references

- `prostate-2026/ingest_prostate_atlas.R` — preparation (lines 93–298), HPCell (300–438), metadata assembly (455–702), cache and readback (703–1002).
- `scTME_human/investigate_deduplicate_samples_between_scTME_cellNexus.R` — source download and verification (10–42), metadata and count preparation (63–365).
- `scTME_human/identify_sctme_sample_counts_distribution.qmd` — count distribution metrics and sample summary Parquet.
- `scTME_human/execute_hpcell_on_sctme.R` — manifest and HPCell (12–243), metadata and CellChat export (245–539), cache and readback (540–846).
- `scTME_human/hpcell_null_sct_pseudobulk_samples.parquet` — saved diagnostics for null outputs.

## 7. cellNexus API maintenance

After verifying the cloud release, follow the steps in the [cellNexus API maintenance checklist (PowerPoint)](cellNexus_API_maintenance_checklist.pptx).
