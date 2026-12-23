# cellNexus development

This repository contains the R scripts and Quarto notebooks used to build and check cellNexus atlas releases and to run analyses on those releases. The atlas workflows cover source data retrieval, metadata harmonisation, sample-level expression files, HPCell quality control and annotation, and release checks.

## Start here

- **Reproduce an atlas release.** Choose a workflow below and use the input version recorded for that release.
- **Ingest a new atlas.** Follow the [new database ingestion guide](cellNexus-newDB-ingestion-guideline.md) for the metadata schema, HPCell inputs, local checks, and Nectar upload.
- **Maintain the cellNexus API after a release.** Follow the [API maintenance checklist (PowerPoint)](cellNexus_API_maintenance_checklist.pptx).

## Reproduce an atlas release

### HCA 2024 and HCA 2025

- [HCA 2024](cellNexus-2024/) starts from the human CELLxGENE Census build dated `2024-07-01`.
- [HCA 2025](cellNexus-2025/) processes primary-data datasets added in the `2025-11-08` Census build relative to `2024-07-01`. Step 1 resolves the `stable` alias at runtime. To reproduce the original build, use the release date and H5AD URI from the same `2025-11-08` entry.
- Work through the steps in order. Check the input paths in each script for the files it expects from earlier steps.

| Step | HCA 2024 code | HCA 2025 code |
| --- | --- | --- |
| 1. Identify and download Census datasets | [Download source H5ADs](cellNexus-2024/step1_downloads_census_datasets_from_aws.R) | [Identify and download new datasets](cellNexus-2025/STEP_1_census_dataset_ids_download_path.R) |
| 2. Extract cell and sample metadata | [Extract metadata](cellNexus-2024/step2_cellxgene_to_metadata.R) | [Extract metadata](cellNexus-2025/STEP_2_new_datasets_cellxgene_to_metadata.R) |
| 3. Define sample groups and split large inputs | [Prepare sample groups](cellNexus-2024/step3_split-large_samples.R) | [Prepare sample groups](cellNexus-2025/STEP_3_split_large_datasets_create_samples.R) |
| 4. Write per-sample H5ADs | [Split AnnData](cellNexus-2024/step4_split_census_anndata_base_on_sample_id.R) | [Split AnnData](cellNexus-2025/STEP_4_split_census_anndata_base_on_sample_id.R) |
| 5. Check expression distributions | [Count distribution notebook](cellNexus-2024/step5_identify_census_sample_counts_distribution.qmd) | [Count distribution notebook](cellNexus-2025/STEP_5_identify_census_sample_counts_distribution_report.qmd) |
| 6. Run HPCell and collect annotations | [HPCell pipeline](cellNexus-2024/step6_execute_hpcell_on_census_and_defining_data_tranformation_mengyuan_version.R) | [HPCell pipeline](cellNexus-2025/STEP_6_execute_hpcell_on_census.R) |
| 7. Prepare the single-cell assay cache | [Single-cell export](cellNexus-2024/step7_prepare_local_cache_splitting_du_dataset_and_cell_type_mengyuan_version.R) | [Single-cell export](cellNexus-2025/STEP_7_prepare_local_cache_splitting_to_dataset_and_cell_type.R) |
| 8. Prepare the pseudobulk cache | [Pseudobulk export](cellNexus-2024/step8_prepare_pseudobulk_local_cache.R) | [Pseudobulk export](cellNexus-2025/STEP_8_prepare_pseudobulk_local_cache.R) |
| 9. Assemble final metadata | [Metadata assembly](cellNexus-2024/step9_unify_and_update_sce_metadata.R) | [Metadata assembly](cellNexus-2025/STEP_9_unify_cell_metadata.R) |
| 10. Check the release with cellNexus | [Query examples](cellNexus-2024/step10_query_cellNexus_data_local_and_cloud.R) | [Query examples](cellNexus-2025/STEP_10_query_cellNexus_data_local_and_cloud.R) |

- For HCA 2025, point the Step 10 check at the Parquet you built. The example uses `metadata.v2025.1.0.0.parquet`.
- For additional outputs, see the supplementary cell maps for [2024](cellNexus-2024/step7_supp_dataset_cell_map.R) and [2025](cellNexus-2025/STEP_7_supp_dataset_cell_map.R), the [2024 metacell aggregation](cellNexus-2024/step12_aggregate_metacell_from_sce.R), and the Zenodo pseudobulk export scripts for [2024](cellNexus-2024/hca2024_create_upload_pseudobulk_to_zenodo.R) and [2025](cellNexus-2025/hca2025_create_upload_pseudobulk_to_zenodo.R).

### Prostate atlas (`prostate_2026/0.3.4`)

1. Open [ingest_prostate_atlas.R](prostate-2026/ingest_prostate_atlas.R) and set `seurat_rds_path` to the source Seurat RDS. Set the atlas directory and target stores for your environment.
2. Run the preparation, HPCell, metadata assembly, and assay export blocks in order. Wait for each background job before starting the next block.
3. Use the local query examples at the end of the script to check `prostate_metadata.v0.3.4.parquet` and the files under `prostate_2026/0.3.4/`.

### Human scTME (`scTME_2026/0.1.0`)

1. Run the [scTME source preparation script](scTME_human/investigate_deduplicate_samples_between_scTME_cellNexus.R) to fetch the human Zenodo deposit, verify the downloads with the [MD5 checks](scTME_human/md5check_sctme_human.R), and write per-sample counts and CPM files.
2. Run the [count distribution notebook](scTME_human/identify_sctme_sample_counts_distribution.qmd) to create `sample_distribution_summary.parquet`.
3. Run [execute_hpcell_on_sctme.R](scTME_human/execute_hpcell_on_sctme.R) to process samples, write `scTME_metadata.v0.1.0.parquet`, and export the assay files. Use the query examples at the end to check the release.

## Reproduce analyses on existing releases

| Analysis or example | Start here |
| --- | --- |
| HCA 2024 vs HCA 2025 metadata and QC | [Quarto source](qc_comparison.qmd) and [rendered report](qc_comparison.html). The notebook names the exact Parquet versions it compares. |
| Immune cell composition with `sccomp` | Use the script for the run you want to reproduce, [1.0.16](sccomp_immune_analysis/sccomp_immune_composition_1_0_16.R) or [1.0.15](sccomp_immune_analysis/sccomp_immune_composition_1_0_15.R). The [disease grouping CSV](disease_data_grouped_further.csv) is included. The ethnicity and cell-type mapping inputs are read from shared Box storage. |
| Healthy donor age ranges by tissue | [Plotting script for runs 1.0.14 and 1.0.15](sccomp_immune_analysis/plot_healthy_donor_age_ranges_by_tissues_v1.0.14_vs_v1.0.15.R). It reads those runs' saved count tables from shared Box storage. |
| Metadata queries across atlases | [query_cellNexus.R](query_cellNexus.R) shows how to combine HCA, prostate, and Human Tumour Atlas lung metadata and check sample annotations. |
| Combined HCA pseudobulk export | [render_pseudobulk_INTERNAL.R](render_pseudobulk_INTERNAL.R) retrieves HCA 2024 and HCA 2025 pseudobulk and writes a combined export using the versions named in the script. |

## Before running a workflow

- Check the packages imported by the selected script. The atlas builds use R, HPCell, and cellNexus. The count distribution and QC notebooks use Quarto.
- Update the source, output, cache, and `targets` store paths in each script, including paths inside `tar_script()` blocks and SQL queries. Many scripts use the original `/vast` HPC paths and Slurm workers configured with `crew`.
- Locate the source matrices and any shared reference or annotation files named in the scripts. For example, parts of the HCA 2024 workflow use an accepted-assay table and ethnicity annotations from outside this checkout.
- Keep the Census build, atlas ID, metadata filename, and assay cache from the same release. Check a small sample with the local query examples before publishing.
