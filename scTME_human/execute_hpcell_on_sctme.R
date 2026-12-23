library(dplyr)
library(tibble)
library(glue)
library(purrr)
library(stringr)
library(HPCell)
library(arrow)
library(targets)
library(crew)
library(crew.cluster)

# ── Paths ─────────────────────────────────────────────────────────────────────
cache_directory        <- "/vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised"
atlas_id               <- "scTME_2026/0.1.0"
counts_dir             <- file.path(cache_directory, atlas_id, "counts")
sample_summary_parquet <- file.path(cache_directory, "sample_distribution_summary.parquet")
sample_tbl_parquet     <- file.path(cache_directory, "sctme_transform_sample_tbl.parquet")
prep_store             <- file.path(cache_directory, "sample_tbl_prep_store")

# ── Targets pipeline: classify sample_summary_df and write sample_tbl ─────────
# HCA step6 also joined CELLxGENE dataset metadata, cellNexus assay, and a
# BD Rhapsody feature threshold. Those inputs do not exist for scTME. The
# decision-tree block (impute_x_approximate_distribution + method_to_apply)
# is what we need, plus file_name / cell_number / feature_thresh for HPCell.
tar_script({
  library(dplyr)
  library(glue)
  library(arrow)
  library(HPCell)
  library(targets)

  cache_directory        <- "/vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised"
  atlas_id               <- "scTME_2026/0.1.0"
  counts_dir             <- file.path(cache_directory, atlas_id, "counts")
  sample_summary_parquet <- file.path(cache_directory, "sample_distribution_summary.parquet")
  sample_tbl_parquet     <- file.path(cache_directory, "sctme_transform_sample_tbl.parquet")

  list(
    tar_target(
      sample_summary_df,
      arrow::read_parquet(sample_summary_parquet),
      deployment = "main"
    ),

    tar_target(
      sample_tbl,
      {
        sample_summary_classified <- sample_summary_df |>
          HPCell::impute_x_approximate_distribution(
            counts_gap_threshold = 0.25,
            pos_mode_threshold   = 1
          ) |>
          dplyr::mutate(
            count_upper_bound = 10,
            method_to_apply   = dplyr::case_when(
              inferred_distribution == "double_log1p" ~ "safe_expm1",
              inferred_distribution == "log1p" ~ "expm1",
              inferred_distribution == "log_negative_max_10" ~ "exp",
              inferred_distribution %in% c("raw", "raw_scaled", "raw_negative_scaled") ~ "identity"
            ),
            # scTME ingest already dropped cells with nFeature_RNA <= 200.
            feature_thresh = 200L,
            file_name = file.path(counts_dir, sample_id),
            cell_number = as.integer(n_cells)
          )

        sample_summary_classified |>
          dplyr::select(
            file_name, cell_number, dataset_id, sample, sample_id,
            inferred_distribution, method_to_apply, count_upper_bound, feature_thresh
          )
      },
      deployment = "main"
    ),

    tar_target(
      sample_tbl_parquet_file,
      {
        arrow::write_parquet(sample_tbl, sample_tbl_parquet)
        sample_tbl_parquet
      },
      format = "file",
      deployment = "main"
    )
  )

}, ask = FALSE, script = glue("{prep_store}/_targets.R"))

job::job({
  tar_make(
    reporter = "summary",
    script   = glue("{prep_store}/_targets.R"),
    store    = glue("{prep_store}/_targets")
  )
})

# ── Read assembled sample_tbl for HPCell ──────────────────────────────────────
sample_tbl        <- read_parquet(sample_tbl_parquet)
sample_names      <- sample_tbl |> pull(file_name) |> set_names(sample_tbl |> pull(sample))# |> head()
functions         <- sample_tbl |> pull(method_to_apply) #|> head()
feature_thresh    <- sample_tbl |> pull(feature_thresh) #|> head()
count_upper_bound <- sample_tbl |> pull(count_upper_bound) #|> head()

my_store <- file.path(cache_directory, "process_sctme_samples_hpcell_target_store")

# ── Define cell type unification map ─────────────────────────────────────────────────
# TEMPORARY: I need to move the map to HPCell::celltype_unification_maps
sctme_cellxgene_map <- tibble::tribble(
  ~cell_type,                    ~cell_type_unified,
  # lymphoid
  "Lym Treg FOXP3+",             "treg",
  "Lym T CD8+/ISG15+",           "t cd8",
  "Lym T CD8+/GZMB+",            "t cd8",
  "Lym T CD8+/GZMK+",            "t cd8",
  "Lym T CD4+/IL7R+",            "t cd4",
  "Lym Tfh CXCL13+",             "cd4 fh em",
  "Lym NK KLRD1+",               "nk",
  "Lym Plasma JCHAIN+",          "plasma",
  "Lym B naive IGHM+",           "b naive",
  "Lym B mem BANK1",             "b memory",
  "Lym B germinal RGS13+",       "b",
  # myeloid
  "Myl Neut CSF3R+",             "granulocyte",
  "Myl Mono CD14+",              "cd14 mono",
  "Myl Mono CD16+",              "cd16 mono",
  "Myl Mac MARCO+",              "macrophage",
  "Myl Mac SPP1+",               "macrophage",
  "Myl Mac ISG15+",              "macrophage",
  "Myl Mac C1QC+",               "macrophage",
  "Myl Osteoclast CTSK+",        "macrophage",
  "Myl DC mregDC LAMP3+",        "dc",
  "Myl DC cDC2 CD1C+",           "cdc",
  "Myl DC cDC1 CLEC9A+",         "cdc",
  "Myl Mast CPA3+",              "mast",
  # mural / muscle
  "Mur Pericyte ISG15+",         "pericyte",
  "Mur Pericyte CCL2+",          "pericyte",
  "Mur Pericyte CD248+",         "pericyte",
  "Mur SMC visceral DES+",       "muscle",
  "Mur SMC vascular RERGL+",     "muscle",
  "Mur SMC vascular WFDC1+",     "muscle",
  # fibroblast / CAF
  "Fib mCAF LRRC15+",            "stromal",
  "Fib mCAF COL4A1+",            "stromal",
  "Fib ssCAF CXCL14+",           "stromal",
  "Fib ssCAF PI16+",             "stromal",
  "Fib iCAF CXCL8+",             "stromal",
  "Fib iCAF ISG15+",             "stromal",
  "Fib apCAF CD74+",             "stromal",
  # endothelial
  "End Capillary CA4+",          "endothelial",
  "End Tip ESM1+",               "endothelial",
  "End Artery GJA5+",            "endothelial",
  "End Vein ACKR1+",             "endothelial",
  "End Lymphatic PROX1+",        "endothelial",
  # epithelial / neural
  "Epi Epithelial",              "epithelial",
  "Ner Schwann non-myel NGFR+",  "glial",
  "Ner Schwann myel MPZ+",       "glial",
  "Ner Melanocyte MLANA+",       "epidermal",
  # Missing cellType_fine is stored as "Unknown". Same unified label as
  # CELLxGENE "unknown" -> "other": "other" is in nonimmune_cellxgene, so this
  # is a non-immune override.
  "Unknown",                     "other"
)

sctme_maps <- HPCell::celltype_unification_maps
sctme_maps$cellxgene <- sctme_cellxgene_map

new_elastic <- function(name, mem_gb, time_min, workers, crashes_max, cpus_per_task = 1, backup = NULL) {
  crew_controller_slurm(
    name = name,
    workers = workers,
    crashes_max = crashes_max,
    seconds_idle = 30,
    options_cluster = crew_options_slurm(
      memory_gigabytes_required = mem_gb,
      cpus_per_task = cpus_per_task,
      time_minutes = time_min
    ),
    backup = backup
  )
}
elastic_160       <- new_elastic("elastic_160",       160, 60 * 24, workers = 10,  crashes_max = 2)
elastic_120       <- new_elastic("elastic_120",       120, 60 * 4,  workers = 24,  crashes_max = 1, backup = elastic_160)
elastic_80        <- new_elastic("elastic_80",         80, 60 * 4,  workers = 35,  crashes_max = 1, backup = elastic_120)
elastic_40        <- new_elastic("elastic_40",         40, 60 * 4,  workers = 70,  crashes_max = 1, backup = elastic_80)
elastic_20        <- new_elastic("elastic_20",         20, 60 * 4,  workers = 140, crashes_max = 1, backup = elastic_40)
elastic_10        <- new_elastic("elastic_10",         10, 60 * 4,  workers = 290, crashes_max = 2, backup = elastic_20)
elastic_5_minimal <- new_elastic("elastic_5_minimal",   5, 60 * 4,  workers = 440, crashes_max = 2, backup = elastic_10)

controllers <- crew_controller_group(
  elastic_10, elastic_20, elastic_40, elastic_80, elastic_120, elastic_160, elastic_5_minimal
)

job::job({

  library(HPCell)

  sample_names |>
    initialise_hpc(
      store = my_store,
      gene_nomenclature = "ensembl",
      data_container_type = "anndata",
      computing_resources = list(
        elastic_5_minimal, elastic_10, elastic_20, elastic_40, elastic_80, elastic_120, elastic_160
      ),
      default_controller = "elastic_20",
      verbosity = "summary",
      update = "never",
      error = "continue",
      garbage_collection = 100,
      workspace_on_error = TRUE,
      species = "human"
    ) |>
    # All samples counts are raw. No transformation targets needed
    # sample_tbl|>pull(method_to_apply)|>unique()
    # [1] "identity"
    #transform_assay(fx = functions, target_output = "sce_transformed", scale_max = count_upper_bound) |>
    sanity_check_transform_samples(target_input = "data_object", target_output = "sanity_checked_sample_stats") |>
    remove_empty_threshold(target_input = "data_object", RNA_feature_threshold = feature_thresh) |>
    annotate_cell_type(target_input = "data_object", azimuth_reference = "pbmcref") |>
    celltype_consensus_constructor(
      target_input = "data_object",
      target_output = "cell_type_concensus_tbl",
      celltype_unification_maps = sctme_maps
    ) |>
    remove_dead_scuttle(target_input = "data_object", target_annotation = "cell_type_concensus_tbl",
                        group_by = "cell_type_unified_ensemble") |>
    remove_doublets_scDblFinder(target_input = "data_object") |>
    normalise_abundance_seurat_SCT(target_input = "data_object", factors_to_regress = c(
      "subsets_Mito_percent",
      "subsets_Ribo_percent"
    )) |>
    calculate_pseudobulk(target_input = "data_object",
                         group_by = "cell_type_unified_ensemble") |>
    ligand_receptor_cellchat(target_input = "data_object",
                             group_by = "cell_type_unified_ensemble") |>
    print()

})

tar_progress_branches(store=my_store)

# ---- Final metadata: harmonised_meta + HPCell labels --------------------------
# Same three targets as prostate ingest: hpcell_output_metadata, final_metadata,
# metadata_parquet. scTME has no harmonised_meta target, so the first target
# reads harmonised_meta.parquet. That file has no cell_id; the SCE colnames are
# the barcode rank written in the ingest, so the same rank is added here.
metadata_assembly_store <- file.path(cache_directory, "cell_metadata_assembly_store")
dir.create(metadata_assembly_store, recursive = TRUE, showWarnings = FALSE)

tar_script({
  library(dplyr)
  library(DBI)
  library(duckdb)
  library(dbplyr)
  library(targets)
  library(crew)
  library(crew.cluster)
  library(arrow)

  cache_directory       <- "/vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised"
  harmonised_meta_path  <- file.path(cache_directory, "harmonised_meta.parquet")
  sample_tbl_parquet    <- file.path(cache_directory, "sctme_transform_sample_tbl.parquet")
  my_store              <- file.path(cache_directory, "process_sctme_samples_hpcell_target_store")
  metadata_path         <- file.path(cache_directory, "scTME_metadata.v0.1.0.parquet")
  lr_parquet            <- file.path(cache_directory, "sctme_lr_signaling_pathway_strength.parquet")
  atlas_id              <- "scTME_2026/0.1.0"

  # Names absent from a table are skipped. Columns not listed here are
  # appended in alphabetical order.
  first_cols <- c(
    "cell_id",
    "observation_joinid",
    "dataset_id",
    "sample_id",
    "donor_id",
    "feature_count",
    "age_days",
    "nFeature_expressed_in_sample",
    "nCount_RNA",
    "empty_droplet",
    "cell_type_unified_ensemble",
    "is_immune",
    "subsets_Mito_percent",
    "subsets_Ribo_percent",
    "high_mitochondrion",
    "high_ribosome",
    "scDblFinder.class",
    "file_id_cellNexus_single_cell",
    "file_id_cellNexus_pseudobulk",
    "count_upper_bound",
    "nfeature_expressed_thresh",
    "inferred_distribution",
    "inversed_inferred_distribution",
    "alive",
    "cell_annotation_blueprint_singler",
    "cell_annotation_monaco_singler",
    "cell_annotation_azimuth_l2",
    "ethnicity_flagging_score",
    "low_confidence_ethnicity",
    ".aggregated_cells",
    "imputed_ethnicity",
    "max_lt_10,min_lt_0,rounding_error",
    "atlas_id"
  )

  elastic_40 <- crew_controller_slurm(
    name         = "elastic_40",
    workers      = 1,
    crashes_max  = 1,
    seconds_idle = 30,
    options_cluster = crew_options_slurm(
      memory_gigabytes_required = 40,
      cpus_per_task             = 1,
      time_minutes              = 60 * 24
    )
  )

  tar_option_set(
    memory             = "transient",
    garbage_collection = 100,
    error              = "continue",
    format             = "qs",
    controller         = crew_controller_group(elastic_40),
    resources          = tar_resources(crew = tar_resources_crew(controller = "elastic_40"))
  )

  
  list(
    # Joins harmonised_meta with all HPCell outputs.
    # cue "always": the inputs live in other stores, which targets cannot track, so
    # rebuild every time (cheap) to pick up newly finished HPCell samples.
    tar_target(
      hpcell_output_metadata,
      {
        con <- DBI::dbConnect(duckdb::duckdb())
        on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

        # cell_id matches the SCE colnames: rank of the barcode within sample_id.
        harmonised_meta <- dplyr::tbl(
          con,
          dbplyr::sql(sprintf(
            "SELECT *, CAST(ROW_NUMBER() OVER (PARTITION BY sample_id ORDER BY original_cell_id) AS INTEGER) AS cell_id
             FROM read_parquet('%s')",
            harmonised_meta_path
          ))
        ) |>
          dplyr::collect()
        
        # One tibble per HPCell output (tar_read gives a list with one tibble per sample).
        # Columns already in harmonised_meta (e.g. nCount_RNA, cell_type) are
        # dropped from the HPCell side so the join does not create .x / .y duplicates.
        # sample_id is kept: remapped cell_id is unique only within a sample.
        read_hpcell_cell_tbl <- function(name) {
          tar_read_raw(name, store = my_store) |>
            dplyr::bind_rows() |>
            dplyr::select(
              .cell,
              !dplyr::any_of(setdiff(names(harmonised_meta), c("cell_id", "sample_id")))
            ) |>
            # Assay colnames are character; metadata cell_id is integer, as in HCA.
            dplyr::mutate(.cell = as.integer(.cell))
        }

        empty_droplet <- read_hpcell_cell_tbl("empty_tbl")

        alive_cells <- read_hpcell_cell_tbl("alive_tbl") |>
          dplyr::select(-dplyr::any_of("cell_type_unified_ensemble"))  # taken from the cell type table

        doublet_cells <- read_hpcell_cell_tbl("doublet_tbl")

        cell_type_concensus_tbl <- read_hpcell_cell_tbl("cell_type_concensus_tbl") |>
          # Keep the labels and the ensemble result; drop SingleR score columns
          dplyr::select(
            .cell, sample_id,
            cell_annotation_blueprint_singler = blueprint_first_labels_fine,
            cell_annotation_monaco_singler    = monaco_first_labels_fine,
            cell_annotation_azimuth_l2        = azimuth_predicted_celltype_l2,
            cell_type_unified_ensemble, is_immune
          )

        meta <- harmonised_meta |>
          dplyr::select(-dplyr::any_of("original_cell_id")) |>
          dplyr::left_join(empty_droplet,           by = c("cell_id" = ".cell", "sample_id")) |>
          dplyr::left_join(cell_type_concensus_tbl, by = c("cell_id" = ".cell", "sample_id")) |>
          dplyr::left_join(alive_cells,             by = c("cell_id" = ".cell", "sample_id")) |>
          dplyr::left_join(doublet_cells,           by = c("cell_id" = ".cell", "sample_id")) |>
          dplyr::mutate(
            cell_type_unified_ensemble        = dplyr::coalesce(cell_type_unified_ensemble,        "Unknown"),
            cell_annotation_blueprint_singler = dplyr::coalesce(cell_annotation_blueprint_singler, "Other"),
            cell_annotation_monaco_singler    = dplyr::coalesce(cell_annotation_monaco_singler,    "Other"),
            cell_annotation_azimuth_l2        = dplyr::coalesce(cell_annotation_azimuth_l2,        "Other"),
            file_id_cellNexus_single_cell     = paste0(sample_id, ".h5ad"),
            # No chunking: one pseudobulk file per sample, named like the single cell file
            # (required by cellNexus::get_pseudobulk())
            file_id_cellNexus_pseudobulk      = paste0(sample_id, ".h5ad"),
            atlas_id                          = atlas_id
          )

        # Joins must not add or drop cells. cell_id is unique only within sample_id.
        stopifnot(
          nrow(meta) == nrow(harmonised_meta),
          setequal(
            paste(meta$sample_id, meta$cell_id, sep = "\t"),
            paste(harmonised_meta$sample_id, harmonised_meta$cell_id, sep = "\t")
          )
        )

        # Intermediate HPCell columns. The published labels are
        # cell_annotation_* and cell_type_unified_ensemble. Mito sum and
        # detected arrive on the alive/empty/doublet tables.
        meta <- meta |>
          dplyr::select(-dplyr::any_of(c(
            "azimuth", "blueprint", "monaco", "data_driven_ensemble",
            "subsets_Mito_detected", "subsets_Mito_sum"
          )))

        # Column order: first_cols first, the rest sorted
        meta <- meta |>
          dplyr::select(dplyr::any_of(first_cols),
                        dplyr::all_of(sort(setdiff(names(meta), first_cols))))

        meta
      },
      cue = tar_cue(mode = "always")
    ),

    # Harmonise the metadata matching cellNexus style.
    # Not done here, because they are not in the scTME table:
    #  - ethnicity imputation / low confidence flags (lowConf_ethnicity_df, imputed_ethnicity_df)
    tar_target(
      final_metadata,
      {
        meta <- hpcell_output_metadata

        # Sample-level transform record. The parquet column sample_id is the
        # file stem plus ".h5ad"; metadata sample_id matches the bare `sample` column.
        sample_distribution <- arrow::read_parquet(sample_tbl_parquet) |>
          dplyr::transmute(
            sample_id = sample,
            count_upper_bound,
            nfeature_expressed_thresh = as.integer(feature_thresh),
            inferred_distribution,
            inversed_inferred_distribution = method_to_apply
          )

        # Per-sample HPCell transform sanity checks, as one compact string per sample:
        # "max_lt_10,min_lt_0,rounding_error", e.g. "1,0,0" (0 when a sample has no entry)
        sanity_flags <- tar_read(sanity_checked_sample_stats_combined, store = my_store) |>
          dplyr::select(sample_id, sanity_check_max_lt_10, sanity_check_min_lt_0,
                        sanity_check_rounding_error)

        # Post-QC cells per sample and cell type (cells combined in each pseudobulk sample)
        sample_celltype_count <- meta |>
          dplyr::filter(
            empty_droplet == FALSE,
            alive == TRUE,
            scDblFinder.class != "doublet"
          ) |>
          dplyr::count(sample_id, cell_type_unified_ensemble, name = ".aggregated_cells") |>
          dplyr::mutate(.aggregated_cells = as.integer(.aggregated_cells))

        meta <- meta |>
          dplyr::left_join(sample_distribution, by = "sample_id") |>
          dplyr::left_join(sample_celltype_count, by = c("sample_id", "cell_type_unified_ensemble")) |>
          dplyr::left_join(sanity_flags, by = "sample_id") |>
          dplyr::mutate(
            `max_lt_10,min_lt_0,rounding_error` = paste(
              dplyr::coalesce(sanity_check_max_lt_10,      0L),
              dplyr::coalesce(sanity_check_min_lt_0,       0L),
              dplyr::coalesce(sanity_check_rounding_error, 0L),
              sep = ","
            )
          ) |>
          dplyr::select(-sanity_check_max_lt_10, -sanity_check_min_lt_0, -sanity_check_rounding_error) |>

          # Convert column type to integer
          dplyr::mutate(dplyr::across(
            dplyr::any_of(c("feature_count", "nFeature_expressed_in_sample", "cell_count")) |
              dplyr::contains(c("_chunk", "subsets_")),
            \(x) as.integer(round(x))
          ))
        
        # TEMPORARY fix: Delete this part after re-run the whole pipeline. 
        if (!"feature_count" %in% names(meta)) {
          meta <- meta |>
            dplyr::mutate(feature_count = as.integer(nrow(BPCells::open_matrix_10x_hdf5("/vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_counts.h5"))))
        }
        
        # TEMPORARY fix: Delete this part after re-run the whole pipeline. 
        if (!"is_primary_data" %in% names(meta)) {
          meta <- meta |>
            dplyr::mutate(is_primary_data = TRUE)
        }
        
        # Column order: first_cols first, the rest sorted
        meta |>
          dplyr::select(dplyr::any_of(first_cols),
                        dplyr::all_of(sort(setdiff(names(meta), first_cols))))
      },
      cue = tar_cue(mode = "always"),
      deployment = "main"
    ),

    # Only publish the parquet once every cell has HPCell labels
    tar_target(
      metadata_parquet,
      {
        arrow::write_parquet(final_metadata, metadata_path)
        metadata_path
      },
      format = "file"
    ),

    # Prostate does not publish CellChat here. scTME still writes the pathway table.
    tar_target(
      lr_parquet_file,
      {
        ligand_receptor_tbl <- tar_read(ligand_receptor_tbl, store = my_store) |>
          dplyr::bind_rows()
        ligand_receptor_tbl |> arrow::write_parquet(lr_parquet, compression = "zstd")
        lr_parquet
      },
      format = "file"
    )
  )

}, ask = FALSE, script = glue("{metadata_assembly_store}/_targets.R"))

job::job({
  tar_make(
    reporter = "summary",
    script   = glue("{metadata_assembly_store}/_targets.R"),
    store    = glue("{metadata_assembly_store}/_targets")
  )
})

# ---- Local cache: rank, SCT and pseudobulk ------------------------------------
# counts and cpm were already written during ingestion (per sample, named by
# sample_id). Here:
#   - rank:       computed from the HPCell `data_object` counts. scTME skipped
#                 transform_assay (counts are already raw), so there is no
#                 `sce_transformed` target.
#   - sct:        already computed by HPCell (`sct_matrix`), saved as is
#   - pseudobulk: already computed by HPCell (`pseudobulk_se_iterated`), saved as is
# One file per sample, so no chunking and no cbind across samples. File names are the
# sample_id, i.e. the same as file_id_cellNexus_single_cell without ".h5ad".
# Layout read by cellNexus: <atlas_id>/{rank,sct}/<file>.h5ad and
# <atlas_id>/pseudobulk/counts/<file>.h5ad
cache_store <- file.path(cache_directory, "sctme_cache_store")
dir.create(cache_store, recursive = TRUE, showWarnings = FALSE)

tar_script({
  library(dplyr)
  library(targets)
  library(crew)
  library(crew.cluster)

  # ---- Config (must match the ingestion and HPCell stores above) ---------------
  my_store  <- "/vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised/process_sctme_samples_hpcell_target_store"
  atlas_dir <- "/vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised"
  atlas_id  <- "scTME_2026/0.1.0"

  new_elastic <- function(name, mem_gb, time_min, workers, crashes_max, cpus_per_task = 1, backup = NULL) {
    crew_controller_slurm(
      name = name,
      workers = workers,
      crashes_max = crashes_max,
      seconds_idle = 30,
      options_cluster = crew_options_slurm(
        memory_gigabytes_required = mem_gb,
        cpus_per_task = cpus_per_task,
        time_minutes = time_min
      ),
      backup = backup
    )
  }

  # Small -> large, with fallbacks to the next size up. 160 GB is the top of the
  # chain because some scTME samples are larger than the prostate samples.
  elastic_80         <- new_elastic("elastic_80",         80, 60 * 4,  35, crashes_max = 1, cpus_per_task = 1)
  elastic_40         <- new_elastic("elastic_40",         40, 60 * 4,  70, crashes_max = 1, cpus_per_task = 1, backup = elastic_80)
  elastic_20         <- new_elastic("elastic_20",         20, 60 * 4, 140, crashes_max = 1, cpus_per_task = 1, backup = elastic_40)
  elastic_10         <- new_elastic("elastic_10",         10, 60 * 4, 290, crashes_max = 2, cpus_per_task = 1, backup = elastic_20)
  elastic_5_minimal  <- new_elastic("elastic_5_minimal",   5, 60 * 4, 440, crashes_max = 2, cpus_per_task = 1, backup = elastic_10)

  # Group for targets (small → large)
  controllers <- crew_controller_group(
    elastic_10, elastic_20, elastic_40, elastic_80, elastic_5_minimal
  )
  
  res_10 <- tar_resources(crew = tar_resources_crew(controller = "elastic_10"))
  res_20 <- tar_resources(crew = tar_resources_crew(controller = "elastic_20"))
  
  tar_option_set(
    memory = "transient",
    garbage_collection = 100,
    storage = "worker",
    retrieval = "worker",
    error = "continue",
    cue = tar_cue(mode = "never"),
    format = "qs",
    workspace_on_error = TRUE,
    controller = controllers,
    trust_object_timestamps = TRUE,
    packages = c("dplyr", "glue", "purrr", "tibble", "SummarizedExperiment",
                 "SingleCellExperiment", "S4Vectors", "Matrix", "HDF5Array",
                 "DelayedArray", "HPCell"),
    resources = tar_resources(crew = tar_resources_crew(controller = "elastic_5_minimal"))
  )

  # ---- Helpers ------------------------------------------------------------------

  # HPCell outputs are branches of one target per sample, in the order of sample_names.
  # tar_read_raw(..., branches = i) returns a list of length 1.
  read_hpcell_branch <- function(name, i, my_store) {
    targets::tar_read_raw(name, branches = i, store = my_store)[[1]]
  }

  get_sample_id <- function(x) {
    unique(as.character(SummarizedExperiment::colData(x)$sample_id))
  }

  # Rank genes in vertical slices to keep memory bounded
  process_matrix_in_slices <- function(h5_matrix, output_filepath_temp, chunk_size = 1000) {
    n_cols <- ncol(h5_matrix)

    if (file.exists(output_filepath_temp)) file.remove(output_filepath_temp)

    slice_names <- character(0)
    for (start_col in seq(1, n_cols, by = chunk_size)) {
      end_col <- min(start_col + chunk_size - 1, n_cols)
      message("Processing columns ", start_col, " to ", end_col)

      matrix_slice <- as.matrix(h5_matrix[, start_col:end_col, drop = FALSE])

      # singscore ranks start at 1; shift to 0 so the sparse matrix stays sparse
      ranked_slice <- singscore::rankGenes(matrix_slice) - 1
      sparse_ranked_slice <- as(ranked_slice, "CsparseMatrix")

      slice_name <- paste0("rank_", start_col, "_to_", end_col)
      HDF5Array::writeHDF5Array(
        sparse_ranked_slice,
        filepath = output_filepath_temp,
        name = slice_name,
        as.sparse = TRUE,
        H5type = "H5T_STD_I32LE"
      )
      slice_names <- c(slice_names, slice_name)
    }

    slice_names |>
      purrr::map(~ HDF5Array::HDF5Array(output_filepath_temp, name = .x)) |>
      do.call(cbind, args = _)
  }

  # ---- rank ---------------------------------------------------------------------
  save_rank_per_sample <- function(i, my_store, cache_directory) {
    dir.create(cache_directory, recursive = TRUE, showWarnings = FALSE)

    .x <- read_hpcell_branch("data_object", i, my_store)
    .y <- get_sample_id(.x)

    # Check if the 'sce' has only one cell (column)
    if (ncol(.x) == 1) {
      # Duplicate the assay to prevent saving errors due to single-column matrices
      my_assay <- cbind(SummarizedExperiment::assay(.x), SummarizedExperiment::assay(.x))
      colnames(my_assay)[2] <- paste0("DUMMY", "___", colnames(my_assay)[2])

      cd <- SummarizedExperiment::colData(.x)
      cd <- rbind(cd, cd)
      rownames(cd)[2] <- paste0("DUMMY", "___", rownames(cd)[2])

      .x <- SingleCellExperiment::SingleCellExperiment(
        assays = list(my_assay) |> purrr::set_names(SummarizedExperiment::assayNames(.x)[1]),
        colData = cd
      )
    }

    temp_file <- file.path(cache_directory, paste0(.y, "_rank_matrix_temp.HDF5Array"))
    on.exit(if (file.exists(temp_file)) file.remove(temp_file), add = TRUE)

    message("start ranking ", .y)
    counts_assay <- SummarizedExperiment::assay(.x)
    rank_assay <- process_matrix_in_slices(counts_assay, temp_file, chunk_size = 1000)

    # writeHDF5Array does not keep dimnames: restore genes and cells
    dimnames(rank_assay) <- dimnames(counts_assay)

    message("creating SCE")
    .x <- SingleCellExperiment::SingleCellExperiment(
      assays = list(rank = rank_assay),
      colData = SummarizedExperiment::colData(.x)
    )

    message("saving")
    HPCell::save_experiment_data(.x, glue::glue("{cache_directory}/{.y}"))

    tibble::tibble(branch = i, sample_id = .y, status = "saved")
  }

  # ---- sct (already computed by HPCell) ------------------------------------------
  save_sct_per_sample <- function(i, my_store, cache_directory) {
    dir.create(cache_directory, showWarnings = FALSE, recursive = TRUE)

    .x <- read_hpcell_branch("sct_matrix", i, my_store)
    .y <- get_sample_id(.x)

    # Keep colData light. scTME has no donor_id.
    keep <- intersect(c("dataset_id", "sample_id", "cell_type"),
                      colnames(SummarizedExperiment::colData(.x)))
    SummarizedExperiment::colData(.x) <- SummarizedExperiment::colData(.x)[, keep, drop = FALSE]

    SummarizedExperiment::assayNames(.x)[1] <- "sct"

    # Wrap save with explicit error logging so the real cause is visible
    tryCatch(
      HPCell::save_experiment_data(.x, glue::glue("{cache_directory}/{.y}")),
      error = function(e) {
        message(glue::glue("[save_sct_per_sample] FAILED for {.y}: {conditionMessage(e)}"))
        stop(e)
      }
    )

    tibble::tibble(branch = i, sample_id = .y, status = "saved")
  }

  # ---- pseudobulk (already computed by HPCell) -----------------------------------
  save_pseudobulk_per_sample <- function(i, my_store, cache_directory) {
    dir.create(cache_directory, showWarnings = FALSE, recursive = TRUE)

    .x <- read_hpcell_branch("pseudobulk_se_iterated", i, my_store)

    .y <- get_sample_id(.x)

    SummarizedExperiment::assayNames(.x)[1] <- "counts"

    # Drop list-type columns in colData (e.g. SingleR score tables)
    cd <- SummarizedExperiment::colData(.x)
    is_list_col <- vapply(cd, is.list, logical(1))
    SummarizedExperiment::colData(.x) <- cd[, !is_list_col, drop = FALSE]

    # Load the delayed assays in memory before saving
    SummarizedExperiment::assays(.x) <- SummarizedExperiment::assays(.x) |>
      purrr::map(DelayedArray::realize)

    HPCell::save_experiment_data(.x, glue::glue("{cache_directory}/{.y}"))

    tibble::tibble(branch = i, sample_id = .y, status = "saved")
  }


  list(
    tar_target(my_store_path, my_store, deployment = "main"),
    tar_target(cache_directory, file.path(atlas_dir, atlas_id), deployment = "main"),

    # One entry per HPCell sample branch (same order as the HPCell sample_names)
    tar_target(
      hpcell_branch,
      seq_along(targets::tar_read_raw("sample_names", store = my_store)),
      deployment = "main"
    ),

    tar_target(
      saved_rank,
      save_rank_per_sample(hpcell_branch, my_store_path, paste0(cache_directory, "/rank")),
      pattern = map(hpcell_branch),
      resources = res_10
    ),

    tar_target(
      saved_sct,
      save_sct_per_sample(hpcell_branch, my_store_path, paste0(cache_directory, "/sct")),
      pattern = map(hpcell_branch),
      resources = res_10
    ),

    tar_target(
      saved_pseudobulk,
      save_pseudobulk_per_sample(hpcell_branch, my_store_path, paste0(cache_directory, "/pseudobulk/counts")),
      pattern = map(hpcell_branch),
      resources = res_10
    )
  )

}, ask = FALSE, script = glue("{cache_store}/_targets.R"))

job::job({
  tar_make(
    reporter = "summary",
    script   = glue("{cache_store}/_targets.R"),
    store    = glue("{cache_store}/_targets")
  )
})

tar_progress_branches( store    = glue("{cache_store}/_targets"))

# =============================================================================
# scTME_metadata.v0.2.0.parquet
# =============================================================================
# cellNexus annotations only. Built from v0.1.0 by dropping the original
# scTME fields, plus cell_type and tissue, which are renamed from
# cellType_fine and organ. Join keys cell_id and sample_id are kept so
# get_tme_metadata() can be attached afterwards.
library(dplyr)
library(duckdb)
library(DBI)

sctme_v010_parquet <- file.path(cache_directory, "scTME_metadata.v0.1.0.parquet")
sctme_v020_parquet <- file.path(cache_directory, "scTME_metadata.v0.2.0.parquet")

sctme_v020_columns <- c(
  "cell_id",
  "dataset_id",
  "sample_id",
  "feature_count",
  "nFeature_expressed_in_sample",
  "nCount_RNA",
  "empty_droplet",
  "cell_type_unified_ensemble",
  "is_immune",
  "subsets_Mito_percent",
  "subsets_Ribo_percent",
  "high_mitochondrion",
  "high_ribosome",
  "scDblFinder.class",
  "file_id_cellNexus_single_cell",
  "file_id_cellNexus_pseudobulk",
  "count_upper_bound",
  "nfeature_expressed_thresh",
  "inferred_distribution",
  "inversed_inferred_distribution",
  "alive",
  "cell_annotation_blueprint_singler",
  "cell_annotation_monaco_singler",
  "cell_annotation_azimuth_l2",
  ".aggregated_cells",
  "max_lt_10,min_lt_0,rounding_error",
  "atlas_id",
  "is_primary_data"
)

sctme_original_columns <- c(
  "cancer",
  "cellType_fine",
  "cellType_fine_abbr",
  "clinical_stage",
  "nFeature_RNA",
  "percent.mt",
  "site",
  "sorting",
  "treatment_response"
)

# Renamed from original scTME columns: cellType_fine -> cell_type, organ -> tissue.
sctme_renamed_columns <- c(
  "cell_type",
  "tissue"
)

con_v020 <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
sctme_v010 <- tbl(con_v020, sql(glue("SELECT * FROM read_parquet('{sctme_v010_parquet}')")))

sctme_v020 <- sctme_v010 |>
  dplyr::select(-dplyr::any_of(c(sctme_original_columns, sctme_renamed_columns))) |>
  dplyr::select(dplyr::all_of(sctme_v020_columns))

sctme_v020_sql <- dbplyr::sql_render(sctme_v020)
DBI::dbExecute(
  con_v020,
  glue(
    "COPY ({sctme_v020_sql}) TO '{sctme_v020_parquet}' ",
    "(FORMAT PARQUET, COMPRESSION ZSTD, COMPRESSION_LEVEL 15)"
  )
)
DBI::dbDisconnect(con_v020, shutdown = TRUE)

# ---- Query examples -----------------------------------------------------------
# cache_directory is the atlas root. get_single_cell_experiment() and
# get_pseudobulk() append atlas_id themselves:
#   <cache_directory>/scTME_2026/0.1.0/{counts,cpm,sct,rank}/<sample_id>.h5ad
#   <cache_directory>/scTME_2026/0.1.0/pseudobulk/counts/<sample_id>.h5ad
library(cellNexus)

metadata_parquet <- file.path(cache_directory, "scTME_metadata.v0.2.0.parquet")

# Local
samples <- get_metadata(local_metadata = metadata_parquet,
                        cloud_metadata = NULL) |>
  distinct(sample_id) |> head(50) |> collect() |> pull()

sce <- get_metadata(local_metadata = metadata_parquet,
                    cloud_metadata = NULL) |>
  dplyr::filter(sample_id %in% samples) |>
  get_single_cell_experiment(cache_directory = cache_directory,
                             assays = c("counts", "cpm", "sct", "rank"),
                             repository = NULL)

pb <- get_metadata(local_metadata = metadata_parquet,
                   cloud_metadata = NULL) |>
  dplyr::filter(sample_id %in% c("GSM6061657","GSM3405529")) |>
  get_pseudobulk(cache_directory = cache_directory,
                 repository = NULL)

# Upload to cloud...

# Test from cloud when the parquet is published. Uncomment after upload.
sce <- get_metadata(cloud_metadata = get_metadata_url("scTME_metadata.v0.1.0.parquet")) |>
  get_single_cell_experiment(assays = c("counts", "cpm"))

# After upload. Read scTME together with HCA from a clean cache.
# scTME covers many tissues, so the shared samples are matched on sample_id.
# scTME rows have no is_primary_data; HCA rows do. NA keeps the scTME cells.
# sctme_samples <- tar_read(final_metadata,
#                           store = paste0(metadata_assembly_store, "/_targets")) |>
#   dplyr::pull(sample_id) |>
#   unique()
#
# sce <- get_metadata(cloud_metadata = get_metadata_url(c("hca_2024", "scTME_metadata.v0.1.0.parquet"))) |>
#   dplyr::filter(sample_id %in% sctme_samples,
#                 is_primary_data | is.na(is_primary_data)) |>
#   get_single_cell_experiment(cache_directory = tempdir(),
#                              assays = c("counts", "cpm"))

# QC plots
# Cells removed by HPCell QC, from final_metadata (one row per cell):
#   - empty droplets:                  empty_droplet == TRUE
#   - non-empty droplets, dead cells:  empty_droplet == FALSE & alive == FALSE
#   - non-empty droplets, doublets:    empty_droplet == FALSE & scDblFinder.class == "doublet"
library(ggplot2)
library(tidyr)
library(scales)

final_metadata <- tar_read(final_metadata, store = paste0(metadata_assembly_store, "/_targets"))

qc_cells <- final_metadata |>
  dplyr::mutate(
    is_empty   = dplyr::coalesce(empty_droplet == TRUE, FALSE),
    is_dead    = !is_empty & dplyr::coalesce(alive == FALSE, FALSE),
    is_doublet = !is_empty & dplyr::coalesce(scDblFinder.class == "doublet", FALSE)
  )

qc_labels <- c(
  n_empty   = "Empty droplets",
  n_dead    = "Non-empty droplets:\ndead cells",
  n_doublet = "Non-empty droplets:\ndoublets"
)

# Atlas-wide counts
qc_totals <- qc_cells |>
  dplyr::summarise(
    n_empty   = sum(is_empty),
    n_dead    = sum(is_dead),
    n_doublet = sum(is_doublet)
  ) |>
  tidyr::pivot_longer(dplyr::everything(), names_to = "category", values_to = "n_cells") |>
  dplyr::mutate(
    category  = factor(category, levels = names(qc_labels), labels = qc_labels),
    pct_cells = n_cells / nrow(qc_cells),
    label     = glue::glue("{scales::percent(pct_cells, accuracy = 0.1)}\n({scales::comma(n_cells)})")
  )

qc_totals_plot <- qc_totals |>
  ggplot(aes(x = category, y = pct_cells, fill = category)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.3, size = 3.5, lineheight = 0.9) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL, y = "Percentage of all cells",
    title = "Cells removed by HPCell QC",
    subtitle = glue::glue("Percentage of {scales::comma(nrow(qc_cells))} cells in total (number of cells in brackets)")
  ) +
  theme_minimal(base_size = 12)

qc_totals_plot |>
  ggsave("/vast/home/users/shen.m/git_control/cellNexus_development/scTME_human/scTME_human_qc_plots.png", plot = _)
