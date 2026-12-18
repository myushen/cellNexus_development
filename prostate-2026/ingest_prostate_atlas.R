library(targets)
library(tidyverse)

target_store <- "/vast/projects/cellxgene_curated/prostate_atlas/"

tar_script({
  library(targets)
  library(tarchetypes)
  library(crew)
  library(crew.cluster)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(stringr)
  library(glue)
  library(arrow)
  library(Seurat)
  library(tidyseurat)
  library(SingleCellExperiment)
  library(tidySingleCellExperiment)
  library(SummarizedExperiment)
  library(scuttle)
  library(cellNexus)
  library(HPCell)
  
  # ---- Config ------------------------------------------------------------------
  atlas_dir       <- "/vast/projects/cellxgene_curated/prostate_atlas/"
  atlas_id        <- "prostate_2026/0.3.4" # v0.3.4 to match rds version
  collection_id   <- "hutchison_prostate_2026"
  seurat_rds_path <- "/vast/projects/cellxgene_curated/prostate_atlas/prostate_atlas_sc_v3.3_from_william.rds"
  counts_dir      <- file.path(atlas_dir, atlas_id,  "counts")
  cpm_dir         <- file.path(atlas_dir, atlas_id, "cpm")
  metadata_path   <- file.path(atlas_dir, "prostate_metadata.v0.3.4.parquet")
  smoke_test_cache <- "/home/users/allstaff/shen.m/cellxgene_curated/prostate_atlas"
  
  # Columns placed first in the final metadata; the remaining columns are sorted.
  first_cols <- c(
    "cell_id", "cell_type", "sample_id", "donor_id", "dataset_id", "disease",
    "tissue", "collection_id", "age_days", "assay", "sex",
    "self_reported_ethnicity", "feature_count", "is_primary_data",
    "cell_annotation_blueprint_singler", "cell_annotation_monaco_singler",
    "cell_annotation_azimuth_l2", "cell_type_unified_ensemble", "is_immune",
    "file_id_cellNexus_single_cell", "atlas_id", "title"
  )
  
  # ---- Slurm controllers -------------------------------------------------------
  new_elastic <- function(name, mem_gb, time_min, workers, crashes_max, cpus_per_task = 2, backup = NULL) {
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
  
  # Each controller falls back to the next larger one when a worker crashes.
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
    resources = tar_resources(crew = tar_resources_crew(controller = "elastic_5_minimal"))
  )
  
  list(
    
    # ---- 1. Load atlas and harmonise metadata (main process: large objects) ------
    
    tar_target(
      seurat_atlas,
      {
        se <- readRDS(seurat_rds_path)
        se[["RNA_decontx"]] <- NULL
        se
      },
      deployment = "main"
    ),
    
    tar_target(
      gene_counts_by_study,
      seurat_atlas |>
        group_by(study_id) |>
        group_split() |>
        map_dfr(\(x) {
          tibble(study_id = unique(x$study_id),
                 feature_count = length(rownames(x)))
        }, .progress = TRUE),
      deployment = "main"
    ),
    
    # Retrieve metadata.
    # cell_id is remapped to a per-sample sequential integer, ordered by the
    # original barcode so the mapping is reproducible. IDs restart at 1 in every
    # sample, matching the HCA cell map (integer new_cell_id).
    tar_target(
      harmonised_meta,
      {
        meta <- seurat_atlas[[]] |>
          rownames_to_column("cell_id") |>
          as_tibble() |>
          mutate(
            annotation_manual_collapsed = case_when(
              str_starts(annotation_manual_fine, "unidentified") ~ "unidentified",
              str_starts(annotation_manual_fine, "macrophage") ~ "macrophage",
              .default = annotation_manual_fine
            ),
            cell_type = annotation_manual_collapsed,
            age_days = sample_age_years * 365,
            sex = "male",
            tissue = if_else(is.na(sample_location), "prostate", sample_location),
            collection_id = collection_id,
            # The study GSE172301 was accessed using cellNexus and all others were accessed by other methods.
            # is_primary_data FALSE is about whether those same cells are already represented elsewhere
            is_primary_data = ifelse(str_detect(study_data, "cellxgene.cziscience.com"), 
                                     FALSE, TRUE),
            dataset_id = ifelse(
              str_detect(study_data, "cellxgene.cziscience.com"),
              str_extract(study_data, "(?<=/e/)[0-9a-f-]+(?=\\.cxg)"),
              study_id
            ),
            self_reported_ethnicity = ifelse(!is.na(sample_ethnicity), sample_ethnicity, "unknown")
          ) |>
          dplyr::rename(
            assay = sample_technology_platform,
            disease = sample_disease,
            title = study_name
          ) |>
          left_join(
            gene_counts_by_study,
            by = "study_id"
          ) |>
          group_by(sample_id) |>
          arrange(cell_id, .by_group = TRUE) |>
          mutate(
            original_cell_id = cell_id,
            cell_id = row_number()
          ) |>
          ungroup()
        
        stopifnot(
          "cell_id is not unique within sample_id" =
            !anyDuplicated(paste(meta$sample_id, meta$cell_id, sep = "\t")),
          "cell_id has NA" = !anyNA(meta$cell_id),
          "original_cell_id has duplicates" = !anyDuplicated(meta$original_cell_id)
        )
        
        meta
      },
      deployment = "main"
    ),
    
    # Replace the Seurat metadata slot with harmonised_meta (includes cell_type,
    # etc.), then split by sample. The per-sample SCE objects built downstream
    # inherit these columns as colData.
    # split by sample for now. Split by study_id and cell type is more ideal in the future.
    # Done in one target so the full Seurat object is not stored a second time.
    tar_target(
      seurat_sample_split_list,
      {
        se <- seurat_atlas
        # Metadata rownames must be the original barcodes until after the split:
        # remapped cell_id repeats across samples ("1" in every sample), so it
        # cannot be the Seurat colnames of the combined object.
        meta <- harmonised_meta |> column_to_rownames("original_cell_id")
        stopifnot(setequal(rownames(meta), colnames(se)))
        se@meta.data <- meta[colnames(se), , drop = FALSE]
        split_list <- SplitObject(se, split.by = "sample_id")
        lapply(split_list, function(obj) {
          new_ids <- as.character(obj$cell_id)
          stopifnot(
            !anyDuplicated(new_ids),
            length(new_ids) == ncol(obj)
          )
          RenameCells(obj, new.names = new_ids)
        })
      },
      resources = res_20
    ),
    
    # ---- 2. Per-sample processing ------------------------------------------------
    
    tar_target(
      sample_ids,
      unique(harmonised_meta$sample_id),
      deployment = "main"
    ),
    
    # Process each sample independently
    tar_target(
      sce_by_sample,
      {
        seu_obj <- seurat_sample_split_list[[sample_ids]]
        # seu_obj@meta.data was already replaced with harmonised_meta in
        # seurat_sample_split_list, so keep all of its columns in colData
        # (cell_type, sample_id, ...). HPCell's cell type harmonisation needs
        # cell_type to be present.
        sce <- SingleCellExperiment(
          assays = list(counts = GetAssayData(seu_obj, layer = "counts", assay = "RNA")),
          colData = DataFrame(seu_obj[[]][, c("sample_id", "dataset_id", "cell_type"), drop = FALSE])
        )
        
        # Convert gene symbols to Ensembl IDs. When a symbol maps to multiple
        # Ensembl IDs, keep the first match. Symbols without a match are dropped.
        gene_map <- HPCell::convert_gene_names(
          id = rownames(sce),
          current_nomenclature = "symbol",
          species = "human"
        ) |>
          as_tibble() |>
          filter(str_detect(gene_id, "^ENSG")) |>
          distinct(gene_name, .keep_all = TRUE) |>  # first match per symbol
          distinct(gene_id, .keep_all = TRUE)       # unique rownames
        
        sce <- sce[gene_map$gene_name, ]
        rownames(sce) <- gene_map$gene_id
        sce
      },
      pattern = map(sample_ids),
      resources = res_20
    ),
    
    tar_target(
      save_counts,
      {
        dir.create(counts_dir, recursive = TRUE, showWarnings = FALSE)
        anndataR::write_h5ad(sce_by_sample, path = file.path(counts_dir, paste0(sample_ids, ".h5ad")),
                             compression = "gzip", mode = "w")
        file.path(counts_dir, sample_ids)
      },
      pattern = map(sce_by_sample, sample_ids)
    ),
    
    tar_target(
      save_cpm,
      {
        dir.create(cpm_dir, recursive = TRUE, showWarnings = FALSE)
        cpm_stem <- file.path(cpm_dir, sample_ids)
        sce_cpm <- SingleCellExperiment::SingleCellExperiment(
          assay = list(cpm = scuttle::calculateCPM(
            sce_by_sample,
            assay.type = names(SummarizedExperiment::assays(sce_by_sample))[1]
          )),
          colData = SummarizedExperiment::colData(sce_by_sample)
        )
        HPCell::save_experiment_data(sce_cpm, cpm_stem)
        paste0(cpm_stem, ".h5ad")
      },
      pattern = map(sce_by_sample, sample_ids)
    ),
    
    # Input table for the HPCell pipeline: one row per sample, in the same order
    tar_target(
      sample_input_for_hpcell_tbl,
      {
        tibble(
          sample_id = basename(save_counts),
          file_name = paste0(save_counts, ".h5ad")
        )
      },
      pattern = map(save_counts),
      deployment = "main"
    ))
}, script = paste0(target_store, "_target_script.R"), ask = FALSE)

# Run the pipeline as a background RStudio job
job::job({
  targets::tar_make(
    script = paste0(target_store, "_target_script.R"),
    store = target_store,
    reporter = "summary"
  )
})

# Add annotations from HPCell
sample_tbl        <- tar_read(sample_input_for_hpcell_tbl, store = target_store) |> bind_rows()
sample_names      <- sample_tbl |> pull(file_name) |> set_names(sample_tbl |> pull(sample_id))# |> head(2)
functions         <- rep("identity", nrow(sample_tbl)) #|> head(2)
feature_thresh    <- rep(200, nrow(sample_tbl)) #|> head(2)
count_upper_bound <- rep(10, nrow(sample_tbl)) #|> head(2)

my_store = "/vast/projects/cellxgene_curated/prostate_atlas/process_prostate_samples_hpcell_target_store"

# ---- Cell type unification map for the prostate atlas -------------------------
# William's manual `cell_type` plays the role of the CELLxGENE label in
# HPCell::cell_type_ensembl_harmonised(), i.e. it is the 4th vote with weight 2
# (method_weights = c(1, 1, 1, 2)). HPCell joins it by `cell_type`
# and gets `cell_type_unified`. Here I only replace the cellxgene map with William's annotation.
# so HPCell package data is untouched). Values must be nodes of HPCell::immune_graph
# (immune labels) or in HPCell::nonimmune_cellxgene (non-immune labels), otherwise
# the vote is silently dropped. Mappings follow inst/extdata/immune_map_cellxgene.csv.
prostate_cellxgene_map <- tibble::tribble(
  ~cell_type,                       ~cell_type_unified,
  # immune
  "b",                              "b",
  "plasma",                         "plasma",
  "mast",                           "mast",
  "macrophage",                     "macrophage",
  "monocyte",                       "monocytic",
  "dendritic",                      "dc",
  "t_cd4",                          "t cd4",
  "t_cd8_cytotoxic",                "t cd8",
  "t_cd8_tissue_resident_memory",   "t cd8",
  "t_regulatory",                   "treg",
  "natural_killer_cd56_dim",        "nk",
  "natural_killer_cd56_bright",     "nk",
  # non-immune
  "endothelial",                    "endothelial",
  "smooth_muscle",                  "muscle",
  "fibroblast",                     "stromal",
  "epithelial_luminal",             "epithelial",
  "epithelial_basal",               "epithelial",
  "epithelial_club",                "epithelial",
  "epithelial_hillock",             "epithelial",
  "epithelial_neuroendocrine_like", "endocrine",
  # No usable label. Same unified label as CELLxGENE "unknown" -> "other":
  # "other" is in nonimmune_cellxgene, so this is a non-immune override.
  "unidentified",                   "other"
)

prostate_maps <- HPCell::celltype_unification_maps
prostate_maps$cellxgene <- prostate_cellxgene_map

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
elastic_40  <- new_elastic("elastic_40",   40,  60 * 4,  workers = 70, crashes_max = 1, cpus_per_task = 1)
elastic_20  <- new_elastic("elastic_20",   20,  60 * 4,  workers = 140, crashes_max = 1, cpus_per_task = 1, backup = elastic_40)
elastic_10   <- new_elastic("elastic_10",   10, 60 * 4,  workers = 290, crashes_max = 2, cpus_per_task = 1, backup = elastic_20)
elastic_5_minimal   <- new_elastic("elastic_5_minimal",     5, 60 * 4,  workers = 440, crashes_max = 2, cpus_per_task = 1, backup = elastic_10)

# Group for targets (small → large)
controllers <- crew_controller_group(
  elastic_10, elastic_20, elastic_40, elastic_5_minimal
)

job::job({
  
  library(HPCell)
  
  sample_names |>
    initialise_hpc(
      store = my_store,
      gene_nomenclature = "ensembl",
      data_container_type = "anndata",
      computing_resources = list(
        elastic_5_minimal, elastic_10, elastic_20, elastic_40
      ),
      default_controller = "elastic_5_minimal", 
      verbosity = "summary",
      update = "never", 
      error = "continue",
      garbage_collection = 100, 
      workspace_on_error = TRUE,
      species = "human"
      
    ) |> 
    
    # All raw data. This step to make sure sanity_check does not flag samples
    transform_assay(fx = functions, target_output = "sce_transformed", scale_max = count_upper_bound) |>
    
    # sanity_check_ non sensical expression samples
    sanity_check_transform_samples(target_input = "sce_transformed", target_output = "sanity_checked_sample_stats") |>
    
    # # Remove empty outliers based on RNA count threshold per cell
    remove_empty_threshold(target_input = "sce_transformed", RNA_feature_threshold = feature_thresh) |>
    
    # Annotation
    annotate_cell_type(target_input = "sce_transformed", azimuth_reference = "pbmcref") |>
    
    # Cell type harmonisation. William's manual cell_type acts as the weight-2
    # "cellxgene" vote through the custom map (forwarded to cell_type_ensembl_harmonised)
    celltype_consensus_constructor(target_input = "sce_transformed",
                                   target_output = "cell_type_concensus_tbl",
                                   celltype_unification_maps = prostate_maps) |>
    
    # Alive identification
    remove_dead_scuttle(target_input = "sce_transformed", target_annotation = "cell_type_concensus_tbl",
                        group_by = "cell_type_unified_ensemble") |>
    
    # Doublets identification
    remove_doublets_scDblFinder(target_input = "sce_transformed") |>
    
    # SCT
    normalise_abundance_seurat_SCT(target_input = "sce_transformed", factors_to_regress = c(
      "subsets_Mito_percent",
      "subsets_Ribo_percent")) |>
    
    # Pseudobulk
    calculate_pseudobulk(target_input = "sce_transformed",
                         group_by = "cell_type_unified_ensemble") |>
    
    # Cell Chat
    ligand_receptor_cellchat(target_input = "sce_transformed",
                             group_by = "cell_type_unified_ensemble") |>
    
    print()
  
  
})

tar_progress_branches(store=my_store)

# tar_workspace(cell_type_concensus_tbl_fab8166b12075604,store=my_store)
# debugonce(cell_type_ensembl_harmonised)
# cell_type_ensembl_harmonised(sce_transformed, annotation_tbl, celltype_unification_maps = prostate_maps)
# 
# harmonised_meta=tar_read(harmonised_meta,store=target_store)
# x = harmonised_meta|>filter(sample_id == "SCG-PCA6-T-HG")
# meta <- x |> column_to_rownames("cell_id")
# stopifnot(setequal(rownames(meta), colnames(sce_transformed)))
# colData(sce_transformed) <- S4Vectors::DataFrame(
#   meta[colnames(sce_transformed), , drop = FALSE]
# )
# 
# tar_workspace(ligand_receptor_tbl_1d07c3198ad32316,store=my_store,source=FALSE)


# ---- Final metadata: harmonised_meta + HPCell labels --------------------------
metadata_assembly_store <- "/vast/projects/cellxgene_curated/prostate_atlas/prostate_metadata_assembly_store"
dir.create(metadata_assembly_store, recursive = TRUE, showWarnings = FALSE)

tar_script({
  library(dplyr)
  library(targets)
  library(crew)
  library(crew.cluster)
  library(arrow)
  
  # ---- Config (must match the ingestion and HPCell stores above) ---------------
  ingestion_store <- "/vast/projects/cellxgene_curated/prostate_atlas/"
  my_store        <- "/vast/projects/cellxgene_curated/prostate_atlas/process_prostate_samples_hpcell_target_store"
  atlas_dir       <- "/vast/projects/cellxgene_curated/prostate_atlas/"
  atlas_id        <- "prostate_2026/0.3.4"
  metadata_path   <- file.path(atlas_dir, "prostate_metadata.v0.3.4.parquet")
  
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
      time_minutes              = 60 * 4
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
        harmonised_meta <- tar_read(harmonised_meta, store = ingestion_store)
      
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
    # Not done here, because they are not needed for this atlas:
    #  - ethnicity imputation / low confidence flags (lowConf_ethnicity_df, imputed_ethnicity_df)
    tar_target(
      final_metadata,
      {
        meta <- hpcell_output_metadata
        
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
          dplyr::left_join(sample_celltype_count, by = c("sample_id", "cell_type_unified_ensemble")) |>
          dplyr::left_join(sanity_flags, by = "sample_id") |>
          # Same values passed to HPCell: raw counts, identity transform,
          # scale_max 10, RNA feature threshold 200.
          dplyr::mutate(
            count_upper_bound = 10L,
            nfeature_expressed_thresh = 200L,
            inferred_distribution = "raw",
            inversed_inferred_distribution = "identity",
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
        
        # Column order: first_cols first, the rest sorted
        meta |>
          dplyr::select(dplyr::any_of(first_cols),
                        dplyr::all_of(sort(setdiff(names(meta), first_cols))))
      },
      cue = tar_cue(mode = "always")
    ),
    
    # Only publish the parquet once every cell has HPCell labels
    tar_target(
      metadata_parquet,
      {
        arrow::write_parquet(final_metadata, metadata_path)
        metadata_path
      },
      format = "file"
    )
  )
  
}, ask = FALSE, script = paste0(metadata_assembly_store, "/_targets.R"))

job::job({
  targets::tar_make(
    reporter = "summary",
    script   = paste0(metadata_assembly_store, "/_targets.R"),
    store    = paste0(metadata_assembly_store, "/_targets")
  )
})

# Inspect the result (also available when the parquet target was not written)
# hpcell_output_metadata: harmonised_meta + HPCell labels; final_metadata: harmonised for cellNexus
hpcell_output_metadata <- tar_read(hpcell_output_metadata, store = paste0(metadata_assembly_store, "/_targets"))
final_metadata <- tar_read(final_metadata, store = paste0(metadata_assembly_store, "/_targets"))

# ---- Local cache: rank, SCT and pseudobulk ------------------------------------
# counts and cpm were already written during ingestion (per sample, named by
# file_id_cellNexus_single_cell). Here:
#   - rank:       computed from the HPCell `sce_transformed` counts
#   - sct:        already computed by HPCell (`sct_matrix`), saved as is
#   - pseudobulk: already computed by HPCell (`pseudobulk_se_iterated`), saved as is
# One file per sample, so no chunking and no cbind across samples. File names are the
# sample_id, i.e. the same as file_id_cellNexus_single_cell without ".h5ad".
# Layout read by cellNexus: <atlas_id>/{rank,sct}/<file>.h5ad and
# <atlas_id>/pseudobulk/counts/<file>.h5ad
cache_store <- "/vast/projects/cellxgene_curated/prostate_atlas/prostate_cache_store"
dir.create(cache_store, recursive = TRUE, showWarnings = FALSE)

tar_script({
  library(dplyr)
  library(targets)
  library(crew)
  library(crew.cluster)
  
  # ---- Config (must match the ingestion and HPCell stores above) ---------------
  my_store  <- "/vast/projects/cellxgene_curated/prostate_atlas/process_prostate_samples_hpcell_target_store"
  atlas_dir <- "/vast/projects/cellxgene_curated/prostate_atlas/"
  atlas_id  <- "prostate_2026/0.3.4"
  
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
  
  # Small -> large, with fallbacks to the next size up
  elastic_80 <- new_elastic("elastic_80", 80, 60 * 4, workers = 10, crashes_max = 1)
  elastic_40 <- new_elastic("elastic_40", 40, 60 * 4, workers = 20, crashes_max = 1, backup = elastic_80)
  elastic_20 <- new_elastic("elastic_20", 20, 60 * 4, workers = 35, crashes_max = 1, backup = elastic_40)
  elastic_10 <- new_elastic("elastic_10", 10, 60 * 4, workers = 35, crashes_max = 2, backup = elastic_20)
  
  controllers <- crew_controller_group(elastic_10, elastic_20, elastic_40, elastic_80)
  
  tar_option_set(
    memory = "transient",
    garbage_collection = 100,
    storage = "worker",
    retrieval = "worker",
    error = "continue",
    # Inputs live in the HPCell store, which targets cannot track: skip outdated checks
    cue = tar_cue(mode = "never"),
    format = "qs",
    workspace_on_error = TRUE,
    controller = controllers,
    trust_object_timestamps = TRUE,
    packages = c("dplyr", "glue", "purrr", "tibble", "SummarizedExperiment",
                 "SingleCellExperiment", "S4Vectors", "Matrix", "HDF5Array",
                 "DelayedArray", "HPCell"),
    resources = tar_resources(crew = tar_resources_crew(controller = "elastic_10"))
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
    
    .x <- read_hpcell_branch("sce_transformed", i, my_store)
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
    
    # Keep colData light
    keep <- intersect(c("donor_id", "dataset_id", "sample_id", "cell_type"),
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
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_20"))
    ),
    
    tar_target(
      saved_sct,
      save_sct_per_sample(hpcell_branch, my_store_path, paste0(cache_directory, "/sct")),
      pattern = map(hpcell_branch),
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_20"))
    ),
    
    tar_target(
      saved_pseudobulk,
      save_pseudobulk_per_sample(hpcell_branch, my_store_path, paste0(cache_directory, "/pseudobulk/counts")),
      pattern = map(hpcell_branch),
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_10"))
    )
  )
  
}, ask = FALSE, script = paste0(cache_store, "/_targets.R"))

job::job({
  targets::tar_make(
    reporter = "summary",
    script   = paste0(cache_store, "/_targets.R"),
    store    = paste0(cache_store, "/_targets")
  )
})

# Local
sce = get_metadata(local_metadata = "/vast/projects/cellxgene_curated/prostate_atlas/prostate_metadata.v0.3.4.parquet",
                   cloud_metadata = NULL) |>
  #filter(sample_id %in% c("5e19044ab72e9295bdce1b455e8aa309", "SCG-PCA6-T-HG")) |>
  get_single_cell_experiment(cache_directory = "/vast/projects/cellxgene_curated/prostate_atlas",
                             assays = c("counts","cpm", "sct", "rank"),
                             repository = NULL)

pb = get_metadata(local_metadata = "/vast/projects/cellxgene_curated/prostate_atlas/prostate_metadata.v0.3.4.parquet",
                  cloud_metadata = NULL) |>
  #filter(sample_id %in% c("5e19044ab72e9295bdce1b455e8aa309", "SCG-PCA6-T-HG")) |>
  get_pseudobulk(cache_directory = "/vast/projects/cellxgene_curated/prostate_atlas", repository = NULL)

# Upload to cloud...

# Test from cloud when available
sce = get_metadata(cloud_metadata = get_metadata_url("prostate_metadata.v0.3.4.parquet")) |>
  get_single_cell_experiment( assay = c("counts", "cpm"))

# After uploaded to cloud. Test integrate with prostate samples in cellNexus from clean cache
get_cellnexus_prostate_samples <- function(){
  metadata <- get_metadata() |>
    keep_quality_cells()
  census_metadata <- cellNexus:::get_census_metadata("2024-07-01")
  
  con <- dbplyr::remote_con(metadata)
  
  duckdb::duckdb_register_arrow(con, "census_metadata", census_metadata)
  
  metadata <- metadata |>
    dplyr::left_join(tbl(con, "census_metadata") |> 
                       dplyr::select(observation_joinid, dataset_id, tissue,
                                     self_reported_ethnicity, cell_type, assay,
                                     disease, sex))
  
  metadata |> filter(tissue |> stringr::str_detect("prostate")) |> distinct(sample_id ) |> pull()
}


cellnexus_prostate_samples = get_cellnexus_prostate_samples() |> head()
william_prostate_samples = tar_read(final_metadata, 
                                    store = paste0(metadata_assembly_store, "/_targets")) |> 
  pull(sample_id) |> unique()

sce = get_metadata(cloud_metadata = get_metadata_url(c("hca_2024", "prostate_metadata.v0.3.4.parquet"))) |>
  filter(sample_id %in% c(cellnexus_prostate_samples, william_prostate_samples), 
         # is_primary_data is not a column in cellNexus (bc cellNexus assumes all data are primary)
         is_primary_data | is.na(is_primary_data)) |>
  get_single_cell_experiment(cache_directory = tempdir(), 
                             assays = c("counts","cpm"))

# QC plots
# Cells removed by HPCell QC, from `hpcell_output_metadata` (one row per cell):
#   - empty droplets:                  empty_droplet == TRUE
#   - non-empty droplets, dead cells:  empty_droplet == FALSE & alive == FALSE
#   - non-empty droplets, doublets:    empty_droplet == FALSE & scDblFinder.class == "doublet"
library(ggplot2)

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
    category    = factor(category, levels = names(qc_labels), labels = qc_labels),
    # Percentage of all cells (droplets) in the atlas
    pct_cells   = n_cells / nrow(qc_cells),
    label       = glue::glue("{scales::percent(pct_cells, accuracy = 0.1)}\n({scales::comma(n_cells)})")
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
  ggsave("/vast/home/users/shen.m/git_control/cellNexus_development/prostate-2026/prostate_qc_plots.png", plot = _)

