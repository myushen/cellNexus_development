if (!requireNamespace("zen4R", quietly = TRUE)) {
  install.packages("zen4R")
}
library(zen4R)
library(cellNexus)
library(DBI)
library(duckdb)
library(dplyr)

setwd("/vast/home/users/shen.m/git_control/cellNexus_development/scTME_human/")
base_dir <- "/vast/scratch/users/shen.m/tmeatlas"
doi <- "10.5281/zenodo.23029384"

# Find all human files
client <- zen4R::ZenodoManager$new()
record <- client$getRecordByDOI(doi)
files <- record$listFiles()

human_files <- files$filename[
  grepl("human", files$filename, fixed = TRUE)
]
stopifnot(length(human_files) > 0L)

# Existing metadata file is skipped
zen4R::download_zenodo(
  doi = doi,
  path = base_dir,
  files = human_files,
  overwrite = FALSE,
  timeout = 86400
)

# Check MD5Sum download is successful
source("scTME_human/md5check_sctme_human.R")

# Decompress files 
system("cat /vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_counts.h5.xz.part* > /vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_counts.h5.xz")
expected_md5 <- "cf9963bba683a9ed7cd39124dc3846d5"
stopifnot(
  "MD5 checksum mismatch" = unname(tools::md5sum("/vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_counts.h5.xz")) == expected_md5
)
system("xz -dk -T 8 /vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_counts.h5.xz")

## Counts
# raw counts.
# At ingest, CreateSeuratObject(..., min.cells = 3, min.features = 200) drops genes seen in fewer than 3 cells and cells with fewer than 200 genes.
# Gene synonyms are mapped to GRCh38.p14 symbols (GRCm39 for mouse), and rows that collapse to the same symbol are summed.
# Every sample is expanded to that reference gene list, with missing genes filled as zero.
# After samples are merged by study, genes detected in fewer than 0.1% of cells across all studies are dropped.

### QC per sample they did
# skips the sample if every cell has 200 genes or fewer
# drops cells with nFeature_RNA <= 200 (expressed genes per cell <= 200)
# drops cells with mitochondrial fraction >= 20% (^MT- for human, ^mt- for mouse)
# skips the sample if fewer than 2 cells remain
# runs Scrublet on that sample, unless it has 30 cells or fewer, and removes predicted doublets


# Chatgpt says: study id GSE201348 contains HTAN data. (I need to investigate further, for now assuming all primary data)
# ...


# Split the deposited human counts by sample_id and write one .h5ad per sample.
# Output:
#   /vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised/harmonised_meta.parquet
#     (cells, plus feature_count: genes in the counts matrix, one value per dataset_id)
#   /vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised/metadata/<sample>.csv.gz
#   /vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised/scTME_2026/0.1.0/counts/<sample>.h5ad
#   /vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised/scTME_2026/0.1.0/cpm/<sample>.h5ad
# The counts HDF5 has no sample column. Sample membership is the row order of
# tme_atlas_human_metadata.csv.gz. A sample stored in more than one contiguous
# column block is cbind-ed back together in that order.
# cell_id is a per-sample sequential integer, ordered by the original barcode.
library(targets)

store_file_sctme <- "/vast/scratch/users/shen.m/tmeatlas/targets_split_by_sample"
atlas_id <- "scTME_2026/0.1.0"

tar_script({
    library(dplyr)
    library(targets)
    library(crew)
    library(crew.cluster)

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

    # Every branch reads the same HDF5, so the worker count stays well below
    # the step 7 pipeline. A branch that runs out of memory retries on elastic_40.
    elastic_40 <- new_elastic("elastic_40", 40, 60 * 12, workers = 70, crashes_max = 2)
    elastic_20 <- new_elastic("elastic_20", 20, 60 * 12, workers = 140, crashes_max = 2, backup = elastic_40)
    elastic_10 <- new_elastic("elastic_10", 10, 60 * 12, workers = 290, crashes_max = 2, backup = elastic_20)
    elastic_5_minimal   <- new_elastic("elastic_5_minimal",     5, 60 * 4,  workers = 440, crashes_max = 2, cpus_per_task = 1, backup = elastic_10)
    
    controllers <- crew_controller_group(
      elastic_10, elastic_20, elastic_40, elastic_5_minimal
    )
    tar_option_set(
      memory = "transient",
      garbage_collection = 100,
      storage = "worker",
      retrieval = "worker",
      error = "continue",
      format = "qs",
      workspace_on_error = TRUE,
      controller = controllers,
      trust_object_timestamps = TRUE,
      resources = tar_resources(
        crew = tar_resources_crew(controller = "elastic_20")
      )
    )

    write_harmonised_meta <- function(meta_path, cache_directory, h5_path) {
      dir.create(cache_directory, recursive = TRUE, showWarnings = FALSE)
      out_path <- file.path(cache_directory, "harmonised_meta.parquet")

      Sys.setenv(HDF5_USE_FILE_LOCKING = "FALSE")
      feature_count <- as.integer(nrow(BPCells::open_matrix_10x_hdf5(h5_path)))

      con <- DBI::dbConnect(duckdb::duckdb())
      on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

      # File order matches the counts HDF5 columns. Keep an ingest row index so
      # DuckDB collect() cannot reorder cells.
      sql <- sprintf("
        SELECT *
        FROM read_csv_auto(
          '%s',
          nullstr = ['NA', ''],
          header = true,
          types = {'clinical_stage': 'VARCHAR'}
        )
      ", meta_path)

      meta <- dplyr::tbl(con, dbplyr::sql(sql)) |>
        dplyr::mutate(.ingest_row = dplyr::row_number()) |>
        dplyr::select(
          .ingest_row,
          original_cell_id = barcode,
          sample_id = sample,
          dataset_id = study,
          tissue = organ,
          cancer, site, nCount_RNA, nFeature_RNA, percent.mt,
          cellType_fine, cellType_fine_abbr, sorting, clinical_stage, treatment_response
        ) |>
        dplyr::mutate(
          cell_type = dplyr::if_else(
            is.na(cellType_fine) | cellType_fine == "",
            "Unknown",
            cellType_fine
          ),
          is_primary_data = TRUE
        ) |>
        dplyr::collect() |>
        dplyr::arrange(.ingest_row) |>
        dplyr::select(-.ingest_row) |>
        dplyr::mutate(feature_count = feature_count)
      arrow::write_parquet(meta, out_path)
      out_path
    }

    # Read harmonised_meta once. Its row order matches the counts-matrix columns.
    # Record each contiguous run of a sample as column start/end, add a per-sample
    # cell_id index, and write that sample's rows to metadata/<sample>.csv.gz.
    write_sample_metadata <- function(harmonised_meta_path, cache_directory) {
      dir.create(cache_directory, recursive = TRUE, showWarnings = FALSE)
      meta_dir <- file.path(cache_directory, "metadata")
      dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)

      meta <- data.table::as.data.table(arrow::read_parquet(harmonised_meta_path))
      meta[, row_id := .I]
      meta[, block := data.table::rleid(sample_id)]

      runs <- meta[, .(
        row_start = min(row_id),
        row_end = max(row_id),
        n_cells = .N
      ), by = .(sample_id, block)]
      stopifnot(all(runs$n_cells == (runs$row_end - runs$row_start + 1L)))

      manifest_path <- file.path(cache_directory, "_sample_blocks.parquet")
      arrow::write_parquet(as.data.frame(runs), manifest_path)

      meta[, c("row_id", "block") := NULL]

      # cell_id is remapped to a per-sample sequential integer, ordered by the
      # original barcode so the mapping is reproducible. IDs restart at 1 in every
      # sample, matching the HCA cell map (integer new_cell_id). Row order is
      # left as the HDF5 column order so slices still line up.
      meta[, cell_id := data.table::frank(original_cell_id, ties.method = "first"), by = sample_id]

      stopifnot(
        "cell_id is not unique within sample_id" =
          !anyDuplicated(paste(meta$sample_id, meta$cell_id, sep = "\t")),
        "cell_id has NA" = !anyNA(meta$cell_id),
        "original_cell_id has duplicates within sample_id" =
          !anyDuplicated(paste(meta$sample_id, meta$original_cell_id, sep = "\t"))
      )

      for (s in unique(meta$sample_id)) {
        data.table::fwrite(
          meta[sample_id == s],
          file.path(meta_dir, paste0(s, ".csv.gz"))
        )
      }
      manifest_path
    }

    build_sample_sce <- function(sample_id, sample_manifest, h5_path, cache_directory) {
      this_sample <- sample_id
      runs <- data.table::as.data.table(arrow::read_parquet(sample_manifest))
      runs <- runs[sample_id == this_sample][order(row_start)]
      stopifnot(nrow(runs) >= 1L)

      Sys.setenv(HDF5_USE_FILE_LOCKING = "FALSE")

      counts <- BPCells::open_matrix_10x_hdf5(h5_path)
      pieces <- lapply(seq_len(nrow(runs)), function(i) {
        counts[, runs$row_start[i]:runs$row_end[i]]
      })
      mat <- pieces[[1]]
      if (length(pieces) > 1L) {
        for (piece in pieces[-1]) mat <- cbind(mat, piece)
      }
      mat <- as(mat, "dgCMatrix")

      sample_meta <- data.table::fread(
        file.path(cache_directory, "metadata", paste0(this_sample, ".csv.gz"))
      )

      cell_ids <- as.character(sample_meta$cell_id)
      colnames(mat) <- cell_ids
      coldata <- S4Vectors::DataFrame(as.data.frame(sample_meta))
      rownames(coldata) <- cell_ids
      sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = mat),
        colData = coldata
      )

      # Convert gene symbols to Ensembl IDs. When a symbol maps to multiple
      # Ensembl IDs, keep the first match. Symbols without a match are dropped.
      gene_map <- HPCell::convert_gene_names(
        id = rownames(sce),
        current_nomenclature = "symbol",
        species = "human"
      ) |>
        tibble::as_tibble() |>
        dplyr::filter(stringr::str_detect(gene_id, "^ENSG")) |>
        dplyr::distinct(gene_name, .keep_all = TRUE) |>
        dplyr::distinct(gene_id, .keep_all = TRUE)

      sce <- sce[gene_map$gene_name, ]
      rownames(sce) <- gene_map$gene_id
      sce
    }

    list(
      tar_target(
        h5_path,
        "/vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_counts.h5",
        deployment = "main"
      ),
      tar_target(
        meta_path,
        "/vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_metadata.csv.gz",
        deployment = "main"
      ),
      tar_target(
        cache_directory,
        "/vast/scratch/users/shen.m/tmeatlas/scTME_human_atlas_harmonised",
        deployment = "main"
      ),
      tar_target(
        harmonised_meta,
        write_harmonised_meta(meta_path, cache_directory, h5_path),
        format = "file",
        packages = c("DBI", "duckdb", "dbplyr", "dplyr", "arrow", "BPCells"),
        deployment = "main"
      ),
      tar_target(
        sample_manifest,
        write_sample_metadata(harmonised_meta, cache_directory),
        format = "file",
        packages = c("data.table", "arrow"),
        resources = tar_resources(
          crew = tar_resources_crew(controller = "elastic_20")
        )
      ),
      tar_target(
        sample_id,
        unique(arrow::read_parquet(sample_manifest)$sample_id)
        # |>
        #   head()
        ,
        deployment = "main",
        packages = "arrow"
      ),
      tar_target(
        get_sample_h5ad,
        build_sample_sce(sample_id, sample_manifest, h5_path, cache_directory),
        pattern = map(sample_id),
        packages = c("BPCells", "data.table", "arrow", "Matrix", "S4Vectors", "SingleCellExperiment", "HPCell", "dplyr", "tibble", "stringr"),
        resources = tar_resources(
          crew = tar_resources_crew(controller = "elastic_5_minimal")
        )
      ),
      tar_target(
        save_counts,
        {
          counts_dir <- file.path(cache_directory, atlas_id, "counts")
          dir.create(counts_dir, recursive = TRUE, showWarnings = FALSE)
          counts_stem <- file.path(counts_dir, sample_id)
          HPCell::save_experiment_data(get_sample_h5ad, counts_stem)
          paste0(counts_stem, ".h5ad")
        },
        pattern = map(get_sample_h5ad, sample_id),
        format = "file",
        packages = c("HPCell", "tidySingleCellExperiment", "dplyr", "anndataR", "SummarizedExperiment"),
        resources = tar_resources(
          crew = tar_resources_crew(controller = "elastic_5_minimal")
        )
      ),
      tar_target(
        save_cpm,
        {
          cpm_dir <- file.path(cache_directory, atlas_id, "cpm")
          dir.create(cpm_dir, recursive = TRUE, showWarnings = FALSE)
          cpm_stem <- file.path(cpm_dir, sample_id)
          .x <- get_sample_h5ad
          sce_cpm <- SingleCellExperiment::SingleCellExperiment(
            assay = list(cpm = scuttle::calculateCPM(.x, assay.type = names(SummarizedExperiment::assays(.x))[1])),
            colData = SummarizedExperiment::colData(.x)
          )
          HPCell::save_experiment_data(sce_cpm, cpm_stem)
          paste0(cpm_stem, ".h5ad")
        },
        pattern = map(get_sample_h5ad, sample_id),
        format = "file",
        packages = c("scuttle", "SingleCellExperiment", "SummarizedExperiment", "HPCell", "tidySingleCellExperiment", "dplyr", "anndataR"),
        resources = tar_resources(
          crew = tar_resources_crew(controller = "elastic_5_minimal")
        )
      )
    )
  }, script = paste0(store_file_sctme, "_target_script.R"), ask = FALSE)

job::job({
  tar_make(
    script = paste0(store_file_sctme, "_target_script.R"),
    store = store_file_sctme,
    reporter = "summary"
  )
})

library(anndataR)
library(tidySingleCellExperiment)
library(tidyverse)
library(patchwork)
metadata <- data.table::fread("/vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_metadata.csv.gz")

# Plot distribution of cells per sample. Cell counts across Organs
cells_per_sample <- metadata |>
  dplyr::count(study, sample, name = "n_cells")

p1 <- cells_per_sample |>
  ggplot(aes(x = n_cells)) +
  geom_histogram(
    bins = 40,
    fill = "#4477AA",
    colour = "white",
    linewidth = 0.2
  ) +
  scale_x_log10(labels = scales::label_log()) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    title = "Distribution of cells per sample",
    x = "Number of cells per sample (log10 scale)",
    y = "Number of samples"
  ) +
  theme_classic(base_size = 12)

cells_per_organ <- metadata |>
  dplyr::count(organ, name = "n_cells", sort = TRUE) |>
  mutate(proportion = n_cells / sum(n_cells))

p2 <- cells_per_organ |>
  ggplot(aes(
    x = n_cells,
    y = fct_reorder(organ, n_cells)
  )) +
  geom_col(fill = "#4477AA", width = 0.8) +
  geom_text(
    aes(label = scales::percent(proportion, accuracy = 0.1)),
    hjust = -0.2,
    size = 3
  ) +
  scale_x_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Cell counts across organs",
    x = "Number of cells",
    y = NULL
  ) +
  theme_classic(base_size = 12)

(p1 + p2) +
  plot_annotation(
    title = "Cellular coverage of the human tumour microenvironment atlas",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(
        size = 16,
        face = "bold",
        hjust = 0.5
      )
    )
  )
ggsave("/vast/home/users/shen.m/git_control/cellNexus_development/scTME_human/human_scTME_cell_distribution.pdf", plot = last_plot())

tar_invalidate(starts_with("save_"), store = store_file_sctme)

# Read full metadata 
con <- dbConnect(duckdb())

tme_human <- tbl(
  con,
  sql("
    SELECT *
    FROM read_csv_auto(
      '/vast/scratch/users/shen.m/tmeatlas/tme_atlas_human_metadata.csv.gz',
      nullstr = ['NA', ''],
      header = true,
      types = {'clinical_stage': 'VARCHAR'}
    )
  ")
)

tme_human |> 
  filter(sample == "TBB035") |>
  collect()



