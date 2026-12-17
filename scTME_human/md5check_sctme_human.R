library(zen4R)
library(dplyr)

base_dir <- "/vast/scratch/users/shen.m/tmeatlas"
doi <- "10.5281/zenodo.23029384"

# Set TRUE to delete and re-download files that are missing or fail the check
redownload_bad <- FALSE

client <- zen4R::ZenodoManager$new()
record <- client$getRecordByDOI(doi)
files <- record$listFiles()

remote <- files |>
  as_tibble() |>
  filter(grepl("human", filename, fixed = TRUE)) |>
  transmute(
    filename,
    remote_size = as.numeric(filesize),
    remote_md5 = tolower(sub("^md5:", "", checksum))
  )
stopifnot(nrow(remote) > 0L)

local_path <- file.path(base_dir, remote$filename)
exists_local <- file.exists(local_path)

# tools::md5sum streams the file, so it is safe for multi-GB parts
local_md5 <- rep(NA_character_, length(local_path))
local_md5[exists_local] <- unname(tools::md5sum(local_path[exists_local]))

report <- remote |>
  mutate(
    local_size = ifelse(exists_local, file.size(local_path), NA_real_),
    local_md5 = local_md5,
    status = case_when(
      !exists_local ~ "missing",
      local_size != remote_size ~ "size_mismatch",
      local_md5 != remote_md5 ~ "md5_mismatch",
      TRUE ~ "ok"
    )
  )

print(count(report, status))
bad <- filter(report, status != "ok")
print(select(bad, filename, status, remote_size, local_size), n = Inf)

write.csv(report, file.path(base_dir, "download_md5check_human.csv"), row.names = FALSE)

if (redownload_bad && nrow(bad) > 0L) {
  bad_paths <- file.path(base_dir, bad$filename)
  unlink(bad_paths[file.exists(bad_paths)])
  zen4R::download_zenodo(
    doi = doi,
    path = base_dir,
    files = bad$filename,
    overwrite = TRUE,
    timeout = 86400
  )
}
