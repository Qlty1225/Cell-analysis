# Maintainers only. Always write the candidate lock to a new external file.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]), getRversion() == "4.5.1",
          packageVersion("renv") == "1.3.1", packageVersion("BiocVersion") == "3.22.0")
roots <- scan(args[1], what = character(), quiet = TRUE)
out <- file.path(normalizePath(dirname(args[2])), basename(args[2]))
work <- tempfile("renv-snapshot-")
dir.create(work)
setwd(work)
options(repos = c(CRAN = "https://cloud.r-project.org"))
Sys.setenv(R_BIOC_VERSION = "3.22", BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS = "FALSE")
stopifnot(all(roots %in% rownames(installed.packages())))
snapshot <- file.path(work, "renv.lock")
renv::snapshot(project = work, library = .libPaths(), lockfile = snapshot, packages = roots, prompt = FALSE)
lock <- renv::lockfile_read(snapshot)
stopifnot(all(roots %in% names(lock$Packages)), lock$Bioconductor$Version == "3.22")
lock$Packages <- lapply(lock$Packages, function(record) {
    # Binary repository labels can obscure the actual Bioconductor source.
    if (grepl("\\.db$", record$Package) && !is.null(record$biocViews)) {
        record$Source <- "Bioconductor"
    }
    keep <- c("Package", "Version", "Source", "Depends", "Imports", "LinkingTo", "Hash")
    if (record$Source == "Repository") keep <- c(keep, "Repository")
    if (record$Source == "GitHub") {
        stopifnot(grepl("^[a-f0-9]{40}$", record$RemoteSha))
        keep <- c(keep, "RemoteType", "RemoteHost", "RemoteUsername", "RemoteRepo", "RemoteSha")
    }
    record[intersect(keep, names(record))]
})
renv::lockfile_write(lock, out, project = work)
