# Called by the Python bootstrap only after validating the archive digests.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) > 3L, getRversion() == "4.5.1")
lockfile <- normalizePath(args[1], winslash = "/")
lib <- normalizePath(args[2], winslash = "/")
profile <- match.arg(args[3], c("analysis", "replay"))
archives <- args[-(1:3)]
work <- tempfile("renv-restore-")
dir.create(work)
setwd(work)
.libPaths(c(lib, .Library), include.site = FALSE)
options(timeout = 1200, repos = c(CRAN = "https://cloud.r-project.org"))
type <- if (.Platform$OS.type == "windows") "win.binary" else "source"
for (archive in archives) {
    utils::install.packages(archive, lib = lib, type = type, repos = NULL, dependencies = FALSE)
    name <- sub("_.*$", "", basename(archive))
    if (!file.exists(file.path(lib, name, "DESCRIPTION"))) stop("install failed for ", name)
}
lock <- renv::lockfile_read(lockfile)
stopifnot(lock$R$Version == as.character(getRversion()), lock$Bioconductor$Version == "3.22")
required <- sub("_.*$", "", basename(archives))
if (profile == "analysis") {
    # May contact the configured CRAN / Bioconductor repositories and GitHub.
    renv::restore(project = work, lockfile = lockfile, library = lib,
                  clean = FALSE, strict = TRUE, prompt = FALSE)
    required <- names(lock$Packages)
}
for (name in required) {
    description <- file.path(lib, name, "DESCRIPTION")
    if (!file.exists(description) ||
        !identical(unname(read.dcf(description)[1, "Version"]), lock$Packages[[name]]$Version)) {
        stop("lock mismatch for ", name)
    }
}
cat("Verified", length(required), "pinned R packages in the target library\n")
