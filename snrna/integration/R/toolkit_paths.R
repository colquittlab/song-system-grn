## ---------------------------------------------------------------------------
## Locate finch-integration-toolkit from R.
##
## The R counterpart of snrna/integration/integration_paths.py, which does the
## same job for the Python scripts. Same search order, so the two agree:
##
##   1. $FINCH_INTEGRATION_TOOLKIT
##   2. a checkout beside this repo
##   3. the cluster path
##
## Usage:
##   source(here::here("snrna/integration/R/toolkit_paths.R"))
##   source(file.path(finch_toolkit_dir(), "R", "open_world_transfer.R"))
## ---------------------------------------------------------------------------

#' Path to the finch-integration-toolkit checkout.
#'
#' @param required stop if not found (default), else return NULL.
finch_toolkit_dir <- function(required = TRUE) {
  repo_root <- tryCatch(here::here(), error = function(e) getwd())
  candidates <- c(
    Sys.getenv("FINCH_INTEGRATION_TOOLKIT", unset = NA),
    file.path(dirname(repo_root), "finch-integration-toolkit"),
    ## a git worktree sits at <repo>/.claude/worktrees/<name>, so the sibling
    ## above resolves inside the repo; also try the real checkout's parent
    file.path(dirname(dirname(dirname(dirname(repo_root)))),
              "finch-integration-toolkit"),
    "/private/groups/colquittlab/finch-integration-toolkit"
  )
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  hit <- candidates[dir.exists(candidates)][1]
  if (is.na(hit) || !length(hit)) {
    if (!required) return(NULL)
    stop("finch-integration-toolkit not found; clone colquittlab/",
         "finch-integration-toolkit next to this repo or set ",
         "FINCH_INTEGRATION_TOOLKIT.", call. = FALSE)
  }
  normalizePath(hit)
}

#' Source one of the toolkit's R modules by file name.
#'
#'   source_toolkit_r("open_world_transfer.R")
source_toolkit_r <- function(file, ...) {
  path <- file.path(finch_toolkit_dir(), "R", file)
  if (!file.exists(path))
    stop("no such toolkit module: ", path, call. = FALSE)
  source(path, ...)
}
