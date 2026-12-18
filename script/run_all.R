# Locate the project relative to this script when run via Rscript or source().
local({
  script_path <- sys.frame(1)$ofile
  if (is.null(script_path)) {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(file_arg)) {
      script_path <- sub("^--file=", "", file_arg[1])
    } else {
      script_path <- if (file.exists("CKD-Project/script/run_all.R")) {
        "CKD-Project/script/run_all.R"
      } else {
        "script/run_all.R"
      }
    }
  }
  old_dir <- setwd(dirname(dirname(normalizePath(script_path, mustWork = TRUE))))
  on.exit(setwd(old_dir))
  scripts <- c(
    paste0("script/Fig_", letters[1:4], ".R"),
    "script/JGI/00.map.R",
    "script/JGI/01.ecosystem.R",
    "script/JGI/02.eco_enrichment.R"
  )
  stopifnot(all(file.exists(scripts)))
  dir.create("plot", showWarnings = FALSE)
  for (script in scripts) {
    message("Running ", script)
    status <- system2(file.path(R.home("bin"), "Rscript"), script)
    stopifnot(status == 0)
  }
})
