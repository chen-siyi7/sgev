args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) && !args %in% c("full", "additional", "check"))) {
  stop("Usage: Rscript --vanilla simulations/reproduce.R [full|additional|check]")
}
mode <- if (length(args)) args[[1L]] else "full"
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (length(script) != 1L) stop("Run this program with Rscript")
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
scripts <- dirname(normalizePath(script, mustWork = TRUE))
root <- dirname(scripts)
out <- file.path(root, "output")
original <- file.path(out, "full")
orig <- file.path(original, "results")
extra <- file.path(out, "additional")
added <- file.path(extra, "results")
focus <- file.path(extra, "focus_results")
auditDir <- file.path(out, "verification")

run <- function(file, args = character(), log = "") {
  message("Running ", file)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", shQuote(file.path(scripts, file)), shQuote(args)),
                    stdout = log)
  if (status != 0L) stop("Failed: ", file)
}

if (mode == "full") run("run.R", "full")
if (mode != "check") {
  dir.create(extra, recursive = TRUE, showWarnings = FALSE)
  setwd(extra)
  for (file in c("run.R", "examples.R", "tables.R", "focus.R")) {
    run(file.path("additional", file))
  }
} else if (!all(dir.exists(c(orig, added, focus)))) {
  stop("Run simulations/reproduce.R full before requesting check")
}
setwd(extra)
for (file in c("checks", "audit", "decision_checks", "schedule_integral", "calibration_comparisons")) {
  input <- if (file == "decision_checks" && mode != "additional") orig else character()
  run(file.path("additional", paste0(file, ".R")), input, file.path(added, paste0(file, ".txt")))
}

setwd(root)
dir.create(auditDir, recursive = TRUE, showWarnings = FALSE)
checks <- "contrast_and_time.R"
if (mode != "additional") {
  checks <- c(checks, "original.R", "independent.R", "independent_focus.R", "tables.R", "claims.R")
}
for (file in checks) {
  message("Verifying ", file)
  source(file.path(scripts, "verification", file), local = new.env(parent = globalenv()))
}
message("Checks passed. Results in ", out)
