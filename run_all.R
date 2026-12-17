# Run with Rscript --vanilla run_all.R from the extracted package directory.
local({
  if (!file.exists("01_data/samples.tsv")) {
    stop("Start R in the directory containing run_all.R.")
  }
  required <- c("limma", "WGCNA", "dynamicTreeCut", "fastcluster")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the missing packages first: ", paste(missing, collapse = ", "))

  samples <- read.delim("01_data/samples.tsv", stringsAsFactors = FALSE)
  stopifnot(identical(names(samples), c("sample_id", "group", "dataset")),
            !anyDuplicated(samples$sample_id), all(grepl("^GSM[0-9]+$", samples$sample_id)),
            identical(sort(unique(samples$dataset)), c("GSE55235", "GSE55457")),
            identical(sort(unique(samples$group)), c("Control", "OA", "RA")))
  n <- with(samples, table(dataset, group))
  print(n)
  stopifnot(all(n == rbind(c(10, 10, 10), c(10, 10, 13))))
  check_matrix <- function(name, ids) {
    m <- read.delim(file.path("01_data", paste0(name, ".tsv")), check.names = FALSE,
                    stringsAsFactors = FALSE, quote = "", comment.char = "")
    stopifnot(names(m)[1] == "gene_symbol", identical(names(m)[-1], ids),
              nrow(m) == 12548L, !anyNA(m), !anyDuplicated(m$gene_symbol),
              all(nzchar(m$gene_symbol)), all(is.finite(as.matrix(m[-1]))))
    m$gene_symbol
  }
  genes <- check_matrix("expression_combat", samples$sample_id)
  for (id in rownames(n)) {
    input <- check_matrix(id, samples$sample_id[samples$dataset == id])
    stopifnot(identical(genes, input))
  }
  message("Verified the sample labels, expression dimensions and gene order.")
  if ("--check-only" %in% commandArgs(trailingOnly = TRUE)) {
    message("Input checks complete.")
  } else {
    # The network verifies the blue gene set before the archived list is used.
    source("02_wgcna/run.R", local = new.env(parent = globalenv()))
    source("03_differential_expression/run.R", local = new.env(parent = globalenv()))
    msg <- read.delim("results/03_differential_expression/summary.tsv")
    expect <- c(OA_nominal = 1500L, OA_BH = 1255L, OA_nominal_RA_blue = 477L,
                OA_nominal_RA_blue_aging = 29L, OA_BH_RA_blue_aging = 26L,
                candidates_RA_BH = 17L, both_BH = 601L, both_BH_aging = 69L)
    stopifnot(all(msg$n_genes[match(names(expect), msg$screen)] == expect))
    message("Completed both analyses. See results/ for output tables.")
  }
})
