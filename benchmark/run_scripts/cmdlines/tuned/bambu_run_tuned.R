suppressMessages(library(bambu))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 4) { cat("usage: bambu_run_tuned.R genome gtf bam outdir [key=value ...]\n", file = stderr()); quit(status = 2) }
genome <- a[1]; gtf <- a[2]; bam <- a[3]; outdir <- a[4]
known <- c("min.readCount", "min.readFractionByGene", "min.txScore.singleExon", "remove.subsetTx")
NDR <- NULL; opt <- list()
for (x in a[-(1:4)]) {
  p <- strsplit(x, "=", fixed = TRUE)[[1]]
  if (length(p) != 2) { cat("bad argument", x, "\n", file = stderr()); quit(status = 2) }
  k <- p[1]; v <- p[2]
  val <- if (v %in% c("TRUE", "FALSE")) as.logical(v) else suppressWarnings(as.numeric(v))
  if (is.na(val)) { cat("bad value", x, "\n", file = stderr()); quit(status = 2) }
  if (k == "NDR") NDR <- val
  else if (k %in% known) opt[[k]] <- val
  else { cat("not a tuned key:", k, "\n", file = stderr()); quit(status = 2) }
}
cat("bambu tune: NDR =", if (is.null(NDR)) "NULL (Bambu's choice)" else NDR,
    "; opt.discovery =", if (length(opt)) paste(names(opt), unlist(opt), sep = "=", collapse = " ") else "(none)", "\n")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
anno <- prepareAnnotations(gtf)
msgs <- character()
se <- withCallingHandlers(
  bambu(reads = bam, annotations = anno, genome = genome, NDR = NDR,
        opt.discovery = if (length(opt)) opt else NULL,
        discovery = TRUE, quant = TRUE, verbose = TRUE),
  message = function(m) msgs <<- c(msgs, conditionMessage(m)))
writeLines(msgs, file.path(outdir, "bambu_messages.txt"))
if (any(grepl("does not exist", msgs, fixed = TRUE))) {
  cat("bambu_run_tuned.R: Bambu reports a parameter that does not exist:\n",
      grep("does not exist", msgs, value = TRUE, fixed = TRUE), file = stderr())
  quit(status = 7)
}
writeBambuOutput(se, path = outdir, prefix = "bambu_")
ndr_src <- NULL
if (!is.null(SummarizedExperiment::rowData(se)$NDR)) {
  ndr_src <- SummarizedExperiment::rowData(se)
} else if (!is.null(S4Vectors::mcols(SummarizedExperiment::rowRanges(se))$NDR)) {
  ndr_src <- S4Vectors::mcols(SummarizedExperiment::rowRanges(se))
}
if (is.null(ndr_src)) {
  cat("bambu_run_tuned.R: no NDR column on the result.\n", file = stderr())
  quit(status = 6)
}
ndr <- data.frame(TXNAME = as.character(ndr_src$TXNAME),
                  NDR    = as.numeric(ndr_src$NDR))
ndr <- ndr[!is.na(ndr$NDR), ]
write.table(ndr, file = file.path(outdir, "bambu_NDR.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat("bambu NDR rows:", nrow(ndr), "->", file.path(outdir, "bambu_NDR.tsv"), "\n")
cat("bambu done ->", outdir, "\n")
