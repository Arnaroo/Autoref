suppressMessages(library(bambu))
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 4)
genome <- a[1]; gtf <- a[2]; bam <- a[3]; outdir <- a[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
opt <- list(remove.subsetTx = FALSE, min.readFractionByGene = 0, min.txScore.multiExon = 0,
            min.txScore.singleExon = 1, min.sampleNumber = 1)
anno <- prepareAnnotations(gtf)
se <- bambu(reads = bam, annotations = anno, genome = genome, NDR = 0.2, opt.discovery = opt,
            discovery = TRUE, quant = TRUE, verbose = TRUE)
writeBambuOutput(se, path = outdir, prefix = "bambu_")
ndr_src <- NULL
if (!is.null(SummarizedExperiment::rowData(se)$NDR)) {
  ndr_src <- SummarizedExperiment::rowData(se)
} else if (!is.null(S4Vectors::mcols(SummarizedExperiment::rowRanges(se))$NDR)) {
  ndr_src <- S4Vectors::mcols(SummarizedExperiment::rowRanges(se))
}
if (is.null(ndr_src)) {
  cat("bambu_run.R: no NDR column on the result\n", file = stderr())
  quit(status = 6)
}
ndr <- data.frame(TXNAME = as.character(ndr_src$TXNAME),
                  NDR    = as.numeric(ndr_src$NDR))
ndr <- ndr[!is.na(ndr$NDR), ]
write.table(ndr, file = file.path(outdir, "bambu_NDR.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
