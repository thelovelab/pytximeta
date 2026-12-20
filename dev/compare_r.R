# Run tximeta's importData -> updateMetadata -> tximport::summarizeToGene on the
# tximportData oarfish example and write outputs for dev/compare_r.py.
# Usage: Rscript dev/compare_r.R OUTDIR   (downloads the GENCODE v48 GTF on first run)
suppressPackageStartupMessages({library(tximeta); library(SummarizedExperiment); library(GenomicRanges)})
options(timeout = 1200)  # the GENCODE GTF download can exceed R's 60 s default
out <- commandArgs(TRUE)[1]; dir.create(out, showWarnings=FALSE, recursive=TRUE)
setTximetaBFC(file.path(out, "bfc"), quiet=TRUE)
dir <- system.file("extdata/oarfish", package="tximportData")
names <- paste0("rep", 2:4)
coldata <- data.frame(files=file.path(dir, paste0("sgnex_h9_", names, ".quant.gz")), names)
se <- importData(coldata, type="oarfish", quiet=TRUE)
print(inspectDigests(se, count=TRUE))
novel <- data.frame(
  seqnames = paste0("chr", rep(1:22, each=500)),
  start = 1e6 + 1 + 0:499 * 1000, end = 1e6 + 1 + 0:499 * 1000 + 1000 - 1,
  strand = "+", tx_name = paste0("novel", 1:(22*500)),
  gene_id = paste0("novel_gene", rep(1:(22*10), each=50)), type = "protein_coding")
novel_gr <- as(novel, "GRanges"); names(novel_gr) <- novel$tx_name
r <- updateMetadata(se, txpData=novel_gr, ranges=TRUE)
gene <- as.character(mcols(r)$gene_id)  # gene_id is a CharacterList (see dev/tximeta-fix-prompt.md)
write.csv(data.frame(tx=rownames(r), seqnames=as.character(seqnames(r)), start=start(r), end=end(r),
  strand=as.character(strand(r)), gene_id=gene, index=mcols(r)$index), file.path(out, "r_var.csv"), row.names=FALSE)
rn <- rownames(r); fix <- function(m) {rownames(m) <- rn; m}
txi <- list(counts=fix(assay(r,"counts")), abundance=fix(assay(r,"abundance")), length=fix(assay(r,"length")),
            countsFromAbundance="no")
write.csv(txi$counts, file.path(out, "r_counts.csv"))
t2g <- data.frame(tx=rn, gene=gene)
g <- tximport::summarizeToGene(txi, tx2gene=t2g)
for (a in c("counts","abundance","length")) write.csv(g[[a]], file.path(out, paste0("g_", a, ".csv")))
g2 <- tximport::summarizeToGene(txi, tx2gene=t2g, countsFromAbundance="lengthScaledTPM")
write.csv(g2$counts, file.path(out, "g_lstpm.csv"))
