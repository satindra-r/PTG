if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("ensembldb", "AnnotationHub"))

library(ensembldb)
library(AnnotationHub)
library(IRanges)

ah <- AnnotationHub()
edb <- ah[["AH119325"]]

all_genes <- genes(edb)$gene_id
length(all_genes)
head(all_genes)

all_transcripts <- transcripts(edb)$tx_id
length(all_transcripts)
head(all_transcripts)

all_proteins <- proteins(edb)$protein_id
length(all_proteins)
head(all_proteins)

kdr_transcripts <- transcripts(edb, filter = ~ gene_name == "KDR")
kdr_transcripts$tx_id

kdr_proteins <- proteins(edb, filter = ~ gene_name == "KDR")
kdr_proteins$protein_id

write.table(kdr_transcripts$tx_id,
            file = "KDR_transcripts.tsv",
            sep = "\t", row.names = FALSE,
            col.names = FALSE, quote = FALSE)

write.table(kdr_proteins$protein_id,
            file = "KDR_proteins.tsv",
            sep = "\t", row.names = FALSE,
            col.names = FALSE, quote = FALSE)


kdr_protein_ids <- proteins(edb, filter = ~ gene_name == "KDR")$protein_id

for (prot_id in kdr_protein_ids) {
  cat("\nMapping protein:", prot_id, "\n")

  prot_range <- IRanges(start = 1, end = 100)
  names(prot_range) <- prot_id

  pmap <- proteinToGenome(prot_range, edb)
  print(pmap)

  map_df <- as.data.frame(pmap[[1]])

  write.table(map_df,
              file = paste0(prot_id, "_genome_map.tsv"),
              sep = "\t", row.names = FALSE,
              col.names = TRUE, quote = FALSE)
}