library(data.table)
library(deTS)
library(DOSE)

data <- fread("protein_associations_annotated.csv")
data("GTEx_t_score", package = "deTS")

for (trait in unique(data$Phenotype)) {

  dat <- data[Phenotype == trait]

  for (direction in c("positive", "negative")) {

    if (direction == "positive") {
      significant <- dat[pval < 1.7e-5 & beta > 0]
    } else {
      significant <- dat[pval < 1.7e-5 & beta < 0]
    }

    if (nrow(significant) == 0) next

    filename <- paste0(
      gsub("[^A-Za-z0-9]", "_", trait), "_", direction
    )

    # Tissue enrichment
    tissue <- tsea.analysis(
      query_gene_list = unique(na.omit(significant$Gene)),
      score = GTEx_t_score,
      p.adjust.method = "bonferroni"
    )

    fwrite(
      as.data.table(tissue, keep.rownames = "Tissue"),
      paste0(filename, "_tissue_enrichment.csv")
    )

    # Disease ontology enrichment
    disease <- enrichDO(
      gene = unique(na.omit(as.character(significant$NCBIEntrez))),
      universe = unique(na.omit(as.character(dat$NCBIEntrez))),
      ont = "DO",
      pAdjustMethod = "bonferroni",
      pvalueCutoff = 1,
      qvalueCutoff = 1
    )

    fwrite(
      as.data.frame(disease),
      paste0(filename, "_disease_enrichment.csv")
    )
  }
}