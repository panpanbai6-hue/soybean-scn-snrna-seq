###############################################################################
## Step 1: Quality control and preprocessing of snRNA-seq libraries
###############################################################################

rm(list = ls())

library(Seurat)
library(dplyr)
library(ggplot2)
library(DoubletFinder)

###############################################################################
## 1. Input and output paths
###############################################################################

matrix_dir <- "matrix_two_v4"
output_dir <- "1_filter"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

samples <- c(
  "F1_1", "F1_2", "F3_1", "F3_2", "F7_1", "F7_2",
  "P1_1", "P1_2", "P3_1", "P3_2", "P7_1", "P7_2",
  "W1_1", "W1_2", "W3_1", "W3_2", "W7_1", "W7_2"
)

###############################################################################
## 2. Read 10X matrices and create Seurat objects
###############################################################################

scn.all <- vector("list", length(samples))

for (i in seq_along(samples)) {
  counts <- Read10X(data.dir = file.path(matrix_dir, samples[i]))

  scn.all[[i]] <- CreateSeuratObject(
    counts = counts,
    min.cells = 5,
    min.features = 300,
    project = samples[i]
  )
}

###############################################################################
## 3. Filter nuclei by UMI and gene counts
###############################################################################

scn.all.filter <- scn.all

## F1, F3, F7, P1, P3, W1 and W3.
for (i in c(1:10, 13:16)) {
  scn.all.filter[[i]] <- subset(
    scn.all[[i]],
    subset = nCount_RNA < 25000 &
      nFeature_RNA > 450 &
      nFeature_RNA < 11000
  )
}

## P7 and W7.
for (i in c(11, 12, 17, 18)) {
  scn.all.filter[[i]] <- subset(
    scn.all[[i]],
    subset = nCount_RNA < 15000 &
      nFeature_RNA > 450 &
      nFeature_RNA < 7000
  )
}

###############################################################################
## 4. Detect and remove doublets per library
###############################################################################

scn.all.filterdouble <- scn.all.filter

for (i in seq_along(samples)) {

  message("Running DoubletFinder: ", samples[i])

  obj <- scn.all.filter[[i]]

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(
    obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE
  )
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 1, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:20, verbose = FALSE)

  sweep.res_list <- paramSweep(obj, PCs = 1:20, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res_list, GT = FALSE)

  ## Suppress the intermediate pK plot.
  pdf(NULL)
  bcmvn <- find.pK(sweep.stats)
  dev.off()

  ## Use MeanBC to retain the criterion in the original workflow.
  pK_use <- as.numeric(as.vector(
    bcmvn[bcmvn$MeanBC == max(bcmvn$MeanBC), ]$pK
  ))

  homotypic.prop <- modelHomotypic(obj$seurat_clusters)
  nExp_poi <- round(0.075 * ncol(obj))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))

  obj <- doubletFinder(
    obj,
    PCs = 1:20,
    pN = 0.25,
    pK = pK_use,
    nExp = nExp_poi.adj,
    reuse.pANN = NULL,
    sct = FALSE
  )

  doublet_cols <- grep(
    "^DF.classifications", colnames(obj@meta.data), value = TRUE
  )

  obj$doublet_info <- obj@meta.data[[tail(doublet_cols, 1)]]
  obj <- subset(obj, subset = doublet_info == "Singlet")

  obj$library <- samples[i]

  ## Remove intermediate DoubletFinder metadata.
  remove_cols <- grep(
    "^pANN_|^DF.classifications", colnames(obj@meta.data), value = TRUE
  )
  obj@meta.data <- obj@meta.data[
    , !colnames(obj@meta.data) %in% remove_cols, drop = FALSE
  ]

  scn.all.filterdouble[[i]] <- obj
}

###############################################################################
## 5. Classify nuclei and retain genes from the assigned species
###############################################################################

scn_combine_filter_species <- scn.all.filterdouble

for (i in seq_along(samples)) {

  obj <- scn.all.filterdouble[[i]]

  ## Use the original gene ID patterns and classify before subsetting genes.
  obj$prop_soybean <- PercentageFeatureSet(obj, pattern = "^ann1.Glyma")
  obj$prop_scn <- PercentageFeatureSet(obj, pattern = "^Hetgly")

  obj$species <- case_when(
    obj$prop_soybean >= 80 ~ "soybean",
    obj$prop_scn >= 80 ~ "scn",
    TRUE ~ "mixed"
  )

  soybean_genes <- grep("ann1.Glyma", rownames(obj), value = TRUE)
  scn_genes <- grep("Hetgly", rownames(obj), value = TRUE)

  soybean_obj <- subset(obj, subset = species == "soybean")
  soybean_obj <- subset(soybean_obj, features = soybean_genes)

  scn_obj <- subset(obj, subset = species == "scn")
  scn_obj <- subset(scn_obj, features = scn_genes)

  ## Join the two species within each library, not across libraries.
  scn_combine_filter_species[[i]] <- merge(
    x = soybean_obj,
    y = scn_obj,
    add.cell.ids = c("soybean", "scn")
  )
  scn_combine_filter_species[[i]] <- JoinLayers(scn_combine_filter_species[[i]])
}

###############################################################################
## 6. Merge all filtered libraries
###############################################################################

scn_combine_filter <- merge(
  x = scn_combine_filter_species[[1]],
  y = scn_combine_filter_species[-1],
  add.cell.ids = samples
)

###############################################################################
## 7. Normalize, select variable features, scale data and run PCA
###############################################################################

scn_combine_filter <- NormalizeData(scn_combine_filter)
scn_combine_filter <- FindVariableFeatures(
  scn_combine_filter,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)
scn_combine_filter <- ScaleData(scn_combine_filter)
scn_combine_filter <- RunPCA(scn_combine_filter, npcs = 50)

## Assess the first 30 PCs as in the original analysis.
scn_combine_filter <- JackStraw(
  scn_combine_filter,
  num.replicate = 100,
  dims = 30
)

ggsave(
  file.path(output_dir, "ElbowPlot_plot.pdf"),
  plot = ElbowPlot(scn_combine_filter, ndims = 50),
  width = 8,
  height = 6
)

###############################################################################
## 8. Save filtered object
###############################################################################

saveRDS(
  scn_combine_filter,
  file = file.path(output_dir, "scn_combine_filter.rds")
)
