#########analysis#########
#load packages#
library(SingleCellExperiment)
library(Seurat)
library(tidyverse)
library(Matrix)
library(scales)
library(cowplot)
library(RCurl)
library(SingleR)
library(AnnotationHub)
library(ensembldb)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(pheatmap)
library(clustree)
library(remotes)
library(RColorBrewer)
library(nichenetr)
library(tidyverse)
library(CellChat)
library(readxl)
library(patchwork)
#load data#
seurat_integrated <- readRDS("mouselimb_seurat.rds")
#check cell number#
metadata <- seurat_integrated@meta.data
cell_counts <- table(metadata$sample)
cell_counts_df <- as.data.frame(cell_counts)
colnames(cell_counts_df) <- c("Sample")
print(cell_counts_df)
###Reducing dimensions ###
seurat_integrated <- RunPCA(seurat_integrated, verbose = FALSE)
DimHeatmap(seurat_integrated, dims = 1:10, cells = 500, balanced = TRUE)
#ElbowPlot(object = seurat_integrated, ndims = 40)
pc <- 30
seurat_integrated <- RunTSNE(seurat_integrated, reduction = "pca",dims = 1:pc)
seurat_integrated <- RunUMAP(seurat_integrated, reduction = "pca", dims = 1:pc)
Idents(seurat_integrated) <- seurat_integrated$sample
DimPlot(seurat_integrated, reduction = "tsne",group.by = "ident",label=T,pt.size = 0.5)
DimPlot(seurat_integrated,reduction = "umap",label=T,pt.size = 0.3)
###joinLayers combine counts and data###
seurat_integrated [['RNA']] <- JoinLayers(seurat_integrated [['RNA']])
#Dimensionality reduction and clustering using UMAP
seurat_integrated  <- FindNeighbors(seurat_integrated,dims = 1:pc)
# resolution 0.1 - 1 ,and need adjust!!
seurat_integrated  <- FindClusters(seurat_integrated ,resolution = seq(from = 0.1,to = 1.0, by = 0.1))
seurat_integrated  <- RunUMAP(seurat_integrated ,dims = 1:pc)
seurat_integrated  <- RunTSNE(seurat_integrated ,dims = 1:pc)
###to chose resolution 
library(clustree)
clustree(seurat_integrated ) 
DimPlot(seurat_integrated ,reduction = 'umap',group.by = "sample")
# chose 0.4 resolution
seurat_integrated <- FindClusters(object = seurat_integrated,resolution = 0.4)
seurat_integrated <- RunUMAP(seurat_integrated, reduction = "pca", dims = 1:pc)
seurat_integrated <- RunTSNE(seurat_integrated,reduction = "pca",dims = 1:pc)
DimPlot(seurat_integrated,reduction = "tsne",label = TRUE,label.size = 6)
DimPlot(seurat_integrated,reduction = "umap",label = TRUE,label.size = 6)
####annotation###
cell_mark <- c("Col10a1","Runx2","Sp7",               # Growth plate
               "Col2a1", "Acan","Sox6","Sox9","Sox5", # Mature cartilage(Col10a1-)
               "Hoxd13",                              # Cartilage precursors
               "Col1a1","Dcn",                        # Mesenchymal cells
               "Scx","Tnmd",                          # Tendon lineage 
               "Krt14",                               # Skin
               "Cdh5",                                # Vasculature 
               "Lyz2",                                # Blood
               "Myog")                                # Muscle  
DotPlot(seurat_integrated , features = cell_mark,assay = "RNA",cluster.idents = F,
        scale.by = "size",scale = TRUE,col.min = -2,col.max = 2) +
  coord_flip() + 
  theme_bw() +  labs(x = NULL , y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=1, size=15),
        axis.text.y = element_text(size=15)) +
  scale_color_gradient2(low = "#2166AC", mid = "white",high = "#B2182B")
#cell.cluster.ids#
new.cluster.ids <- c( "Mature cartilage_1",               # "Col2a1", "Acan" 
                      "Cartilage precursors_1",           # "Hoxd13"
                      "Mature cartilage_2",               # "Col2a1", "Acan" 
                      "Vasculature_1",                    # "Cdh5"
                      "Skin_1",                           # "Krt14"
                      "Tendon_lineage_1",                 # "Scx","Col1a1",
                      "Muscle_1",                         # "Myog"
                      "Mesenchymal cells_1",              # "Col1a1
                      "Growth plate_1",                   # "Col10a1"
                      "Blood_1",                          # "Lyz2"
                      "Cartilage precursors_2",           # "Hoxd13"
                      "Skin_2",                           # "Krt14"
                      "Muscle_2",                         # "Myog"
                      "Blood_2")                          # "Lyz2"
names(new.cluster.ids) <- levels(seurat_integrated)
seurat_integrated <- RenameIdents(seurat_integrated, new.cluster.ids)
seurat_integrated <- AddMetaData(object = seurat_integrated, 
                                 metadata = seurat_integrated@active.ident,
                                 col.name = "celltype")
DimPlot(seurat_integrated,reduction = "umap",label = TRUE,label.size = 3)
DimPlot(seurat_integrated,reduction = "tsne",label = TRUE,label.size = 3)
DimPlot(seurat_integrated,reduction = "umap",label = T,label.size =3) +theme(legend.position = "none")
seurat_integrated_1<-seurat_integrated
###############################
inputlist <- read_excel("list.xlsx")
inputlist <- inputlist %>%dplyr::filter(inmouse == TRUE) %>%
  dplyr::mutate(inmouseclustertend = factor(mouseclustertend,levels = c("DOWNUP", "UPDOWN", "DOWN", "UP"))) %>%
  dplyr::arrange(inmouseclustertend)
cell_mark <- inputlist$`Ortholog(mouse)`
# Remove NA and empty values
cell_mark <- cell_mark[!is.na(cell_mark) &cell_mark != ""]
# Remove duplicated genes while preserving inputlist order
cell_mark <- unique(cell_mark)
cell_mark
length(cell_mark)
celltype_order <- c("Mesenchymal cells_1","Cartilage precursors_1","Cartilage precursors_2","Mature cartilage_1","Mature cartilage_2","Growth plate_1")
seurat_integrated_plot <- subset(seurat_integrated,subset = celltype %in% celltype_order)
seurat_integrated_plot$celltype <- factor(seurat_integrated_plot$celltype,levels = celltype_order)
### Set identities according to the required order
Idents(seurat_integrated_plot) <- "celltype"
table(seurat_integrated_plot$celltype)
levels(Idents(seurat_integrated_plot))
cell_mark <- inputlist$`Ortholog(mouse)`
### Remove NA / empty values
cell_mark <- cell_mark[!is.na(cell_mark) &cell_mark != ""]
cell_mark <- unique(cell_mark)
cell_mark_present <- cell_mark[cell_mark %in% rownames(seurat_integrated_plot)]
cell_mark_missing <- setdiff(cell_mark,rownames(seurat_integrated_plot))
cat("Total genes:", length(cell_mark), "\n")
cat("Genes present:", length(cell_mark_present), "\n")
cat("Genes missing:", length(cell_mark_missing), "\n")
cell_mark_missing
cell_mark_present <- factor(cell_mark_present,levels = cell_mark_present)
DotPlot(seurat_integrated_plot,features = cell_mark_present,
        assay = "RNA",cluster.idents = FALSE,scale.by = "size",scale = TRUE,col.min = -2,col.max = 2
) +
  coord_flip() +
  theme_bw() +
  labs(x = NULL,y = NULL
  ) +
  theme(axis.text.x = element_text(angle = 60,hjust = 1,vjust = 1,size = 12),
    axis.text.y = element_text(size = 12),
    legend.text = element_text(size = 11)
  ) +
  scale_color_gradient2(low = "#2166AC",mid = "white",high = "#B2182B"
  ) +
  guides(size = guide_legend(order = 1),color = guide_colorbar(order = 2))
#########################
### Read regulate gene list
inputregulatelist <- read_excel("regulate gene list.xlsx")
inputregulatelist <- inputregulatelist %>%mutate(tend = factor(tend,levels = c("DOWNUP", "UPDOWN", "DOWN", "UP"))) %>%arrange(tend)
regulate_mark <- inputregulatelist$name
regulate_mark <- regulate_mark[
  !is.na(regulate_mark) & regulate_mark != ""
]
regulate_mark <- unique(regulate_mark)
regulate_mark_present <- regulate_mark[
  regulate_mark %in% rownames(seurat_integrated_plot)
]
regulate_mark_missing <- setdiff(regulate_mark,rownames(seurat_integrated_plot))
cat("Total genes:", length(regulate_mark), "\n")
cat("Genes present:", length(regulate_mark_present), "\n")
cat("Genes missing:", length(regulate_mark_missing), "\n")
regulate_mark_missing
regulate_mark_present <- factor(
  regulate_mark_present,
  levels = regulate_mark_present
)
DotPlot(
  seurat_integrated_plot,
  features = regulate_mark_present,
  assay = "RNA",
  cluster.idents = FALSE,
  scale.by = "size",
  scale = TRUE,
  col.min = -2,
  col.max = 2
) +
  coord_flip() +
  theme_bw() +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1,
      size = 12
    ),
    axis.text.y = element_text(
      size = 12
    ),
    legend.text = element_text(
      size = 11
    )
  ) +
  scale_color_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B"
  ) +
  guides(
    size = guide_legend(order = 1),
    color = guide_colorbar(order = 2)
  )