###human limb code###
library(Seurat)
library(sceasy)
library(readxl)
library(Seurat)
#library(UCell)
library(dplyr)
library(ggplot2)
#reticulate::py_install("anndata")
#convert H5AD
#getwd()
#sceasy::convertFormat("skeletalatlas_cellxgene.h5ad",from = "anndata",to = "seurat",outFile = "object.rds")
#read in and ensure filtered
limb1<-readRDS("object.rds")
#
inputlist <- read_excel("list.xlsx")
inputlist <- inputlist %>%filter(inhuman == TRUE) %>%
  mutate(humanclustertend = factor(humanclustertend,levels = c("DOWNUP","UPDOWN","DOWN","UP"))
  ) %>%arrange(humanclustertend)
#
cell_mark <- inputlist$Symbol
# Remove NA and empty values
cell_mark <- cell_mark[!is.na(cell_mark) &cell_mark != ""]
# Remove duplicated genes while preserving inputlist order
cell_mark <- unique(cell_mark)
cell_mark
length(cell_mark)
#visualize#
Idents(limb1) <- limb1$fineanno
all_types<- unique(limb1$fineanno)
unique_fine <- unique(limb1$fineanno)
grep("CC", unique_fine, ignore.case = TRUE, value = TRUE)

priority_groups <- c("Proximal Mesenchyme", "Proximal Mesenchyme 2",
                     "Distal Mesenchyme","Distal Mesenchyme 2", 
                     "Distal Mesenchyme 3","ISL1 Mesenchyme","Chondroprogenitor",
                     "Early Resting CC","Resting CC","Proliferating CC",        
                     "Cycling CC","Prehypertrophic CC","Hypertrophic CC","Articular CC",
                     "Pre Osteoblast 2", "Pre Osteoblast 1", "Early Osteoblast", 
                     "Mature Osteoblast", "HEY1 Osteoblast", 
                     "Osteocyte", "Osteoclast Precursor", "Mature Osteoclast")

limb1_plot <- subset(limb1,subset = fineanno %in% priority_groups)
limb1_plot$fineanno <- factor(limb1_plot$fineanno,levels = priority_groups)
Idents(limb1_plot) <- "fineanno"
#FeaturePlot(limb1)
library(ggplot2)
library(dplyr)
DotPlot(limb1_plot, features = cell_mark,assay = "RNA",cluster.idents = F,
        scale.by = "size",scale = TRUE,col.min = -2,col.max = 2) +
  coord_flip() + 
  theme_bw() +  labs(x = NULL , y = NULL) +
  theme(axis.text.x = element_text(angle = 60, hjust=1, vjust=1, size=12),
        axis.text.y = element_text(size=12),legend.text = element_text(size = 11)) +
  scale_color_gradient2(low = "#2166AC", mid = "white",high = "#B2182B")
### Read regulate gene list
inputregulatelist <- read_excel("regulate gene list.xlsx")
inputregulatelist <- inputregulatelist %>%mutate(tend = factor(tend,levels = c("DOWNUP", "UPDOWN", "DOWN", "UP"))) %>%arrange(tend)
regulate_mark <- inputregulatelist$name
regulate_mark <- regulate_mark[
  !is.na(regulate_mark) & regulate_mark != ""
]
regulate_mark <- unique(regulate_mark)
regulate_mark_present <- regulate_mark[
  regulate_mark %in% rownames(limb1_plot)
]
regulate_mark_missing <- setdiff(regulate_mark,rownames(limb1_plot))
cat("Total genes:", length(regulate_mark), "\n")
cat("Genes present:", length(regulate_mark_present), "\n")
cat("Genes missing:", length(regulate_mark_missing), "\n")
regulate_mark_missing
regulate_mark_present <- factor(
  regulate_mark_present,
  levels = regulate_mark_present
)
DotPlot(limb1_plot,features = regulate_mark_present,assay = "RNA",
        cluster.idents = FALSE,scale.by = "size",scale = TRUE,col.min = -2,col.max = 2
) +
  coord_flip() +
  theme_bw() +
  labs(x = NULL,y = NULL
  ) +
  theme(axis.text.x = element_text(angle = 60,hjust = 1,vjust = 1,size = 12),
        axis.text.y = element_text(size = 12),legend.text = element_text(size = 11)
  ) +
  scale_color_gradient2(low = "#2166AC",mid = "white",high = "#B2182B"
                        )+ 
  guides(
    size = guide_legend(order = 1),
    color = guide_colorbar(order = 2)
  )
