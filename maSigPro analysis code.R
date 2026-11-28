library(readxl)
library(dplyr)
library(writexl)
##########################human################################
expr_mean <- read_excel("GSE109503_norm.data.xlsx")
gene_match <- expr_mean %>%select(geneID, geneName)
write_xlsx(gene_match,"geneID_geneName_match.xlsx")
expr_mean <- expr_mean %>%select(-geneName)
expr_mean2 <-expr_mean
expr_mean2 <- as.data.frame(expr_mean2)
rownames(expr_mean2) <- expr_mean2$geneID
expr_mean2$geneID <- NULL
expr_mean <-expr_mean2
expr_mean <- log2(expr_mean + 1)
##maSigPro##
edesign <- data.frame(Time = rep(c(1,3,7,14,21), each = 3),Replicates = rep(1:5, each = 3),hCH = 1)
rownames(edesign) <- colnames(expr_mean)
###desgin###
library(maSigPro)
design <- make.design.matrix(edesign,degree = 2)
names(design)
fit <- p.vector(data = expr_mean,design = design,counts = F,Q = 0.05,MT.adjust = "BH")
summary(fit)
tstep <- T.fit(fit,step.method = "backward")
sigs <- get.siggenes(tstep,rsq = 0.5,vars = "all")
names(sigs$sig.genes)
clusters <- see.genes(sigs$sig.genes,show.fit = T,dis = design$dis,
                      cluster.method = "hclust",cluster.data = 1,k = 6)
cluster_result <- data.frame(Gene = names(clusters$cut),Cluster = clusters$cut)
write.csv(cluster_result,"human_maSigPro_cluster_assignmentNormalize.csv",row.names = FALSE)
##########################mouse################################
library(edgeR)       
library(limma)       
library(tinyarray)  
library(readxl)
##BEFORE#
all_genesanalysis <- read_excel("mousedata.xlsx",col_names = TRUE)
matchlist <- all_genesanalysis[, c("GeneSymbol", "GENE")]
write.csv(matchlist, "matchlist_GeneSymbol_GENES.csv", row.names = FALSE)
matchlist
library(dplyr)
expr_mean <- all_genesanalysis[, -1]
expr_mean <- as.data.frame(expr_mean)   
rownames(expr_mean) <- expr_mean$GENE
expr_mean <- expr_mean[ , -c(1)]
##Filter out low-expression genes##
keep <- rowSums(expr_mean >= 10) >= 3
expr_mean <- expr_mean[keep, ]
expr_D1 <- expr_mean[, 1:3]
expr_D3 <- expr_mean[, 4:6]
expr_D6 <- expr_mean[, 7:9]
expr_D10 <- expr_mean[, 10:12]
group4 <- c(rep('D1', ncol(expr_D1)), rep('D3', ncol(expr_D3)),
            rep('D6', ncol(expr_D6)),rep('D10', ncol(expr_D10)))
group4 <- factor(group4, levels = c("D1",'D3', 'D6',"D10"))
colData <- data.frame(row.names = colnames(expr_mean),group = group4)
expr_meanDESeq <- apply(expr_mean, 2, as.integer)
rownames(expr_meanDESeq) <- rownames(expr_mean)
dds <- DESeqDataSetFromMatrix(countData = expr_meanDESeq, colData = colData,        design = ~ group)  
dds <- DESeq(dds)
##Obtain DESeq2_normalized_log2data#####
expr_normalized <- counts(dds, normalized = TRUE)
expr_log2 <- log2(expr_normalized + 1)
expr_log2 <- as.data.frame(expr_log2)
expr_log2$GENE <- rownames(expr_log2)
expr_log2 <- merge(matchlist,expr_log2,by = "GENE",all.x = FALSE)
expr_log2 <- expr_log2[, c("GeneSymbol","GENE",setdiff(colnames(expr_log2), c("GeneSymbol", "GENE")))]
colnames(expr_log2)[colnames(expr_log2) == "GeneSymbol"] <- "geneName"
colnames(expr_log2)[colnames(expr_log2) == "GENE"] <- "geneID"
write.csv(expr_log2,"mouse_DESeq2_normalized_log2.csv",row.names = FALSE)
##mouse maSigPro analysis
expr_mean <- read_csv("mouse_DESeq2_normalized_log2.csv")
gene_match <- expr_mean %>%select(geneID, geneName)
write_xlsx(gene_match,"geneID_geneName_match.xlsx")
expr_mean <- expr_mean %>%select(-geneName)
expr_mean2 <-expr_mean
expr_mean2 <- as.data.frame(expr_mean2)
rownames(expr_mean2) <- expr_mean2$geneID
expr_mean2$geneID <- NULL
expr_mean <-expr_mean2
expr_mean <- log2(expr_mean + 1)
edesign <- data.frame(Time = rep(c(1,3,6,10), each = 3),Replicates = rep(1:4, each = 3),mCH = 1)
rownames(edesign) <- colnames(expr_mean)
###desgin###
library(maSigPro)
design <- make.design.matrix(edesign,degree = 2)
names(design)
fit <- p.vector(data = expr_mean,design = design,counts = F,Q = 0.05,MT.adjust = "BH")
summary(fit)
tstep <- T.fit(fit,step.method = "backward")
sigs <- get.siggenes(tstep,rsq = 0.5,vars = "all")
names(sigs$sig.genes)
clusters <- see.genes(sigs$sig.genes,show.fit = T,dis = design$dis,
                      cluster.method = "hclust",cluster.data = 1,k = 6)
cluster_result <- data.frame(Gene = names(clusters$cut),Cluster = clusters$cut)
write.csv(cluster_result,"mouse_maSigPro_cluster_assignmentNormalize.csv",row.names = FALSE)
##########################chicken################################
library(readxl)
library(dplyr)
library(writexl)
expr_mean <- read_excel("chicken_DESeq2_normalized.xlsx")
gene_match <- expr_mean %>%select(geneID, geneName)
write_xlsx(gene_match,"geneID_geneName_match.xlsx")
expr_mean <- expr_mean %>%select(-geneName)
expr_mean2 <-expr_mean
expr_mean2 <- as.data.frame(expr_mean2)
rownames(expr_mean2) <- expr_mean2$geneID
expr_mean2$geneID <- NULL
expr_mean <-expr_mean2
expr_mean <- log2(expr_mean + 1)
###desgin###
edesign <- data.frame(Time = rep(c(1,3,6,10,15), each = 3),Replicates = rep(1:5, each = 3),cCH = 1)
rownames(edesign) <- colnames(expr_mean)
library(maSigPro)
design <- make.design.matrix(edesign,degree = 2)
names(design)
fit <- p.vector(data = expr_mean,design = design,counts = F,Q = 0.05,MT.adjust = "BH")
summary(fit)
tstep <- T.fit(fit,step.method = "backward")
sigs <- get.siggenes(tstep,rsq = 0.5,vars = "all")
names(sigs$sig.genes)
clusters <- see.genes(sigs$sig.genes,show.fit = T,dis = design$dis,
                      cluster.method = "hclust",cluster.data = 1,k = 6)
cluster_result <- data.frame(Gene = names(clusters$cut),Cluster = clusters$cut)
write.csv(cluster_result,"chicken_maSigPro_cluster_assignmentNormalize.csv",row.names = FALSE)