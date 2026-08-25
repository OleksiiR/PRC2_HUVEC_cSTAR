

# Part 1. Getting counts - skipped because we already have raw counts

# BiocManager::install("sva")

# Part 2. Getting DEGs using DESeq2

#  reading raw counts
#mycounts <- readRDS("my_counts.rds")
cts_all <- read.delim("DLL4_KN_raw_read_counts.txt",row.names = 1)
coldata <- read.csv("SraRunTable.csv")

library("sva")
#cts_corr <- ComBat_seq(as.matrix(cts_all[c(-7,-9,-10)]),coldata$Donor[c(-7,-9,-10)],group = coldata$genotype[c(-7,-9,-10)],full_mod = TRUE)
cts_corr <- ComBat_seq(as.matrix(cts_all),coldata$Donor,group = coldata$genotype,full_mod = TRUE)

# filtering
#cts <- cts_all[,1:9]
#cts <- cts[,-6]
cts <- cts_corr #[c(-7,-9,-10)]
#colnames(cts) <-paste0(coldata$Donor,"_",coldata$genotype)[c(-7,-9,-10)]
#coldata <- coldata[c(-7,-9,-10),]

#library("FactoMineR")
#cts_pca <- PCA(t(mycounts$counts[,1:9]))
#cts_pca <- PCA(t(cts))
#plot(cts_pca)



#read in the column/sample info
#library("readxl")
#coldata <- read_excel("ID_expiriments_HUVEC.xlsx")
row.names(coldata) <- paste0(as.list(coldata$Run),".bam")
#coldata <- coldata[,c("Conditions", "Group")]


coldata <- coldata[colnames(cts),]
#row.names(coldata) <- paste0(as.list(coldata$ID),".bam")

#check that col data and count data are in the same order - required for DeSeq
all(rownames(coldata) %in% colnames(cts))
all(rownames(coldata) == colnames(cts))


#begin differential expression from the count matrix and column data 
library("DESeq2")
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design = ~ genotype)
#additional feature data,  added to the DESeqDataSet by adding to the metadata columns
featureData <- data.frame(gene=rownames(cts))
mcols(dds) <- DataFrame(mcols(dds), featureData)
mcols(dds)

dds

#pre-filter low count genes before running the DESeq2 functions
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]



#Tell the DESeq2 functions which level you want to compare against STAT
dds$Group <- relevel(dds$genotype, ref = "CTRL")
#differential expression analysis steps results, which extracts a results table with log2 fold changes, p values and adjusted p values
dds_res <- DESeq(dds)
res <- results(dds_res)
res
resultsNames(dds_res)
#write all results into a csv files
write.csv(as.data.frame(results(dds_res, contrast = list("genotype_D114_vs_CTRL"))),file="D114_vs_CTRL_DEGs.csv")
write.csv(as.data.frame(results(dds_res, contrast = list("genotype_Jag1_vs_CTRL"))),file="Jag1_vs_CTRL_DEGs.csv")


# Part 2 end.


# Part 3 data augmentation

DEGs <- results(dds_res, contrast = list("genotype_D114_vs_CTRL"))

# getting normalized counts
# normalization for sequencing depth
dds <- estimateSizeFactors(dds)
sizeFactors(dds)
# log transformation with variance stabilization
rld <- rlog(dds, blind = FALSE)
normalized_counts <- assay(rld)
#write.table(normalized_counts, file="normalized_counts.txt", sep="\t", quote=F, col.names=NA)




# selecting subset of genes
DEGs[is.na(DEGs$padj),'padj'] <- 1
thr = 0.2
DEGs_thr <- DEGs[(DEGs$padj < thr),]
genes <- rownames(DEGs_thr)
ncounts <- normalized_counts[genes,]

# Calculate the Correlation Matrix
cormat <- cor(t(ncounts)) # Transpose because cor() works on columns

# Create the Diagonal Matrix of Standard Errors
lfcSEs <- DEGs_thr$lfcSE
errmat <- diag(lfcSEs)

# checking that the order of genes is correct
all(rownames(DEGs_thr) %in% colnames(cormat))
all(rownames(DEGs_thr) == colnames(cormat))

# Calculate the final Covariance Matrix (Sigma)
Sigma <- errmat %*% cormat %*% errmat
rm(cormat)
rm(errmat)

# Augment the Data: Sample from the Multivariate Normal Distribution
library("mvtnorm")
n_samples <- 20
augmented_log2FCs <- rmvnorm(n = n_samples, mean = DEGs_thr$log2FoldChange, sigma = Sigma)
#saveRDS(augmented_log2FCs,"augmented_log2FCs.rds")
colnames(augmented_log2FCs) <- genes
write.csv(as.data.frame(t(augmented_log2FCs)),file="augmented_DLL4_KN.csv")




# selecting only genes with padj < 0.05
augmented_log2FCs <- t(read.csv("augmented_PSS_DAPT_vs_PSS_DEGs.csv",row.names = 1))

genes_filt <- rownames(DEGs[(DEGs$padj < 0.05),])
augmented_log2FCs_filt <- augmented_log2FCs[,genes_filt]
write.csv(as.data.frame(t(augmented_log2FCs_filt)),file="augmented_filt_DLL4_KN.csv")


