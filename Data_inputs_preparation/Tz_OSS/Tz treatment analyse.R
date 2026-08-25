

# reading data

# metadata
library("xlsx")
coldata <- read.xlsx2("Tz_OSS_vascular_codes.xlsx",sheetIndex = 1,row.names=1)
# reading raw counts
listdirs = as.list(list.files("."))
list_raw_counts = listdirs[grep("raw_read_counts.txt",listdirs)]
ls_columns <- list()
raw_counts <- read.delim(list_raw_counts[[1]],header=TRUE,check.names = FALSE)
ls_columns <- append(ls_columns,ncol(raw_counts)-1)
for (countsfile in list_raw_counts[-1]){
  tmp_df = read.delim(countsfile,header=TRUE,check.names = FALSE)
  raw_counts <- merge(raw_counts,tmp_df,by="Gene")
  ls_columns <- append(ls_columns,ncol(tmp_df)-1)
}
row.names(raw_counts) <- raw_counts$Gene
raw_counts$Gene <- NULL
rm(tmp_df)


# cleaning from outlier genes
#bad_genes = c("LOC124905331","RNR1","RNR2","LOC105376535","LINC02923")
#raw_counts <- raw_counts[!(row.names(raw_counts) %in% bad_genes),]
#keep_cts <- rowSums(raw_counts) >= 500
#raw_counts <- raw_counts[keep_cts,]



# batch correction - ComBat_seq is not applicable here, skipping
#BiocManager::install("sva")
#library(sva)
#counts_corr <- as.data.frame(ComBat_seq(as.matrix(raw_counts),batch = coldata$Batch,group=coldata$Group_batch))
#counts_corr <- ComBat_seq(as.matrix(raw_counts),batch = coldata$Batch)
#write.table(counts_corr, file="raw_batchcorr_counts.txt", sep="\t", quote=F, col.names=NA)
counts_corr <- raw_counts

#library(tidyverse)
#library(tibble)
#df <- as.data.frame(counts_corr)
#df <- tibble::rownames_to_column(df, "Gene")
#write_csv(df,file='total_counts.csv')



#check that col data and count data are in the same order - required for DeSeq
all(rownames(coldata) %in% colnames(counts_corr))
all(rownames(coldata) == colnames(counts_corr))
#begin differential expression from the count matrix and column data 
library("DESeq2")
dds <- DESeqDataSetFromMatrix(countData = counts_corr,
                              colData = coldata,
                              design = ~ Group)
#additional feature data,  added to the DESeqDataSet by adding to the metadata columns
featureData <- data.frame(gene=rownames(counts_corr))
mcols(dds) <- DataFrame(mcols(dds), featureData)
#mcols(dds)
#dds
#pre-filter low count genes before running the DESeq2 functions
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]
# getting normalized counts
#dds <- estimateSizeFactors(dds)
#sizeFactors(dds)
#normalized_counts_FSS <- counts(dds, normalized=TRUE)
#write.table(normalized_counts_FSS, file="normalized_counts_siCDK2_FSS.txt", sep="\t", quote=F, col.names=NA)




# calculating DEGs

dds$Group <- relevel(dds$Group, ref = "UntOSS")
dds_res <- DESeq(dds)
res <- results(dds_res)
#res
resultsNames(dds_res)
#write all results into a csv files
write.csv(as.data.frame(results(dds_res, contrast = list("Group_TzOSS_vs_UntOSS"))),file="TzOSS_vs_UntOSS_DEGs.csv")




# Part 3 data augmentation

DEGs <- read.csv("TzOSS_vs_UntOSS_DEGs.csv",row.names = 1,check.names = F)
dds <- estimateSizeFactors(dds)
rld <- rlog(dds, blind = FALSE)
normalized_counts <- assay(rld)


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
write.csv(as.data.frame(t(augmented_log2FCs)),file="augmented_TzOSS_vs_UntOSS.csv")


# selecting only genes with padj < 0.05
augmented_log2FCs <- t(read.csv("augmented_TzOSS_vs_UntOSS.csv",row.names = 1))

genes_filt <- rownames(DEGs[(DEGs$padj < 0.05),])
augmented_log2FCs_filt <- augmented_log2FCs[,genes_filt]

# save filtered genes with human names
write.csv(as.data.frame(t(augmented_log2FCs_filt)),file="augmented_filt_TzOSS_vs_UntOSS.csv")

