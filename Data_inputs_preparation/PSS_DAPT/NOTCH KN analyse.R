

# Part 1. Getting counts - to run it you need to download fastq files based on SRA codes from the file "NOTCH_codes.txt"
# but no need to run it because raw counts are already uploaded

#if (!requireNamespace("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("Rsubread")
library(Rsubread)


# building index for alignment - genomic
#buildindex(basename="human_index",reference="GCF_000001405.40_GRCh38.p14_genomic.fna.gz")
# building index for alignment - transcriptomic
#buildindex(basename="human_index_rna",reference="GCF_000001405.40_GRCh38.p14_rna.fna.gz")

files_fastq <- as.list(read.delim("NOTCH_codes.txt",header = F)$V1)

for (file_fastq in files_fastq) {
  align(index="human_index", readfile1=paste0(file_fastq,"_1.fastq.gz"), output_file=paste0(file_fastq,".bam"), output_format="BAM",nthreads = 3)
}



outputbamfiles = paste0(files_fastq,".bam")
#propmapped(outputbamfiles)


# Getting read counts using the index previously built
mycounts<-featureCounts(outputbamfiles, annot.ext="GCF_000001405.40_GRCh38.p14_genomic.gtf.gz", isGTFAnnotationFile=TRUE, isPairedEnd=FALSE,nthreads = 3)
# inbuilt mm10 generates weird gene names
#mycounts<-featureCounts(outputbamfiles, annot.inbuilt="mm10", isGTFAnnotationFile=FALSE, isPairedEnd=TRUE)

# Checking your output object
summary(mycounts)
dim(mycounts$counts)
head(mycounts$annotation)
mycounts$targets
mycounts$stat

library("FactoMineR")
cts_pca <- PCA(t(mycounts$counts[,1:9]))
plot(cts_pca)
# SRR5857953 seems like an outlier
# print out counts table
write.table(mycounts$counts,file="NOTCH_DAPT_raw_read_counts.txt",sep="\t", quote=F,append=F)

# Part 1 end.


# Part 2. Getting DEGs using DESeq2

#  reading raw counts
#mycounts <- readRDS("my_counts.rds")
cts_all <- read.delim("NOTCH_DAPT_raw_read_counts.txt")

#read in the column/sample info
library("readxl")
coldata <- read_excel("ID_expiriments_HUVEC.xlsx")
row.names(coldata) <- paste0(as.list(coldata$ID),".bam")
#coldata <- coldata[,c("Conditions", "Group")]

# filtering
#cts <- cts_all[,1:9]
#cts <- cts[,-6]
cts <- cts_all

coldata <- coldata[colnames(cts),]
row.names(coldata) <- paste0(as.list(coldata$ID),".bam")

#check that col data and count data are in the same order - required for DeSeq
all(rownames(coldata) %in% colnames(cts))
all(rownames(coldata) == colnames(cts))


#begin differential expression from the count matrix and column data 
library("DESeq2")
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design = ~ Group)
#additional feature data,  added to the DESeqDataSet by adding to the metadata columns
featureData <- data.frame(gene=rownames(cts))
mcols(dds) <- DataFrame(mcols(dds), featureData)
mcols(dds)

dds

#pre-filter low count genes before running the DESeq2 functions
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]



#Tell the DESeq2 functions which level you want to compare against STAT
dds$Group <- relevel(dds$Group, ref = "STAT_PSS")
#differential expression analysis steps results, which extracts a results table with log2 fold changes, p values and adjusted p values
dds_res <- DESeq(dds)
res <- results(dds_res)
res
resultsNames(dds_res)
#write all results into a csv files
write.csv(as.data.frame(results(dds_res, contrast = list("Group_PSS_DAPT_vs_STAT_PSS"))),file="PSS_DAPT_vs_STAT_PSS_DEGs.csv")
write.csv(as.data.frame(results(dds_res, contrast = list("Group_PSS_vs_STAT_PSS"))),file="PSS_vs_STAT_PSS_DEGs.csv")


#Tell the DESeq2 functions which level you want to compare against PSS
dds$Group <- relevel(dds$Group, ref = "PSS")
#differential expression analysis steps results, which extracts a results table with log2 fold changes, p values and adjusted p values
dds_res <- DESeq(dds)
res <- results(dds_res)
res
resultsNames(dds_res)
#write all results into a csv files
write.csv(as.data.frame(results(dds_res, contrast = list("Group_PSS_DAPT_vs_PSS"))),file="PSS_DAPT_vs_PSS_DEGs.csv")


# Part 2 end.


# Part 3 data augmentation

DEGs <- results(dds_res, contrast = list("Group_PSS_DAPT_vs_PSS"))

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
write.csv(as.data.frame(t(augmented_log2FCs)),file="augmented_PSS_DAPT_vs_PSS_DEGs.csv")




# selecting only genes with padj < 0.05
augmented_log2FCs <- t(read.csv("augmented_PSS_DAPT_vs_PSS_DEGs.csv",row.names = 1))

genes_filt <- rownames(DEGs[(DEGs$padj < 0.05),])
augmented_log2FCs_filt <- augmented_log2FCs[,genes_filt]
write.csv(as.data.frame(t(augmented_log2FCs_filt)),file="augmented_filt_PSS_DAPT_vs_PSS_DEGs.csv")


