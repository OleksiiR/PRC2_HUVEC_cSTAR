

# Part 1. Getting counts - to run it you need to download fastq files from SRA, SRA codes are in "KLF_codes.csv"
# but no need to run it because raw counts are already uploaded

#if (!requireNamespace("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("Rsubread")
library(Rsubread)

files_fastq <- as.list(read.csv("KLF_codes.csv")$SRR_code)

for (file_fastq in files_fastq) {
  align(index="mouse_index", readfile1=paste0(file_fastq,"_1.fastq.gz"), output_file=paste0(file_fastq,".bam"), output_format="BAM",nthreads = 5)
}

outputbamfiles = paste0(files_fastq,".bam")
#propmapped(outputbamfiles)

# Getting read counts using the index previously built
mycounts<-featureCounts(outputbamfiles, annot.ext="mm10.refGene.gtf", isGTFAnnotationFile=TRUE, isPairedEnd=FALSE,nthreads = 5)

# Checking your output object
summary(mycounts)
dim(mycounts$counts)
head(mycounts$annotation)
mycounts$targets
mycounts$stat

library("FactoMineR")
cts_pca <- PCA(t(mycounts$counts))
plot(cts_pca)
# SRR5857953 seems like an outlier
# print out counts table
write.table(mycounts$counts,file="KLF_KO_raw_read_counts.txt",sep="\t", quote=F,append=F)

# Part 1 end.


# Part 2. Getting DEGs using DESeq2

#  reading raw counts
#mycounts <- readRDS("my_counts.rds")
cts_all <- read.delim("KLF_KO_raw_read_counts.txt",row.names = 1)

#read in the column/sample info
#library("readxl")
coldata <- read.csv("KLF_codes.csv")
row.names(coldata) <- paste0(as.list(coldata$SRR_code),".bam")
#coldata <- coldata[,c("Conditions", "Group")]

cts <- cts_all

coldata <- coldata[colnames(cts),]
row.names(coldata) <- paste0(as.list(coldata$SRR_code),".bam")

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
dds$Group <- relevel(dds$Group, ref = "Ctrl")
#differential expression analysis steps results, which extracts a results table with log2 fold changes, p values and adjusted p values
dds_res <- DESeq(dds)
res <- results(dds_res)
res
resultsNames(dds_res)
#write all results into a csv files
write.csv(as.data.frame(results(dds_res, contrast = list("Group_KLF2_KO_vs_Ctrl"))),file="KLF2_KO_vs_Ctrl_DEGs.csv")
write.csv(as.data.frame(results(dds_res, contrast = list("Group_KLF4_KO_vs_Ctrl"))),file="KLF4_KO_vs_Ctrl_DEGs.csv")
write.csv(as.data.frame(results(dds_res, contrast = list("Group_KLF24_KO_vs_Ctrl"))),file="KLF24_KO_vs_Ctrl_DEGs.csv")


# Part 2 end.


# Part 3 data augmentation

# getting normalized counts
# normalization for sequencing depth
dds <- estimateSizeFactors(dds)
sizeFactors(dds)
# log transformation with variance stabilization
rld <- rlog(dds, blind = FALSE)
normalized_counts <- assay(rld)
#write.table(normalized_counts, file="normalized_counts.txt", sep="\t", quote=F, col.names=NA)


# now we have to take log2FC for KLF2 and KLF4 from single KO data
DEGs <- results(dds_res, contrast = list("Group_KLF24_KO_vs_Ctrl"))
DEGs_KLF2 <- results(dds_res, contrast = list("Group_KLF2_KO_vs_Ctrl"))
DEGs_KLF4 <- results(dds_res, contrast = list("Group_KLF4_KO_vs_Ctrl"))

# selecting subset of genes
DEGs[is.na(DEGs$padj),'padj'] <- 1
thr = 0.1
genes <- append(as.vector(rownames(DEGs[(DEGs$padj < thr),])),c('Klf2','Klf4'))

DEGs_thr <- DEGs[genes,]
ncounts <- normalized_counts[genes,]

# Calculate the Correlation Matrix
cormat <- cor(t(ncounts)) # Transpose because cor() works on columns

# Create the Diagonal Matrix of Standard Errors
lfcSEs <- DEGs_thr$lfcSE
lfcSEs[length(lfcSEs)-1] <- DEGs_KLF2['Klf2',"lfcSE"]
lfcSEs[length(lfcSEs)] <- DEGs_KLF4['Klf4',"lfcSE"]
errmat <- diag(lfcSEs)

# checking that the order of genes is correct
all(rownames(DEGs_thr) %in% colnames(cormat))
all(rownames(DEGs_thr) == colnames(cormat))

# Calculate the final Covariance Matrix (Sigma)
Sigma <- errmat %*% cormat %*% errmat
rm(cormat)
rm(errmat)

# creating array of mean log2FCs
log2FCs <- DEGs_thr$log2FoldChange
log2FCs[length(log2FCs)-1] <- DEGs_KLF2['Klf2',"log2FoldChange"]
log2FCs[length(log2FCs)] <- DEGs_KLF4['Klf4',"log2FoldChange"]


# Augment the Data: Sample from the Multivariate Normal Distribution
library("mvtnorm")
n_samples <- 20
augmented_log2FCs <- rmvnorm(n = n_samples, mean = log2FCs, sigma = Sigma)
#saveRDS(augmented_log2FCs,"augmented_log2FCs.rds")
colnames(augmented_log2FCs) <- genes
write.csv(as.data.frame(t(augmented_log2FCs)),file="augmented_KLF24_KO_vs_Ctrl_DEGs.csv")



# selecting only genes with padj < 0.05
augmented_log2FCs <- t(read.csv("augmented_KLF24_KO_vs_Ctrl_DEGs.csv",row.names = 1))

genes_filt <- append(as.vector(rownames(DEGs[(DEGs$padj < 0.05),])),c('Klf2','Klf4'))
augmented_log2FCs_filt <- augmented_log2FCs[,genes_filt]

# converting to human genes
library(gprofiler2)
mouse_genes <- colnames(augmented_log2FCs_filt)

orth <- gorth(
  query = mouse_genes,
  source_organism = "mmusculus",
  target_organism = "hsapiens"
)
orth <- orth[!is.na(orth$input),]
augmented_log2FCs_filt <- augmented_log2FCs_filt[,(orth$input)]
colnames(augmented_log2FCs_filt) <- orth$ortholog_name
# save filtered genes with human names
write.csv(as.data.frame(t(augmented_log2FCs_filt)),file="augmented_filt_KLF24_KO_vs_Ctrl_DEGs.csv")

