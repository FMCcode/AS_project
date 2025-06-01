library("readxl")
library(DESeq2)
library(tidyr)
workdir="workdir"
setwd(workdir)

# read abundance data
data = read.table("./mice.count.rarefied.species",sep = '\t',header = T,row.names = 1,check.names = F)
temp = data
temp = as.data.frame(t(temp))

# read metadata
meta = read_xlsx("./AS_cohorts_metaData_new.xlsx")
periodMapped = meta$Age
names(periodMapped) = meta$`Sample ID2`
groupMapped = meta$Group
names(groupMapped) = meta$`Sample ID2`


temp$period = periodMapped[rownames(temp)]
temp$group = groupMapped[rownames(temp)]


# deseq2
coldata = temp[,c("period","group")]
data = data[colnames(temp)[1:(length(colnames(temp))-2)],]

dds <- DESeqDataSetFromMatrix(countData = round(data),
                              colData = coldata,
                              design = ~group)
dds <- DESeq(dds,test = "Wald",fitType="local")


for(i in resultsNames(dds)){
  if (i !="Intercept"){
    na = gsub("group_","",i)
    res<- as.data.frame(results(dds, name=i,test = "Wald",pAdjustMethod="fdr", alpha=0.05) )
    # results
    res <- res[order(res$padj),]
  }
}


