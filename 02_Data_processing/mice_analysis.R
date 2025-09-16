#### mice diff ####

library("readxl")
library(DESeq2)
library(tidyr)

setwd("workdir")

# read abundance data
data = read.table("./medusa_mice.count.rarefied.species",sep = '\t',header = T,row.names = 1,check.names = F)


# read metadata
mice = read.csv("./mice_analysis_useData.csv")
periodMapped = mice$Age
names(periodMapped) = mice$Sample.ID2
groupMapped = mice$Group
names(groupMapped) = mice$Sample.ID2
data = data[,colnames(data) %in% mice$Sample.ID2]



diffFunc <- function(data,fileName){
  
  wb <- createWorkbook()
  result <- data
  
  temp = result
  temp = as.data.frame(t(temp))
  
  mice = read.csv("./mice_analysis_useData.csv")
  periodMapped = mice$Age
  names(periodMapped) = mice$Sample.ID2
  groupMapped = mice$Group
  names(groupMapped) = mice$Sample.ID2
  
  
  temp$period = periodMapped[rownames(temp)]
  temp$group = groupMapped[rownames(temp)]
  
  if (length(unique(temp$group)) == 3){
    uniqueGroups = c("DDA","PGISp","AM100")
  }
  else if (length(unique(temp$group)) == 2){
    uniqueGroups  = c("DDA","PGISp")
  }
  
  deseq2Func(temp,wb,fileName)
  
  saveWorkbook(wb, paste("./miceRes/",fileName,"_diff.xlsx",sep = ""), overwrite = TRUE)
  return(res)
}

deseq2Func <- function(temp,wb,fileName){
  
  res = data.frame()
  coldata = temp[,c("period","group")]
  temp = temp[,colnames(temp)[1:(length(colnames(temp))-2)]]
  
  if (length(unique(coldata$group)) == 2){
    coldata$group = factor(coldata$group,levels = c("DDA","PGISp"))
  }else if (length(unique(coldata$group)) == 3){
    coldata$group = factor(coldata$group,levels = c("DDA","PGISp","AM100"))
  }
  
  
  dds <- DESeqDataSetFromMatrix(countData = round(t(temp)),
                                colData = coldata,
                                design = ~group)
  dds <- DESeq(dds,test = "Wald",fitType="local")
  
  # resultsNames(dds)
  for(i in resultsNames(dds)){
    if (i !="Intercept"){
      na = gsub("group_","",i)
      tempDseq <- as.data.frame(results(dds, name=i,test = "Wald",pAdjustMethod="fdr", alpha=0.05) )
      tempDseq <- tempDseq[order(tempDseq$padj),]
      addWorksheet(wb, na)
      writeData(wb, sheet = na, tempDseq,rowNames = T)
      
    }
  }
  
  
  if (grepl("20WK",fileName)){
    
    tempDseq <- as.data.frame(results(dds, contrast=c("group","AM100","PGISp")))
    tempDseq <- tempDseq[order(tempDseq$padj),]
    addWorksheet(wb, "AM100_vs_PGISp")
    writeData(wb, sheet = "AM100_vs_PGISp", tempDseq,rowNames = T)
  }
  
  
  
  return(wb)
}

data_10wk = data[,periodMapped[colnames(data)]=="10WK"] 
diffFunc(data_10wk,"mice_10wk_deseq2")
data_20wk = data[,periodMapped[colnames(data)]=="20WK"] 
diffFunc(data_20wk,"mice_20wk_deseq2")


