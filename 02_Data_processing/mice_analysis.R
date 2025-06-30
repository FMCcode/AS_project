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


# wilcox
wilcoxFunc <- function(data,fileName){
  
  wb <- createWorkbook()
  result <- data
  
  temp = result
  temp = as.data.frame(t(temp))
  
  mice = read.csv("./mice_analysis_useData.csv")
  periodMapped = mice$Age
  names(periodMapped) = mice$Sample.ID2
  groupMapped = mice$Group
  names(groupMapped) = mice$Sample.ID2
  
  min=10
  
  commSpecies = c()
  for (g in unique(groupMapped[row.names(temp)])){
    tg = temp[g==groupMapped[row.names(temp)],]
    # at least 1% samples
    tg = tg[,colnames(tg[,(colSums(tg >= min) / length(row.names(tg))) >=0.01])]
    if (length(commSpecies)>0){
      commSpecies = intersect(commSpecies,colnames(tg))
    }else{
      commSpecies = colnames(tg)
    }
  }
  temp = temp[,commSpecies]
  
  # print(paste("species:",length(colnames(temp))))
  # print(paste("sample:",length(rownames(temp))))
  
  
  temp$period = periodMapped[rownames(temp)]
  temp$group = groupMapped[rownames(temp)]
  
  if (length(unique(temp$group)) == 3){
    uniqueGroups = c("DDA","PGISp","AM100")
  }
  else if (length(unique(temp$group)) == 2){
    uniqueGroups  = c("DDA","PGISp")
  }
  
  temp_long = gather(temp, key = "species", value = "abundance",-c(`group`,`period`))
  for ( g in combn(uniqueGroups,2,function(x){return(paste(x[1],x[2],sep = "|"))}) ){
    res = data.frame()
    compare1=strsplit(g,"\\|")[[1]][1]
    compare2=strsplit(g,"\\|")[[1]][2]
    for (name in unique(temp_long$species)){
      if(name != "Unknown species"){
        ttt = temp_long[temp_long$species==name & (temp_long$group == strsplit(g,"\\|")[[1]][1] | temp_long$group == strsplit(g,"\\|")[[1]][2]),]
        if ((length(row.names(as.data.frame(ttt)))>0) & all(table(ttt$group)>0)){
          wilres = wilcox.test(abundance~group,ttt)
          pv=wilres$p.value
        }else{
          pv=NA
        }
        hcmean = mean(temp_long[temp_long$species==name&temp_long$group==compare1,"abundance"])
        asmean = mean(temp_long[temp_long$species==name&temp_long$group==compare2,"abundance"])
        res = rbind(res,data.frame(species=name,group=paste(compare2,"vs",compare1),compare1Mean=asmean,compare2Mean=hcmean,Log2FC=log2(asmean/hcmean),p=pv))
      }
    }
    res$fdr = p.adjust(res$p,method = "fdr")
    
    res = res[order(res$fdr),]
    res = res[order(res$group),]
    
    addWorksheet(wb, paste(paste(compare2,"vs",compare1),sep = "_"))
    writeData(wb, sheet = paste(paste(compare2,"vs",compare1),sep = "_"), res,rowNames = F)
  }
  
  
  saveWorkbook(wb, paste("./miceRes/",fileName,"_diff.xlsx",sep = ""), overwrite = TRUE)
  return(res)
}

data_10wk = data[,periodMapped[colnames(data)]=="10WK"] 
wilcoxFunc(data_10wk,"mice_10wk_wilcox")
data_20wk = data[,periodMapped[colnames(data)]=="20WK"] 
wilcoxFunc(data_20wk,"mice_20wk_wilcox")


