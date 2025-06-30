
#### cohort different ####

setwd("workdir")
library("readxl")
library(dplyr)
library(tidyr)
library(metafor)
library(compute.es)
library(openxlsx)


processData <- function(fileName,co){
  
  ## read abundance table
  data <- read_excel(paste(fileName,".xlsx",sep = ""),sheet = co)
  aN=unlist(lapply(data[,1],function(x) trimws(x)))
  data=data[,-1]
  colnames(data) <- gsub("^X","",colnames(data))
  row.names(data)=aN
  
  ## read metadata
  metaData = read_excel("./metadata/AS_cohorts_metaData_v3.xlsx")
  data = data[,colnames(data) %in% metaData$`Sample ID2`]
  groupMapped=metaData$Group
  names(groupMapped) = metaData$`Sample ID2`
  coMapped = metaData$cohort
  names(coMapped) = metaData$`Sample ID2`
  
  ## relative abundance
  if (!grepl("metaphlan",fileName)){
    for (i in colnames(data)){
      data[,i]=data[,i]/sum(data[,i])
    }
  }else{
    for (i in colnames(data)){
      data[,i]=data[,i]/100
    }
  }
  
  
  resmean = data.frame()
  temp = data
  temp = as.data.frame(t(temp))
  

  # caculate mean value
  temp$group=groupMapped[row.names(temp)]
  temp$study = coMapped[row.names(temp)]
  hc = temp[temp$group=="HC",]
  as = temp[temp$group=="AS",]
  
  # print(co)
  # print(paste("HC :",length(rownames(hc)),sep = ""))
  # print(paste("AS :",length(rownames(as)),sep = ""))
  
  # at least 5% samples
  temp = temp[,intersect(colnames(hc[,(colSums(hc > 0.00001) / length(row.names(hc))) >=0.05]),colnames(as[,(colSums(as > 0.00001) / length(row.names(as))) >=0.05]))]
  
  # print(paste("species :",length(colnames(hc)),sep = ""))
  
  hcSamples = row.names(temp)[groupMapped[row.names(temp)]=="HC"]
  asSamples = row.names(temp)[groupMapped[row.names(temp)]=="AS"]
  
  for (i in colnames(temp)){
    if (i!="study" & i!="group"){
      resmean = rbind(resmean,data.frame(species=i,nT=length(asSamples),mT=mean(unlist(temp[asSamples,i])),sdT=sd(unlist(temp[asSamples,i])),nC=length(hcSamples),mC=mean(unlist(temp[hcSamples,i])),sdC=sd(unlist(temp[hcSamples,i]))))
    }
  }
  
  return(list(data=temp,resmean=resmean))
}



cohorts = c("AS_beijing","AS_shanghai","AS_zhejiang")
# fileName="AS_motu_cohorts_hg38"
# fileName="AS_medusa_abund_newIndex_hg38"
fileName="AS_metaphlan_cohorts_v2"
resMean=list()
wb <- createWorkbook()

for (co in cohorts){
  
  # data preprocess
  prores = processData(fileName,co)
  temp=prores$data
  resmean=prores$resmean
  resMean[[co]] = resmean
  
  # wilcox
  res = data.frame()
  temp_long = gather(temp, key = "species", value = "abundance",-c(`group`,`study`)) 
  temp_long$study = factor(temp_long$study)
  
  for(i in unique(temp_long$species)){
    if (length(unique(temp_long[temp_long$species==i,"group"])) == 2){
      wilres = wilcox.test(abundance~group,temp_long[temp_long$species==i,])
      pv=wilres$p.value
      hcmean = mean(temp_long[temp_long$species==i&temp_long$group=="HC","abundance"])
      asmean = mean(temp_long[temp_long$species==i&temp_long$group=="AS","abundance"])
      res = rbind(res,data.frame(species=i,HCMean=hcmean,ASMean=asmean,Log2FC=log2(asmean/hcmean),p=pv))
    }
  }
  temp_long$group = factor(temp_long$group,levels = c("HC","AS"))
  
  # wilcox result
  res$fdr = p.adjust(res$p,method = "fdr")
  res = res[order(res$fdr),]
  
  addWorksheet(wb, co)
  writeData(wb, sheet = co, res,rowNames = F)
  
}

## 2.meta-analysis
# data preparation
beijing = resMean["AS_beijing"][[1]]
shanghai = resMean["AS_shanghai"][[1]]
zhejiang = resMean["AS_zhejiang"][[1]]

commSpecies = intersect(unlist(beijing[,"species"]),unlist(shanghai[,"species"]))
commSpecies = intersect(commSpecies,unlist(zhejiang[,"species"]))
row.names(beijing) = beijing$species
row.names(shanghai) = shanghai$species
row.names(zhejiang) = zhejiang$species

# meta-analysis
metaRes=data.frame()
for (i in commSpecies){
  if ((beijing[i,"species"]==shanghai[i,"species"]) & (shanghai[i,"species"]==zhejiang[i,"species"])){
    data = data.frame()
    data = rbind(data,data.frame(study="beijing",nT=beijing[i,"nT"],mT=beijing[i,"mT"],sdT=beijing[i,"sdT"],nC=beijing[i,"nC"],mC=beijing[i,"mC"],sdC=beijing[i,"sdC"]))
    data = rbind(data,data.frame(study="shanghai",nT=shanghai[i,"nT"],mT=shanghai[i,"mT"],sdT=shanghai[i,"sdT"],nC=shanghai[i,"nC"],mC=shanghai[i,"mC"],sdC=shanghai[i,"sdC"]))
    data = rbind(data,data.frame(study="zhejiang",nT=zhejiang[i,"nT"],mT=zhejiang[i,"mT"],sdT=zhejiang[i,"sdT"],nC=zhejiang[i,"nC"],mC=zhejiang[i,"mC"],sdC=zhejiang[i,"sdC"]))
    data <- escalc(measure="SMD", n1i=nT, m1i=mT ,sd1i=sdT,n2i=nC,m2i=mC ,sd2i=sdC, data=data,digits = 30)
    if ((all(!is.na(data$yi))) &  (all(!is.na(data$vi)))){
      temp = rma(yi, vi, data=data,method="DL")
      metaRes = rbind(metaRes,data.frame(species=beijing[i,"species"],I2=temp$I2,CF=temp$beta["intrcpt",1],SE=temp$se,CI_lb=temp$ci.lb,CI_ub=temp$ci.ub,p_val=temp$pval,log2FC=log2(((beijing[i,"mT"]+shanghai[i,"mT"]+zhejiang[i,"mT"])/3)/((beijing[i,"mC"]+shanghai[i,"mC"]+zhejiang[i,"mC"])/3))))
    }
  }
}

# meta-analysis result
metaRes$fdr = p.adjust(metaRes$p_val,method = "fdr")
metaRes = metaRes[order(metaRes$fdr),]
metaRes = metaRes[,c(colnames(metaRes)[1:(length(colnames(metaRes))-2)],"fdr","log2FC")]

addWorksheet(wb, "All3_metafor")
writeData(wb, sheet = "All3_metafor", metaRes,rowNames = F)


saveWorkbook(wb, "resultfileName", overwrite = TRUE)



