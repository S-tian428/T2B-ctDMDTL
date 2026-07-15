####ctDNA
rm(list=ls())
#install.packages("Tmisc")
library(Tmisc)
library(tidyr)
library(circlize) 
library(ComplexHeatmap)
driver_result<-read.table("F:/ctDNA_BC_subtypes/data/result1/driver_result.txt",
                          header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
driver_result<-driver_result$x
setwd("F:/ctDNA_BC_subtypes/data/result1/geMERlb/significant_result/")
geMERlb_files<-list.files(pattern = ".txt")
i=1
geMERlb_result<-NULL
for (i in 1:length(geMERlb_files)) {
  element<-gsub("_result.*","",geMERlb_files[i])
  file<-read.table(geMERlb_files[i],
                   header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  file1<-data.frame(Gene=file$Gene,log10FDR=-log10(lowestnonzero(file$FDR)),element=element)
  geMERlb_result<-rbind(geMERlb_result,file1)
}
#unique(geMERlb_result$Gene)
####将没有的基因补全
diff_driver<-setdiff(driver_result,geMERlb_result$Gene)
elements<-unique(geMERlb_result$element)
diffdriver_result<-data.frame(rep(diff_driver,each=length(elements)),NA,rep(elements,length(diff_driver))) 
colnames(diffdriver_result)<-colnames(geMERlb_result)
geMERlb_result<-rbind(geMERlb_result,diffdriver_result)
#长数据变宽数据
geMERlb_wide<-spread(geMERlb_result, key = "element",
                 value = "log10FDR")

####读取基因ensemble注释文件
ensemble_files<-read.table("F:/ctDNA_BC_subtypes/data/result1/ensemble/ensemble_gene_length.txt",
                           header = F,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
ensemble_files<-data.frame(Gene=ensemble_files$V7,chr=ensemble_files$V1,
                           start=ensemble_files$V3,end=ensemble_files$V4)
ensemble_files<-unique(ensemble_files)
ensemble_files$Gene<-gsub(";","",ensemble_files$Gene)
####获得driver gene的注释信息
index<-match(geMERlb_wide$Gene,ensemble_files$Gene)
ensemble_gene<- ensemble_files[index,] 
ensemble_gene$chr<-paste("chr",ensemble_gene$chr,sep = "")
geMERlb_circos<-data.frame(ensemble_gene,geMERlb_wide[,2:ncol(geMERlb_wide)])

######在每个染色体组中将基因按照基因start排序
list1<- split(geMERlb_circos, geMERlb_circos$chr)
order_fun<-function(data){
  data<-data[order(data[,3]),]
}
list1_order<-lapply(list1,order_fun)  
#list1_order$chr1
geMERlb_circos<-do.call(rbind.data.frame,list1_order)
bed<-geMERlb_circos[,c(2:4,1)]
geMERlb_circos<-geMERlb_circos[,-1] 

#####ActiveDriverWGS
setwd("F:/ctDNA_BC_subtypes/data/result1/ActiveDriverWGS/element_result/")
ActiveDriverWGS_files<-list.files(pattern = ".txt")
i=1
ActiveDriverWGS_result<-NULL
for (i in 1:length(ActiveDriverWGS_files)) {
  element<-gsub("_result.*","",ActiveDriverWGS_files[i])
  file<-read.table(ActiveDriverWGS_files[i],
                   header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  file1<-data.frame(Gene=file$id,log10FDR=-log10(lowestnonzero(file$fdr_element)),element=element)
  ActiveDriverWGS_result<-rbind(ActiveDriverWGS_result,file1)
}
#unique(geMERlb_result$Gene)
####将没有的基因补全
diff_driver<-setdiff(driver_result,ActiveDriverWGS_result$Gene)
elements<-unique(ActiveDriverWGS_result$element)
diffdriver_result<-data.frame(rep(diff_driver,each=length(elements)),NA,rep(elements,length(diff_driver))) 
colnames(diffdriver_result)<-colnames(ActiveDriverWGS_result)
ActiveDriverWGS_result<-rbind(ActiveDriverWGS_result,diffdriver_result)
#长数据变宽数据
ActiveDriverWGS_wide<-spread(ActiveDriverWGS_result, key = "element",
                     value = "log10FDR")
a<-match(bed$Gene,ActiveDriverWGS_wide$Gene)
ActiveDriverWGS_circos<-data.frame(bed[,1:3],ActiveDriverWGS_wide[a,2:ncol(ActiveDriverWGS_wide)])
###DriverPower
setwd("F:/ctDNA_BC_subtypes/data/result1/driverpower/element_result/")
driverpower_files<-list.files(pattern = ".txt")
i=1
driverpower_result<-NULL
for (i in 1:length(driverpower_files)) {
  element<-gsub("_result.*","",driverpower_files[i])
  file<-read.table(driverpower_files[i],
                   header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  file1<-data.frame(Gene=file$binID,log10FDR=-log10(lowestnonzero(file$raw_q)),element=element)
  driverpower_result<-rbind(driverpower_result,file1)
}
#unique(geMERlb_result$Gene)
####将没有的基因补全
diff_driver<-setdiff(driver_result,driverpower_result$Gene)
elements<-unique(driverpower_result$element)
diffdriver_result<-data.frame(rep(diff_driver,each=length(elements)),NA,rep(elements,length(diff_driver))) 
colnames(diffdriver_result)<-colnames(driverpower_result)
driverpower_result<-rbind(driverpower_result,diffdriver_result)
#长数据变宽数据
driverpower_wide<-spread(driverpower_result, key = "element",
                             value = "log10FDR")
a<-match(bed$Gene,driverpower_wide$Gene)
driverpower_circos<-data.frame(bed[,1:3],CDS=driverpower_wide[a,2:ncol(driverpower_wide)])

###设置颜色区间
max(ActiveDriverWGS_result$log10FDR[!is.na(ActiveDriverWGS_result$log10FDR)])
min(ActiveDriverWGS_result$log10FDR[!is.na(ActiveDriverWGS_result$log10FDR)])

#####热图颜色
col_fun1 <- colorRamp2(
  c(1, 10, 20), 
  color = c("#8898d3", "#fdf0d5", "#f2b6de")
)
max(geMERlb_result$log10FDR[!is.na(geMERlb_result$log10FDR)])
min(geMERlb_result$log10FDR[!is.na(geMERlb_result$log10FDR)])

library(viridis)
col_fun2 = colorRamp2(
  c(1, 2.5, 5), 
  color = c("#5d8ebd", "#fdf0d5","#ffca91")
  
)
  
max(driverpower_result$log10FDR[!is.na(driverpower_result$log10FDR)])
min(driverpower_result$log10FDR[!is.na(driverpower_result$log10FDR)])
col_fun3 <- colorRamp2(
  c(1, 2, 3),
  color = c("#bee4ed", "#fff6d9", "#f0988c"))


#####绘制环形图
# circos.initializeWithIdeogram(plotType ="labels",
#                              species = "hg19",
#                               chromosome.index =unique(c(HER_circos$chr,"chr21","chrY"))
#)
pdf("F:/ctDNA_BC_subtypes/data/result1/Driver_ctDNA_circos1.pdf",height = 10,width = 15)
circos.initializeWithIdeogram(plotType =NULL,
                              species = "hg19",
                              chromosome.index =unique(c(geMERlb_circos$chr,"chr21","chrY"))
)
circos.genomicLabels(
  bed, labels.column = 4, side = "outside",
  col = "black",cex = 0.6,facing="reverse.clockwise",
  connection_height=0.04
  
)
#circos.initializeWithIdeogram(plotType =NULL,
#                           species = "hg19",
#                            chromosome.index =unique(HER_circos$chr,))
circos.genomicIdeogram(species = "hg19")  



circos.genomicHeatmap(geMERlb_circos, col_fun2,na_col = "white",
                      side = "inside",heatmap_height = 0.25,
                      border = NA,connection_height = mm_h(1.5))
circos.genomicHeatmap(ActiveDriverWGS_circos, col_fun1,na_col = "white",
                      side = "inside",heatmap_height = 0.25,
                      border = NA,connection_height = mm_h(1.5))
circos.genomicHeatmap(driverpower_circos, col_fun3,na_col = "white",
                      side = "inside",heatmap_height = 0.15,
                      border = NA,connection_height = mm_h(1.5))
#circos.clear()

#####绘制图例
library(grid)
pushViewport(viewport(width = 0.9, height = 0.9))
lgd1 = Legend(col_fun = col_fun1, title = "ActiveDriverWGS")
draw(lgd1, x = unit(3, "cm"), y = unit(10, "cm"), just = c("left", "bottom"))

lgd2 = Legend(col_fun = col_fun2, title = "geMERlb")
draw(lgd2,x = unit(3, "cm"), y = unit(15, "cm"), just = c("left", "bottom"))

lgd3 = Legend(col_fun = col_fun3, title = "DriverPower")
draw(lgd3,x = unit(3, "cm"), y = unit(5, "cm"), just = c("left", "bottom"))
###width=13,height=8 
#circos.clear()
dev.off()




####组织
rm(list=ls())
library(Tmisc)
library(tidyr)
library(circlize) 
library(ComplexHeatmap)
driver_result<-read.table("F:/ctDNA_BC_subtypes/data/result1/driver_result.txt",
                          header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
driver_result<-driver_result$x
setwd("F:/ctDNA_BC_subtypes/data/result1/MSKCC/driver/geMERlb/Significant_result/")
geMERlb_files<-list.files(pattern = ".txt")
i=1
geMERlb_result<-NULL
for (i in 1:length(geMERlb_files)) {
  element<-gsub("_result.*","",geMERlb_files[i])
  file<-read.table(geMERlb_files[i],
                   header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  file1<-data.frame(Gene=file$Gene,log10FDR=-log10(lowestnonzero(file$FDR)),element=element)
  geMERlb_result<-rbind(geMERlb_result,file1)
}
#unique(geMERlb_result$Gene)
####将没有的基因补全
diff_driver<-setdiff(driver_result,geMERlb_result$Gene)
elements<-unique(geMERlb_result$element)
diffdriver_result<-data.frame(rep(diff_driver,each=length(elements)),NA,rep(elements,length(diff_driver))) 
colnames(diffdriver_result)<-colnames(geMERlb_result)
geMERlb_result<-rbind(geMERlb_result,diffdriver_result)
#长数据变宽数据
geMERlb_wide<-spread(geMERlb_result, key = "element",
                     value = "log10FDR")

####读取基因ensemble注释文件
ensemble_files<-read.table("F:/ctDNA_BC_subtypes/data/result1/ensemble/ensemble_gene_length.txt",
                           header = F,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
ensemble_files<-data.frame(Gene=ensemble_files$V7,chr=ensemble_files$V1,
                           start=ensemble_files$V3,end=ensemble_files$V4)
ensemble_files<-unique(ensemble_files)
ensemble_files$Gene<-gsub(";","",ensemble_files$Gene)
####获得driver gene的注释信息
index<-match(geMERlb_wide$Gene,ensemble_files$Gene)
ensemble_gene<- ensemble_files[index,] 
ensemble_gene$chr<-paste("chr",ensemble_gene$chr,sep = "")
geMERlb_circos<-data.frame(ensemble_gene,geMERlb_wide[,2:ncol(geMERlb_wide)])

######在每个染色体组中将基因按照基因start排序
list1<- split(geMERlb_circos, geMERlb_circos$chr)
order_fun<-function(data){
  data<-data[order(data[,3]),]
}
list1_order<-lapply(list1,order_fun)  
#list1_order$chr1
geMERlb_circos<-do.call(rbind.data.frame,list1_order)
bed<-geMERlb_circos[,c(2:4,1)]
geMERlb_circos<-geMERlb_circos[,-1] 

#####ActiveDriverWGS
setwd("F:/ctDNA_BC_subtypes/data/result1/MSKCC/driver/ActiveDriverWGS/element_result/")
ActiveDriverWGS_files<-list.files(pattern = ".txt")
i=1
ActiveDriverWGS_result<-NULL
for (i in 1:length(ActiveDriverWGS_files)) {
  element<-gsub("_result.*","",ActiveDriverWGS_files[i])
  file<-read.table(ActiveDriverWGS_files[i],
                   header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  file1<-data.frame(Gene=file$id,log10FDR=-log10(lowestnonzero(file$fdr_element)),element=element)
  ActiveDriverWGS_result<-rbind(ActiveDriverWGS_result,file1)
}
#unique(geMERlb_result$Gene)
####将没有的基因补全
diff_driver<-setdiff(driver_result,ActiveDriverWGS_result$Gene)
elements<-unique(ActiveDriverWGS_result$element)
diffdriver_result<-data.frame(rep(diff_driver,each=length(elements)),NA,rep(elements,length(diff_driver))) 
colnames(diffdriver_result)<-colnames(ActiveDriverWGS_result)
ActiveDriverWGS_result<-rbind(ActiveDriverWGS_result,diffdriver_result)
#长数据变宽数据
ActiveDriverWGS_wide<-spread(ActiveDriverWGS_result, key = "element",
                             value = "log10FDR")
a<-match(bed$Gene,ActiveDriverWGS_wide$Gene)
ActiveDriverWGS_circos<-data.frame(bed[,1:3],ActiveDriverWGS_wide[a,2:ncol(ActiveDriverWGS_wide)])
###DriverPower
setwd("F:/ctDNA_BC_subtypes/data/result1/MSKCC/driver/driverpower/element_result/")
driverpower_files<-list.files(pattern = ".txt")
i=1
driverpower_result<-NULL
for (i in 1:length(driverpower_files)) {
  element<-gsub("_result.*","",driverpower_files[i])
  file<-read.table(driverpower_files[i],
                   header = T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  file1<-data.frame(Gene=file$binID,log10FDR=-log10(lowestnonzero(file$raw_q)),element=element)
  driverpower_result<-rbind(driverpower_result,file1)
}
#unique(geMERlb_result$Gene)
####将没有的基因补全
diff_driver<-setdiff(driver_result,driverpower_result$Gene)
elements<-unique(driverpower_result$element)
diffdriver_result<-data.frame(rep(diff_driver,each=length(elements)),NA,rep(elements,length(diff_driver))) 
colnames(diffdriver_result)<-colnames(driverpower_result)
driverpower_result<-rbind(driverpower_result,diffdriver_result)
#长数据变宽数据
driverpower_wide<-spread(driverpower_result, key = "element",
                         value = "log10FDR")
a<-match(bed$Gene,driverpower_wide$Gene)
driverpower_circos<-data.frame(bed[,1:3],driverpower_wide[a,2:ncol(driverpower_wide)])

###设置颜色区间
max(ActiveDriverWGS_result$log10FDR[!is.na(ActiveDriverWGS_result$log10FDR)])
min(ActiveDriverWGS_result$log10FDR[!is.na(ActiveDriverWGS_result$log10FDR)])

#####热图颜色
col_fun1 <- colorRamp2(
  c(1, 10, 20), 
  color = c("#8898d3", "#fdf0d5", "#f2b6de")
)

max(geMERlb_result$log10FDR[!is.na(geMERlb_result$log10FDR)])
min(geMERlb_result$log10FDR[!is.na(geMERlb_result$log10FDR)])

library(viridis)
col_fun2 = colorRamp2(
  c(1, 2.5, 5), 
  color = c("#5d8ebd", "#fdf0d5","#ffca91")
  
)

max(driverpower_result$log10FDR[!is.na(driverpower_result$log10FDR)])
min(driverpower_result$log10FDR[!is.na(driverpower_result$log10FDR)])
col_fun3 <- colorRamp2(
  c(1, 3, 6), 
  color = c("#bee4ed", "#fff6d9", "#f0988c"))


#####绘制环形图
# circos.initializeWithIdeogram(plotType ="labels",
#                              species = "hg19",
#                               chromosome.index =unique(c(HER_circos$chr,"chr21","chrY"))
#)
pdf("F:/ctDNA_BC_subtypes/data/result1/Driver_MSKCC_circos1.pdf",height = 10,width = 15)
circos.initializeWithIdeogram(plotType =NULL,
                              species = "hg19",
                              chromosome.index =unique(c(geMERlb_circos$chr,"chr21","chrY"))
)
circos.genomicLabels(
  bed, labels.column = 4, side = "outside",
  col = "black",cex = 0.6,facing="reverse.clockwise",
  connection_height=0.04
  
)
#circos.initializeWithIdeogram(plotType =NULL,
#                           species = "hg19",
#                            chromosome.index =unique(HER_circos$chr,))
circos.genomicIdeogram(species = "hg19")  



circos.genomicHeatmap(geMERlb_circos, col_fun2,na_col = "white",
                      side = "inside",heatmap_height = 0.25,
                      border = NA,connection_height = mm_h(1.5))
circos.genomicHeatmap(ActiveDriverWGS_circos, col_fun1,na_col = "white",
                      side = "inside",heatmap_height = 0.25,
                      border = NA,connection_height = mm_h(1.5))
circos.genomicHeatmap(driverpower_circos, col_fun3,na_col = "white",
                      side = "inside",heatmap_height = 0.15,
                      border = NA,connection_height = mm_h(1.5))
circos.clear()

#####绘制图例
library(grid)
pushViewport(viewport(width = 0.9, height = 0.9))
lgd1 = Legend(col_fun = col_fun1, title = "ActiveDriverWGS")
draw(lgd1, x = unit(3, "cm"), y = unit(10, "cm"), just = c("left", "bottom"))

lgd2 = Legend(col_fun = col_fun2, title = "geMERlb")
draw(lgd2,x = unit(3, "cm"), y = unit(15, "cm"), just = c("left", "bottom"))

lgd3 = Legend(col_fun = col_fun3, title = "DriverPower")
draw(lgd3,x = unit(3, "cm"), y = unit(5, "cm"), just = c("left", "bottom"))

###width=12,height=8 
circos.clear()
dev.off()
