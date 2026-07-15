###绘制每种方法5个元件获得的driver韦恩图
###eMHR
rm(list = ls())
#install.packages("VennDiagram")
library(VennDiagram)
setwd("F:/ctDNA_BC_subtypes/data/result1/geMERlb/significant_result/")
list<-list.files(pattern = ".txt")
eMHR_sig_gene<-NULL
k=1
eMHR_element_gene<-list()
for (k in 1:length(list)) {
  element_result<-read.table(list[k],
                             header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
  gene<-element_result$Gene
  element<-gsub("_result.*","",list[k])
  gene_list<-list(gene)
  names(gene_list)[1]<-element
  eMHR_element_gene<-append(eMHR_element_gene,gene_list)
  eMHR_sig_gene<-unique(c(gene,eMHR_sig_gene))
  
}

####5维
venn.plot <- venn.diagram(
  eMHR_element_gene,
  filename = NULL,
 # lty = "dotted",
  lwd = 2,
 col = c("3UTR"="#a1a9d0","5UTR"="#96cccb", "CDS"="#f6cae5", 
         "promoter"="#cfeaf1","splice_site"="#c4a5de"),
  fill = c("3UTR"="#a1a9d0","5UTR"="#96cccb", "CDS"="#f6cae5", 
           "promoter"="#cfeaf1","splice_site"="#c4a5de"),
  alpha = 1,
  #cat.col = c("#606c38", "#d4a373", "#e5989b", "#8d99ae", "#1d3557"),
  cat.cex = 0.8,
  cat.fontface = "bold",
  margin = 0.07,
  cex = 1.5
)
pdf('F:/ctDNA_BC_subtypes/data/result1/geMERlb/geMERlb_Venn1.pdf', width = 5, height = 5)
grid.draw(venn.plot)
dev.off()
###ActiveDriverWGS
setwd("F:/ctDNA_BC_subtypes/data/result1/ActiveDriverWGS/element_result/")
list<-list.files(pattern = ".txt")
ActiveDriverWGS_sig_gene<-NULL
i=1
ActiveDriverWGS_element_gene<-list()
for (i in 1:length(list)) {
  element_result<-read.table(list[i],
                             header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
  gene<-element_result$id
  element<-gsub("_.*","",list[i])
  gene_list<-list(gene)
  names(gene_list)[1]<-element
  ActiveDriverWGS_element_gene<-append(ActiveDriverWGS_element_gene,gene_list)
  ActiveDriverWGS_sig_gene<-unique(c(gene,ActiveDriverWGS_sig_gene))
}
####5维
venn.plot <- venn.diagram(
  ActiveDriverWGS_element_gene,
  filename = NULL,
  # lty = "dotted",
  lwd = 2,
 # col = c("3UTR"="#0077b6","5UTR"="#2fab67", "CDS"="#f29100", 
  #        "promoter"="#cdcd00","splice_site"="#7d4e25"),
 #fill = c("3UTR"="#0077b6","5UTR"="#2fab67", "CDS"="#f29100", 
 #         "promoter"="#cdcd00","splice_site"="#7d4e25"),
  col = c("3UTR"="#a1a9d0","5UTR"="#96cccb", "CDS"="#f6cae5", 
        "promoter"="#cfeaf1","splice_site"="#c4a5de"),
  fill = c("3UTR"="#a1a9d0","5UTR"="#96cccb", "CDS"="#f6cae5", 
         "promoter"="#cfeaf1","splice_site"="#c4a5de"),

alpha = 1,
  #cat.col = c("#606c38", "#d4a373", "#e5989b", "#8d99ae", "#1d3557"),
  cat.cex = 0.8,
  cat.fontface = "bold",
  margin = 0.07,
  cex = 1.5
)
pdf('F:/ctDNA_BC_subtypes/data/result1/ActiveDriverWGS/ActiveDriverWGS_Venn1.pdf', width = 5, height = 5)
grid.draw(venn.plot)
dev.off()
###driverpower
setwd("F:/ctDNA_BC_subtypes/data/result1/driverpower/element_result/")
list<-list.files(pattern = ".txt")
driverpower_element_gene<-list()
driverpower_sig_gene<-NULL
j=1
for (j in 1:length(list)) {
  element_result<-read.table(list[j],
                             header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
  gene<-element_result$binID
  element<-gsub("_.*","",list[j])
  gene_list<-list(gene)
  names(gene_list)[1]<-element
  driverpower_element_gene<-append(driverpower_element_gene,gene_list)
  driverpower_sig_gene<-unique(c(gene,driverpower_sig_gene))
}

####1维
venn.plot <- venn.diagram(
  driverpower_element_gene,
  filename = NULL,
  #lty = "dotted",
  lwd = 2,
  col = "white",  #"transparent",
  fill = c("CDS"="#f6cae5"),
  alpha =1,
 # cat.col = c("#606c38"),
  cat.cex = 0.8,
  cat.fontface = "bold",
  margin = 0.07,
  cex = 1.5
)
pdf('F:/ctDNA_BC_subtypes/data/result1/driverpower/DriverPower_Venn1.pdf', width = 5, height = 5)
grid.draw(venn.plot)
dev.off()
#install.packages("UpSetR")
library(UpSetR)
listInput <- list(
  eMHR=eMHR_sig_gene, 
  ActiveDriverWGS=ActiveDriverWGS_sig_gene, 
  DriverPower=driverpower_sig_gene)
###一样的，颜色自己调
pdf('F:/ctDNA_BC_subtypes/data/result1/ctDNA_Tools_Overlap.pdf', width = 8, height = 7)
upset(fromList(listInput), order.by = "freq")
dev.off()

####8 7
#####三组sig_gene取并集
###从图可以看出，driverpower有的另外两个都有
####所以只需要另外两个取并集即可
driver<-union(eMHR_sig_gene,ActiveDriverWGS_sig_gene)
write.table(driver,"F:/ctDNA_BC_subtypes/data/result1/ctDNA_driver.txt",sep="\t",quote=FALSE,row.names = F)
