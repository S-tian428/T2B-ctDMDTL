####ctDNA和组织样本的driver交集
rm(list = ls())
MSKCC_driver<-read.table("F:/ctDNA_BC_subtypes/data/result1/MSKCC/driver/driver_result.txt",
                           header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
MSKCC_driver<-MSKCC_driver$x
ctDNA_driver<-read.table("F:/ctDNA_BC_subtypes/data/result1/ctDNA_driver.txt",
                         header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
ctDNA_driver<-ctDNA_driver$x
#TCGA_driver<-read.table("F:/ctDNA_post/tissue data/TCGA/driver/driver_result.txt",
 #                        header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
#TCGA_driver<-TCGA_driver$x
venn.plot <- venn.diagram(
  driver_result<-list("MSKCC"=MSKCC_driver,"ctDNA"=ctDNA_driver
                      #,"TCGA"=TCGA_driver
                      ),
  filename = NULL,
  lty = "dotted",
  lwd = 2,
  col = "white",  #"transparent",
  fill = c("#e9edc9", "#faedcd"),
  alpha = 0.60,
  cat.col = c("#606c38", "#d4a373"),
  cat.cex = 0.8,
  cat.fontface = "bold",
  margin = 0.07,
  cex = 1
)
pdf('F:/ctDNA_BC_subtypes/data/result1/ctDNA_MSKCC_Venn.pdf', width = 5, height = 5)
grid.draw(venn.plot)
dev.off()
####三个数据集取交集
driver_result<- Reduce(intersect, list(ctDNA_driver, MSKCC_driver))
write.table(driver_result,"F:/ctDNA_BC_subtypes/data/result1/driver_result.txt",sep="\t",quote=FALSE,row.names = F)
