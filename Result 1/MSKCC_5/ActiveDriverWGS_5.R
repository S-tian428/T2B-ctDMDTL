rm(list=ls())

mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/ctDNA_mutations.txt",header = T,sep="\t",stringsAsFactors=FALSE,quote = "") 
mutations_result<-data.frame(chr=mutations$Chromosome,pos1=mutations$Start_Position,
                             pos2=mutations$End_Position,ref=mutations$Reference_Allele,
                             alt=mutations$Alt_Allele,patient=mutations$Tumor_Sample_Barcode,stringsAsFactors=FALSE)
write.table(mutations_result,"F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/ActiveDriverWGS/ActiveDriverWGS_pre.txt",sep="\t",quote=FALSE,row.names = F)
#install.packages("ActiveDriverWGS")
library(ActiveDriverWGS)
##所以基因组原件也需要用hg19
#元件
wd1<-"F:/ctDNA_BC_subtypes/data/reslut1/driverpover_element/element_hg19/"
setwd(wd1)
element_files<-list.files()
elements<-gsub("_hg19.bed","",element_files)
#突变文件
mutations_result$chr<-paste("chr",mutations_result$chr,sep = "")
mutations_result<-unique(mutations_result)
#mutations_result$patient<-as.character(mutations_result$patient)
i=1
for (i in 1:length(elements)) {
  element<-read.table(paste(wd1,element_files[i],sep=""),
                      header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  element<-unique(element)
  colnames(element)<-c("chr", "start", "end", "id")
  #######CDS
  element_results = ActiveDriverWGS(mutations= mutations_result,
                                    elements = element,ref_genome = "hg19")
  ########ActiveDriverWGS基于fdr_element<0.05筛选的候选驱动基因  
  element_results<-element_results[element_results$fdr_element<0.05,]
  if(nrow(element_results)>0){
    write.table(element_results,
                paste("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/ActiveDriverWGS/element_result/",elements[i],"_result.txt",sep = "")
                ,sep="\t",quote=FALSE,row.names = F)
    
  }
  
  
  
}



