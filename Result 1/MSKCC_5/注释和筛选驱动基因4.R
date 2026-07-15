rm(list = ls())
####将结果文件增加chr start end 
setwd("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/geMERlb/Outputs/")
list<-list.files(pattern = ".txt")
#element<-gsub("_length.txt","",list)
i=1
for (i in 1:length(list)) {
  element_result<-read.table(list[i],
                             header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
  #unique(element_result$Gene)
  element_length<-read.table(paste("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/geMERlb/element_files/",list[i],sep = ""),
                             header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
  element_length<-data.frame(element_length$Hugo_Symbol,element_length$Chromosome,element_length$ElementStart,element_length$ElementEnd,element_length$ElementLength,stringsAsFactors=FALSE)
  element_length<-unique(element_length)
  colnames(element_length)<-gsub("element_length\\.","",colnames(element_length))
  #由于识别时是按顺序对基因进行分析的，所以直接合并即可
  element_result<-data.frame(element_result,element_length$Chromosome,element_length$ElementStart,element_length$ElementEnd,element_length$ElementLength,stringsAsFactors=FALSE)
  colnames(element_result)<-gsub("element_length\\.","",colnames(element_result))
  
  element_result$FDR<-p.adjust(element_result$P,method = "fdr")
  element_result<-element_result[element_result$FDR<0.05,]
  if(nrow(element_result)>0){
    output<-gsub("_length","_result",list[i])
    write.table(element_result,paste("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/geMERlb/Significant_result/",output,sep = ""),sep="\t",quote=FALSE,row.names = F)
  }
  print(i)
}
