rm(list=ls())

  mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/data/ctDNA_mutation.txt",header = T,sep="\t",stringsAsFactors=FALSE,quote = "") 
  mutations_result<-data.frame(mutations$Chromosome,mutations$Start_Position,mutations$End_Position,mutations$Reference_Allele,
                               mutations$Tumor_Seq_Allele2,mutations$Patient_ID_code,stringsAsFactors=FALSE)
  colnames(mutations_result)<-c("chr","pos1","pos2","ref","alt","patient")
  write.table(mutations_result,"F:/ctDNA_BC_subtypes/data/reslut1/ActiveDriverWGS/ActiveDriverWGS_pre.txt",sep="\t",quote=FALSE,row.names = F)


