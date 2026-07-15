rm(list = ls())
  result<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/driverpower/Output/DriverPower_burden.result.tsv"
                   ,header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
  #####CDS
  index_cds<-grep("cds::",result$binID)
  CDS_result<-result[index_cds,]
  m<-strsplit(CDS_result$binID,"::")
  CDS_result$binID<-sapply(m,"[",3)
  CDS_result<-CDS_result[CDS_result$raw_q<0.1,]
  if(nrow(CDS_result)>0){
    write.table(CDS_result,"F:/ctDNA_BC_subtypes/data/reslut1/driverpower/element_result/CDS_result.txt",sep="\t",quote=FALSE,row.names = F)
  }
  
  ####3UTR
  index_3utr<-grep("3utr::",result$binID)
  UTR3_result<-result[index_3utr,]
  n<-strsplit(UTR3_result$binID,"::")
  UTR3_result$binID<-sapply(n,"[",3)
  UTR3_result<-UTR3_result[UTR3_result$raw_q<0.1,]
  if(nrow(UTR3_result)>0){
    write.table(UTR3_result,"F:/ctDNA_BC_subtypes/data/reslut1/driverpower/element_result/3UTR_result.txt",sep="\t",quote=FALSE,row.names = F)
  }  
  ####5UTR
  index_5utr<-grep("5utr::",result$binID)
  UTR5_result<-result[index_5utr,]
  o<-strsplit(UTR5_result$binID,"::")
  UTR5_result$binID<-sapply(o,"[",3)
  UTR5_result<-UTR5_result[UTR5_result$raw_q<0.1,]
  if(nrow(UTR5_result)>0){
    write.table(UTR5_result,"F:/ctDNA_BC_subtypes/data/reslut1/driverpower/element_result/UTR5_result.txt",sep="\t",quote=FALSE,row.names = F)
  } 
  #####promoter
  index_promoter<-grep("promCore::",result$binID)
  promoter_result<-result[index_promoter,]
  p<-strsplit(promoter_result$binID,"::")
  promoter_result$binID<-sapply(p,"[",3)
  promoter_result<-promoter_result[promoter_result$raw_q<0.1,]
  if(nrow(promoter_result)>0){
    write.table(promoter_result,"F:/ctDNA_BC_subtypes/data/reslut1/driverpower/element_result/promoter_result.txt",sep="\t",quote=FALSE,row.names = F)
  }  
  #####ss::
  index_ss<-grep("ss::",result$binID)
  ss_result<-result[index_ss,]
  q<-strsplit(ss_result$binID,"::")
  ss_result$binID<-sapply(q,"[",3)
  ss_result<-ss_result[ss_result$raw_q<0.1,]
  if(nrow(ss_result)>0){
    write.table(ss_result,"F:/ctDNA_BC_subtypes/data/reslut1/driverpower/element_result/ss_result.txt",sep="\t",quote=FALSE,row.names = F)
  } 
  