rm(list=ls())
##读取所有非同义体细胞突变数据
cfDNA_mutation<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/data/33893289_mutations.txt",
                           header = T,sep = "\t",stringsAsFactors = F,quote = "")
table(cfDNA_mutation$phenotype)
#####使用所有的突变样本进行驱动基因的识别
#index<-which(cfDNA_mutation$phenotype%in%"Unobtainable")
#cfDNA_mutation_result<-cfDNA_mutation[-index,]
#table(cfDNA_mutation$Consequence)
###虽然有同义突变，但也有另一种突变类型，先不删除
index1<-grep("synonymous",cfDNA_mutation$Consequence)
cfDNA_mutation<-cfDNA_mutation[-index1,]
write.table(cfDNA_mutation,"F:/ctDNA_BC_subtypes/data/reslut1/data/ctDNA_mutation.txt",sep="\t",quote=FALSE,row.names = F)

