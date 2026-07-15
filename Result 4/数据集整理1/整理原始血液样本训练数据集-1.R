rm(list = ls())
######血液样本最终亚型标签
ctDNA_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/data/ctDNA_mutation.txt",
                            header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
table(ctDNA_mutations$phenotype)
index_TNBC<-which(ctDNA_mutations$phenotype%in%"HR-, HER2-")
index_HER2<-which(ctDNA_mutations$phenotype%in%"HR-, HER2+")
index_HR<-which(ctDNA_mutations$phenotype%in%"HR+, HER2+"|ctDNA_mutations$phenotype%in%"HR+, HER2-")
index_Unobtainable<-which(ctDNA_mutations$phenotype%in%"Unobtainable")
ctDNA_mutations$phenotype[index_TNBC]<-"TNBC"
ctDNA_mutations$phenotype[index_HER2]<-"HER2"
ctDNA_mutations$phenotype[index_HR]<-"HR"
ctDNA_mutations_result<-ctDNA_mutations[-index_Unobtainable,]
#write.table(ctDNA_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut3/All_ctDNA_mutations.txt",
#            sep="\t",quote=FALSE,row.names = F)
# drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
#                     header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
# drivers<-drivers$Genes
#driver_ctDNA_mutations<-ctDNA_mutations_result[ctDNA_mutations_result$Hugo_Symbol%in%drivers,]
write.table(ctDNA_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut3/ctDNA Training data/ctDNA_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)

