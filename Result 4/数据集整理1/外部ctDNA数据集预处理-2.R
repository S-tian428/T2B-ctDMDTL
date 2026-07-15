#####31350313
###清空环境
rm(list=ls())
setwd("F:/ctDNA_BC_subtypes/data/reslut3/ctDNA exdata")
mutations<-read.table("31350313/Tissue-plasma_Mutations.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
mutations$Patient.ID<-paste0("Patient-31350313-",mutations$ID)
####筛选治疗前
index<-which(mutations$Plasma.pre.surgery%in%"/")
mutations_result<-mutations[-index,]
clinical<-read.table("31350313/Clinical_subtypes.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
clinical$Patient.ID<-paste0("Patient-31350313-",clinical$ID)
####将突变和患者亚型信息合并
mutations_result<-merge(mutations_result,clinical,by= "Patient.ID")
table(mutations_result$Molecular.subtype)
index<-which(mutations_result$Molecular.subtype%in%"/")
mutations_result<-mutations_result[-index,]
#write.table(A,"F:/ctDNA_post/test dataset/31350313/Plasma_Mutations_Clinical.txt",
#                        sep = "\t",col.names = T,row.names=F,quote = F)
length(unique(mutations_result$Patient.ID))
mutations_result$Final.Subtypes<-mutations_result$Molecular.subtype
index_TNBC<-which(mutations_result$Final.Subtypes%in%"Basal"|
                    mutations_result$Final.Subtypes%in%"Basal-like"|
                    mutations_result$Final.Subtypes%in%"TNBC")
mutations_result$Final.Subtypes[index_TNBC]<-"TNBC"
index_HER2<-which(mutations_result$Final.Subtypes%in%"Her2"|
                    mutations_result$Final.Subtypes%in%"HER2")
mutations_result$Final.Subtypes[index_HER2]<-"HER2"
index_HR<-setdiff(1:nrow(mutations_result),c(index_TNBC,index_HER2))
mutations_result$Final.Subtypes[index_HR]<-"HR"
table(mutations_result$Final.Subtypes)
genes<-unique(mutations_result$Gene)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                                      header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
# driver_mutations<-A[A$Gene%in%intersect_gene,]
mutations_result$Gene.Symbol<-mutations_result$Gene
subtype_num<-as.data.frame(table(mutations_result$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"31350313"
table(mutations_result$Final.Subtypes)
#gene_all<-NULL
write.table(mutations_result,"31350313/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"31350313/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

#######28729728
rm(list=ls())
mutations<-read.table("28729728/28729728.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
mutations$Patient.ID<-paste0("Patient-28729728-",mutations$Patient.ID)
mutations$Final.Subtypes<-NA
mutations$Final.Subtypes[mutations$Subtype%in%"1"]<-"HR"
mutations$Final.Subtypes[mutations$Subtype%in%"2"]<-"HR"
mutations$Final.Subtypes[mutations$Subtype%in%"3"]<-"HER2"
mutations$Final.Subtypes[mutations$Subtype%in%"4"]<-"TNBC"
#mutations_result<-na.omit(mutations)
genes<-unique(mutations$Gene.Symbol)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
subtype_num<-as.data.frame(table(mutations$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"28729728"

write.table(mutations,"28729728/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"28729728/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

######29807833
rm(list=ls())
mutations<-read.table("29807833/29807833.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
##删除掉拷贝数变异或者碱基改变为空的行
index<-which(mutations$Base.change%in%"amplification"|mutations$Base.change%in%"")
mutations_result<-mutations[-index,]
mutations_result$Patient.ID<-paste0("Patient-29807833-",mutations_result$ID)
genes<-unique(mutations_result$Mutation.genes)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
mutations_result$Gene.Symbol<-mutations_result$Mutation.genes
table(mutations_result$subtype)
mutations_result$Final.Subtypes<-mutations_result$subtype
mutations_result$Final.Subtypes<-gsub("Linimal B","HR",mutations_result$Final.Subtypes)
subtype_num<-as.data.frame(table(mutations_result$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"29807833"
write.table(mutations_result,"29807833/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"29807833/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

######34680380
rm(list=ls())
mutations<-read.table("34680380/34680380.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
mutations$Final.Subtypes<-"TNBC"
genes<-unique(mutations$Gene.refGene)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
mutations$Gene.Symbol<-mutations$Gene.refGene
mutations$Patient.ID<-paste0("Patient-34680380-",mutations$Tumor_Sample_Barcode)

table(mutations$Final.Subtypes)
subtype_num<-as.data.frame(table(mutations$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"34680380"
write.table(mutations,"34680380/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"34680380/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

######36495126
rm(list=ls())
mutations<-read.table("36495126/36495126.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
table(mutations$Subtypes)
mutations$Final.Subtypes<-"HR"
mutations$Final.Subtypes[mutations$Subtypes%in%"HR-HER2+"]<-"HER2"
mutations$Final.Subtypes[mutations$Subtypes%in%"HR-HER2-"]<-"TNBC"
#mutations_result<-na.omit(mutations)
genes<-unique(mutations$Genes)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
mutations$Patient.ID<-paste0("Patient-36495126-",mutations$Patient.ID)
mutations$Gene.Symbol<-mutations$Genes
subtype_num<-as.data.frame(table(mutations$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"36495126"
#table(driver_mutations$Subtype_novel)
write.table(mutations,"36495126/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"36495126/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)


######37704212
rm(list=ls())
mutations<-read.table("37704212/37704212.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")

genes<-unique(mutations$Gene)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
###删除掉收集前接受治疗的样本
mutations<-mutations[mutations$Therapy.prior.BM.collection%in%"NO",]
table(mutations$BC.Subtype.)
mutations$Final.Subtypes<-mutations$BC.Subtype.
mutations$Final.Subtypes<-gsub("Luminal A|Luminal B","HR",mutations$Final.Subtypes)
table(mutations$Final.Subtypes)
mutations$Patient.ID<-paste0("Patient-37704212-",mutations$Case.ID)
mutations$Gene.Symbol<-mutations$Gene

subtype_num<-as.data.frame(table(mutations$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"37704212"

write.table(mutations,"37704212/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"37704212/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

######38650031
rm(list=ls())
mutations<-read.table("38650031/38650031.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
####先删除掉没有亚型的样本
table(mutations$Subtype.TP0)
index<-which(mutations$Subtype.TP0%in%""|mutations$Subtype.TP0%in%"Normal")
mutations<-mutations[-index,]
#####按照逗号，将一行拆成多行
library(tidyr)
mutations <-mutations %>% as_tibble() %>% 
  separate_rows(ctDNA...C1D1..Baseline.mutation, sep = ",")
mutations$ctDNA...C1D1..Baseline.mutation<-gsub("\"","",mutations$ctDNA...C1D1..Baseline.mutation)
mutations<-na.omit(mutations)
mutations<-unique(mutations)
####拆分基因和突变
a<-strsplit(mutations$ctDNA...C1D1..Baseline.mutation,split = "\\.")
####提取基因名
mutations$gene<-unlist(lapply(a, function(a) a[1]))
mutations$mutation<-unlist(lapply(a, function(a) a[2]))
genes<-unique(mutations$gene)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)

table(mutations$Subtype.TP0)
mutations$Final.Subtypes<-mutations$Subtype.TP0
mutations$Patient.ID<-paste0("Patient-38650031-",mutations$Patient.ID)
mutations$Gene.Symbol<-mutations$gene
mutations$Final.Subtypes<-gsub("Basal","TNBC",mutations$Final.Subtypes)
mutations$Final.Subtypes<-gsub("Her2","HER2",mutations$Final.Subtypes)
mutations$Final.Subtypes<-gsub("LumA|LumB","HR",mutations$Final.Subtypes)
table(mutations$Final.Subtypes)

subtype_num<-as.data.frame(table(mutations$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"38650031"

write.table(subtype_statics,"38650031/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(mutations,"38650031/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

######29109393
rm(list=ls())
mutations<-read.table("29109393/29109393.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
######只要乳腺癌的血液样本
index1<-grep("ctDNA",mutations$Tumor_Sample_Barcode)
ctDNA_mutations<-mutations[index1,]
index2<-grep("MBC",ctDNA_mutations$Tumor_Sample_Barcode)
MBC_ctDNA_mutations<-ctDNA_mutations[index2,]
MBC_ctDNA_mutations$Tumor_Sample_Barcode<-gsub("\\..*","",MBC_ctDNA_mutations$Tumor_Sample_Barcode)
clinical<-read.table("29109393/Clinical.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
clinical$Subtype<-"HR"
#TNBC
clinical$Subtype[clinical$ER%in%"neg"&clinical$PR%in%"neg"&clinical$HER2%in%"neg"]<-"TNBC"
#HER2
clinical$Subtype[clinical$ER%in%"neg"&clinical$PR%in%"neg"&clinical$HER2%in%"pos"]<-"HER2"
clinical_result<-data.frame(Patient=clinical$Patient,Subtype=clinical$Subtype)
clinical_result<-na.omit(clinical_result)
mutations_result<-merge(MBC_ctDNA_mutations,clinical_result,by.x ="Tumor_Sample_Barcode",by.y = "Patient")
genes<-unique(mutations_result$Hugo_Symbol)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
mutations_result$Final.Subtypes<-mutations_result$Subtype
mutations_result$Patient.ID<-paste0("Patient-29109393-",mutations_result$Tumor_Sample_Barcode)
mutations_result$Gene.Symbol<-mutations_result$Hugo_Symbol
subtype_num<-as.data.frame(table(mutations_result$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"29109393"

###删除掉收集前接受治疗的样本
#table(driver_mutations$Subtype)
write.table(mutations_result,"29109393/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"29109393/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)


######35771551
rm(list=ls())
mutations<-read.table("35771551/35771551.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
######只要TNBC亚型样本
mutations<-mutations[mutations$cohort%in%"TNBC",]
mutations$patientID<-paste0("Patient",mutations$patientID)
genes<-unique(mutations$gene)
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
intersect_gene<-intersect(genes,drivers)
mutations$Final.Subtypes<-mutations$cohort
mutations$Patient.ID<-paste0("Patient-35771551-",mutations$patientID)
mutations$Gene.Symbol<-mutations$gene
subtype_num<-as.data.frame(table(mutations$Final.Subtypes))
gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
subtype_statics<-rbind(subtype_num,gene_num)
subtype_statics$dataset<-"35771551"
write.table(mutations,"35771551/Driver_Mutations_Clinical.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)
write.table(subtype_statics,"35771551/subtype_statics.txt",
            sep = "\t",col.names = T,row.names=F,quote = F)

