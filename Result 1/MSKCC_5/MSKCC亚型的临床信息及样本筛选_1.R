rm(list = ls())
####获得MSKCC转移性乳腺癌的各亚型
clinical<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/breast_msk_2018/data_clinical_sample.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
#转移的和原发的都要
table(clinical$RECEPTOR_STATUS_PRIMARY)
#index_TNBC<-which(clinical$RECEPTOR_STATUS_PRIMARY %in% "Triple Negative"|clinical$RECEPTOR_STATUS_PRIMARY %in% "HR-/HER2-")
#index_HER2<-which(clinical$RECEPTOR_STATUS_PRIMARY %in% "HR-/HER2+")
#index_HR_HER2<-which(clinical$RECEPTOR_STATUS_PRIMARY %in% "HR+/HER2+")
#index_HR<-which(clinical$RECEPTOR_STATUS_PRIMARY %in% "HR+/HER2-")
###
#clinical$RECEPTOR_STATUS_PRIMARY[index_TNBC]<-"TNBC"
#clinical$RECEPTOR_STATUS_PRIMARY[index_HER2]<-"HER2+"
#clinical$RECEPTOR_STATUS_PRIMARY[index_HR]<-"HR+,HER2-"
#clinical$RECEPTOR_STATUS_PRIMARY[index_HR_HER2]<-"HR+,HER2+"
clinical_result<-clinical
###
#clinical_result<-clinical[c(index_TNBC,index_HER2,index_HR_HER2,index_HR),]
#table(clinical_result$RECEPTOR_STATUS_PRIMARY)
write.table(clinical_result,"F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/clinical_result.txt",
            sep="\t",quote=FALSE,row.names = F)

####筛选突变数据
MSKCC_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/breast_msk_2018/data_mutations.txt",
                            header = T,sep = "\t",stringsAsFactors = F,quote = "")
index<-match(MSKCC_mutations$Tumor_Sample_Barcode,clinical_result$SAMPLE_ID)
MSKCC_mutations$Subtypes<-clinical_result$RECEPTOR_STATUS_PRIMARY[index]

#####只保留有标签的样本
#Patient_IDs<-unique(clinical_result$SAMPLE_ID)
#MSKCC_mutations<-MSKCC_mutations[MSKCC_mutations$Tumor_Sample_Barcode%in%Patient_IDs,]
####删除非同义突变
table(MSKCC_mutations$Consequence)
index<-which(MSKCC_mutations$Consequence%in%"synonymous_variant")
MSKCC_mutations<-MSKCC_mutations[-index,]
write.table(MSKCC_mutations,"F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/mutation_result.txt",
            sep="\t",quote=FALSE,row.names = F)
