rm(list = ls())
####MSKCC
MSKCC_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/mutation_result.txt",
                            header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
table(MSKCC_mutations$Subtypes)
index_TNBC<-which(MSKCC_mutations$Subtypes%in%"HR-/HER2-"|MSKCC_mutations$Subtypes%in%"Triple Negative")
index_HER2<-which(MSKCC_mutations$Subtypes%in%"HR-/HER2+")
index_HR<-which(MSKCC_mutations$Subtypes%in%"HR+/HER2_Equivocal"|MSKCC_mutations$Subtypes%in%"HR+/HER2-"|
                  MSKCC_mutations$Subtypes%in%"HR+/HER2_Unknown"|MSKCC_mutations$Subtypes%in%"HR+/HER2+")
index_Unobtainable<-which(MSKCC_mutations$Subtypes%in%"HR-/HER2_Equivocal"|
                          MSKCC_mutations$Subtypes%in%"HR-/HER2_Unknown"|
                          MSKCC_mutations$Subtypes%in%"Unk/ND")
MSKCC_mutations$Subtypes[index_TNBC]<-"TNBC"
MSKCC_mutations$Subtypes[index_HER2]<-"HER2"
MSKCC_mutations$Subtypes[index_HR]<-"HR"
MSKCC_mutations_result<-MSKCC_mutations[-index_Unobtainable,]
index<-which(is.na(MSKCC_mutations_result$Subtypes))
table(MSKCC_mutations_result$Subtypes)
# driver_mutations<-A[A$Gene%in%intersect_gene,]
write.table(MSKCC_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/MSKCC_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)
rm(list = ls())
####TCGA
data_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/TCGA/brca_tcga_pan_can_atlas_2018/data_clinical_patient.txt",
                                  header = T,sep = "\t",stringsAsFactors = F,quote = "")
####获得患者的样本ID
data_clinical_sample<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/TCGA/brca_tcga_pan_can_atlas_2018/data_clinical_sample.txt",
                                 header = T,sep = "\t",stringsAsFactors = F,quote = "")
index1<-match(data_clinical_patient$PATIENT_ID,data_clinical_sample$PATIENT_ID)
data_clinical_patient$sample_ID<-data_clinical_sample$SAMPLE_ID[index1]
table(data_clinical_patient$SUBTYPE)
TCGA_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/TCGA/brca_tcga_pan_can_atlas_2018/data_mutations.txt",
                           header = T,sep = "\t",stringsAsFactors = F,quote = "")
#####只保留有亚型标签的样本
# index3<-which(TCGA_mutations$Tumor_Sample_Barcode%in%clinical_result$sample_ID)
# TCGA_mutations<-TCGA_mutations[index3,]
index<-match(TCGA_mutations$Tumor_Sample_Barcode,data_clinical_patient$sample_ID)
TCGA_mutations$Subtypes<-data_clinical_patient$SUBTYPE[index]
table(TCGA_mutations$Subtypes)
index_TNBC<-which(TCGA_mutations$Subtypes%in%"BRCA_Basal")
index_HER2<-which(TCGA_mutations$Subtypes%in%"BRCA_Her2")
index_HR<-which(TCGA_mutations$Subtypes%in%"BRCA_LumA"|TCGA_mutations$Subtypes%in%"BRCA_LumB")
index_Unobtainable<-which(TCGA_mutations$Subtypes%in%""|
                            TCGA_mutations$Subtypes%in%"BRCA_Normal")
TCGA_mutations$Subtypes[index_TNBC]<-"TNBC"
TCGA_mutations$Subtypes[index_HER2]<-"HER2"
TCGA_mutations$Subtypes[index_HR]<-"HR"
TCGA_mutations_result<-TCGA_mutations[-index_Unobtainable,]
index<-which(is.na(TCGA_mutations_result$Subtypes))

write.table(TCGA_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/TCGA_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)
rm(list = ls())
####METABRIC
METABRIC_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_metabric/data_clinical_patient.txt",
                                  header = T,sep = "\t",stringsAsFactors = F,quote = "")

METABRIC_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_metabric/data_mutations.txt",
                            header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(METABRIC_mutations$Tumor_Sample_Barcode,METABRIC_clinical_patient$PATIENT_ID)
METABRIC_mutations$Subtypes<-METABRIC_clinical_patient$CLAUDIN_SUBTYPE[index]
table(METABRIC_mutations$Subtypes)
index_TNBC<-which(METABRIC_mutations$Subtypes%in%"Basal")
index_HER2<-which(METABRIC_mutations$Subtypes%in%"Her2")
index_HR<-which(METABRIC_mutations$Subtypes%in%"LumA"|METABRIC_mutations$Subtypes%in%"LumB")
index_Unobtainable<-which(METABRIC_mutations$Subtypes%in%""|
                            METABRIC_mutations$Subtypes%in%"claudin-low"|
                            METABRIC_mutations$Subtypes%in%"NC"|
                            METABRIC_mutations$Subtypes%in%"Normal")
METABRIC_mutations$Subtypes[index_TNBC]<-"TNBC"
METABRIC_mutations$Subtypes[index_HER2]<-"HER2"
METABRIC_mutations$Subtypes[index_HR]<-"HR"
METABRIC_mutations_result<-METABRIC_mutations[-index_Unobtainable,]
index<-which(is.na(METABRIC_mutations_result$Subtypes))

write.table(METABRIC_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/METABRIC_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)


rm(list = ls())
####BCCRC
BCCRC_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_bccrc/data_clinical_sample.txt",
                                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
BCCRC_clinical_patient$Subtypes<-NA
BCCRC_clinical_patient$Subtypes[BCCRC_clinical_patient$ER_STATUS%in%"Negative"&
                                  BCCRC_clinical_patient$PR_STATUS%in%"Negative"&
                                  BCCRC_clinical_patient$IHC_HER2%in%"Negative"]<-"TNBC"

BCCRC_clinical_patient$Subtypes[BCCRC_clinical_patient$ER_STATUS%in%"Negative"&
                                  BCCRC_clinical_patient$PR_STATUS%in%"Negative"&
                                  BCCRC_clinical_patient$IHC_HER2%in%"Positive"]<-"HER2"

BCCRC_clinical_patient$Subtypes[BCCRC_clinical_patient$ER_STATUS%in%"Positive"|
                                  BCCRC_clinical_patient$PR_STATUS%in%"Positive"]<-"HR"

table(BCCRC_clinical_patient$Subtypes)

BCCRC_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_bccrc/data_mutations.txt",
                               header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(BCCRC_mutations$Tumor_Sample_Barcode,BCCRC_clinical_patient$PATIENT_ID)
BCCRC_mutations$Subtypes<-BCCRC_clinical_patient$Subtypes[index]
index<-which(is.na(BCCRC_mutations$Subtypes))
BCCRC_mutations_result<-BCCRC_mutations[-index,]
index<-which(is.na(BCCRC_mutations_result$Subtypes))

write.table(BCCRC_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/BCCRC_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)
rm(list = ls())
####BROAD
BROAD_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_broad/data_clinical_patient.txt",
                                   header = T,sep = "\t",stringsAsFactors = F,quote = "")
table(BROAD_clinical_patient$SUBTYPE)
index_TNBC<-which(BROAD_clinical_patient$SUBTYPE%in%"Basal")
index_HER2<-which(BROAD_clinical_patient$SUBTYPE%in%"HER2")
index_HR<-which(BROAD_clinical_patient$SUBTYPE%in% c("Luminal A","Luminal B"))
BROAD_clinical_patient$SUBTYPE[index_TNBC]<-"TNBC"
BROAD_clinical_patient$SUBTYPE[index_HER2]<-"HER2"
BROAD_clinical_patient$SUBTYPE[index_HR]<-"HR"
table(BROAD_clinical_patient$SUBTYPE)
BROAD_clinical_patient<-BROAD_clinical_patient[c(index_TNBC,
                                                 index_HER2,
                                                 index_HR),]
BROAD_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_BROAD/data_mutations.txt",
                            header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(BROAD_mutations$Tumor_Sample_Barcode,BROAD_clinical_patient$PATIENT_ID)
BROAD_mutations$Subtypes<-BROAD_clinical_patient$SUBTYPE[index]
index<-which(is.na(BROAD_mutations$Subtypes))
BROAD_mutations<-BROAD_mutations[-index,]
write.table(BROAD_mutations,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/BROAD_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)


rm(list = ls())
####IGR
IGR_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_igr_2015/data_clinical_sample.txt",
                                   header = T,sep = "\t",stringsAsFactors = F,quote = "")
table(IGR_clinical_patient$IHC_HER2)
index_TNBC<-which(IGR_clinical_patient$IHC_HER2%in%"HR-/HER2-")
index_HER2<-which(IGR_clinical_patient$IHC_HER2%in%"HER2+")
index_HR<-which(IGR_clinical_patient$IHC_HER2%in% "HR+/HER2-")
IGR_clinical_patient$IHC_HER2[index_TNBC]<-"TNBC"
IGR_clinical_patient$IHC_HER2[index_HER2]<-"HER2"
IGR_clinical_patient$IHC_HER2[index_HR]<-"HR"
table(IGR_clinical_patient$IHC_HER2)
IGR_clinical_patient<-IGR_clinical_patient[c(index_TNBC,
                                                 index_HER2,
                                                 index_HR),]
IGR_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_igr_2015/data_mutations.txt",
                            header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(IGR_mutations$Tumor_Sample_Barcode,IGR_clinical_patient$PATIENT_ID)
IGR_mutations$Subtypes<-IGR_clinical_patient$IHC_HER2[index]

index<-which(is.na(IGR_mutations$Subtypes))
IGR_mutations<-IGR_mutations[-index,]
table(IGR_mutations$Subtypes)

write.table(IGR_mutations,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/IGR_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)

rm(list = ls())
####mbcproject
mbcproject_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_mbcproject_2022/data_clinical_patient.txt",
                                 header = T,sep = "\t",stringsAsFactors = F,quote = "")
# mbcproject_clinical_patient1<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_mbcproject_wagle_2017/data_clinical_patient.txt",
#                                         header = T,sep = "\t",stringsAsFactors = F,quote = "")

#length(which(mbcproject_clinical_patient$PATIENT_ID%in%mbcproject_clinical_patient1$PATIENT_ID))

table(mbcproject_clinical_patient$IHC_HER2)
mbcproject_clinical_patient$Subtypes<-NA
mbcproject_clinical_patient$Subtypes[mbcproject_clinical_patient$DX_ER%in%"NEGATIVE"&
                                  mbcproject_clinical_patient$DX_PR%in%"NEGATIVE"&
                                  mbcproject_clinical_patient$DX_HER2OVERALL%in%"NEGATIVE"]<-"TNBC"

mbcproject_clinical_patient$Subtypes[mbcproject_clinical_patient$DX_ER%in%"NEGATIVE"&
                                  mbcproject_clinical_patient$DX_PR%in%"NEGATIVE"&
                                  mbcproject_clinical_patient$DX_HER2OVERALL%in%"POSITIVE"]<-"HER2"

mbcproject_clinical_patient$Subtypes[mbcproject_clinical_patient$DX_ER%in%"POSITIVE"|
                                  mbcproject_clinical_patient$DX_PR%in%"POSITIVE"]<-"HR"

table(mbcproject_clinical_patient$Subtypes)

####获得患者的样本ID
data_clinical_sample<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_mbcproject_2022/data_clinical_sample.txt",
                                 header = T,sep = "\t",stringsAsFactors = F,quote = "")
index1<-match(mbcproject_clinical_patient$PATIENT_ID,data_clinical_sample$PATIENT_ID)
mbcproject_clinical_patient$sample_ID<-data_clinical_sample$SAMPLE_ID[index1]

mbcproject_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_mbcproject_2022/data_mutations.txt",
                          header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(mbcproject_mutations$Tumor_Sample_Barcode,mbcproject_clinical_patient$sample_ID)
mbcproject_mutations$Subtypes<-mbcproject_clinical_patient$Subtypes[index]

index<-which(is.na(mbcproject_mutations$Subtypes))
mbcproject_mutations<-mbcproject_mutations[-index,]
table(mbcproject_mutations$Subtypes)
write.table(mbcproject_mutations,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/mbcproject_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)



rm(list = ls())
####SANGER
SANGER_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_sanger/data_clinical_sample.txt",
                                        header = T,sep = "\t",stringsAsFactors = F,quote = "")
                                        
SANGER_clinical_patient$Subtypes<-NA
SANGER_clinical_patient$Subtypes[SANGER_clinical_patient$ER_STATUS%in%"-ve"&
                                       SANGER_clinical_patient$PR_STATUS%in%"-ve"&
                                       SANGER_clinical_patient$HER2_STATUS%in%"-ve"]<-"TNBC"

SANGER_clinical_patient$Subtypes[SANGER_clinical_patient$ER_STATUS%in%"-ve"&
                                       SANGER_clinical_patient$PR_STATUS%in%"-ve"&
                                       SANGER_clinical_patient$HER2_STATUS%in%"+ve"]<-"HER2"

SANGER_clinical_patient$Subtypes[SANGER_clinical_patient$ER_STATUS%in%"+ve"|
                                       SANGER_clinical_patient$PR_STATUS%in%"+ve"]<-"HR"

table(SANGER_clinical_patient$Subtypes)
SANGER_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_sanger/data_mutations.txt",
                                 header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(SANGER_mutations$Tumor_Sample_Barcode,SANGER_clinical_patient$PATIENT_ID)
SANGER_mutations$Subtypes<-SANGER_clinical_patient$Subtypes[index]
index<-which(is.na(SANGER_mutations$Subtypes))
table(SANGER_mutations$Subtypes)
write.table(SANGER_mutations,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/SANGER_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)

rm(list = ls())
####SMC
SMC_clinical_patient<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_smc_2018/data_clinical_sample.txt",
                                 header = T,sep = "\t",stringsAsFactors = F,quote = "")
table(SMC_clinical_patient$PAM50_SUBTYPE)
index_TNBC<-which(SMC_clinical_patient$PAM50_SUBTYPE%in%"Basal")
index_HER2<-which(SMC_clinical_patient$PAM50_SUBTYPE%in%"Her2")
index_HR<-which(SMC_clinical_patient$PAM50_SUBTYPE%in% c("LuminalA","LuminalB"))
SMC_clinical_patient$PAM50_SUBTYPE[index_TNBC]<-"TNBC"
SMC_clinical_patient$PAM50_SUBTYPE[index_HER2]<-"HER2"
SMC_clinical_patient$PAM50_SUBTYPE[index_HR]<-"HR"
table(SMC_clinical_patient$PAM50_SUBTYPE)
SMC_clinical_patient<-SMC_clinical_patient[c(index_TNBC,
                                             index_HER2,
                                             index_HR),]
SMC_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/brca_SMC_2018/data_mutations.txt",
                          header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
index<-match(SMC_mutations$Tumor_Sample_Barcode,SMC_clinical_patient$PATIENT_ID)
SMC_mutations$Subtypes<-SMC_clinical_patient$PAM50_SUBTYPE[index]

index<-which(is.na(SMC_mutations$Subtypes))
SMC_mutations<-SMC_mutations[-index,]
table(SMC_mutations$Subtypes)

write.table(SMC_mutations,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/SMC_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)
####TNBC
rm(list = ls())
####fuscc
fuscc_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Tissue data/cBioportal/TNBC/brca_fuscc_2020/data_mutations.txt",
                          header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)
fuscc_mutations$Subtypes<-"TNBC"
write.table(fuscc_mutations,"F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/fuscc_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)
