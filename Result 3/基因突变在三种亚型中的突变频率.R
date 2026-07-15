rm(list=ls())
mutations<-read.table("G:/BRCA_Transformer/Result6/Biomarker_Tissue/TCGA_mutations.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
PIK3CA_mutations<-mutations[mutations$Hugo_Symbol%in%"PIK3CA",]
PIK3CA_mutation<-c("p.E542K","p.H1047L","p.H1047R","p.N345K","p.E545K")
PIK3CA_mutation_result<-PIK3CA_mutations[PIK3CA_mutations$HGVSp_Short%in%PIK3CA_mutation,]
PIK3CA_mutation_result<-PIK3CA_mutation_result[,c(17,1,5,6,7,12,14,40,9)]
TTN_Region_mutation<-read.table("G:/eMHR/pfam/TTN_Region_mutation.txt",
                                header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
colnames(PIK3CA_mutation_result)<-colnames(TTN_Region_mutation)[1:9]
PIK3CA_mutation_result$chrom<-paste0("chr",PIK3CA_mutation_result$chrom)
table(PIK3CA_mutation_result$effect)

#####后面几个网页没有分类，先随便用网页的一种分类
####后面在图上改一下注释即可
PIK3CA_mutation_result$effect<-gsub("missense_variant","M",PIK3CA_mutation_result$effect)

PIK3CA_result<-data.frame(Name=PIK3CA_mutation_result$Amino_Acid_Change,pos=PIK3CA_mutation_result$start,class=PIK3CA_mutation_result$effect,sample=PIK3CA_mutation_result$Sample_ID)
write.table(PIK3CA_result,"G:/BRCA_Transformer/Result6/ProteinPaint/PIK3CA_result.txt",sep="\t",quote=FALSE)

####AKT1

AKT1_mutations<-mutations[mutations$Hugo_Symbol%in%"AKT1",]
AKT1_mutation<-"p.E17K"
AKT1_mutation_result<-AKT1_mutations[AKT1_mutations$HGVSp_Short%in%AKT1_mutation,]
AKT1_mutation_result<-AKT1_mutation_result[,c(17,1,5,6,7,12,14,40,9)]
colnames(AKT1_mutation_result)<-colnames(TTN_Region_mutation)[1:9]
AKT1_mutation_result$chrom<-paste0("chr",AKT1_mutation_result$chrom)
table(AKT1_mutation_result$effect)

#####后面几个网页没有分类，先随便用网页的一种分类
####后面在图上改一下注释即可
AKT1_mutation_result$effect<-gsub("missense_variant,splice_region_variant","M",AKT1_mutation_result$effect)

AKT1_result<-data.frame(Name=AKT1_mutation_result$Amino_Acid_Change,pos=AKT1_mutation_result$start,class=AKT1_mutation_result$effect,sample=AKT1_mutation_result$Sample_ID)
write.table(AKT1_result,"G:/BRCA_Transformer/Result6/ProteinPaint/AKT1_result.txt",sep="\t",quote=FALSE)


###TP53
TP53_mutations<-mutations[mutations$Hugo_Symbol%in%"TP53",]
TP53_mutation<-c("p.R342*","p.Y163C")
TP53_mutation_result<-TP53_mutations[TP53_mutations$HGVSp_Short%in%TP53_mutation,]
TP53_mutation_result<-TP53_mutation_result[,c(17,1,5,6,7,12,14,40,9)]
colnames(TP53_mutation_result)<-colnames(TTN_Region_mutation)[1:9]
TP53_mutation_result$chrom<-paste0("chr",TP53_mutation_result$chrom)
table(TP53_mutation_result$effect)

#####后面几个网页没有分类，先随便用网页的一种分类
####后面在图上改一下注释即可
TP53_mutation_result$effect<-gsub("missense_variant","M",TP53_mutation_result$effect)
TP53_mutation_result$effect<-gsub("stop_gained","S",TP53_mutation_result$effect)

TP53_result<-data.frame(Name=TP53_mutation_result$Amino_Acid_Change,pos=TP53_mutation_result$start,class=TP53_mutation_result$effect,sample=TP53_mutation_result$Sample_ID)
write.table(TP53_result,"G:/BRCA_Transformer/Result6/ProteinPaint/TP53_result.txt",sep="\t",quote=FALSE,row.names = F)

###ERBB2
ERBB2_mutations<-mutations[mutations$Hugo_Symbol%in%"ERBB2",]
ERBB2_mutation<-"p.V777L"
ERBB2_mutation_result<-ERBB2_mutations[ERBB2_mutations$HGVSp_Short%in%ERBB2_mutation,]
ERBB2_mutation_result<-ERBB2_mutation_result[,c(17,1,5,6,7,12,14,40,9)]
colnames(ERBB2_mutation_result)<-colnames(TTN_Region_mutation)[1:9]
ERBB2_mutation_result$chrom<-paste0("chr",ERBB2_mutation_result$chrom)
table(ERBB2_mutation_result$effect)

#####后面几个网页没有分类，先随便用网页的一种分类
####后面在图上改一下注释即可
ERBB2_mutation_result$effect<-gsub("missense_variant","M",ERBB2_mutation_result$effect)

ERBB2_result<-data.frame(Name=ERBB2_mutation_result$Amino_Acid_Change,pos=ERBB2_mutation_result$start,class=ERBB2_mutation_result$effect,sample=ERBB2_mutation_result$Sample_ID)
write.table(ERBB2_result,"G:/BRCA_Transformer/Result6/ProteinPaint/ERBB2_result.txt",sep="\t",quote=FALSE,row.names = F)
