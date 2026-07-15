rm(list=ls())
mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/ctDNA_mutations.txt",
                      header = T,sep="\t",stringsAsFactors=FALSE,quote = "") 
mutations$Chromosome<-paste("chr",mutations$Chromosome,sep = "")
###每个样本按染色体排序
###按染色体排序
mutations$Chromosome<-mutations$Chromosome[order(mutations$Chromosome)]
mutations$Patient_ID_code<-paste("Patient",mutations$Patient_ID_code,sep = "")

#mutation$Patient_ID_code<-as.character(mutation$Patient_ID_code)
mutations<-data.frame(mutations$Chromosome,mutations$Start_Position,
                      mutations$End_Position,mutations$Reference_Allele,
                      mutations$Alt_Allele,mutations$Tumor_Sample_Barcode)
colnames(mutations)<-c("#chr","start","end","ref","alt","id")




mutation_ls<-split(mutations,mutations$Tumor_Sample_Barcode)

# mutation_file<-mutation_ls$`P-0000004-T01-IM3`
# sample_chr_fun<-function(mutation_file){
#   mutation_file$Chromosome<-mutation_file$Chromosome[order(mutation_file$Chromosome)]
#   return(mutation_file)  
#     }
#     
# Sample_chr_result<-lapply(mutation_ls,sample_chr_fun)
# element_file_result<-do.call(rbind.data.frame,Sample_chr_result)
# #mutations$Patient_ID_code<-as.character(mutations$Patient_ID_code)
# mutations<-data.frame(element_file_result$Chromosome,element_file_result$Start_Position,element_file_result$End_Position,element_file_result$Reference_Allele,element_file_result$Alt_Allele,element_file_result$Tumor_Sample_Barcode)
# colnames(mutations)<-c("#chr","start","end","ref","alt","id")

write.table(mutations,"F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/driverpower/Input_mutations/MSKCC_driverpower_input.tsv", sep="\t",row.names = F,quote = F)






