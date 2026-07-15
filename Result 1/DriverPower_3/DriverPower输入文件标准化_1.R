rm(list=ls())

mutation<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/data/ctDNA_mutation.txt",
                               header=T,sep = "\t", stringsAsFactors=FALSE)
  mutation$Chromosome<-paste("chr",mutation$Chromosome,sep = "")
  ###按染色体排序
  mutation$Chromosome<-mutation$Chromosome[order(mutation$Chromosome)]
  mutation$Patient_ID_code<-paste("Patient",mutation$Patient_ID_code,sep = "")
  
  #mutation$Patient_ID_code<-as.character(mutation$Patient_ID_code)
  mutation<-data.frame(mutation$Chromosome,mutation$Start_Position,mutation$End_Position,mutation$Reference_Allele,mutation$Tumor_Seq_Allele2,mutation$Patient_ID_code)
  colnames(mutation)<-c("#chr","start","end","ref","alt","id")
   
  write.table(mutation,"F:/ctDNA_BC_subtypes/data/reslut1/driverpower/Input_mutations/driverpower_input.tsv", sep="\t",row.names = F,quote = F)

  




