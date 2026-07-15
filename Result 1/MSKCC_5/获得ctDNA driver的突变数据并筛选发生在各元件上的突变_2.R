rm(list = ls())
####组织突变
MSKCC_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/mutation_result.txt",
                           header = T,sep = "\t",stringsAsFactors = F,quote = "")
###获得ctDNA drivers
ctDNA_drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/ctDNA_driver.txt",
                            header = T,sep = "\t",stringsAsFactors = F,quote = "")
ctDNA_drivers<-ctDNA_drivers$x
MSKCC_mutations_result<-MSKCC_mutations[MSKCC_mutations$Hugo_Symbol%in%ctDNA_drivers,]
MSKCC_mutations_result<-data.frame(Hugo_Symbol=MSKCC_mutations_result$Hugo_Symbol,
                                   Chromosome=MSKCC_mutations_result$Chromosome,
                                   Start_Position=MSKCC_mutations_result$Start_Position,
                                   End_Position=MSKCC_mutations_result$End_Position,
                                   Variant_Classification=MSKCC_mutations_result$Variant_Classification,
                                   Variant_Type=MSKCC_mutations_result$Variant_Type,
                                   Reference_Allele=MSKCC_mutations_result$Reference_Allele,
                                   Alt_Allele=MSKCC_mutations_result$Tumor_Seq_Allele2,
                                   Tumor_Sample_Barcode=MSKCC_mutations_result$Tumor_Sample_Barcode,
                                   HGVSc=MSKCC_mutations_result$HGVSc,
                                   HGVSp=MSKCC_mutations_result$HGVSp,
                                   HGVSp_Short=MSKCC_mutations_result$HGVSp_Short,
                                   Transcript_ID=MSKCC_mutations_result$Transcript_ID,
                                   RefSeq=MSKCC_mutations_result$RefSeq,
                                   Protein_position=MSKCC_mutations_result$Protein_position,
                                   Codons=MSKCC_mutations_result$Codons,
                                   Subtypes=MSKCC_mutations_result$Subtypes)

write.table(MSKCC_mutations_result,"F:/ctDNA_BC_subtypes/data/reslut1/MSKCC/driver/ctDNA_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)

###注释到基因组元件（GRCh37）
#####针对每一个突变文件，匹配5种元件
setwd("F:/ctDNA_post/driverpover_element/element_hg19/")
element_files<-list.files()
element<-gsub("_hg19.bed","",element_files)
#获得三种亚型突变文件
#定义突变位点与元件位置匹配的Function
element_file_fun<-function(mutation_file){
  element_file_index<-which(element_file$gene%in%mutation_file$Hugo_Symbol[1])
  if(length(element_file_index)>0){
    element_file_index1<-which(mutation_file$Start_Position>=element_file$start[element_file_index] &
                                 mutation_file$End_Position<=element_file$end[element_file_index] )
    if(length(element_file_index1)>0){
      element_file_mut<-mutation_file[element_file_index1,]
      ElementLength<-element_file$end[element_file_index]-element_file$start[element_file_index]+1
      ElementStart<-element_file$start[element_file_index]
      ElementEnd<-element_file$end[element_file_index]
      element_file_mut<-data.frame(ElementStart,ElementEnd,ElementLength,element_file_mut)
      return(element_file_mut)  
    }
    
  }
}
####读取用户输入的突变数据
###格式一定要严格要求统一
#按基因名将文件分成多个list
mutation_ls<-split(MSKCC_mutations_result,MSKCC_mutations_result$Hugo_Symbol)
#####与每个元件进行匹配
i=1
for (i in 1:length(element_files)) {
  element_file<-read.table(element_files[i],
                           header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  #元件文件中基因有重复，
  #我们取最小值和最大值作为该基因对应元件的最小值和最大值
  gene_start<-aggregate(element_file$START,by=list(element_file$GENE),min)
  gene_end<-aggregate(element_file$END,by=list(element_file$GENE),max)
  #由于后面匹配用不到chr,所以只合并基因名和起始终止位点
  element_file<-cbind(gene_start,gene_end$x)
  colnames(element_file)<-c("gene","start","end")
  ###这句测试用的，可以删除
  # mutation_file<-as.data.frame(mutation_ls[1])
  #colnames(mutation_file)<-colnames(cfDNA_mutation)
  element_file_result<-lapply(mutation_ls,element_file_fun)
  ####删除掉列表中的空值项
  m<-element_file_result[vapply(element_file_result, Negate(is.null), NA)]
  ##筛选突变数>3的基因
  element_file_ls_row<-lapply(m,nrow)
  index1<-which(element_file_ls_row>=4)
  element_file<-m[index1]
  element_file_result<-do.call(rbind.data.frame,element_file)
  write.table(element_file_result,paste("F:/ctDNA_post/tissue data/MSKCC/driver/geMERlb/element_files/",element[i],"_length.txt",sep = ""),
              sep="\t",quote=FALSE,row.names = F)
  
}

