rm(list = ls())
library(ComplexHeatmap)
####首先获得driver基因的所有突变
#计算所有基因在不同亚型的所有样本中发生突变的可能性
mutations<-read.table("G:/BRCA_Transformer/Result3/ctDNA Training data/Training_mutations.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
#mutations<-unique(mutations)
####筛选最终平滑矩阵使用的样本
Patients_subtype<-read.table("G:/BRCA_Transformer/Result3/Generating smooth matrix/ctDNA_Patients_subtype.txt",
                             header = T,sep = "\t",stringsAsFactors = F,quote = "")
mutations<-mutations[mutations$Patient_ID_code%in%Patients_subtype$Patient_ID_code,]

driver_gene<-read.table("G:/BRCA_Transformer/Result2/KEGG/breast_cancer_genes.txt",
                        header = T,sep = "\t",stringsAsFactors = F,quote = "")
driver_gene<-driver_gene$Genes
#####最终的driver genes对应的突变
mutation_result<-mutations[mutations$Hugo_Symbol%in%driver_gene,]
mutation_result<-unique(mutation_result)
nHR<-length(mutation_result$Patient_ID_code[mutation_result$phenotype%in%"HR"])
nHER<-length(mutation_result$Patient_ID_code[mutation_result$phenotype%in%"HER2"])
nTNBC<-length(mutation_result$Patient_ID_code[mutation_result$phenotype%in%"TNBC"])

frequency_subtypes<-aggregate(mutation_result$Patient_ID_code,by=list(mutation_result$Hugo_Symbol,mutation_result$phenotype),length)
colnames(frequency_subtypes)<-c("gene","subtype","nMutations")
frequency_subtypes$nsample<-NA
frequency_subtypes$nsample[frequency_subtypes$subtype%in%"HR"]<-nHR
frequency_subtypes$nsample[frequency_subtypes$subtype%in%"HER2"]<-nHER
frequency_subtypes$nsample[frequency_subtypes$subtype%in%"TNBC"]<-nTNBC
frequency_subtypes$nwild<-frequency_subtypes$nsample-frequency_subtypes$nMutations

#25个关键基因Fisher精确检验
k=21
gene_result<-NULL
for (k in 1:length(driver_gene)) {
  gene<-driver_gene[k]
  gene_mutation<-frequency_subtypes[frequency_subtypes$gene%in%gene,]
  gene_mutation_number<-gene_mutation[,c(3,5)]
  rownames(gene_mutation_number)<-gene_mutation$subtype
  if(nrow(gene_mutation_number)>1){
    ###Fisher精确检验两两比较组间差异
    #RVAideMemoireR包中的函数可以输入3*2矩阵，并两两比较
    gene_mutation_number<-as.matrix(gene_mutation_number)
    #install.packages("RVAideMemoire")
    library(RVAideMemoire)
    fisher_test<-fisher.test(gene_mutation_number)
    print(paste(gene,fisher_test$p.value,sep = ":"))
    if(fisher_test$p.value<0.05){
      fisher_multcomp<-fisher.multcomp(gene_mutation_number)
      fisher_multcomp_p<-fisher_multcomp$p.value
       write.table(fisher_multcomp_p,paste("G:/BRCA_Transformer/Result3/nMut_Fisher/",gene,"_fisher_p.txt",sep=""),sep="\t",quote=FALSE)
    gene_result<-c(gene_result,gene)
    }
     }
 
}
colnames(frequency_subtypes)
frequency_subtypes$frequency<-frequency_subtypes$nMutations/frequency_subtypes$nsample*100
frequency_subtypes_gene<-frequency_subtypes[frequency_subtypes$gene%in%gene_result,]
library(ggplot2)
library(ggsci)
#install.packages("ggsci")
  p<-ggplot(frequency_subtypes_gene,aes(x = subtype,y = nMutations))+
    geom_bar(stat = 'identity',aes(fill = subtype),position = position_dodge(0.9)) +#使柱子并排放置
    facet_wrap(. ~ gene,scales = 'free')+
    theme_bw()+ scale_fill_npg()+ theme (axis.title.x = element_blank ())
  p
  ggsave("G:/BRCA_Transformer/Result3/nMut_Fisher_barplot.pdf",p,height = 6,width = 9)
  
  # p<-p+theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
  # p
  
  
  

