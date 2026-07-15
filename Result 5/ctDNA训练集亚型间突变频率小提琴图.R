rm(list = ls())
#计算所有基因在不同亚型的所有样本中发生突变的可能性
mutations<-read.table("G:/BRCA_Transformer/Result4/ctDNA Training data/Training_mutations.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")
# ####筛选最终平滑矩阵使用的样本
Patients_subtype<-read.table("G:/BRCA_Transformer/Result4/Generating smooth matrix/ctDNA_Patients_subtype.txt",
                       header = T,sep = "\t",stringsAsFactors = F,quote = "")
mutations<-mutations[mutations$Patient_ID_code%in%Patients_subtype$Patient_ID_code,]
subtypes<-names(table(mutations$phenotype))
#####一个样本的突变只计数一次
###每个亚型有多少个driver genes发生突变
i=1
frequency_all<-NULL
for (i in 1:length(subtypes)) {
  mutations_subtypes<-mutations[mutations$phenotype%in%subtypes[i],]
  frequency_subtypes<-aggregate(mutations_subtypes$Patient_ID_code,by=list(mutations_subtypes$Hugo_Symbol),length)
  colnames(frequency_subtypes)<-c("gene","nMutations")
  #samplenum<-nrow(mutations_subtypes)
  samplenum<-nrow(mutations_subtypes)
  frequency_subtypes$frequency<-frequency_subtypes$nMutations/samplenum
  frequency_subtypes$subtypes<-subtypes[i]
  frequency_all<-rbind(frequency_all,frequency_subtypes)
}
frequency_all$frequency<-frequency_all$frequency*100
#names(gene_number_result)<-subtypes
library(ggpubr)
my_compare<-list(c("HER2","HR"),
                 c("HER2","TNBC"),
                 c("HR","TNBC")
)
# ######所有基因突变数量分别比较
# p<-ggplot(frequency_all, aes(x=subtypes, y=nMutations,color=subtypes))+geom_violin(linewidth=1)+
#   scale_color_brewer(palette="Dark2")+
#   stat_summary(fun=mean, geom="point", size=3,color="black")+
#   theme_bw()+xlab("")+
#   stat_compare_means()+
#   stat_compare_means(comparisons=my_compare,method = "wilcox.test",
#                      #label = "p.signif"
#                      )
# p
# ggsave("F:/ctDNA_BC_subtypes/data/result4/all_mutations_nMut.pdf",p,height = 6,width = 6)
# #p

# ######所有基因突变频率分别比较
# p<-ggplot(frequency_all, aes(x=subtypes, y=frequency,color=subtypes))+geom_violin(linewidth=1)+
#   scale_color_brewer(palette="Dark2")+
#   stat_summary(fun=mean, geom="point", size=3,color="black")+
#   theme_bw()+xlab("")+
#   stat_compare_means()+
#   stat_compare_means(comparisons=my_compare,method = "wilcox.test",
#                     # label = "p.signif"
#                     )
# p
#ggsave("F:/ctDNA_BC_subtypes/data/result4/all_mutations_frequency.pdf",p,height = 6,width = 6)
# #####driver gene
pathway_genes<-read.table("G:/BRCA_Transformer/Result2/KEGG/breast_cancer_genes.txt",
                          header = T,sep = "\t",stringsAsFactors = F,quote = "")
pathway_genes<-pathway_genes$Genes
frequency_driver<-frequency_all[frequency_all$gene%in%pathway_genes,]
# 
 p<-ggplot(frequency_driver, aes(x=subtypes, y=nMutations,color=subtypes))+geom_violin(linewidth=1)+
   scale_color_brewer(palette="Dark2")+
  stat_summary(fun=mean, geom="point", size=3,color="black")+
   theme_bw()+xlab("")+
   stat_compare_means()+
   stat_compare_means(comparisons=my_compare,method = "wilcox.test")
 p
 ggsave("G:/BRCA_Transformer/Result3/driver_mutations_nMut.pdf",p,height = 5.5,width = 6)
# 
# ######所有基因突变频率分别比较
 p<-ggplot(frequency_driver, aes(x=subtypes, y=frequency,color=subtypes))+geom_violin(linewidth=1)+
   scale_color_brewer(palette="Dark2")+
   stat_summary(fun=mean, geom="point", size=3,color="black")+
  theme_bw()+xlab("")+
   stat_compare_means()+
   stat_compare_means(comparisons=my_compare,method = "wilcox.test",
                     # label = "p.signif"
                     )
 p
 ggsave("G:/BRCA_Transformer/Result3/driver_mutations_frequency.pdf",p,height = 5.5,width = 6)

