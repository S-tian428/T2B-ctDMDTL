rm(list=ls())
drivers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
setwd("F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/")
files<-list.files(pattern = ".txt")
i=1
Tissue_subtype_statics<-NULL
for (i in 1:length(files)) {
  Tissue_file<-read.table(files[i],
                            header = T,sep = "\t", quote = "",stringsAsFactors=FALSE)
  subtype_num<-as.data.frame(table(Tissue_file$Subtypes))
  genes<-unique(Tissue_file$Hugo_Symbol)
  intersect_gene<-intersect(genes,drivers)
  # driver_mutations<-A[A$Gene%in%intersect_gene,]
  gene_num<-data.frame(Var1="driver",Freq=length(intersect_gene))
  subtype_statics<-rbind(subtype_num,gene_num)
  Tissue_name<-gsub("_.*","",files[i])
  subtype_statics$dataset<-Tissue_name
  Tissue_subtype_statics<-rbind(Tissue_subtype_statics,subtype_statics)
}
###绘制条形图
library(ggplot2)
colnames(Tissue_subtype_statics)
files_statics<-Tissue_subtype_statics
files_statics$dataset<-as.factor(files_statics$dataset)
inder_driver<-which(files_statics$Var1%in%"driver")
driver_statics<-files_statics[inder_driver,]
subtype_statics<-files_statics[-inder_driver,]
# 配色
col.palette <- setNames(c("#6a51a3", "#ffc556", "#b0d45d"), 
                        c("TNBC", "HER2", "HR"))
p<-ggplot(data = subtype_statics,aes(x=dataset,y=Freq,fill=Var1, label = Freq))+
  geom_bar(stat = "identity",
           position = "stack")+ 
  geom_text(
             size = 4, position = position_stack(vjust = 0.5))+
  xlab("") + ylab("Number of mutation record")  + 
  scale_fill_manual(values = col.palette)+theme_bw()
p
ggsave("F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/subtype_statics.pdf",p,width =8,height = 6 )



####普通条形图
g <- ggplot(driver_statics, aes(dataset,Freq, label = Freq))+ 
  geom_col(fill="#4c9568") +
  geom_text(
    size = 4, position = position_stack(vjust = 0.5))+
  xlab("") + 
  theme_bw() + ylab("Driver number")
g
ggsave("F:/ctDNA_BC_subtypes/data/reslut3/Tissue Testing data/Driver_statics.pdf",g,width =8,height = 6 )
