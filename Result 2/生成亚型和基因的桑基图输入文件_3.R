rm(list=ls())
##富集到乳腺癌通路中的基因（从网页中复制过来的）
BC_genes<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                        header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
BC_genes<-BC_genes$Genes
##每个基因家族对应的亚型
Family_Subtypes<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/Family_Subtypes.txt",
                     header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
####每个基因家族涵盖的gene
Family_genes<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/Family_genes.txt",
                             header=T,sep = "\t", quote = "",stringsAsFactors=FALSE)

####删除基因列前后的空格
Family_genes$Gene.name<-trimws(Family_genes$Gene.name)
Family_genes<-unique(Family_genes)
Family_genes<-Family_genes[Family_genes$Gene.name%in%BC_genes,]
###为每种家族基因附上颜色
Family_color<-data.frame(Gene.family=unique(Family_genes$Gene.family),Color = c("#b0d45d","#7fb961","#4c9568","#356d67","#42465c","#5066a1",
             "#76afda","#abddff","#dcf2ff","#fddbc8","#ffe788","#ffc556",
             "#e8743c","#f06152","#b20000","#eb998b","#a14462","#D8D155",
             "#9e6c69","#6a51a3","#562e3c"))

Family_genes_color<-merge(Family_genes,Family_color, by="Gene.family")

result<-merge(Family_Subtypes,Family_genes_color, by="Gene.family")

result$Gene.family<-paste("family",result$Gene.family,sep = ".")

result$subtypes.family<-paste(result$Subtypes,result$Gene.family,sep = " [1] ")
result$family.gene<-paste(result$Gene.family,result$Gene.name,sep = " [1] ")
result$subtypes.family.color<-paste(result$subtypes.family,result$Color,sep = " ")
result$family.gene.color<-paste(result$family.gene,result$Color,sep = " ")

result$family.color<-paste(result$Gene.family,result$Color,sep = " ")
result$family.color<-paste(":",result$family.color,sep = "")

result$gene.color<-paste(result$Gene.name,"#FFFFE0",sep = " ")
result$gene.color<-paste(":",result$gene.color,sep = "")

result$subtypes.color<-paste(result$Subtypes,"#FFFFE0",sep = " ")
result$subtypes.color<-paste(":",result$subtypes.color,sep = "")


#result$family.gene.color<-paste(":",result$family.gene.color,sep = "")
write.table(result,"F:/ctDNA_BC_subtypes/data/reslut2/KEGG/Sankey_input.txt",sep="\t",quote=FALSE,row.names = F)


