rm(list = ls())
library(dplyr)
library(tidyr)
library(tibble)
library(dnet)
library(igraph)
library(NMF)
setwd("G:/BRCA_Transformer/Result4/Tissue Training data")
Tissue_data<-list.files(pattern = ".txt")
i=1
Tissue_files<-NULL
for (i in 1:length(Tissue_data)) {
  file1<-read.table(Tissue_data[i],
                    header = T,sep = "\t",stringsAsFactors = F,quote = "")
  file1<-data.frame(Hugo_Symbol=file1$Hugo_Symbol,
                    Tumor_Sample_Barcode=file1$Tumor_Sample_Barcode,
                    Subtypes=file1$Subtypes)
  print(length(unique(file1$Tumor_Sample_Barcode))) 
  
  Tissue_files<-rbind(Tissue_files,file1)
  
}
print(length(unique(Tissue_files$Tumor_Sample_Barcode))) 

table(Tissue_files$Subtypes)
Tissue_mutation_result<-data.frame(Tumor_Sample_Barcode=Tissue_files$Tumor_Sample_Barcode,
                                  Hugo_Symbol=Tissue_files$Hugo_Symbol)
####赋予患者亚型信息
Tissue_Patients_subtype<-unique(data.frame(Tumor_Sample_Barcode=Tissue_files$Tumor_Sample_Barcode,
                                          Subtypes=Tissue_files$Subtypes))

table(Tissue_Patients_subtype$Subtypes)
####突变0 1矩阵
Tissue_mutations_long<-Tissue_mutation_result %>% group_by_all() %>% count
###获得基因在样本中发生突变数量的矩阵（不是0和1）
mutation_result_wide<-spread(Tissue_mutations_long, Tumor_Sample_Barcode, n)
mutation_result_wide[is.na(mutation_result_wide)]<-0
mutation_result_wide<-as.data.frame(mutation_result_wide)
mutation_result_wide<-column_to_rownames(mutation_result_wide, "Hugo_Symbol") 
####先用这个版本试一下
load("G:/BRCA_Transformer/Result4/Generating smooth matrix/string0.7.rda")

#用网络中的所有基因试一下
string0.7<-as.matrix(x1[,c(1,2)])
network<-graph_from_edgelist(string0.7,directed = FALSE)
network_node<-names(V(network))

#matrix<-matrix(0,ncol = ncol(mutation_result_wide),nrow = length(network_node))
#ppseed<-mutation_result_wide
i=1
smooth_matrix<-NULL
for(i in 1:ncol(mutation_result_wide)){
  aSeeds<-mutation_result_wide[,i]
  setSeeds<-data.frame(aSeeds)
  rownames(setSeeds)<-rownames(mutation_result_wide)
  suppressMessages(PTmatrix<-as.matrix(dRWR(g=network,normalise = "laplacian",setSeeds = setSeeds,restart = 0.7,parallel = FALSE)))
  smooth_matrix<-cbind(smooth_matrix,PTmatrix)
}
rownames(smooth_matrix)<-network_node
colnames(smooth_matrix)<-colnames(mutation_result_wide)
matrix<-as.data.frame(smooth_matrix)
write.table(matrix,
            "G:/BRCA_Transformer/Result4/Generating smooth matrix/Tissue_PPI_smoothmatrix.txt",sep="\t",quote=FALSE)
matrix<-read.table("G:/BRCA_Transformer/Result4/Generating smooth matrix/Tissue_PPI_smoothmatrix.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)

PPI<-x1[,c(1,2)]
drivers<-read.table("G:/BRCA_Transformer/Result2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
PPI_dirctly<-PPI[PPI$protein1%in%drivers|PPI$protein2%in%drivers,] 
####2550个与25个基因直接相连的PPI基因
feature_gene<-unique(c(PPI_dirctly$protein1,PPI_dirctly$protein2))
#######最后使用的是特征矩阵
feature_matrix<-matrix[rownames(matrix)%in%feature_gene,]
feature_matrix<-scale(feature_matrix)
dim(feature_matrix)
feature_matrix[is.na(feature_matrix)]<-0
feature_matrix <- feature_matrix[,colSums(feature_matrix == 0) == 0]
dim(feature_matrix)
###ctDNA 特征矩阵
ctDNA_feature_matrix<-read.table("G:/BRCA_Transformer/Result5/20250704/trans_ctDNA_smoothmatrix_featuregene.txt",
                                 header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
feature_gene<-ctDNA_feature_matrix$Symbol
#######最后使用的是特征矩阵
feature_matrix<-feature_matrix[rownames(feature_matrix)%in%feature_gene,]
colnames(feature_matrix)<-gsub("\\.","-",colnames(feature_matrix))
write.table(feature_matrix,"G:/BRCA_Transformer/Result5/WGCNA_result/tissue_feature_matrix.txt",sep="\t",
            quote=FALSE)
Tissue_Patients_subtype<-Tissue_Patients_subtype[Tissue_Patients_subtype$Tumor_Sample_Barcode%in%colnames(feature_matrix),]
write.table(Tissue_Patients_subtype,"G:/BRCA_Transformer/Result5/WGCNA_result/Tissue_Patients_subtype.txt",sep="\t",
            quote=FALSE,row.names = F)
