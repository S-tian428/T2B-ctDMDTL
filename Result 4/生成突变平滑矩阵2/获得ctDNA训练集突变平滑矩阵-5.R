rm(list = ls())
library(dplyr)
library(tidyr)
library(tibble)
####随机游走所需要的R包
library(dnet)
#install.packages("igraph")
#PPI网络预处理需要的R包
#最新版本（老版本下载不了）
library(igraph)
###非负矩阵分解
library(NMF)
####获得三个亚型的驱动基因在样本中的突变
mutations<-read.table("G:/BRCA_Transformer/Result4/ctDNA Training data/Training_mutations.txt",
                      header = T,sep = "\t",stringsAsFactors = F,quote = "")

unique(mutations$Hugo_Symbol)
Patients_subtype<-unique(mutations[,c(1,3)])
table(Patients_subtype$phenotype)

mutation_result<-mutations[,1:2]
#####统计每个基因在样本中发生突变的个数
mutation_result_long<-mutation_result %>% group_by_all() %>% count
#colnames(mutation_result_long)
#class(mutation_result_long)
###获得基因在样本中发生突变数量的矩阵（不是0和1）
mutation_result_wide<-spread(mutation_result_long, Patient_ID_code, n)
mutation_result_wide[is.na(mutation_result_wide)]<-0
mutation_result_wide<-as.data.frame(mutation_result_wide)
mutation_result_wide<-column_to_rownames(mutation_result_wide, "Hugo_Symbol") 
###生成平滑矩阵之前是没有全为0的列的
#删除值全为0的行
#a <- mutation_result_wide[rowSums(mutation_result_wide != 0) > 0, ]
#删除值全为0的列
#a <- a[,colSums(a != 0) > 0 ]
####先用这个版本试一下
load("G:/BRCA_Transformer/Result4/Generating smooth matrix/string0.7.rda")
string0.7<-as.matrix(x1[,c(1,2)])
network<-graph_from_edgelist(string0.7,directed = FALSE)
network_node<-names(V(network))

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
            "G:/BRCA_Transformer/Result4/Generating smooth matrix/PPI_smoothmatrix.txt",sep="\t",quote=FALSE)

####提取25个driver基因及与其直接相连的PPI节点
#用网络中的所有基因试一下
PPI<-x1[,c(1,2)]
drivers<-read.table("G:/BRCA_Transformer/result2/KEGG/breast_cancer_genes.txt",
                    header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
drivers<-drivers$Genes
PPI_dirctly<-PPI[PPI$protein1%in%drivers|PPI$protein2%in%drivers,] 
####2550个与25个基因直接相连的PPI基因
feature_gene<-unique(c(PPI_dirctly$protein1,PPI_dirctly$protein2))
#######最后使用的是特征矩阵
feature_matrix<-matrix[rownames(matrix)%in%feature_gene,]
feature_matrix<-t(feature_matrix)
feature_matrix <-feature_matrix[rowSums(feature_matrix != 0) > 0, ]
dim(feature_matrix)
write.table(feature_matrix,
            "G:/BRCA_Transformer/Result4/Generating smooth matrix/ctDNA_feature_smoothmatrix.txt",sep="\t",quote=FALSE)

Patients_subtype<-Patients_subtype[Patients_subtype$Patient_ID_code%in%rownames(feature_matrix),]
table(Patients_subtype$phenotype)
write.table(Patients_subtype,"G:/BRCA_Transformer/Result4/Generating smooth matrix/ctDNA_Patients_subtype.txt",sep="\t",
            quote=FALSE,row.names = F)
#feature_matrix<-read.table("G:/BRCA_Transformer/Result4/Generating smooth matrix/ctDNA_feature_smoothmatrix.txt",
#                          header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
feature_matrix<-t(feature_matrix)
is.na(feature_matrix)
write.table(feature_matrix,
            "G:/BRCA_Transformer/Result4/Generating smooth matrix/ctDNA_feature_smoothmatrix.txt",sep="\t",quote=FALSE)
