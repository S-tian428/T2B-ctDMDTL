options(stringsAsFactors = FALSE)
###清空环境
rm(list=ls())
Feature_matrix<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Filter_smoothmatrix/Feature_smoothmatrix.txt",header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
colnames(Feature_matrix)<-gsub("\\.","-",colnames(Feature_matrix))
Patients_subtype<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/Filter_smoothmatrix/Patients_subtype.txt",header = T,sep="\t",stringsAsFactors=FALSE,quote = "")
HER2_sample<-Patients_subtype$Patient_ID_code[Patients_subtype$phenotype%in%"HER2"]
HR_sample<-Patients_subtype$Patient_ID_code[Patients_subtype$phenotype%in%"HR"]
TNBC_sample<-Patients_subtype$Patient_ID_code[Patients_subtype$phenotype%in%"TNBC"]
########分别提取三种亚型矩阵并生成随机矩阵
HER2_matrix<-Feature_matrix[,HER2_sample]
library(stats)
# 对数据进行PCA降维
HER2_pca_result <- prcomp(HER2_matrix, center = TRUE, scale. = TRUE)
# 查看主成分的方差比例
summary(HER2_pca_result)
#####选择主要主成分
####选择前几个主成分，
##使得这些主成分的累积方差解释比例大于或等于95%。
# 查看每个主成分的方差比例
explained_variance <- summary(HER2_pca_result)$importance[2,]
cum_variance <- cumsum(explained_variance)

# 选择累积方差比例超过99%的主成分数
num_components <- which(cum_variance >= 0.99)[1]
#cat("选择的主成分数:", num_components, "\n")
##在主成分空间中生成新样本
###生成新的样本可以通过对主成分得分进行扰动或重新采样。
##例如，使用正态分布在主成分空间中生成新的样本。
# 提取前 num_components 个主成分
pca_scores <- HER2_pca_result$x[, 1:num_components]
# 使用更小的标准差生成主成分得分
noise_sd <- 0.1  # 降低噪声的标准差
new_pca_scores <- pca_scores + noise_sd * matrix(rnorm(nrow(pca_scores) * num_components), nrow = nrow(pca_scores), ncol = num_components)
set.seed(123)  # 设置随机种子确保可复现
# 在主成分空间中生成新样本（可以使用正态分布生成）
#new_pca_scores <- matrix(rnorm(nrow(pca_scores) * num_components), nrow = nrow(pca_scores), ncol = num_components)
# 通过新主成分得分重建数据
HER2_new_data <- new_pca_scores %*% t(HER2_pca_result$rotation[, 1:num_components]) + HER2_pca_result$center
# 计算原始数据与新数据的皮尔逊相关系数
# 计算原始数据与新数据的皮尔逊相关系数
similarity <- cor(HER2_matrix, HER2_new_data)
similarity<-as.data.frame(similarity)
similarity$Patients<-rownames(similarity)
##宽数据变长数据
library(tidyr)
HER2_long <- gather(similarity, key = "sample", value = "pearson",-`Patients`)
index<-which(HER2_long$Patients==HER2_long$sample)
HER2_long<-HER2_long[index,]
HER2_long<-HER2_long[HER2_long$pearson>0.95,]
HER2_matrix<-HER2_new_data[,HER2_long$Patients]
dim(HER2_matrix)
min(HER2_long$pearson)
###HR
########分别提取三种亚型矩阵并生成随机矩阵
HR_matrix<-Feature_matrix[,HR_sample]
library(stats)
# 对数据进行PCA降维
HR_pca_result <- prcomp(HR_matrix, center = TRUE, scale. = TRUE)
# 查看主成分的方差比例
#####选择主要主成分
####选择前几个主成分，
##使得这些主成分的累积方差解释比例大于或等于95%。
# 查看每个主成分的方差比例
explained_variance <- summary(HR_pca_result)$importance[2,]
cum_variance <- cumsum(explained_variance)

# 选择累积方差比例超过99%的主成分数
num_components <- which(cum_variance >= 0.99)[1]
#cat("选择的主成分数:", num_components, "\n")
##在主成分空间中生成新样本
###生成新的样本可以通过对主成分得分进行扰动或重新采样。
##例如，使用正态分布在主成分空间中生成新的样本。
# 提取前 num_components 个主成分
pca_scores <- HR_pca_result$x[, 1:num_components]
# 使用更小的标准差生成主成分得分
noise_sd <- 0.1  # 降低噪声的标准差
new_pca_scores <- pca_scores + noise_sd * matrix(rnorm(nrow(pca_scores) * num_components), nrow = nrow(pca_scores), ncol = num_components)
set.seed(123)  # 设置随机种子确保可复现
# 在主成分空间中生成新样本（可以使用正态分布生成）
#new_pca_scores <- matrix(rnorm(nrow(pca_scores) * num_components), nrow = nrow(pca_scores), ncol = num_components)
# 通过新主成分得分重建数据
HR_new_data <- new_pca_scores %*% t(HR_pca_result$rotation[, 1:num_components]) + HR_pca_result$center
# 计算原始数据与新数据的皮尔逊相关系数
# 计算原始数据与新数据的皮尔逊相关系数
similarity <- cor(HR_matrix, HR_new_data)
similarity<-as.data.frame(similarity)
similarity$Patients<-rownames(similarity)
##宽数据变长数据
library(tidyr)
HR_long <- gather(similarity, key = "sample", value = "pearson",-`Patients`)
index<-which(HR_long$Patients==HR_long$sample)
HR_long<-HR_long[index,]
min(HR_long$pearson)
HR_long<-HR_long[HR_long$pearson>0.95,]
HR_matrix<-HR_new_data[,HR_long$Patients]
dim(HR_matrix)
########分别提取三种亚型矩阵并生成随机矩阵
###TNBC
TNBC_matrix<-Feature_matrix[,TNBC_sample]
library(stats)
# 对数据进行PCA降维
TNBC_pca_result <- prcomp(TNBC_matrix, center = TRUE, scale. = TRUE)
# 查看主成分的方差比例
#####选择主要主成分
####选择前几个主成分，
##使得这些主成分的累积方差解释比例大于或等于95%。
# 查看每个主成分的方差比例
explained_variance <- summary(TNBC_pca_result)$importance[2,]
cum_variance <- cumsum(explained_variance)

# 选择累积方差比例超过99%的主成分数
num_components <- which(cum_variance >= 0.99)[1]
#cat("选择的主成分数:", num_components, "\n")
##在主成分空间中生成新样本
###生成新的样本可以通过对主成分得分进行扰动或重新采样。
##例如，使用正态分布在主成分空间中生成新的样本。
# 提取前 num_components 个主成分
pca_scores <- TNBC_pca_result$x[, 1:num_components]
# 使用更小的标准差生成主成分得分
noise_sd <- 0.1  # 降低噪声的标准差
new_pca_scores <- pca_scores + noise_sd * matrix(rnorm(nrow(pca_scores) * num_components), nrow = nrow(pca_scores), ncol = num_components)
set.seed(123)  # 设置随机种子确保可复现
# 在主成分空间中生成新样本（可以使用正态分布生成）
#new_pca_scores <- matrix(rnorm(nrow(pca_scores) * num_components), nrow = nrow(pca_scores), ncol = num_components)
# 通过新主成分得分重建数据
TNBC_new_data <- new_pca_scores %*% t(TNBC_pca_result$rotation[, 1:num_components]) + TNBC_pca_result$center
# 计算原始数据与新数据的皮尔逊相关系数
# 计算原始数据与新数据的皮尔逊相关系数
similarity <- cor(TNBC_matrix, TNBC_new_data)
similarity<-as.data.frame(similarity)
similarity$Patients<-rownames(similarity)
##宽数据变长数据
library(tidyr)
TNBC_long <- gather(similarity, key = "sample", value = "pearson",-`Patients`)
index<-which(TNBC_long$Patients==TNBC_long$sample)
TNBC_long<-TNBC_long[index,]
min(TNBC_long$pearson)
TNBC_long<-TNBC_long[TNBC_long$pearson>0.95,]
TNBC_matrix<-TNBC_new_data[,TNBC_long$Patients]
Random_Feature_matrix<-cbind(HER2_matrix,HR_matrix,TNBC_matrix)
Patients_subtype_new<-Patients_subtype[Patients_subtype$Patient_ID_code%in%colnames(Random_Feature_matrix),]
#######查看新生成数据的类内和类间情况
# 将特征矩阵和标签结合
Random_Feature_matrix <- t(Random_Feature_matrix)
write.table(Random_Feature_matrix,"F:/ctDNA_BC_subtypes/data/reslut3/Random_smoothmatrix/Feature_smoothmatrix.txt",sep="\t",quote=FALSE)
write.table(Patients_subtype_new,"F:/ctDNA_BC_subtypes/data/reslut3/Random_smoothmatrix/Patients_subtype.txt",sep="\t",quote=FALSE,row.names = F)
