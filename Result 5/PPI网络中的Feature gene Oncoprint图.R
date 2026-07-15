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
###长数据变宽数据
###每个基因在每个样本中的突变记一次
mutation_long<-unique(mutation_result[,1:2])
mutation_long$number<-1
library(tidyr)
mutation_width <- spread(mutation_long, key = "Patient_ID_code",
                     value = "number")
mutation_width[mutation_width==1] = "Mut"
mutation_width[is.na(mutation_width)] = ""
rownames(mutation_width)<-mutation_width[,1]
mutation_width<-mutation_width[,-1]
mutation_width<-as.matrix(mutation_width)
#注释不同的颜色
col = c("Mut" = "#7d4e25")
#col = c("DEL" = "#428AFF", "INS" = "#B33833", "SNP" = "#76925C","DNP" = "#A0D1FF","TNP" = "#FFCC98")

alter_fun = list(
  background = function(x, y, w, h) {
    grid.rect(x, y, w-unit(2, "pt"), h-unit(2, "pt"), 
              gp = gpar(fill = "#FFFFFF", col = NA))
  },
  # big blue
  Mut = function(x, y, w, h) {
    grid.rect(x, y, w-unit(2, "pt"), h-unit(2, "pt"), 
              gp = gpar(fill = col["Mut"], col = NA))
  }
)
alter_fun = list(
  background = alter_graphic("rect", fill = "#FFFFFF"),   
  Mut = alter_graphic("rect", fill = col["Mut"])
)
#heatmap_legend_param = list(title = "Alternations", at = c("INS", "DEL", "SNP"), 
#                            labels = c("Deep deletion", "Amplification", "Mutation"))
#oncoPrint(na_max,
#          alter_fun = alter_fun, col = col)
###样本亚型信息
clinical<-unique(mutation_result[,c(1,3)])
clinical<-clinical[order(clinical$phenotype),]
#将样本按照亚型排序
sample_order<-clinical$Patient_ID_code
ha<-HeatmapAnnotation(phenotype=clinical$phenotype,
                      #指定颜色
                      col = list(phenotype = c(
                        "HER2" =  "#f29100", "HR" = "#0077b6",
                        "TNBC" =  "#2fab67")),
                      show_annotation_name = TRUE,
                      annotation_name_gp = gpar(fontsize = 10))
#col = c("DEL" = "#428AFF", "INS" = "#B33833", "SNP" = "#76925C","DNP" = "#A0D1FF","TNP" = "#FFCC98")

mutation_width<-mutation_width[,sample_order]
p<-oncoPrint(mutation_width,
             bottom_annotation = ha,#注释信息在底部
             column_order = sample_order,
             alter_fun = alter_fun, col = col,
             use_raster=FALSE)
p
#width=13,height = 6
