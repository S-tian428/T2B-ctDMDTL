#############GO 富集分析
#####模块1
rm(list=ls())
#library(stringr)
#library(enrichplot)
library(clusterProfiler)
library(org.Hs.eg.db)
#dat <- dat %>% dplyr::group_by(group_type) %>% dplyr::do(head(., n = 13)) 
######cytoscape
sce.markers<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/breast_cancer_genes.txt",
                        header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
sce.markers<-sce.markers$Genes
######基因名和ID转换
ids = bitr(sce.markers, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
#sce.markers = merge(sce.markers, ids, by.x='V1', by.y='SYMBOL')
#####GO分析 BP
go_bp<-enrichGO(ids$ENTREZID, OrgDb = org.Hs.eg.db, ont='bp',pAdjustMethod = 'BH',pvalueCutoff = 0.05, 
                qvalueCutoff = 0.2,keyType = 'ENTREZID')
#使用simplify 对GO富集分析结果进行精简
BP_simple<- simplify(go_bp)
BP_result<-BP_simple@result
BP_result<-BP_result[order(BP_result$Count,decreasing = T),]
write.table(BP_result,"F:/ctDNA_BC_subtypes/data/reslut2/GO/Driver_21/BP_result.txt",sep="\t",quote=FALSE,row.names = F)
####可视化
#######BP
####取前10个通路画图
go_result1<-BP_result[1:10,]
####提取有用的两列
go_result1<-data.frame(go_result1$Description,go_result1$geneID)
####数据转换，将一行分成多行
library(tidyr)
go_result2 <-go_result1 %>% as_tibble() %>% 
  separate_rows(go_result1.geneID, sep = "/")
i=1
####id和基因名转换
go_result2$gene_symbol<-NA
for (i in 1:nrow(go_result2)) {
  
  index<-which(ids$ENTREZID%in%go_result2$go_result1.geneID[i])
  if(length(index)>0){
    go_result2$gene_symbol[i]<-ids$SYMBOL[index]
  } 
  
}
#####长数据变宽数据
go_result_wide<-data.frame(spread(go_result2,gene_symbol,go_result1.geneID))
rownames(go_result_wide)<-go_result_wide$go_result1.Description
go_result_wide<-go_result_wide[,-1]
####若基因富集到通路则赋值1，否则赋值0
go_result_wide[!is.na(go_result_wide)]<-1
go_result_wide[is.na(go_result_wide)]<-0
####将字符型变成数值型
a<-apply(go_result_wide,2,as.numeric)
rownames(a)<-rownames(go_result_wide)
go_result_wide<-t(a)
b<-apply(go_result_wide,1,sum)
go_result_wide<-as.data.frame(go_result_wide)
go_result_wide$logFC<-b
####加入差异表达的FC值
#expression_result<-read.table("F:/肝损伤再灌注/差异表达分析/mRNA/Sig_mRNA_result.txt",
#                              header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
#index1<-match(rownames(go_result_wide),expression_result$genes)
#go_result_wide$logFC<-expression_result$logFC[index1]
#go_result_wide<-as.data.frame(a)
#go_result_wide$logFC<-0
#str(go_result_wide)
go_result_wide<-as.matrix(go_result_wide)
####画图
#install.packages("GOplot")
library(GOplot)
p<-GOChord(go_result_wide, 
           space = 0.02, #GO term处间隔大小设置
           #limit = c(3, 5),#第一个数值为至少分配给一个基因的Goterm数，第二个数值为至少分配给一个GOterm的基因数
           gene.order = 'logFC', lfc.max=max(b),####lfc的最大值默认只有3，需要自己设置
           gene.space = 0.25, gene.size = 5,#基因排序，间隔，名字大小设置
           #lfc.col=c('firebrick3', 'white','royalblue3'),
           lfc.col=c('#FF8C00','white','#8B4500'),##上调下调颜色设置
           #ribbon.col=colorRampPalette(c("blue", "red"))(length(EC$process)),#GO term 颜色设置
           ribbon.col=brewer.pal(10, "Set3")#GO term 颜色设置
)
p
#go_result_wide<-as.matrix(go_result_wide)
ggsave("F:/ctDNA_BC_subtypes/data/reslut2/GO/Driver_25/BP_GOChord.pdf",p,width=10,height=11)


#####GO分析 MF
go_mf<-enrichGO(ids$ENTREZID, OrgDb = org.Hs.eg.db, ont='mf',pAdjustMethod = 'BH',pvalueCutoff = 0.05, 
                qvalueCutoff = 0.2,keyType = 'ENTREZID')
#使用simplify 对GO富集分析结果进行精简
MF_simple<- simplify(go_mf)
MF_result<-MF_simple@result
MF_result<-MF_result[order(MF_result$Count,decreasing = T),]

write.table(MF_result,"F:/ctDNA_BC_subtypes/data/reslut2/GO/Driver_25/MF_result.txt",sep="\t",quote=FALSE,row.names = F)
####可视化
#######MF
####取前10个通路画图
go_result1<-MF_result[1:10,]
####提取有用的两列
go_result1<-data.frame(go_result1$Description,go_result1$geneID)
####数据转换，将一行分成多行
library(tidyr)
go_result2 <-go_result1 %>% as_tibble() %>% 
  separate_rows(go_result1.geneID, sep = "/")
i=1
####id和基因名转换
go_result2$gene_symbol<-NA
for (i in 1:nrow(go_result2)) {
  
  index<-which(ids$ENTREZID%in%go_result2$go_result1.geneID[i])
  if(length(index)>0){
    go_result2$gene_symbol[i]<-ids$SYMBOL[index]
  } 
  
}
#####长数据变宽数据
go_result_wide<-data.frame(spread(go_result2,gene_symbol,go_result1.geneID))
rownames(go_result_wide)<-go_result_wide$go_result1.Description
go_result_wide<-go_result_wide[,-1]
####若基因富集到通路则赋值1，否则赋值0
go_result_wide[!is.na(go_result_wide)]<-1
go_result_wide[is.na(go_result_wide)]<-0
####将字符型变成数值型
a<-apply(go_result_wide,2,as.numeric)
rownames(a)<-rownames(go_result_wide)
go_result_wide<-t(a)
b<-apply(go_result_wide,1,sum)
go_result_wide<-as.data.frame(go_result_wide)
go_result_wide$logFC<-b
####加入差异表达的FC值
#expression_result<-read.table("F:/肝损伤再灌注/差异表达分析/mRNA/Sig_mRNA_result.txt",
#                              header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
#index1<-match(rownames(go_result_wide),expression_result$genes)
#go_result_wide$logFC<-expression_result$logFC[index1]
#go_result_wide<-as.data.frame(a)
#go_result_wide$logFC<-0
#str(go_result_wide)
go_result_wide<-as.matrix(go_result_wide)
####画图
#install.packages("GOplot")
library(GOplot)
p<-GOChord(go_result_wide, 
           space = 0.02, #GO term处间隔大小设置
           #limit = c(3, 5),#第一个数值为至少分配给一个基因的Goterm数，第二个数值为至少分配给一个GOterm的基因数
           gene.order = 'logFC', lfc.max=max(b),####lfc的最大值默认只有3，需要自己设置
           gene.space = 0.25, gene.size = 5,#基因排序，间隔，名字大小设置
           #lfc.col=c('firebrick3', 'white','royalblue3'),
           lfc.col=c('#FF8C00','white','#8B4500'),##上调下调颜色设置
           #ribbon.col=colorRampPalette(c("blue", "red"))(length(EC$process)),#GO term 颜色设置
           ribbon.col=brewer.pal(10, "Set3")#GO term 颜色设置
)
p
#go_result_wide<-as.matrix(go_result_wide)
ggsave("F:/ctDNA_BC_subtypes/data/reslut2/GO/Driver_25/MF_GOChord.pdf",p,width=10,height=11)

#####GO分析 CC
go_cc<-enrichGO(ids$ENTREZID, OrgDb = org.Hs.eg.db, ont='cc',pAdjustMethod = 'BH',pvalueCutoff = 0.05, 
                qvalueCutoff = 0.2,keyType = 'ENTREZID')
#使用simplify 对GO富集分析结果进行精简
CC_simple<- simplify(go_cc)
CC_result<-CC_simple@result
CC_result<-CC_result[order(CC_result$Count,decreasing = T),]

write.table(CC_result,"F:/ctDNA_BC_subtypes/data/reslut2/GO/Driver_25/CC_result.txt",sep="\t",quote=FALSE,row.names = F)
####可视化
#######CC
####取前10个通路画图
go_result1<-CC_result[1:10,]
####提取有用的两列
go_result1<-data.frame(go_result1$Description,go_result1$geneID)
####数据转换，将一行分成多行
library(tidyr)
go_result2 <-go_result1 %>% as_tibble() %>% 
  separate_rows(go_result1.geneID, sep = "/")
i=1
####id和基因名转换
go_result2$gene_symbol<-NA
for (i in 1:nrow(go_result2)) {
  
  index<-which(ids$ENTREZID%in%go_result2$go_result1.geneID[i])
  if(length(index)>0){
    go_result2$gene_symbol[i]<-ids$SYMBOL[index]
  } 
  
}
#####长数据变宽数据
go_result_wide<-data.frame(spread(go_result2,gene_symbol,go_result1.geneID))
rownames(go_result_wide)<-go_result_wide$go_result1.Description
go_result_wide<-go_result_wide[,-1]
####若基因富集到通路则赋值1，否则赋值0
go_result_wide[!is.na(go_result_wide)]<-1
go_result_wide[is.na(go_result_wide)]<-0
####将字符型变成数值型
a<-apply(go_result_wide,2,as.numeric)
rownames(a)<-rownames(go_result_wide)
go_result_wide<-t(a)
b<-apply(go_result_wide,1,sum)
go_result_wide<-as.data.frame(go_result_wide)
go_result_wide$logFC<-b
####加入差异表达的FC值
#expression_result<-read.table("F:/肝损伤再灌注/差异表达分析/mRNA/Sig_mRNA_result.txt",
#                              header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
#index1<-match(rownames(go_result_wide),expression_result$genes)
#go_result_wide$logFC<-expression_result$logFC[index1]
#go_result_wide<-as.data.frame(a)
#go_result_wide$logFC<-0
#str(go_result_wide)
go_result_wide<-as.matrix(go_result_wide)
####画图
#install.packages("GOplot")
library(GOplot)
p<-GOChord(go_result_wide, 
           space = 0.02, #GO term处间隔大小设置
           #limit = c(3, 5),#第一个数值为至少分配给一个基因的Goterm数，第二个数值为至少分配给一个GOterm的基因数
           gene.order = 'logFC', lfc.max=max(b),####lfc的最大值默认只有3，需要自己设置
           gene.space = 0.25, gene.size = 5,#基因排序，间隔，名字大小设置
           #lfc.col=c('firebrick3', 'white','royalblue3'),
           lfc.col=c('#FF8C00','white','#8B4500'),##上调下调颜色设置
           #ribbon.col=colorRampPalette(c("blue", "red"))(length(EC$process)),#GO term 颜色设置
           ribbon.col=brewer.pal(10, "Set3")#GO term 颜色设置
)
p
#go_result_wide<-as.matrix(go_result_wide)
ggsave("F:/ctDNA_BC_subtypes/data/reslut2/GO/Driver_25/CC_GOChord.pdf",p,width=10,height=11)
