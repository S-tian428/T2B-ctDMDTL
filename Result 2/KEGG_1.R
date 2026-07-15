#BiocManager::install("clusterProfiler")
chooseBioCmirror()
#BiocManager::install("pathview")
rm(list=ls())
#library(ggplot2)
#library(stringr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(pathview)
#install.packages("R.utils")
####需要运行这个，不然KEGG报错
R.utils::setOption("clusterProfiler.download.method",'auto')

#dat <- dat %>% dplyr::group_by(group_type) %>% dplyr::do(head(., n = 13)) 
######cytoscape
sce.markers<-read.table("F:/ctDNA_BC_subtypes/data/reslut1/driver_result.txt",
                        header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
sce.markers<-sce.markers$x
######基因名和ID转换
ids = bitr(sce.markers, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
ids$KEGG_ID<-paste("hsa",ids$ENTREZID,sep = ":")
ids$Color<-"red"
####KEGG官网获得乳腺癌通路图时需要用到
write.table(ids,"F:/ctDNA_BC_subtypes/data/reslut2/KEGG/Symbol_entrezid.txt",sep="\t",quote=FALSE,row.names = F)

#####基因KEGG分析
kegg<- enrichKEGG(ids$ENTREZID, organism = 'hsa', keyType = 'kegg', pvalueCutoff = 0.05,pAdjustMethod = 'BH', 
                  minGSSize = 10,maxGSSize = 500,qvalueCutoff =0.2,use_internal_data = FALSE)
kegg_RESULT<-kegg@result
kegg_RESULT<-kegg_RESULT[order(kegg_RESULT$Count,decreasing = T),]
write.table(kegg_RESULT,"F:/ctDNA_BC_subtypes/data/reslut2/KEGG/kegg_RESULT.txt",sep="\t",quote=FALSE,row.names = F)
####带注释的可视化柱形图
####
library(dplyr)
library(ggplot2)
library(forcats)
#BiocManager::install("dittoSeq")
library(dittoSeq)
#其实做一个柱状图没有什么难度
####绘制前20个KEGG通路
kegg_20<-kegg_RESULT[1:20,]
#注释文件
kegg_ann<-read.table("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/kegg_annotation.txt",
                     header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
index<-match(kegg_20$Description,kegg_ann$Pathway)
kegg_20$annotation<-kegg_ann$small.annotion[index]
table(kegg_20$Description)
kegg_20 <- kegg_20[order(kegg_20$annotation),]
kegg_20$Description <- factor(kegg_20$Description,levels=kegg_20$Description)
mycol<-colorRampPalette(c("#c6c34f","white", "#f29100"))(50)
p<-ggplot(kegg_20,
          aes(x=Count,y=Description,fill=p.adjust)) + #x??y?ᶨ?壻????ONTOLOGY??????ɫ
  geom_bar(stat="identity", width=0.8) + geom_col()+
  theme_bw()+
  theme_classic()+
  labs(y='',x='Gene count')+ 
  theme(panel.grid = element_blank(),
        legend.position = 'none',
        axis.ticks.y = element_blank(),
        axis.text = element_text(colour = 'black', size = 10),
        plot.margin = margin(0,0,0,-0.05, "cm"))+
  theme(legend.position = "left")+ 
  scale_fill_gradientn(colours = mycol)
p
#构建注释
df1<-data.frame(x="A", y=kegg_20$Description, group=kegg_20$annotation)
df1$y <- factor(df1$y, levels = df1$y)
table(df1$group)
p1 <- ggplot(df1,aes(x,y, fill=group))+
  geom_tile(show.legend = T)+
  #facet_grid(group~.,scales = 'free',space = 'free')+
  labs(x=NULL,y=NULL)+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  theme(panel.background = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.margin = margin(0,-0.05,0,0, "cm"),
        strip.text.y = element_text(angle=0,size=10,color = "black",
                                    hjust = 0,margin = margin(b = 3,t=3)),
        strip.background = element_rect(colour=NULL,fill = 'white'),
        panel.spacing=unit(0, "mm"))+
  scale_fill_manual(values = c("Signal transduction"="#F0E442",
                               "Drug resistance: antineoplastic"="#009E73",
                               "Cancer: specific types"="#56B4E9",
                               "Cancer: overview"="#E69F00",
                               "Infectious disease: viral"="#ee3b3b"))
p1
#拼图
#install.packages("deeptime")
library(deeptime)
p_ano<-ggarrange2(p, p1,nrow = 1,widths =c(2,0.05))
ggsave("F:/ctDNA_BC_subtypes/data/reslut2/KEGG/kegg_ano.pdf",p_ano,width =10,height = 6)


###
###没用
ekegg<-pairwise_termsim(kegg)
p1<-emapplot(ekegg,
             cex.params = list(category_node = 1 # 节点大小
                               , category_label = 1 #节点标签大小
                               , line = 0.5 # 线的粗细
                               #, pie2axis #饼图大小
                               #, label_group #分组标签大小
             ),
             cluster.params = list(cluster = F,method = stats::kmeans 
                                   ,n = 5
                                   ,legend = T 
                                   ,label_style = "shadowtext"
                                   ,label_words_n = 4 
                                   ,label_format = 30 
             )
)
p2<-p1+ scale_fill_gradient2(low="red", high="darkgreen", mid="yellow",midpoint=0.000000000001)
ggsave("F:/ctDNA_post/GO_KEGG/kegg.pdf",p1,width = 10,height = 10)

p3<-emapplot(ekegg,
             cex.params = list(category_node = 1 # 节点大小
                               , category_label = 0.8 #节点标签大小
                               , line = 0.5 # 线的粗细
                               #, pie2axis #饼图大小
                               #, label_group #分组标签大小
             ),
             cluster.params = list(cluster = T,method = stats::kmeans 
                                   ,n = 5
                                   ,legend = T 
                                   ,label_style = "shadowtext"
                                   ,label_words_n = 4 
                                   ,label_format = 30 
             )
)
p4<-p3+ scale_fill_gradient2(low="red", high="darkgreen", mid="yellow",midpoint=0.000000000001)+
  theme(legend.position = "top",
        legend.direction = "vertical"
  )
p4

###没用
#install.packages("aPEAR")
#https://github.com/ievaKer/aPEAR
library(aPEAR)
KEGG_enrich  = kegg@result
KEGG_enrich_20<-KEGG_enrich[1:40,]
#相关阈值设定清查阅读 ?enrichmentNetwork
#enrichmentNetwork返回的是ggplot对象，所以可以用ggplot2主题修饰
p<-enrichmentNetwork(KEGG_enrich_20)
p
ggsave("F:/ctDNA_BC_subtypes/data/reslut2/kegg_network.pdf",p2,width = 10,height = 10)
########
