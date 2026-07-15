rm(list=ls())
library(data.table)###???ļ?
library(dplyr)#####ȥ?ظ?
library(tidyverse)####?б?????
library(ggplot2)
library(ggpubr)
###表达
  TCGA_exp<-read.table("G:/BRCA_Transformer/Result6/Biomarker_Tissue/TCGA_GTEx_expression.txt",
                       header=T,sep = "\t", quote = "\"'",stringsAsFactors=FALSE)
  TCGA_exp<-TCGA_exp[c("PIK3CA","AKT1","TP53","ERBB2"),]
  #####获得肿瘤样本和正常样本标签
  Normal_sample<-grep("^N|^G",colnames(TCGA_exp),value=T)
  Normal_exp<-TCGA_exp[,Normal_sample]
  Normal<-rep("Normal",length(Normal_sample))
  Normal_result<-data.frame(Normal,t(Normal_exp))
  colnames(Normal_result)[1]<-"type"
  Tumor_sample<-setdiff(colnames(TCGA_exp),Normal_sample)
  Tumor_exp<-TCGA_exp[,Tumor_sample]
  Tumor<-rep("Tumor",length(Tumor_exp))
  Tumor_result<-data.frame(Tumor,t(Tumor_exp))
  colnames(Tumor_result)[1]<-"type"
  gene_exp_result<-rbind(Tumor_result,Normal_result)
  
  ###PIK3CA
  p<-ggplot(gene_exp_result, aes(x=type, y=PIK3CA, fill=type)) +
    geom_boxplot()+ # 设置透明度
    # ++
    scale_fill_manual(values = c('#64A9D3', '#ED910D'))+
    #scale_color_manual(values = pal_npg('nrc')(9))+
    #scale_fill_manual(values = pal_npg('nrc')(9))+
    # 设置主题
    theme_bw()+ 
    #theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, angle = 90))+
    stat_compare_means()
  p
  ggsave("G:/BRCA_Transformer/Result6/Biomarker_Tissue/PIK3CA_boxplot.pdf",p,height = 3.5,width = 4)

  ###AKT1
  p<-ggplot(gene_exp_result, aes(x=type, y=AKT1, fill=type)) +
    geom_boxplot()+ # 设置透明度
    # ++
    scale_fill_manual(values = c('#64A9D3', '#ED910D'))+
    #scale_color_manual(values = pal_npg('nrc')(9))+
    #scale_fill_manual(values = pal_npg('nrc')(9))+
    # 设置主题
    theme_bw()+ 
    #theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, angle = 90))+
    stat_compare_means()
  p
  ggsave("G:/BRCA_Transformer/Result6/Biomarker_Tissue/AKT1_boxplot.pdf",p,height = 3.5,width = 4)
  
  ###TP53
  p<-ggplot(gene_exp_result, aes(x=type, y=TP53, fill=type)) +
    geom_boxplot()+ # 设置透明度
    # ++
    scale_fill_manual(values = c('#64A9D3', '#ED910D'))+
    #scale_color_manual(values = pal_npg('nrc')(9))+
    #scale_fill_manual(values = pal_npg('nrc')(9))+
    # 设置主题
    theme_bw()+ 
    #theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, angle = 90))+
    stat_compare_means()
  p
  ggsave("G:/BRCA_Transformer/Result6/Biomarker_Tissue/TP53_boxplot.pdf",p,height = 3.5,width = 4)
  
  
  ###ERBB2
  p<-ggplot(gene_exp_result, aes(x=type, y=ERBB2, fill=type)) +
    geom_boxplot()+ # 设置透明度
    # ++
    scale_fill_manual(values = c('#64A9D3', '#ED910D'))+
    #scale_color_manual(values = pal_npg('nrc')(9))+
    #scale_fill_manual(values = pal_npg('nrc')(9))+
    # 设置主题
    theme_bw()+ 
    #theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, angle = 90))+
    stat_compare_means()
  p
  ggsave("G:/BRCA_Transformer/Result6/Biomarker_Tissue/ERBB2_boxplot.pdf",p,height = 3.5,width = 4)
  