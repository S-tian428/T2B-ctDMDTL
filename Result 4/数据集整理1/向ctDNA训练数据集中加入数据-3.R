#禁止chr转成factor
options(stringsAsFactors = FALSE)
###清空环境
rm(list=ls())
setwd("F:/ctDNA_BC_subtypes/data/reslut3/ctDNA exdata/")
dir_names<-list.files()
i=1
####先确定哪个数据集作为外部验证集
files_statics<-NULL
for (i in 1:length(dir_names)) {
  files<-read.table(paste0(dir_names[i],"/subtype_statics.txt"),
                    header = T,sep = "\t",stringsAsFactors = F,quote = "")
  files_statics<-rbind(files_statics,files)
}
###绘制条形图
library(ggplot2)
colnames(files_statics)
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
ggsave("F:/ctDNA_BC_subtypes/data/reslut3/ctDNA exdata statics/subtype_statics.pdf",p,width =8,height = 6 )



####普通条形图
g <- ggplot(driver_statics, aes(dataset,Freq, label = Freq))+ 
  geom_col(fill="#4c9568") +
  geom_text(
    size = 4, position = position_stack(vjust = 0.5))+
  xlab("") +
  theme_bw() + ylab("Driver number")
g
ggsave("F:/ctDNA_BC_subtypes/data/reslut3/ctDNA exdata statics/Driver_statics.pdf",g,width =8,height = 6 )
#####最终选择28729728作为最终的验证数据集，复制到结果五中
####其他数据集作为训练集合并到原始数据中
####
dir_names<-dir_names[-1]
train_dataset<-NULL
for (i in 1:length(dir_names)) {
  files<-read.table(paste0(dir_names[i],"/Driver_Mutations_Clinical.txt"),
         header = T,sep = "\t",stringsAsFactors = F,quote = "")
  files_result<-data.frame(Patient.ID=files$Patient.ID,
                           Gene.Symbol=files$Gene.Symbol,
                           Final.Subtypes=files$Final.Subtypes)
  
  train_dataset<-rbind(train_dataset,files_result)
}
table(train_dataset$Final.Subtypes)
#####读取原始ctDNA突变数据
ctDNA_mutations<-read.table("F:/ctDNA_BC_subtypes/data/reslut3/ctDNA Training data/ctDNA_mutations.txt",
           header = T,sep = "\t",stringsAsFactors = F,quote = "")
ctDNA_mutations<-data.frame(Patient_ID_code=paste0("Patient",ctDNA_mutations$Patient_ID_code),
                                   Hugo_Symbol=ctDNA_mutations$Hugo_Symbol,
                                   phenotype=ctDNA_mutations$phenotype)
table(ctDNA_mutations$phenotype)

colnames(train_dataset)<-colnames(ctDNA_mutations)

train_dataset_final<-rbind(ctDNA_mutations,train_dataset)
table(train_dataset_final$phenotype)
write.table(train_dataset_final,"F:/ctDNA_BC_subtypes/data/reslut3/ctDNA Training data/Training_mutations.txt",
            sep="\t",quote=FALSE,row.names = F)
