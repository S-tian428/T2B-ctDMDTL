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
mutations<-mutations[mutations$Hugo_Symbol%in%driver_gene,]
####获得基因在样本中发生突变的0,1矩阵
####三个亚型分别做
library(tidyr)
library(tidyverse)
subtypes<-names(table(mutations$phenotype))
j=1
for (j in 1:length(subtypes)) {
  subtype_mutations<-mutations[mutations$phenotype%in%subtypes[j],]
  mutation_long<-data.frame(Hugo_Symbol=subtype_mutations$Hugo_Symbol,Patient_ID_code=subtype_mutations$Patient_ID_code,Value=1)
  ####将某基因在对应的样本中发生突变记为1，不考虑突变的次数
  mutation_long<-unique(mutation_long)
  ###长数据变宽数据
  mutation_wide <- spread(mutation_long, key = "Hugo_Symbol",
                          value = "Value", fill = 0)
  ####
  mutation_result<-column_to_rownames(mutation_wide, "Patient_ID_code")
  
  #####绘制共现性和互斥性热图
  mutMat=as.matrix(mutation_result)
  ###计算相关性
  #pairwise fisher test source code borrowed from: https://www.nature.com/articles/ncomms6901
  interactions = sapply(1:ncol(mutMat), function(i)
    sapply(1:ncol(mutMat), function(j) {
      f = try(fisher.test(mutMat[, i], mutMat[, j]), silent = TRUE)
      if (class(f) == "try-error"){
        if(all(mutMat[,i] == mutMat[,j])){
          if(colnames(mutMat)[i] != colnames(mutMat)[j]){
            warning("All the samples are in the same direction for the genes ", colnames(mutMat)[i], " and ",  colnames(mutMat)[j], "! Could not perform Fisher test.")
          }
          NA
        }else{
          if(colnames(mutMat)[i] != colnames(mutMat)[j]){
            warning("Contigency table could not created for the genes ", colnames(mutMat)[i], " and ",  colnames(mutMat)[j], "! Could not perform Fisher test.")
          }
          NA
        }
      }else{
        ifelse(f$estimate > 1,-log10(f$p.val), log10(f$p.val))
      }
    }))
  #return(interactions)
  oddsRatio <-
    oddsGenes <-
    sapply(1:ncol(mutMat), function(i)
      sapply(1:ncol(mutMat), function(j) {
        f = try(fisher.test(mutMat[, i], mutMat[, j]), silent = TRUE)
        if (class(f) == "try-error")
          if(all(mutMat[,i] == mutMat[,j])){
            NA
          }else{
            NA
          }
        else
          f$estimate
      }))
  rownames(interactions) = colnames(interactions) = rownames(oddsRatio) = colnames(oddsRatio) = colnames(mutMat)
  ###OR>1,共现
  ###OR<1,互斥
  sigPairs = which(x = 10^-abs(interactions) < 1, arr.ind = TRUE)
  sigPairs2 = which(x = 10^-abs(interactions) >= 1, arr.ind = TRUE)
  if(nrow(sigPairs) < 1){
    stop("No meaningful interactions found.")
  }
  ###显著基因对
  sigPairs = rbind(sigPairs, sigPairs2)
  #sigPairs:所有显著的基因对
  ###基因对结果整理
  sigPairsTbl = data.table::rbindlist(
    lapply(X = seq_along(1:nrow(sigPairs)), function(i) {
      x = sigPairs[i,]
      g1 = rownames(interactions[x[1], x[2], drop = FALSE])
      g2 = colnames(interactions[x[1], x[2], drop = FALSE])
      #tbl = as.data.frame(table(apply(X = mutMat[,c(g1, g2), drop = FALSE], 1, paste, collapse = "")))
      tbl = as.data.frame(table(factor(apply(X = mutMat[,c(g1, g2), drop = FALSE], 1, paste, collapse = ""), levels = c("00", "01","11", "10"))))
      combn = data.frame(t(tbl$Freq))
      colnames(combn) = tbl$Var1
      pval = 10^-abs(interactions[x[1], x[2]])
      fest = oddsRatio[x[1], x[2]]
      d = data.table::data.table(gene1 = g1,
                                 gene2 = g2,
                                 pValue = pval, oddsRatio = fest)
      d = cbind(d, combn)
      d
    }), fill = TRUE)
  
  sigPairsTbl[, pAdj := p.adjust(pValue, method = 'fdr')]
  sigPairsTbl[is.na(sigPairsTbl)] = 0
  ###OR>1,共现
  ###OR<1,互斥
  sigPairsTbl$Event = ifelse(test = sigPairsTbl$oddsRatio > 1, yes = "Co_Occurence", no = "Mutually_Exclusive")
  sigPairsTbl$pair = apply(X = sigPairsTbl[,.(gene1, gene2)], MARGIN = 1, FUN = function(x) paste(sort(unique(x)), collapse = ", "))
  sigPairsTbl[,event_ratio := `01`+`10`]
  sigPairsTbl[,event_ratio := paste0(`11`, '/', event_ratio)]
  ###将基因对去重复并按照P值排序
  sigPairsTblSig = sigPairsTbl[order(as.numeric(pValue))][!duplicated(pair)]
  ###删除对角线元素
  sigPairsTblSig = sigPairsTblSig[!gene1 == gene2] 
  if(nrow(interactions) >= 5){
    #interactions[10^-abs(interactions) > max(pvalue)] = 0
    ###矩阵的对角线元素设置为0
    diag(interactions) <- 0
    m <- nrow(interactions)
    n <- ncol(interactions)
    ####设置颜色
    #默认
    #colPal = "Pastel1"
    #col_pal = RColorBrewer::brewer.pal(9, 'PuOr')
    # display.brewer.pal(9, 'PuOr')
    col_pal=colorRampPalette(c("#c4a5de","white","#f6cae5"))(m*n-1)
    # col_pal = c("#f29100","#f4a640","#efc184","#edd4b2","#F7F7F7",
    #             "#0077b6","#3395c1","#97c7dd","#a0d9f2")
    # col_pal = rev(col_pal)
    #colPal = c("#cb997e","#ddbea9","#ffe8d6","#b7b7a4","#a5a58d","#6b705c")
    #col_pal = grDevices::colorRampPalette(col_pal)(m*n-1)

    
    #从上述9种颜色中任意取色
    # col_pal = grDevices::colorRampPalette(c(
    #   "#b7b7a4","#a5a58d","#ddbea9","#f0efeb","#fff1e6","#eddcd2","#cb997e"))(m*n-1)
    ####取基因数*基因数个颜色
    #col_pal = col_pal(m*n-1)
    ###是否将颜色向量逆转
    ##默认
    revPal=FALSE
    if(revPal){
      col_pal = rev(col_pal)
    }
    ####是否为基因排序
    ###默认
    geneOrder=rownames(interactions)
    if(!is.null(geneOrder)){
      if(!all(rownames(interactions) %in% geneOrder)){
        stop("Genes in geneOrder does not match the genes used for analysis.")
      }
      interactions = interactions[geneOrder, geneOrder]
    }
  }
  ###结果左右对称，所以只保留上三角
  interactions[lower.tri(x = interactions, diag = TRUE)] = NA
  ####计算所有基因发生突变的样本数
  gene_sum<-data.frame(table(subtype_mutations$Hugo_Symbol))
  colnames(gene_sum)<-c("Hugo_Symbol","AlteredSamples")
  gene_sum$Hugo_Symbol<-as.character(gene_sum$Hugo_Symbol)
  rownames(gene_sum)<-gene_sum$Hugo_Symbol
  ###展示每个基因发生突变的样本数量
  showSum=TRUE
  if(showSum){
    rownames(gene_sum) = paste0(apply(gene_sum, 1, paste, collapse = ' ['), ']')
  }
  
  ###设置左右边距
  leftMar=4
  topMar=4
  par(bty="n", mar = c(1, leftMar, topMar, 2)+.1, las=2, fig = c(0, 1, 0, 1))
  
  # adjust breaks for colors according to predefined legend values
  breaks = NA
  ###默认
  limitColorBreaks=TRUE
  if(limitColorBreaks){
    ###设置最小的-log10P=3
    minLog10pval = 3
    breaks <- seq(-minLog10pval,minLog10pval,length.out=m*n+1)
    #replace extreme values with the predefined minLog10pval values (and avoid white colored squares)
    interactions4plot  = interactions
    interactions4plot[interactions4plot < (-minLog10pval)] = -minLog10pval
    interactions4plot[interactions4plot > minLog10pval] = minLog10pval
    interactions = interactions4plot
  }
  
  image(x=1:n, y=1:m, interactions, col = col_pal,
        xaxt="n", yaxt="n",
        xlab="",ylab="", xlim=c(0, n+1), ylim=c(0, n+1),
        breaks = seq(-3, 3, length.out = (nrow(interactions) * ncol(interactions))))
  
  #abline(h=0:n+.5, col="white", lwd=.5)
  #abline(v=0:n+.5, col="white", lwd=.5)
  ###默认
  fontSize=0.8
  mtext(side = 2, at = 1:m, text = rownames(gene_sum), cex = fontSize, font = 3)
  mtext(side = 3, at = 1:n, text = rownames(gene_sum), cex = fontSize, font = 3)
  ###默认
  ####显著性*
  showSigSymbols=TRUE
  nShiftSymbols=5
  pvSymbols = c(46,42)
  sigSymbolsSize=2
  sigSymbolsFontSize=0.9
  pvalue = c(0.05, 0.01)
  plotPadj = FALSE
  if(showSigSymbols){
    w = arrayInd(which(10^-abs(interactions) < min(pvalue)), rep(m,2))
    points(w, pch=pvSymbols[2], col="black", cex = sigSymbolsSize)
    #w = arrayInd(which(10^-abs(interactions) < max(pvalue)), rep(m,2))
    w = arrayInd(which((10^-abs(interactions) < max(pvalue)) & (10^-abs(interactions) > min(pvalue))), rep(m,2))
    points(w, pch=pvSymbols[1], col="black", cex = sigSymbolsSize)
  }
  
  if(showSigSymbols){
    points(x = n-nShiftSymbols, y = 0.7*n, pch = pvSymbols[2], cex = sigSymbolsSize) # "*"
    if(plotPadj){
      text(x = n-nShiftSymbols, y = 0.7*n, paste0(" fdr < ", min(pvalue)), pos=4, cex = sigSymbolsFontSize, adj = 0)
    }else{
      text(x = n-nShiftSymbols, y = 0.7*n, paste0(" P < ", min(pvalue)), pos=4, cex = sigSymbolsFontSize, adj = 0)
    }
    
    points(x = n-nShiftSymbols, y = 0.65*n, pch = pvSymbols[1], cex = sigSymbolsSize) # "."
    if(plotPadj){
      text(x = n-nShiftSymbols, y = 0.65*n, paste0(" fdr < ", max(pvalue)), pos=4, cex = sigSymbolsFontSize)
    }else{
      text(x = n-nShiftSymbols, y = 0.65*n, paste0(" P < ", max(pvalue)), pos=4, cex = sigSymbolsFontSize)
    }
  }
  ####绘制图注
  par(fig = c(0.4, 0.7, 0, 0.4), new = TRUE)
  image(
    x = c(0.8, 1),
    y = seq(0, 1, length.out = 200),
    z = matrix(seq(0,1,length.out = 200), nrow = 1),
    col = col_pal, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = NA, ylab = NA
  )
  ###图注注释
  atLims = seq(0, 1, length.out = 7)
  axis(side = 4, at = atLims,  tcl=-.15, labels =c("> 3 (Mutually exclusive)", 2, 1, 0, 1, 2, ">3 (Co-occurence)"), lwd=.5, cex.axis = sigSymbolsFontSize, line = 0.2)
  if(plotPadj){
    text(x = 0.4, y = 0.5, labels = "-log10(fdr)", srt = 90, cex = sigSymbolsFontSize, xpd = TRUE)
  }else{
    text(x = 0.4, y = 0.5, labels = "-log10(P-value)", srt = 90, cex = sigSymbolsFontSize, xpd = TRUE)
  }
  print(subtypes[j])
}
###width=7,height=6.5