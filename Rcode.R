
####baseline description####

library(readxl)
library(compareGroups)

Clinical_information <- read_excel("Clinical information of patients.xlsx")

descr_baseline <- descrTable(Group~.,data = Clinical_information,method = NA,show.all = T)
export2csv(descr_baseline,"descr_baseline.csv")



###---------------------------------------------------###------------------------------------------------###



####PCA####

library(ggplot2)

pca <- prcomp(expr, scale=TRUE)
pca_sum <- summary(pca)
df <- as.data.frame(pca$x)
pca_data <- data.frame(PC1=df$PC1,PC2=df$PC2,Group=rep(c("DbCM","CM","Healthy"),c(11,11,4)))


ggplot(pca_data,aes(x = PC1,y = PC2,colour = Group))+
  geom_point(aes(fill=Group),size = 3,stroke=0.8,shape=21,color="black")+
  labs(x=paste0("PC1(",round(pca_sum$importance[2,1]*100,2),"%)"),
       y=paste0("PC2(",round(pca_sum$importance[2,2]*100,2),"%)"))+
  stat_ellipse(aes(fill=Group),alpha=0.2,geom="polygon")+theme_bw(base_size = 10)+
  theme(legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 12,color="black"))+
  scale_color_manual(values = c("#49B2C7","#F6948D", "#89BC96"))+
  scale_fill_manual(values = c("#49B2C7","#F6948D", "#89BC96"))



###----------------------------------------------------###-----------------------------------------------###



####PLS-DA####

library(ropls)

plsda <- opls(expr,Group, predI = 2,orthoI=0)
vip<- data.frame(getVipVn(plsda))

plsda_data <- data.frame(plsda@scoreMN)
plsda_data$Group <- rep(c("DbCM","CM","Healthy"),c(11,10,4))




###----------------------------------------------------###-----------------------------------------------###



####DESeq2####

library(DESeq2)

group_list <- rep(c("DbCM","CM"),c(11,10))
condition <- factor(group_list)
coldata <- data.frame(row.names = colnames(expr_non192),Age,sex,type,condition)

dds <- DESeqDataSetFromMatrix(countData = expr_non192,
                              colData = coldata,
                              design = ~Age+sex+type+condition)
dds$condition <- relevel(dds$condition, ref = "CM")

dds <- DESeq(dds)  
DEG_DbCMvsCM <- as.data.frame(results(dds,contrast = c('condition', 'DbCM', 'CM')))

DEG_DbCMvsCM$Type <- "No Significant"
DEG_DbCMvsCM$Type[DEG_DbCMvsCM$log2FoldChange > 0.5 & DEG_DbCMvsCM$pvalue < 0.05] <- "Up"
DEG_DbCMvsCM$Type[DEG_DbCMvsCM$log2FoldChange < -0.5 & DEG_DbCMvsCM$pvalue < 0.05] <- "Down"
table(DEG_DbCMvsCM$Type)
DEG_DbCMvsCM$'-logP' <- -log10(DEG_DbCMvsCM$pvalue)



###----------------------------------------------------###-----------------------------------------------###




####Limma####


library(limma)

boxplot(expr,outline = F,las = 2,col = 3)
expr_normalize <- normalizeBetweenArrays(expr)
boxplot(expr_normalize,outline = F,las = 2,col = 3)

group_list <- rep(c("DbCM","CM"),c(11,10))

limma_design <- model.matrix(~ gender+Age+type+group_list)
rownames(limma_design) <- colnames(expr_normalize)

limma_fit <- lmFit(expr_normalize,limma_design)
limma_fit2 <- eBayes(limma_fit)
DEP_DbCMvsCM <- topTable(limma_fit2,adjust="fdr",sort.by="B",coef="group_listDbCM",number=Inf)

DEP_DbCMvsCM$Type[DEP_DbCMvsCM$P.Value >= 0.05] <- "No Significant"
DEP_DbCMvsCM$Type[DEP_DbCMvsCM$logFC > 0 & DEP_DbCMvsCM$P.Value < 0.05] <- "Up"
DEP_DbCMvsCM$Type[DEP_DbCMvsCM$logFC < 0 & DEP_DbCMvsCM$P.Value < 0.05] <- "Down"
table(DEP_DbCMvsCM$Type)
DEP_DbCMvsCM$'-logP'<- -log10(DEP_DbCMvsCM$P.Value)



###----------------------------------------------------###-----------------------------------------------###



####Immune infiltration####


####CIBERSORT#
library(CIBERSORT)

sig_matrix <- system.file("extdata", "LM22.txt", package = "CIBERSORT")
cibersort_res <- cibersort(sig_matrix, "mRNA_expr_fpkm.txt",perm = 1000,QN = T)
cibersort_res <- data.frame(cibersort_res)


####xCell#
library(xCell)

xcell_res <- xCellAnalysis(mRNA_expr_fpkm,rnaseq = TRUE,scale = TRUE, alpha = 0.5, 
                           parallel.sz = 4, parallel.type = "SOCK")
xcell_res <- data.frame(xcell_res)



###----------------------------------------------------###-----------------------------------------------###



####GSEA####

library(clusterProfiler)
library(HDO.db)
library(enrichplot)
library(ggplot2)
library(ggpubr)
library(org.Hs.eg.db)


gsea_data <- DEG_DbCMvsCM[order(DEG_DbCMvsCM$log2FoldChange,decreasing = T),]
gsea_data <- na.omit(gsea_data)
gsea_genelist <- gsea_data$log2FoldChange
names(gsea_genelist) <- gsea_data$ENTREZID

kegg_gsea_result <- gseKEGG(gsea_genelist,organism = "hsa")



###----------------------------------------------------###-----------------------------------------------###



####MOFA####

library(MOFA2)
library(MOFAdata)
library(data.table)
library(R.utils)

mofadata <- list(as.matrix(mofa_DEG_tpm),as.matrix(mofa_DEP),as.matrix(mofa_DEM))

names(mofadata) <- c("RNA-Seq","Proteomics","Metabolomics")

MOFAobject <- create_mofa(mofadata)
mofa_dataview <- plot_data_overview(MOFAobject,colors = c("#2191A8", "#BBBBBB", "#E7524C"))

data_opts <- get_default_data_options(MOFAobject)
head(data_opts)
model_opts <- get_default_model_options(MOFAobject)
model_opts$num_factors <- 5
head(model_opts)
train_opts <- get_default_training_options(MOFAobject)
train_opts$convergence_mode <- "medium"
train_opts$seed <- 42
mofa <- prepare_mofa(MOFAobject, model_options = model_opts)

MOFAobject.trained <- run_mofa(mofa,use_basilisk=TRUE,outfile=file.path(getwd(),"model_mofa.hdf5"))


#r2

r2 <- MOFAobject.trained@cache$variance_explained$r2_per_factor[[1]]

plot_variance_explained(MOFAobject.trained,max_r2 = 50)+
  labs(title = "Variance explainded rate of factors")+
  theme(axis.text.x = element_text(vjust = 0.55,hjust = 0.55,size = 10),
        axis.text.y = element_text(hjust = 0.55,size = 10),
        axis.title = element_text(size = 10),
        plot.title =element_text(size = 11,hjust = 0.5, vjust = 0.5),
        legend.text = element_text(size = 10),
        legend.position = "right",
        legend.title = element_text(size = 10))


#factor values and weights

MOFAfactors <- get_factors(MOFAobject.trained,factors = "all",as.data.frame =T)
MOFAweights <- get_weights(MOFAobject.trained, views = "all", factors = "all", as.data.frame =T)

plot_top_weights(MOFAobject.trained,view = "RNA-Seq",factor = 3,nfeatures =5)
plot_top_weights(MOFAobject.trained,view = "Proteomics",factor = 3,nfeatures =5)
plot_top_weights(MOFAobject.trained,view = "Metabolomics",factor = 3,nfeatures =5)



###----------------------------------------------------###-----------------------------------------------###



####O2PLS####

library(OmicsPLS)

set.seed(123)
crossval_o2m(diff_pro_scale,diff_metab_scale ,2:5,1:3,1:3,nr_folds = 10)
pro_metab_modelfit <- o2m(diff_pro_scale, diff_metab_scale, 4, 2, 3)
print(pro_metab_modelfit)

pro_metab_modelfit$R2X
pro_metab_modelfit$R2Y
pro_metab_modelfit$R2Xcorr
pro_metab_modelfit$R2Ycorr

diff_pro_loading <- data.frame(pro_metab_modelfit$W.)
diff_metab_loading <- data.frame(pro_metab_modelfit$C.)



###----------------------------------------------------###-----------------------------------------------###



####Fig2####
library(reshape2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggvenn)
library(ggsignif)
library(ggpubr)
library(ggbeeswarm)


#pls-da plot

ggplot(plsda_data,aes(x = p1,y = p2,colour = Group))+
  geom_point(aes(fill=Group),size = 3,stroke=0.8,shape=21,color="black")+
  labs(x=paste0("t1(",round(plsda@modelDF[1,1]*100,2),"%)"),
       y=paste0("t2(",round(plsda@modelDF[2,1]*100,2),"%)"))+
  stat_chull(geom="polygon",aes(group=Group,color=Group,fill=Group),alpha=0.1)+theme_bw(base_size = 13)+
  theme(legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 12,color="black"))+
  scale_color_manual(values = c("#49B2C7","#F6948D", "#89BC96"))+
  scale_fill_manual(values = c("#49B2C7","#F6948D", "#89BC96"))



#multi-volcano

col_min<-data.frame(x=c("DbCM vs Healthy","CM vs Healthy","DbCM vs CM"),y=c(-5,-5,-5))
col_max<-data.frame(x=c("DbCM vs Healthy","CM vs Healthy","DbCM vs CM"),y=c(7,7,7))
dfbar<-data.frame(x=c("DbCM vs Healthy","CM vs Healthy","DbCM vs CM"),y=0,
                  label=c("DbCM vs Healthy","CM vs Healthy","DbCM vs CM"))


ggplot()+geom_col(col_min, mapping=aes(x=x, y=y),width=0.8,fill="white",alpha=0.3,show.legend=F)+
  geom_col(data = col_max,mapping=aes(x=x, y=y),width=0.8,fill="white",alpha=0.3,show.legend=F)+
  theme_minimal(base_size = 10)+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "right",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 12,color="black"))+
  scale_x_discrete(limits = c("DbCM vs Healthy","CM vs Healthy","DbCM vs CM"))+
  geom_jitter(data = data,aes(x = Group, y = log2FoldChange,color=Type), size = 2,width =0.4,alpha=0.8)+
  scale_color_manual(values = c("#49B2C7","#F6948D"))+
  geom_text_repel(data=data,aes(x = Group, y = log2FoldChange,label=Label),color="grey20",size=3)+
  geom_tile(data = dfbar,aes(x=x,y=y),width=0.8, height=0.8,color = "black",fill = "#DADADA",alpha = 0.4,show.legend = F)+
  labs(x=" ",y="log2FoldChange")+geom_text(data=dfbar, aes(x=x,y=y,label=label),size =4,color ="black")



#gsea bubble plot

ggplot(data, aes(Group,Pathway,fill=NES)) +
  geom_point(aes(size=`-Log(qvalue)`),stroke=0.6,shape=21,color="black")+theme_bw(base_size = 10)+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "right",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black",angle = 90,vjust = 0.3),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 12,color="black"))+
  scale_fill_gradient2(low = "#49B2C7",high ="#F6948D",mid = "white")+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=1))+
  scale_x_discrete(limits = c("DbCMvsHealthy","CMvsHealthy","DbCMvsCM"))+
  scale_size_continuous(range = c(2,5))+facet_grid(~Data)


#venn

ggvenn(list("DbCM vs CM"=DEGid_DvsC,"DbCM vs Healthy"=DEGid_DvsH,"CM vs Healthy"=DEGid_CvsH),
       show_elements = F,show_percentage = F,fill_color = c("#ECA8A9","#74AED4","#B9B1D4"),
       stroke_color = "white",stroke_size = 1.2,text_size = 6,set_name_size = 6)


#scatter plot

ggplot(data,aes(Group,Proportion))+
  geom_beeswarm(aes(color = Group),size = 2.5, alpha = 0.6,cex =3,method = "centre")+
  stat_summary(fun= median,geom = 'crossbar',width = 0.5, size = 0.5, color = 'black')+
  stat_summary(fun.data=function(x) median_hilow(x,0.5),geom='errorbar',width=0.4, size=0.5,color='black')+
  scale_color_manual(values = c("#A498CB","#3686C9","#ce3138"))+theme_classic()+
  labs(x=" ",y="Cibersort M1-Mø proportion")+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 12,color="black"))+
  stat_compare_means(comparisons = list(c("CM","DbCM"),c("Healthy","DbCM"),c("Healthy","CM")),
                     method = "wilcox.test",label = "p.format",
                     label.y = c(0.12,0.15,0.18))+ylim(-0.01,0.2)



###----------------------------------------------------###-----------------------------------------------###



####Fig3####

library(pheatmap)
library(ComplexHeatmap)

#enrichment bar plot

ggplot(data,aes(reorder(Description,'-logp',decreasing=T),logp,fill=Group))+
  geom_col(width = 0.8)+coord_flip()+scale_fill_manual(values = c("#bbd1e7","#b0d992"))+
  theme_classic(base_size = 10)+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "top",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 10,color="black"))+labs(x=NULL,y="-log(p value)")+
  geom_hline(yintercept = c(0),linetype=2)


ggplot(data,aes(reorder(Description,'-logp',decreasing=T),'-logp')) +
  coord_flip() +geom_col(aes(fill='-logp'), width = 0.1)+
  geom_point(aes(size =2,color='-logp')) +
  theme_bw(base_size = 10)+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "right",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 10,color="black"))+
  scale_fill_gradient2(low = "#49B2C7",high ="#F6948D",mid = "white")+
  scale_color_gradient2(low = "#49B2C7",high ="#F6948D",mid = "white")+ylim(-8,8)+
  labs(x=NULL,y="log(p value)")+geom_hline(yintercept = c(0),linetype=2)+
  geom_text(x = 12, y = 5, label = "Down", size = 4, color = "#49B2C7")+
  geom_text(x =5, y = -5, label = "Up", size = 4, color = "#F6948D")



#scatter plot for 2D annotation

ggplot(data,aes(x=logFC_DH,y=logFC_CH))+
  geom_point(aes(color=Group),size=3)+xlab("protein DvsNF")+ylab("Protein CvsNF")+
  xlim(-1,1)+ylim(-0.7,0.7)+
  scale_color_manual(values=c("#E7524C","#2191A8"))+theme_classic()+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 10,color="black"))+
  geom_vline(xintercept = 0,lty=2)+geom_hline(yintercept = 0,lty=2)+
  geom_text_repel(data =data,label=data$Label)



ggplot(data,aes(x=logFC_rna,y=logFC_p))+
  geom_point(aes(color=Group),size=3)+xlab("mRNA DvsNF")+ylab("Protein DvsNF")+xlim(-0.6,0.6)+ylim(-0.6,0.6)+
  scale_color_manual(values=c("#F6948D","#89BC96","#B9B1D4","#49B2C7"))+
  theme_classic()+theme(axis.line.y = element_line(color = "black", size = 0.5),
                        legend.position = "right",panel.grid = element_blank(),
                        legend.text = element_text(size = 10,color="black"),
                        legend.title = element_text(size = 10,color="black"),
                        axis.text.x = element_text(size = 10,color="black"),
                        axis.text.y = element_text(size = 10,color="black"),
                        axis.title = element_text(size = 10,color="black"))+
  geom_vline(xintercept = 0,lty=2)+geom_hline(yintercept = 0,lty=2)+
  geom_text_repel(data=data,label=data$Label)



#heatmap

pheatmap(as.matrix(collagen_expr),cluster_rows = T,cluster_cols = F,
         color=colorRampPalette(c("#1F658B","white", "#E7524C"))(50),cellwidth = 10,
         show_colnames = T,border_color = "#DADADA",scale = "row",show_rownames =T,gaps_col = c(11,21))



###----------------------------------------------------###-----------------------------------------------###




####Fig5####

#Stacked bar chart

ggplot(data,aes(Type,Percentage,fill=reorder(Class,Percentage,decreasing=T)))+
  geom_bar(stat="identity",position="stack", color="black", width=0.5,linewidth=0.2,alpha=0.8)+
  scale_fill_manual(values = c("Alcohol and amines" = "#1F658B",
                               "Flavonoids" = "#F9B9A4",
                               "TG-triglycerides" = "#CE3138",
                               "Amino acid and Its metabolites" = "#B4C540",
                               "Carbohydrates and Its metabolites" = "#B8CCE4",
                               "Nucleotide And Its metabolites" = "#5989A5",
                               "Alkaloids" = "#E37744",
                               "Aldehyde,Ketones,Esters" = "#E0E2D2",
                               "Hormones and hormone related compounds" = "#b0d992",
                               "Others" = "#6F93CC",
                               "Benzene and substituted derivatives" = "#C0D9AF",
                               "Organic acid And Its derivatives" = "#FFCCC6",
                               "Heterocyclic compounds" = "#6D72BB",
                               "Sphingolipids" = "#3686C9",
                               "Glyceride" = "#F3C661",
                               "CoEnzyme and vitamins" = "#E7524C",
                               "Fatty Acid" = "#E75C3E",
                               "Glycerophospholipids" = "#A498CB",
                               "Alcohol and amines" = "#74AED4",
                               "Tryptamines,Cholines,Pigments"="#2191A8",
                               "Sterol lipids"="#DADADA",
                               "Bile acids"="#ECA8A9",
                               "Terpenoids"="#B9B1D4"))+
  theme_bw(base_size = 10)+theme(axis.line.y = element_line(color = "black", size = 0.5),
                                 legend.position = "none",panel.grid = element_blank(),
                                 legend.text = element_text(size = 10,color="black"),
                                 legend.title = element_text(size = 10,color="black"),
                                 axis.text.x = element_text(size = 10,color="black"),
                                 axis.text.y = element_text(size = 10,color="black"),
                                 axis.title = element_text(size = 10,color="black"))




#rose chart

ggplot(data, mapping=aes(x =Class, y =Count,fill=Regulation))+
  geom_bar(stat="identity",position='stack',color="black",alpha=0.6)+
  coord_polar()+theme_light(base_size = 10)+ylab(" Count") +xlab("")+
  theme(legend.position = "right")+scale_y_log10()+
  scale_fill_manual(values = c("#F4EEE9","#2191A8","#F7BAAD"))




###----------------------------------------------------###-----------------------------------------------###




####Fig6####

library(ggraph)
library(tidygraph)
library(ggnewscale)
library(RColorBrewer)
library(circlize)

#circle plot

ggplot(data,aes(x=3,y=Percentage,fill=Pathway))+
  geom_col(width = 1.5,color = 'white', alpha = 0.8)+coord_polar(theta = "y")+
  xlim(c(0.2, 3.8))+
  scale_fill_manual(values =c("#fccccb","#bdb5e1","#b0d992","#f9d580","#99b9e9","#e3716e","#eca680"))+
  theme_void()+
  theme(legend.title = element_text(size = 10),legend.text = element_text(size = 10))+
  geom_text(aes(label = paste0(round(Percentage,2), '%')),
            position = position_stack(vjust = 0.5),size = 3)


#correlation network

ggraph(data,layout='linear',circular=T) +
  geom_edge_arc(aes(edge_colour=cor),edge_width=0.75, edge_alpha=1)+
  scale_edge_color_gradient2(high = "#F6948D",low = "#0074B3",midpoint = 0)+
  geom_node_point(aes(size=Freq,fill = Type),shape=21,alpha=0.7)+
  scale_fill_manual(values = c("#c0db82","#49B2C7"))+
  geom_node_text(aes(x = x*1.1, y=y*1.1,color=Regulation,label=Name,
                     angle=-((-node_angle(x, y) + 90) %% 180) + 90),
                 size=3,hjust='outward')+
  scale_color_manual(values = c("#0074B3","#F6948D"))+
  coord_cartesian(xlim=c(-2,2),ylim = c(-2,2))+
  scale_edge_width_continuous(range = c(-1,1))+
  theme_graph()+theme(legend.position =c(0.99,0.5))


#liner regression 

ggscatter(data, x="ACSL1",y="BNIP3L",add = "reg.line",conf.int = TRUE, 
                   add.params = list(color = "#74AED4",fill = "#a8cee5"))+
  stat_cor(method = "spearman",color="black")+ theme_classic()+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 10,color="black"))

ggscatter(data, x="FASN",y="BNIP3",add = "reg.line",conf.int = TRUE, 
                   add.params = list(color = "#e3716e",fill = "#ECA8A9"))+
  stat_cor(method = "spearman",color="black")+ theme_classic()+
  theme(axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title = element_text(size = 10,color="black"))



#chord plot

col_fun <- colorRamp2(c(-1,0,1),c("#74AED4","white","#ECA8A9"), transparency=0.2)
chordDiagram(CAR_acsl1_bnip3l_cor,
             grid.col=c("#ECA8A9","#74AED4","#2191A8","#FD9033",  "#B4C540"),
             big.gap=50,col=col_fun,link.lwd = 1, link.lty = 2,link.border = NA,
             annotationTrack="grid",
             preAllocateTracks=list(track.height=max(strwidth(unlist(dimnames(CAR_acsl1_bnip3l_cor))))))

circos.track(track.index=1,panel.fun=function(x,y){
  circos.text(CELL_META$xcenter,CELL_META$ylim[1],CELL_META$sector.index,
              facing="clockwise",niceFacing=TRUE,adj=c(0,1),cex=0.8)},bg.border=NA)


lgd_links=Legend(at=c(-1,-0.5,0,0.5,1),col_fun=col_fun,title="cor")
draw(lgd_links, x = unit(0.85, "npc"), y = unit(0.5, "npc"))




###----------------------------------------------------###-----------------------------------------------###




####Fig7####

ggplot()+geom_bar(data,aes(x=pvalue,y=Description,fill=Factor,alpha=0.6),width = 0.5, stat='identity')+
  theme_classic()+
  scale_x_continuous(expand = c(0,0))+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_line(color = "black", size = 0.5),
        legend.position = "none",panel.grid = element_blank(),
        legend.text = element_text(size = 10,color="black"),
        legend.title = element_text(size = 10,color="black"),
        axis.text.x = element_text(size = 10,color="black"),
        axis.title = element_text(size = 10,color="black")) + 
  geom_text(data,aes(x=0.05,y=Description,label=Description),size=3.8,hjust = 0)+
  geom_text(data,aes(x=0.05,y=Description,label=Symbols),size=3,hjust = 0,vjust = 2.5)+
  labs(y=c("Factor3                                                    Factor2"),x="-Log10(pvalue)")+
  scale_fill_manual(values = c( "#89BC96","#FFCA5C"))





