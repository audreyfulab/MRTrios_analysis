library(data.table)
library(tidyverse)

setwd("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_analysis/raw_Data_Methyl")
cna         <- fread('data_CNA.txt', data.table = F)
gene.exp    <- fread('data_RNA_Seq_v2_mRNA_median_all_sample_Zscores.txt', data.table = F)
TCGA.meth   <- fread("split.names.TCGA.meth.logit.txt", data.table = F)
trios       <- fread("trio.final.protein.coding.txt")
clinical    <- fread("names.pos.patient2.txt", header = FALSE)


com.ind <- intersect(
  intersect(colnames(gene.exp)[3:ncol(gene.exp)],
            colnames(TCGA.meth)[5:ncol(TCGA.meth)]),
  colnames(cna)[3:ncol(cna)])

unique_id <- intersect(com.ind, clinical$V1)

clinical_filter <- clinical %>%
  arrange(match(V1, unique_id)) %>%
  filter(V1 %in% unique_id)

age  <- clinical_filter$V2
race <- clinical_filter$V3

# ── Treat empty/blank/placeholder values as NA ─────────────
# fread() already turns truly empty numeric cells into NA, but
# values stored as blank strings ("", " ") or literal "NA"/"NULL"
# text survive as character data. Normalize all of these to NA
# before they're used as confounders.
age  <- trimws(as.character(age))
race <- trimws(as.character(race))
age[age   %in% c("", "NA", "NULL", "N/A")]  <- NA
race[race %in% c("", "NA", "NULL", "N/A")]  <- NA
age <- suppressWarnings(as.numeric(age))

cna_filter <- cna %>%
  mutate(cna.row = rownames(cna)) %>%
  filter(cna.row %in% unique(trios$cna.row)) %>%
  select(cna.row, all_of(unique_id))

exp_filter <- gene.exp %>%
  mutate(gene.row = rownames(gene.exp)) %>%
  filter(gene.row %in% unique(trios$gene.row)) %>%
  select(gene.row, all_of(unique_id))

meth_filter <- TCGA.meth %>%
  mutate(meth.row = rownames(TCGA.meth)) %>%
  filter(meth.row %in% unique(trios$meth.row)) %>%
  select(meth.row, all_of(unique_id))

##  read the saved filter cna,exp,meth data
setwd("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_analysis/output_Data_2026")
cna_filter <- fread("pos_cna.txt")
exp_filter <- fread("pos_exp.txt")
meth_filter <- fread("pos_meth.txt")

# ── Paths (defined once) ──────────────────────────────────────────────────────
DATA_DIR <- "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA"
RAW_DIR  <- "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_analysis/raw_Data_Methyl"
FIG_DIR  <- "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Figure"

# ── Load model result_baycns (loaded once) ─────────────────────────────────────────
model_pos     <- fread(file.path(DATA_DIR, "Output_posER_BRCA/posER_BRCA_trio_Model_results_ALL_with_BH_fdr_qval_byLZ.txt"))
model_neg     <- fread(file.path(DATA_DIR, "Output_negER_BRCA/negER_BRCA_trio_Model_results_ALL_with_BH_fdr_qval_byLZ.txt"))
model_pos_loc <- readRDS(file.path(DATA_DIR, "Output_posER_BRCA/LZ_trio_results_pos_ALL_with_BH_fdr_qval_with_location.rds"))
model_neg_loc <- readRDS(file.path(DATA_DIR, "Output_negER_BRCA/LZ_trio_results_neg_ALL_with_BH_fdr_qval_with_location.rds"))


###For m0.1(C -> E):###
#Fliter the M0.1 model datasets
# mod0_1 <- model_pos  %>% filter(Inferred.Model=="M0.1",Inferred.Model.BH_fdr=="M0.1",Inferred.Model.qval=="M0.1")
mod0_1 <- model_pos  %>% filter(Inferred.Model=="M0.1",Inferred.Model.BH_fdr=="M0.1")

head(mod0_1,3)
#Running the trio_row number#270001
trios[270001,]
#meth.row, cna.row and gene.row should contain numbers for you to use in scatterplots!
#make sure these values are not in "lists"
#Find the correlation value of 2 varibales
# dat_m0_1 <- data.frame(CNA=unlist(positive_CNA[264,]),Meth=unlist(positive_meth[462699,]),GE=unlist(positive_GE[1197,]))
dat_m0_1 <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==264) %>% select(-cna.row)),
                       Meth=unlist(meth_filter %>% filter(meth.row==462699) %>% select(-meth.row)),
                       GE=unlist(exp_filter %>% filter(gene.row==1197) %>% select(-gene.row)))

dim(dat_m0_1)
cor(dat_m0_1$GE,dat_m0_1$Meth)
cor(dat_m0_1$CNA,dat_m0_1$GE)
cor(dat_m0_1$CNA,dat_m0_1$Meth)

##ggplot2##

#plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8)
library(ggplot2)
library(patchwork)
# Scatterplot GE & Meth
p01_1=ggplot(dat_m0_1,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M0.1 Gene Expression v. Methylation',subtitle = "(r=0.118)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(dat_m0_1, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M0.1 CNA v. GE', subtitle = "(r=0.327)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(dat_m0_1, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M0.1 CNA v. Methylation', subtitle = "(r=0.120)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)
ggsave("Pos_M0.1.pdf")

## M1.1
### trio: 135939
model_pos %>% filter(trio_row==135939)

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==135939) %>% pull(cna.row)) %>% select(-cna.row)),
                       Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==135939) %>% pull(meth.row)) %>% select(-meth.row)),
                       GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==135939) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth)
cor(trio_df$CNA,trio_df$GE)
cor(trio_df$CNA,trio_df$Meth)

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r=-0.6762893)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r=0.08559773)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r=0.02036697)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)
ggsave("Pos_M1.1.pdf")


result_baycn <- fread("/Users/lianzuo/Downloads/trios_sample_baycn.csv")

### trio: 15
model_pos %>% filter(trio_row==15)
trioRow==15

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth)
cor(trio_df$CNA,trio_df$GE)
cor(trio_df$CNA,trio_df$Meth)

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r=)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r=)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r=)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)


trioRow=99

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth)
cor(trio_df$CNA,trio_df$GE)
cor(trio_df$CNA,trio_df$Meth)

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r=)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r=)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r=)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)

model_BLCA <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BLCA/Output_BLCA/BLCA_trio_Model_result_baycns_ALL_with_BH_fdr_qval_byLZ.txt")
model_LIHC <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_LIHC/Output_LIHC/LIHC_trio_Model_result_baycns_ALL_with_BH_fdr_qval_byLZ.txt")

table(result_baycn$Inferred.Model,result_MRGN$Inferred.Model.BH_fdr)
Noconfounder_pos %>% filter(trio_row==15)

sum(table(model_pos$Inferred.Model.BH_fdr))
table(model_pos$Inferred.Model.BH_fdr)/292525

a3 <- table(result_baycn$Inferred.Model, result_MRGN$Inferred.Model.BH_fdr)
a3_df <- as.data.frame.matrix(a3)
a3_df <- cbind(baycn_model = rownames(a3_df), a3_df)
fwrite(a3_df, "/Users/lianzuo/Desktop/posER_brca_baycn_MRGN_confusion_matrix.csv")


model_pos %>% filter(trio_row==15)

result_baycn=fread("/Users/lianzuo/Downloads/trios_sample_baycn.csv")
result_MRGN=head(model_pos,4213)
colnames(result_MRGN)[24]="Inferred.Model_raw"
df_result_combine=result_MRGN %>% left_join(result_baycn,by=c("trio_row","meth.row","cna.row","gene.row","Total.PC.Count"))
colnames(df_result_combine)[51]="baycn_Inferred.Model"
a1=df_result_combine %>% filter(Inferred.Model.BH_fdr=="M1.1",baycn_Inferred.Model=="M2.1")

fwrite(a1,"trio_156samples_MRGN_M1.1_baycn_M2.1.csv")


#a2=posER_brca_M0.1_M0.2_byMRGN_vs_M3_M4_by_baycn.csv is the 300 subset of combined MRGN and baycn 4213 samples result : 
# MRGN classified the model (M0.1 or M0.2), while baycn independently classified as the model (M3 or M4)

a2=df_result_combine %>%
  filter(Inferred.Model.BH_fdr %in% c("M0.1", "M0.2")) %>% filter(
    baycn_Inferred.Model %in% c("M3", "M4"))

fwrite(a2, "/Users/lianzuo/Desktop/posER_brca_M0.1_M0.2_byMRGN_vs_M3_M4_by_baycn.csv")

a2=fread("/Users/lianzuo/Desktop/posER_brca_M0.1_M0.2_byMRGN_vs_M3_M4_by_baycn.csv")


Noconfounder_pos <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Output_posER_BRCA/NoConfounder_Clinical_trio_posER_BRCA_results_ALL_missPart57.txt")

Noconfounder_pos_filter <- Noconfounder_pos %>% mutate(InferModel_Noconfounder=Inferred.Model) %>% select(trio_row,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth,InferModel_Noconfounder) 

model_pos_loc_full <- model_pos_loc %>% left_join(Noconfounder_pos_filter,by="trio_row")

m1.1_interset <- model_pos_loc_full %>% filter(Inferred.Model=="M1.1",Inferred.Model.BH_fdr=="M1.1",Inferred.Model.qval=="M1.1",InferModel_Noconfounder=="M1.1")

m1.1_interset_filter <- m1.1_interset %>% select(trio_row,cna.row,gene.row,meth.row,Total.PC.Count,Confounders,Inferred.Model,Inferred.Model.BH_fdr,Inferred.Model.qval,InferModel_Noconfounder,Name,Gene.name,UCSC_RefGene_Group,Group,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth) %>% distinct()
library(tidyverse)
df <- m1.1_interset_filter %>% select(-c(UCSC_RefGene_Group,Group)) %>% distinct()

df_interest=df %>% filter(abs(cor_CNA_Exp) < abs(cor_CNA_Meth)) %>%
  arrange(desc(abs(cor_CNA_Meth) - abs(cor_CNA_Exp)))
## trio: 213934,213938,213944 only 3 trios have cor_C_M: 0.2 > cor_C_E :0.1
## around 10~11k trios result m1.1 result affected and not affected by confounders.

trioRow=213934

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs")
cor(trio_df$CNA,trio_df$GE, use = "complete.obs")
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs")

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r= -0.5890477)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r= 0.1220043)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r= -0.2474198)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)

# ==================================================================================================================================================================

trioRow=213938

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs")
cor(trio_df$CNA,trio_df$GE, use = "complete.obs")
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs")

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r= -0.5194308)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r= 0.1220043)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r= -0.2077591)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)

# ==================================================================================================================================================================


# ==================================================================================================================================================================

trioRow=213944

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs")
cor(trio_df$CNA,trio_df$GE, use = "complete.obs")
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs")

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r= -0.4814745)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r= 0.1220043)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r= -0.2038931)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)
## saved: 5*7 Portrait trio*_cor_scatter_plot.pdf
# ==================================================================================================================================================================

m1.2_interset <- model_pos_loc_full %>% filter(Inferred.Model=="M1.2",Inferred.Model.BH_fdr=="M1.2",Inferred.Model.qval=="M1.2",InferModel_Noconfounder=="M1.2")

m1.2_interset_filter <- m1.2_interset %>% select(trio_row,cna.row,gene.row,meth.row,Total.PC.Count,Confounders,Inferred.Model,Inferred.Model.BH_fdr,Inferred.Model.qval,InferModel_Noconfounder,Name,Gene.name,UCSC_RefGene_Group,Group,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth) %>% distinct()

df_m1.2 <- m1.2_interset_filter %>% select(-c(UCSC_RefGene_Group,Group)) %>% distinct()

df_interest_m1.2=df_m1.2 %>% filter(abs(cor_CNA_Exp) > abs(cor_CNA_Meth)) %>%
  arrange(desc(abs(cor_CNA_Exp) - abs(cor_CNA_Meth)))

# ==================================================================================================================================================================
## Below are inferred to M1.1 without confounder, inferred to M1.2 with confounder effect
## 196 trios 
m1.2_interset2 <- model_pos_loc_full %>% filter(Inferred.Model=="M1.2",Inferred.Model.BH_fdr=="M1.2",Inferred.Model.qval=="M1.2",InferModel_Noconfounder=="M1.1")

m1.2_interset_filter2 <- m1.2_interset2 %>% select(trio_row,cna.row,gene.row,meth.row,Total.PC.Count,Confounders,Inferred.Model,Inferred.Model.BH_fdr,Inferred.Model.qval,InferModel_Noconfounder,Name,Gene.name,UCSC_RefGene_Group,Group,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth) %>% distinct()

df2_m1.2 <- m1.2_interset_filter2 %>% select(-c(UCSC_RefGene_Group,Group)) %>% distinct()

df2_interest_m1.2=df2_m1.2 %>% filter(abs(cor_CNA_Exp) > abs(cor_CNA_Meth)) %>%
  arrange(desc(abs(cor_CNA_Exp) - abs(cor_CNA_Meth)))

# ==================================================================================================================================================================

trioRow=89761
# cor(C_E)

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs") #0.1494763
cor(trio_df$CNA,trio_df$GE, use = "complete.obs") #0.2807822
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs") #-0.04046334

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.2 Gene Expression v. Methylation',subtitle = "(r= 0.149)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.2 CNA v. GE', subtitle = "(r= 0.281)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.2 CNA v. Methylation', subtitle = "(r= -0.040)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)
## saved: 5*7 Portrait M1.2_trio89761_NoconfounderM1.1_cor_plot.pdf

# ==================================================================================================================================================================
## Below are inferred to M1.1 without confounder, inferred to M1.2 with confounder effect
## 164  trios 
m1.1_interset2 <- model_pos_loc_full %>% filter(Inferred.Model=="M1.1",Inferred.Model.BH_fdr=="M1.1",Inferred.Model.qval=="M1.1",InferModel_Noconfounder=="M1.2")

m1.1_interset_filter2 <- m1.1_interset2 %>% select(trio_row,cna.row,gene.row,meth.row,Total.PC.Count,Confounders,Inferred.Model,Inferred.Model.BH_fdr,Inferred.Model.qval,InferModel_Noconfounder,Name,Gene.name,UCSC_RefGene_Group,Group,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth) %>% distinct()

df2_m1.1 <- m1.1_interset_filter2 %>% select(-c(UCSC_RefGene_Group,Group)) %>% distinct()

df2_interest_m1.1=df2_m1.1 %>% filter(abs(cor_CNA_Exp) < abs(cor_CNA_Meth)) %>%
  arrange(desc(abs(cor_CNA_Meth) - abs(cor_CNA_Exp)))

# ==================================================================================================================================================================

trioRow=208243
# cor(C_E)

trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs") #-0.2417344
cor(trio_df$CNA,trio_df$GE, use = "complete.obs") #0.00283551
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs") #0.1824511

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 Gene Expression v. Methylation',subtitle = "(r= -0.2417)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. GE', subtitle = "(r= 0.0028)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M1.1 CNA v. Methylation', subtitle = "(r= 0.1825)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)
## saved: 5*7 Portrait M1.1_trio208243_NoconfounderM1.2_cor_plot.pdf

# ==================================================================================================================================================================

# MRGN inferred raw and adjusted models are all M1.1
m1.1_interset <- model_pos_loc_full %>% filter(Inferred.Model=="M1.1",Inferred.Model.BH_fdr=="M1.1",Inferred.Model.qval=="M1.1")

m1.1_interset_filter <- m1.1_interset %>% select(trio_row,cna.row,gene.row,meth.row,Total.PC.Count,Confounders,Inferred.Model,Inferred.Model.BH_fdr,Inferred.Model.qval,InferModel_Noconfounder,Name,Gene.name,UCSC_RefGene_Group,Group,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth) %>% distinct()
df_m1.1 <- m1.1_interset_filter %>% select(-c(UCSC_RefGene_Group,Group)) %>% distinct()

table(df_m1.1$InferModel_Noconfounder)

# M0.1  M0.2  M1.1  M1.2  M2.1  M2.2    M3    M4 Other 
# 4540    48 11497   164   670    15  1070   680  3152 
# length(unique(df_m1.1$trio_row))
# 21864

# ==================================================================================================================================================================

# MRGN inferred raw and adjusted models are all M1.2
m1.2_interset <- model_pos_loc_full %>% filter(Inferred.Model=="M1.2",Inferred.Model.BH_fdr=="M1.2",Inferred.Model.qval=="M1.2")

m1.2_interset_filter <- m1.2_interset %>% select(trio_row,cna.row,gene.row,meth.row,Total.PC.Count,Confounders,Inferred.Model,Inferred.Model.BH_fdr,Inferred.Model.qval,InferModel_Noconfounder,Name,Gene.name,UCSC_RefGene_Group,Group,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth) %>% distinct()
df_m1.2 <- m1.2_interset_filter %>% select(-c(UCSC_RefGene_Group,Group)) %>% distinct()

table(df_m1.2$InferModel_Noconfounder)
# M0.1  M0.2  M1.1  M1.2  M2.1  M2.2    M3    M4 Other 
# 41   384   196  1399    49    90   116   264  1432

# length(unique(df_m1.2$trio_row))
# 3989


trioRow=76
# cor(C_E)

## trio:76, InferredModel_raw = "M0.1",InferModel.BH = "M0.1", baycn_Model="M3"
trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs") #0.1928472
cor(trio_df$CNA,trio_df$GE, use = "complete.obs") #0.7435656
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs") #0.2120911

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M0.1 Gene Expression v. Methylation',subtitle = "(r= 0.1928)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M0.1 CNA v. GE', subtitle = "(r= 0.7436)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M0.1 CNA v. Methylation', subtitle = "(r= 0.2121)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)

## Saved: /Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Figure/trio_76_posER_brca_M0.1_MRGN_baycn_M3.pdf

a_nocon=Noconfounder_pos %>% filter(trio_row %in% baycn$trio_row)
a_no=a_nocon %>% select(trio_row,cor_CNA_Exp,cor_CNA_Meth,cor_Exp_Meth,Inferred.Model)
colnames(a_no)[5]="Inferred.Model_NoConfounder"
com=baycn %>% left_join(a_no ,by="trio_row")
a_MRGN=a2 %>% select(trio_row,Inferred.Model.BH_fdr,Inferred.Model_raw,Inferred.Model.qval)
final_com=com %>% left_join(a_MRGN,by="trio_row")

## trio:584

trioRow=584
# cor(C_E)

## trio:584, InferredModel_raw = "M0.2",InferModel.BH = "M0.2", baycn_Model="M3"
trio_df <- data.frame(CNA=unlist(cna_filter %>% filter(cna.row==model_pos %>% filter(trio_row==trioRow) %>% pull(cna.row)) %>% select(-cna.row)),
                      Meth=unlist(meth_filter %>% filter(meth.row==model_pos %>% filter(trio_row==trioRow) %>% pull(meth.row)) %>% select(-meth.row)),
                      GE=unlist(exp_filter %>% filter(gene.row==model_pos %>% filter(trio_row==trioRow) %>% pull(gene.row)) %>% select(-gene.row)))

dim(trio_df)
cor(trio_df$GE,trio_df$Meth, use = "complete.obs") # -0.0083
cor(trio_df$CNA,trio_df$GE, use = "complete.obs") #0.0034
cor(trio_df$CNA,trio_df$Meth, use = "complete.obs") # -0.2071

# Scatterplot GE & Meth
p01_1=ggplot(trio_df,aes(GE,Meth))+geom_point(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M0.2 Gene Expression v. Methylation',subtitle = "(r= -0.0083)", x= 'Gene Expression', y = 'Methylation')
#Boxplot CNA & GE
p01_2 <- ggplot(trio_df, aes(x=factor(CNA), y=GE, color=factor(CNA)))+geom_boxplot()+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))+labs(title = 'M0.2 CNA v. GE', subtitle = "(r= 0.0034)",x = 'Copy Number Alternation', y = 'Gene Expression')
# Boxplot CNA & Meth
p01_3 <- ggplot(trio_df, aes(x=factor(CNA), y=Meth))+geom_boxplot(aes(color=factor(CNA)))+theme_bw()+theme(legend.position="none",plot.title = element_text(size = 10),axis.title.x = element_text(size = 8),  axis.title.y = element_text(size = 8))+labs(title = 'M0.2 CNA v. Methylation', subtitle = "(r= -0.2071)",x = 'Copy Number Alternation', y = 'Methylation')
(p01_1)/(p01_2|p01_3)

## Saved: /Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Figure/trio_584_posER_brca_M0.2_MRGN_baycn_M3.pdf


# ==============================
# Nov 12, 2026 
# ==============================
## bash
awk 'FNR==1 && NR!=1 {next} {print}' trios_batch_{1..59}.csv > baycn_combined_batch_1_59_trios.csv

# Load
library(data.table)
baycn <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/baycn/output.race_chg.PCs_kept.baycn.pos/baycn_combined_batch_1_59_trios.csv")
library(tidyverse)
baycn <- baycn %>% arrange(trio_row)
baycn_1 <- baycn %>% select(-trio_row)
brca_pos <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Output_posER_BRCA_Oct09_2026/posER_BRCA_trio_Model_results_with_stats_v2.txt")

# [31] "Inferred.Model"
colnames(brca_pos)[31]="Inferred.Model_raw"
colnames(baycn)[6] = "baycn_Inferred.Model"
df_combine=brca_pos %>% left_join(baycn,by=c("trio_row","meth.row","cna.row","gene.row","Total.PC.Count"))
## remove baycn_Inferred.Model == NA rows
df_combine_2 <- df_combine %>% filter(!is.na(baycn_Inferred.Model)) ### only 9218 rows matched

trios <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_analysis/raw_Data_Methyl/trio.final.protein.coding.txt")

df_combine_3=brca_pos %>% left_join(baycn,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))
df_combine_3=brca_pos %>% left_join(baycn_1,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))

# Save df_combine_3
fwrite(df_combine_3, "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_combined/combined_MRGN_baycn_posER_BRCA_11132026.csv")

## remove baycn_Inferred.Model == NA rows
df_combine_4 <- df_combine_3 %>% filter(!is.na(baycn_Inferred.Model)) ### 

table(df_combine_4$baycn_Inferred.Model,df_combine_4$Inferred.Model.BH_fdr)
a1=df_combine_4 %>% filter(Inferred.Model.BH_fdr=="M1.1",baycn_Inferred.Model=="M2.1")
a2=df_combine_4 %>% filter(Inferred.Model.BH_fdr=="M1.2",baycn_Inferred.Model=="M2.2")


combined_dir <- "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_combined"
loc_df <- readRDS(file.path(combined_dir, "trio_probe_gene_annot_loc_split_allCancerALL.rds"))
setDT(loc_df)
pos_BRCA_loc <- loc_df %>% filter(Dataset=="posER_BRCA")
df_combine_loc=pos_BRCA_loc %>% left_join(baycn_1,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))
library(dplyr)
df_match <- df_combine_loc %>% filter(baycn_Inferred.Model == Inferred.Model.BH_fdr)

## Draset_levels <- c("All posER_BRCA", "MRGN = baycn")
set_cols   <- c("All posER_BRCA" = "#BDBDBD", "MRGN = baycn" = "#E78AC3")

## Reuse the names the rest of the script expects
cancer_levels <- set_levels
cancer_cols   <- set_cols
out_tag       <- "posER_BRCA_all_vs_baycn"w matched MRGN with baycn Figure1 and figure2



# ==============================
# Nov 24, 2026 
# ==============================

### =========== brca_pos ===========
## bash
awk 'FNR==1 && NR!=1 {next} {print}' trios_batch_{1..59}.csv > baycn_combined_batch_1_59_trios.csv

# Load
library(data.table)
baycn <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/baycn/output.race_chg.PCs_kept.baycn.pos/baycn_combined_batch_1_59_trios.csv")
library(tidyverse)
baycn <- baycn %>% arrange(trio_row)
colnames(baycn)[6] = "baycn_Inferred.Model"

# change Error to Other
baycn <- baycn %>%
  mutate(baycn_Inferred.Model = recode(baycn_Inferred.Model, "Error" = "Other"))

baycn_1 <- baycn %>% select(-trio_row)
brca_pos <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Output_posER_BRCA_Oct09_2026/posER_BRCA_trio_Model_results_with_stats_v2.txt")

# [31] "Inferred.Model"
colnames(brca_pos)[31]="Inferred.Model_raw"

# df_combine=brca_pos %>% left_join(baycn,by=c("trio_row","meth.row","cna.row","gene.row","Total.PC.Count"))
# ## remove baycn_Inferred.Model == NA rows
# df_combine_2 <- df_combine %>% filter(!is.na(baycn_Inferred.Model)) ### only 9218 rows matched

trios <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_analysis/raw_Data_Methyl/trio.final.protein.coding.txt")

# df_combine_3=brca_pos %>% left_join(baycn,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))
df_combine_pos=brca_pos %>% left_join(baycn_1,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))

# Save df_combine_3
fwrite(df_combine_pos, "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_combined/combined_MRGN_baycn_posER_BRCA_11242026.csv")

## remove baycn_Inferred.Model == NA rows
pos_BRCA_combine <- df_combine_pos %>% filter(!is.na(baycn_Inferred.Model)) ### 

# == PosER_BRCA confusion table baycn & MRGN 
table(pos_BRCA_combine$baycn_Inferred.Model,pos_BRCA_combine$Inferred.Model.BH_fdr)
a1=df_combine_4 %>% filter(Inferred.Model.BH_fdr=="M1.1",baycn_Inferred.Model=="M2.1")
a2=df_combine_4 %>% filter(Inferred.Model.BH_fdr=="M1.2",baycn_Inferred.Model=="M2.2")

### =========== brca_neg ===========
## bash
cd /Users/lianzuo/LZ/ResearchProject/Fulab/baycn/output.race_chg.PCs_kept.baycn.neg
awk 'FNR==1 && NR!=1 {next} {print}' trios_batch_{1..59}.csv > baycn_neg_combined_batch_1_59_trios.csv

# Load
library(data.table)
baycn_neg <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/baycn/output.race_chg.PCs_kept.baycn.neg/baycn_neg_combined_batch_1_59_trios.csv")
library(tidyverse)
baycn_neg <- baycn_neg %>% arrange(trio_row)
colnames(baycn_neg)[6] = "baycn_Inferred.Model"

# change Error to Other
baycn_neg <- baycn_neg %>%
  mutate(baycn_Inferred.Model = recode(baycn_Inferred.Model, "Error" = "Other"))

baycn_neg_1 <- baycn_neg %>% select(-trio_row)
brca_neg <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Output_negER_BRCA_Oct09_2026/negER_BRCA_trio_Model_results_with_stats_v2.txt")

# [31] "Inferred.Model"
colnames(brca_neg)[31]="Inferred.Model_raw"

# df_combine=brca_pos %>% left_join(baycn,by=c("trio_row","meth.row","cna.row","gene.row","Total.PC.Count"))
# ## remove baycn_Inferred.Model == NA rows
# df_combine_2 <- df_combine %>% filter(!is.na(baycn_Inferred.Model)) ### only 9218 rows matched

trios <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_analysis/raw_Data_Methyl/trio.final.protein.coding.txt")

# df_combine_3=brca_pos %>% left_join(baycn,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))
df_combine_3=brca_neg %>% left_join(baycn_neg_1,by=c("meth.row","cna.row","gene.row","Total.PC.Count"))
# df_combine_3=brca_neg %>% left_join(baycn_neg_1,by=c("meth.row","cna.row","gene.row"))
# Save df_combine_3
fwrite(df_combine_3, "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_combined/combined_MRGN_baycn_negER_BRCA_11242026.csv")

## remove baycn_Inferred.Model == NA rows
neg_BRCA_combine <- df_combine_3 %>% filter(!is.na(baycn_Inferred.Model)) ### 
# ==== NegER_BRCA confusion table baycn & MRGN ======
table(neg_BRCA_combine $baycn_Inferred.Model,neg_BRCA_combine $Inferred.Model.BH_fdr)

a1=df_combine_4 %>% filter(Inferred.Model.BH_fdr=="M1.1",baycn_Inferred.Model=="M2.1")
a2=df_combine_4 %>% filter(Inferred.Model.BH_fdr=="M1.2",baycn_Inferred.Model=="M2.2")

