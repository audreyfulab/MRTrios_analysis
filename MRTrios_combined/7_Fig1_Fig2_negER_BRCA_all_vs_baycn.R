##############################################################
# Figure 1 & 2: negER_BRCA, all trios vs MRGN = baycn agreement
#
# Compares two sets of negER_BRCA trios:
#   "All negER_BRCA" : every trio in neg_BRCA_loc
#   "MRGN = baycn"   : trios whose MRGN model (Inferred.Model.BH_fdr)
#                      equals the baycn model (baycn_Inferred.Model)
# The set label is stored in the Dataset column, so each figure draws the
# two sets where the original script drew the four cancers.
#
# Requires: baycn_1 already in the workspace, with columns
#   meth.row, cna.row, gene.row, Total.PC.Count, baycn_Inferred.Model
##############################################################

library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)


### ===Bash baycn_neg merge===========
# ==============================================================================================================
cd /Users/lianzuo/LZ/ResearchProject/Fulab/baycn/output.race_chg.PCs_kept.baycn.neg
awk 'FNR==1 && NR!=1 {next} {print}' trios_batch_{1..59}.csv > baycn_neg_combined_batch_1_59_trios.csv
# ==============================================================================================================

# Load
baycn_neg <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/baycn/output.race_chg.PCs_kept.baycn.neg/baycn_neg_combined_batch_1_59_trios.csv")
baycn_neg <- baycn_neg %>% arrange(trio_row)
colnames(baycn_neg)[6] = "baycn_Inferred.Model"

# change Error to Other
baycn_neg <- baycn_neg %>%
  mutate(baycn_Inferred.Model = recode(baycn_Inferred.Model, "Error" = "Other"))

baycn_neg_1 <- baycn_neg %>% select(-trio_row)
#brca_neg <- fread("/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_BRCA/Output_negER_BRCA_Oct09_2026/negER_BRCA_trio_Model_results_with_stats_v2.txt")
# [31] "Inferred.Model"
#colnames(brca_neg)[31]="Inferred.Model_raw"


# ======================= 0. Input =======================
combined_dir <- "/Users/lianzuo/LZ/ResearchProject/Fulab/MRTrios_combined"
loc_df <- readRDS(file.path(combined_dir, "trio_probe_gene_annot_loc_split_allCancerALL.rds"))
setDT(loc_df)

## All negER_BRCA trios
neg_BRCA_loc <- loc_df[Dataset == "negER_BRCA"]

## Add the baycn call, then keep trios where MRGN and baycn agree
join_keys <- c("meth.row", "cna.row", "gene.row", "Total.PC.Count")

df_combine_loc <- neg_BRCA_loc %>% left_join(baycn_neg_1, by = join_keys)
setDT(df_combine_loc)
df_match <- df_combine_loc[baycn_Inferred.Model == Inferred.Model.BH_fdr]

## Output folder (figures and tables are saved here)
fig_dir <- file.path(combined_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)
setwd(fig_dir)

## Analysis columns (change here only if your names differ)
cor_col   <- "cor_exp_meth"
model_col <- "Inferred.Model.BH_fdr"

stopifnot(all(c("Dataset", "Location", "IlmnID", "Gene.name",
                cor_col, model_col) %in% names(df_match)))

# ======================= 1. Settings =======================
## The two sets play the role of the cancers in the original script.
cancer_levels <- c("All negER_BRCA", "MRGN = baycn")
#cancer_cols   <- c("All negER_BRCA" = "#BDBDBD", "MRGN = baycn" = "#E78AC3")
cancer_cols   <- c("All negER_BRCA" = "#33A02C", "MRGN = baycn" = "#E78AC3")
out_tag       <- "negER_BRCA_all_vs_baycn"

## Six Illumina gene regions in gene order (upstream -> downstream)
loc_levels <- c("TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR")
loc_labels <- c("TSS1500", "TSS200", "5'UTR", "1st exon", "Gene body", "3'UTR")

loc_cols   <- setNames(c("#E69F00", "#F0C35A", "#009E73", "#7FCDBB", "#56B4E9", "#CC79A7"),
                       loc_labels)
model_cols <- c(M0.1 = "#A6CEE3", M0.2 = "#1F78B4", M1.1 = "#B2DF8A", M1.2 = "#33A02C",
                M2.1 = "#FB9A99", M2.2 = "#E31A1C", M3 = "#FDBF6F", M4 = "#FF7F00",
                Other = "grey75")

## small_cut : boxes in Fig 1C with fewer pairs than this get a "*"
##             (the matched set is small; check print(n_m) and adjust)
## dodge_w   : dodge width shared by boxes and stars in Fig 1C
## label_cut : % labels in Fig 2A only for segments >= this share
small_cut <- 100
dodge_w   <- 0.85
label_cut <- 0.08

base_theme <- theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(colour = "black"))

# ======================= 2. Data =======================
## Same column selection for both tables, plus the set label in Dataset
make_dat <- function(dt, set_name) {
  dt[!is.na(get(cor_col)) & Location %in% loc_levels,
     .(Dataset      = set_name,
       Gene.name, IlmnID, Location,
       cor_exp_meth = get(cor_col),
       Model        = get(model_col))]
}

dat <- rbind(make_dat(neg_BRCA_loc, "All negER_BRCA"),
             make_dat(df_match,     "MRGN = baycn"))

dat[, Dataset  := factor(Dataset,  levels = cancer_levels)]
dat[, Location := factor(Location, levels = loc_levels, labels = loc_labels)]

## Model table for Fig 1C and Fig 2
model_levels <- intersect(names(model_cols), unique(dat$Model))
dat_m <- dat[Model %in% model_levels]
dat_m[, Model := factor(Model, levels = model_levels)]

## Checks
print(table(dat$Dataset, dat$Location, useNA = "ifany"))
print(table(dat_m$Dataset, dat_m$Model, useNA = "ifany"))


##############################################################
# Figure 1. Correlation landscape by genomic location
##############################################################

# ---- 1A: E-M correlation by location, two sets side by side ----
p1A <- ggplot(dat, aes(x = Location, y = cor_exp_meth, fill = Dataset)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.shape = NA, position = position_dodge(0.8),
               width = 0.7, linewidth = 0.4) +
  scale_fill_manual(values = cancer_cols, name = NULL) +
  scale_y_continuous(breaks = round(seq(-0.6, 0.6, 0.2), 1)) +
  coord_cartesian(ylim = c(-0.6, 0.65)) +
  labs(x = NULL, y = "E–M correlation") +
  base_theme +
  theme(legend.position = "top")

# ---- 1B: medians per location, one line per set ----
med_df <- dat[, .(median_r = median(cor_exp_meth),
                  q1 = quantile(cor_exp_meth, 0.25),
                  q3 = quantile(cor_exp_meth, 0.75)),
              by = .(Dataset, Location)]

p1B <- ggplot(med_df, aes(x = Location, y = median_r,
                          colour = Dataset, group = Dataset)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = cancer_cols, name = NULL) +
  labs(x = NULL, y = "Median E–M correlation") +
  base_theme +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1))

# ---- 1C: E-M correlation by location x model, one row per set ----
n_m     <- dat_m[, .N, by = .(Dataset, Location, Model)]
small_n <- n_m[N < small_cut]
dodge_m <- position_dodge(width = dodge_w, preserve = "single")

p1C <- ggplot(dat_m, aes(x = Location, y = cor_exp_meth, fill = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(position = dodge_m, width = 0.8, outlier.shape = NA, linewidth = 0.25) +
  geom_text(data = small_n,
            aes(x = Location, y = 0.95, label = "*", group = Model),
            position = dodge_m, size = 3.2, inherit.aes = FALSE) +
  facet_wrap(~ Dataset, ncol = 1) +
  scale_fill_manual(values = model_cols, name = "Model") +
  scale_y_continuous(breaks = seq(-1, 1, 0.5)) +
  coord_cartesian(ylim = c(-1, 1.02)) +
  labs(x = NULL, y = "E–M correlation",
       caption = paste0("* n < ", format(small_cut, big.mark = ","),
                        " CpG–gene pairs; full counts in Table S1")) +
  guides(fill = guide_legend(nrow = 1)) +
  base_theme +
  theme(legend.position = "bottom",
        plot.caption = element_text(size = 8.5, colour = "grey40", hjust = 0))

# ---- combine & save ----
fig1 <- ((p1A | p1B) + plot_layout(widths = c(2.2, 1))) / p1C +
  plot_layout(heights = c(1, 1.8)) +
  plot_annotation(
    title = "BRCA ER-: all trios vs MRGN–baycn agreement",
    tag_levels = "A",
    theme = theme(plot.title = element_text(face = "bold", size = 14)))

fig1
ggsave(paste0("Fig1_correlation_by_location_", out_tag, ".pdf"), fig1,
       width = 14, height = 11, device = cairo_pdf)

# ---- Figure 1 statistics and Table S1 ----
## (a) median correlation (% negative, n) per set x location
print(dcast(dat[, .(val = sprintf("%.3f (%.0f%% neg, n=%s)",
                                  median(cor_exp_meth),
                                  100 * mean(cor_exp_meth < 0),
                                  format(.N, big.mark = ","))),
                by = .(Dataset, Location)],
            Dataset ~ Location, value.var = "val"))

## (b) Kruskal-Wallis across locations within each set, with epsilon^2
print(dat[, .(kw_p = kruskal.test(cor_exp_meth ~ Location)$p.value,
              eps2 = {h <- kruskal.test(cor_exp_meth ~ Location)$statistic
                      round(as.numeric(h) / (.N - 1), 3)}),
          by = Dataset])

## (c) Table S1: pairs behind every box in panel C
fwrite(dcast(n_m, Dataset + Model ~ Location, value.var = "N", fill = 0),
       paste0("TableS1_n_pairs_by_set_model_location_", out_tag, ".csv"))


##############################################################
# Figure 2. Causal-model distribution by genomic location
##############################################################

# ---- proportions on a complete grid (zeros where a model is absent) ----
prop_df <- dat_m[, .N, by = .(Dataset, Location, Model)]
prop_df <- prop_df[CJ(Dataset  = factor(cancer_levels, levels = cancer_levels),
                      Location = factor(loc_labels,    levels = loc_labels),
                      Model    = factor(model_levels,  levels = model_levels)),
                   on = .(Dataset, Location, Model)]
prop_df[is.na(N), N := 0L]
prop_df[, total := sum(N), by = .(Dataset, Location)]
prop_df[, prop  := fifelse(total > 0, N / total, 0)]
prop_df[, lab   := fifelse(prop >= label_cut, scales::percent(prop, accuracy = 1), "")]

## Totals above each bar: thousands if large, raw count if small
tot_df <- unique(prop_df[, .(Dataset, Location, total)])
tot_df[, tot_lab := fifelse(total >= 1000,
                            paste0(round(total / 1000), "k"),
                            as.character(total))]

# ---- 2A: 100% stacked bars, one panel per set ----
p2A <- ggplot(prop_df, aes(x = Location, y = prop, fill = Model)) +
  geom_col(width = 0.75, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = lab), position = position_stack(vjust = 0.5), size = 2.5) +
  geom_text(data = tot_df, aes(x = Location, y = 1.04, label = tot_lab),
            inherit.aes = FALSE, size = 2.8, colour = "grey30") +
  facet_wrap(~ Dataset, nrow = 1) +
  scale_fill_manual(values = model_cols, name = "Model") +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 1.07), clip = "off") +
  labs(x = NULL, y = "Proportion of CpG–gene pairs") +
  guides(fill = guide_legend(nrow = 1)) +
  base_theme +
  theme(legend.position = "bottom",
        legend.key.size = unit(0.45, "cm"),
        axis.text.x = element_text(angle = 30, hjust = 1))

# ---- 2B: % of each model per location (dodged) ----
p2B <- ggplot(prop_df, aes(x = Model, y = 100 * prop, fill = Location)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8,
           colour = "white", linewidth = 0.15) +
  facet_wrap(~ Dataset, ncol = 2) +
  scale_fill_manual(values = loc_cols, name = "Location") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "% of pairs at location") +
  guides(fill = guide_legend(nrow = 1)) +
  base_theme +
  theme(legend.position = "bottom")

# ---- combine & save ----
fig2 <- p2A / p2B +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = "BRCA ER-: causal-model distribution, all trios vs MRGN–baycn agreement",
    caption = "Numbers above bars in A: total CpG–gene pairs per location",
    tag_levels = "A",
    theme = theme(plot.title = element_text(face = "bold", size = 14),
                  plot.caption = element_text(size = 9, colour = "grey30", hjust = 0)))

fig2
ggsave(paste0("Fig2_model_distribution_by_location_", out_tag, ".pdf"), fig2,
       width = 12, height = 10, device = cairo_pdf)

# ---- Figure 2 statistics ----
## % behind both panels: one row per set x model, one column per location
print(dcast(prop_df[, .(Dataset, Model, Location, pct = round(100 * prop, 1))],
            Dataset + Model ~ Location, value.var = "pct"))


##############################################################
# Comparison tests: matched vs NOT matched (independent groups)
# Matched trios are a subset of "All", so testing matched vs All is not
# valid; compare matched with the remaining (not matched) trios instead.
##############################################################
not_match <- neg_BRCA_loc[!df_match, on = join_keys]

cmp <- rbind(make_dat(df_match,  "matched"),
             make_dat(not_match, "not matched"))
cmp[, Location := factor(Location, levels = loc_levels, labels = loc_labels)]

## Correlation: Wilcoxon rank-sum test per location
print(cmp[, .(n_matched      = sum(Dataset == "matched"),
              n_not          = sum(Dataset == "not matched"),
              median_matched = median(cor_exp_meth[Dataset == "matched"]),
              median_not     = median(cor_exp_meth[Dataset == "not matched"]),
              wilcox_p       = if (uniqueN(Dataset) == 2)
                                 wilcox.test(cor_exp_meth ~ Dataset)$p.value
                               else NA_real_),
          by = Location][order(Location)])

## Model mix: chi-square test per location
print(cmp[Model %in% model_levels,
          .(chisq_p = if (uniqueN(Dataset) == 2)
                        suppressWarnings(chisq.test(table(Dataset, Model))$p.value)
                      else NA_real_),
          by = Location][order(Location)])

