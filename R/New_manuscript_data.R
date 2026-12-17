
# MANUSCRIPT: DATA AND NUMBERS
# Sourced by manuscript.qmd. Every number reported in the manuscript text
# is computed here and called inline as `r object_name`.
# Model results come from R/model_building.R (seqwrap fits, data/model_building/).
# Read counts and the old-vs-new model comparison come from R/model_check.R
# (data/model_check/ and model_check_output/). Run both scripts first.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(data.table)
})

FDR <- 0.05                      # significance threshold (Benjamini-Hochberg)
fdr_pct <- FDR * 100

# formatting helpers
fmt_n   <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_pct <- function(x, d = 1) formatC(x, format = "f", digits = d)
fmt_d   <- function(x, d = 2) formatC(x, format = "f", digits = d)
fmt_p   <- function(p) ifelse(p < 0.001, "< 0.001", paste("=", formatC(p, format = "f", digits = 3)))
list_and <- function(x) {
  x <- as.character(x)
  if (length(x) <= 1) return(x)
  paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)])
}
# gene:intron label in italics for the text
ital <- function(x) paste0("*", sub(":", "*:", x))

# study labels 
study_labels <- c(vol = "Volume", ct = "ContraTrain", copd = "COPD",
                  `Alpha/Omega` = "Alpha & Omega", ReLiEf = "ReLiEf")

# METADATA (same definitions as R/model_check.R)
read_meta <- function(f) readRDS(f) %>%
  dplyr::select(study, participant, sex, time, seq_sample_id, age)

raw <- readRDS("data/model_check/raw_spliceq_counts_v2.RDS")   # split reads counted once
raw[, total := spl + unspl]                                  # junction reads used in the models

relief_meta <- read_meta("data/Relief_metadata.RDS") %>%
  mutate(age_group = case_when(age < 40 ~ "Young", age > 40 ~ "Old"),
         age_group = factor(age_group, levels = c("Young", "Old"))) %>%
  filter(seq_sample_id %in% raw$seq_sample_id, !is.na(age_group))

pool_meta <- bind_rows(
  read_meta("data/copd_metadata.RDS"),
  read_meta("data/volume_metadata.RDS"),
  read_meta("data/contratrain_metadata.RDS"),
  read_meta("data/Alpha_Omega_metadata.RDS")
) %>%
  mutate(participant = paste0(study, "_", participant)) %>%
  filter(seq_sample_id %in% raw$seq_sample_id)

all_meta <- bind_rows(pool_meta, relief_meta %>% select(-age_group))

# participants and samples 
part <- all_meta %>% distinct(study, participant, sex, age)

n_studies        <- n_distinct(all_meta$study)
n_part_total     <- nrow(part)
n_samples_total  <- nrow(all_meta)
age_min_total    <- round(min(part$age))
age_max_total    <- round(max(part$age))

relief_part <- relief_meta %>% distinct(participant, sex, age, age_group)
relief_n_part    <- nrow(relief_part)
relief_n_samples <- nrow(relief_meta)
relief_n_female  <- sum(relief_part$sex == "female")
relief_n_male    <- sum(relief_part$sex == "male")
relief_young     <- relief_part %>% filter(age_group == "Young")
relief_old       <- relief_part %>% filter(age_group == "Old")
relief_n_young   <- nrow(relief_young)
relief_n_old     <- nrow(relief_old)
relief_young_min <- min(relief_young$age); relief_young_max <- max(relief_young$age)
relief_old_min   <- min(relief_old$age);   relief_old_max   <- max(relief_old$age)
relief_n_pre     <- sum(relief_meta$time == "PreExc")
relief_n_post    <- sum(relief_meta$time == "PostExc")
relief_paired    <- relief_meta %>% group_by(participant) %>%
  summarise(pre = any(time == "PreExc"), post = any(time == "PostExc"), .groups = "drop")
relief_n_paired        <- sum(relief_paired$pre & relief_paired$post)
relief_n_baseline_only <- sum(relief_paired$pre & !relief_paired$post)

pool_part <- pool_meta %>% distinct(study, participant, age)
pool_n_part    <- nrow(pool_part)
pool_n_samples <- nrow(pool_meta)
pool_age_min   <- round(min(pool_part$age))
pool_age_max   <- round(max(pool_part$age))
pool_age_sd    <- pool_part %>% group_by(study) %>% summarise(sd = sd(age), .groups = "drop")
pool_sd_min    <- fmt_d(min(pool_age_sd$sd), 1)
pool_sd_max    <- fmt_d(max(pool_age_sd$sd), 1)
relief_age_sd  <- fmt_d(sd(relief_part$age), 1)

# study table
study_design <- tibble::tribble(
  ~study,        ~trial_id,      ~weeks, ~design,
  "Alpha/Omega", "NCT04279951",  12,     "Contralateral RT, omega-3 supplementation",
  "ct",          "NCT03795025",  10,     "Parallel groups, contralateral RT",
  "copd",        "NCT02598830",  13,     "Contralateral RT, vitamin D supplementation",
  "ReLiEf",      "NCT05063279",  12,     "Contralateral RT, young and older adults",
  "vol",         "NCT02179307",  12,     "Contralateral RT, single vs multiple sets"
)
relief_weeks <- study_design$weeks[study_design$study == "ReLiEf"]
study_table <- all_meta %>%
  group_by(study) %>%
  summarise(samples = n(),
            participants = n_distinct(participant),
            females = n_distinct(participant[sex == "female"]),
            males = n_distinct(participant[sex == "male"]),
            age = paste0(round(min(age)), "-", round(max(age))),
            .groups = "drop") %>%
  left_join(study_design, by = "study") %>%
  mutate(role = ifelse(study == "ReLiEf", "Primary", "Replication"),
         study = study_labels[study]) %>%
  arrange(role != "Primary", study) %>%
  transmute(Study = study, `Trial ID` = trial_id, Analysis = role,
            `Participants (F/M)` = paste0(participants, " (", females, "/", males, ")"),
            `Age (years)` = age, Samples = samples, `Weeks` = weeks, Design = design)


# SPLICING DATA: SE distribution, depth, rounding

raw_used <- raw[seq_sample_id %in% all_meta$seq_sample_id & !is.na(score)]
raw_rel  <- raw_used[source == "ReLiEf"]

min_reads_observed <- min(raw_used$total)
n_measurements     <- fmt_n(nrow(raw_used))
pct_se1_all        <- fmt_pct(100 * mean(raw_used$score == 1))
pct_se0_all        <- fmt_pct(100 * mean(raw_used$score == 0), 2)
pct_se1_rel_raw    <- fmt_pct(100 * mean(raw_rel$score == 1))
pct_se1_rel_round  <- fmt_pct(100 * mean(round(raw_rel$score, 2) == 1))
median_reads_rel   <- round(median(raw_rel$total))
median_se_rel      <- fmt_d(median(raw_rel$score), 3)

depth_breaks <- c(-Inf, 9, 19, 49, 99, Inf)
depth_labels <- c("5-9", "10-19", "20-49", "50-99", "100+")
depth_df <- raw_used[, .(source, SE1 = score == 1,
                         depth = cut(total, depth_breaks, labels = depth_labels))][
  , .(pct_SE1 = 100 * mean(SE1), n = .N), by = .(source, depth)]
depth_df[, study := study_labels[source]]
pct_se1_low_depth  <- fmt_pct(100 * mean(raw_used[total <= 9, score == 1]))     # first depth bin
pct_se1_high_depth <- fmt_pct(100 * mean(raw_used[total >= 100, score == 1]))   # last depth bin
pct_split_equal    <- fmt_pct(100 * raw_used[spl > 0, mean(spl_both == 2 * spl)], 0)   # 5' and 3' split counts identical

round_df <- raw_used[, .(Unrounded = 100 * mean(score == 1),
                         `Rounded to 2 d.p.` = 100 * mean(round(score, 2) == 1)), by = source]
round_df <- melt(round_df, id.vars = "source", variable.name = "values", value.name = "pct")
round_df[, study := study_labels[source]]

# introns fully retained (SE = 0) or perfectly spliced (SE = 1) in every ReLiEf sample,
# among introns quantified in all ReLiEf samples
rel_extreme <- raw_rel[, .(n = .N, all0 = all(score == 0), all1 = all(score == 1)), by = id][
  n == uniqueN(raw_rel$seq_sample_id)]
rel_extreme[, ensembl_transcript_id_version := sub("_\\d+_[^_]+$", "", id)]
rel_extreme <- merge(rel_extreme,
                     unique(as.data.table(readRDS("data/ensembl_gene_annotation.RDS"))[
                       , .(ensembl_transcript_id_version, external_gene_name, transcript_biotype)]),
                     by = "ensembl_transcript_id_version", all.x = TRUE)
n_rel_all_samples    <- nrow(rel_extreme)
n_retained_all       <- sum(rel_extreme$all0)
n_retained_all_lnc   <- sum(rel_extreme$all0 & rel_extreme$transcript_biotype %in% "lncRNA")
retained_all_genes   <- sort(unique(na.omit(rel_extreme$external_gene_name[rel_extreme$all0 &
                                                                          rel_extreme$external_gene_name != ""])))
n_spliced_all        <- sum(rel_extreme$all1)
n_spliced_all_pc     <- sum(rel_extreme$all1 & rel_extreme$transcript_biotype %in% "protein_coding")
spliced_all_genes    <- sort(unique(na.omit(rel_extreme$external_gene_name[rel_extreme$all1 &
                                                                         rel_extreme$external_gene_name != ""])))

# MODEL RESULTS
resA_raw <- readRDS("data/model_building/modelA_relief_raw.RDS")
resA     <- readRDS("data/model_building/modelA_relief.RDS")
resB_raw <- readRDS("data/model_building/modelB_pooled_raw.RDS")
resB     <- readRDS("data/model_building/modelB_pooled.RDS")
resC     <- readRDS("data/model_building/modelC_expression.RDS")
go_res   <- readRDS("data/model_building/go_results.RDS")

# gene names for intron IDs (transcript_intron_chromosome)
annot <- readRDS("data/ensembl_gene_annotation.RDS") %>%
  distinct(ensembl_transcript_id_version, external_gene_name)
label_introns <- function(df) df %>%
  mutate(ensembl_transcript_id_version = sub("_\\d+_[^_]+$", "", target),
         intron = sub("^.*_(\\d+)_[^_]+$", "\\1", target)) %>%
  left_join(annot, by = "ensembl_transcript_id_version") %>%
  mutate(gene = ifelse(is.na(external_gene_name) | external_gene_name == "",
                       ensembl_transcript_id_version, external_gene_name),
         label = paste0(gene, ":", intron)) %>%
  select(-ensembl_transcript_id_version, -external_gene_name)

resA <- label_introns(resA) %>%
  mutate(se_effect = -estimate,                       # positive = higher SE
         conf.low = -estimate - 1.96 * std.error,
         conf.high = -estimate + 1.96 * std.error)
resB <- label_introns(resB) %>%
  mutate(se_effect = -estimate,
         conf.low = -estimate - 1.96 * std.error,
         conf.high = -estimate + 1.96 * std.error)

#  fit quality 
relief_n_candidate <- n_distinct(resA_raw$target)
relief_n_used      <- n_distinct(resA$target)
relief_n_excluded  <- relief_n_candidate - relief_n_used
relief_pct_excl    <- fmt_pct(100 * relief_n_excluded / relief_n_candidate)
pool_n_candidate   <- n_distinct(resB_raw$target)
pool_n_used        <- n_distinct(resB$target)
pool_n_excluded    <- pool_n_candidate - pool_n_used

# contrast summaries (ReLiEf) 
sig <- function(ct) resA %>% filter(contrast == ct, fdr < FDR) %>% arrange(fdr)
age_pre   <- sig("age_effect_pre")
age_post  <- sig("age_effect_post")
tr_old    <- sig("train_old")
tr_young  <- sig("train_young")
tr_inter  <- sig("train_old_vs_young")

n_age_pre        <- nrow(age_pre)
n_age_pre_red    <- sum(age_pre$effect == "Reduced SE")
n_age_pre_imp    <- sum(age_pre$effect == "Improved SE")
pct_age_pre      <- fmt_pct(100 * n_age_pre / relief_n_used, 2)
n_age_pre_genes  <- n_distinct(age_pre$gene)
age_pre_top      <- list_and(ital(head(age_pre$label, 5)))
age_pre_red_or   <- fmt_d(exp(median(age_pre$estimate[age_pre$effect == "Reduced SE"])))
age_pre_or_min   <- fmt_d(exp(min(abs(age_pre$estimate))))
age_pre_or_max   <- fmt_d(exp(max(abs(age_pre$estimate))))
age_pre_genes_multi <- age_pre %>% count(gene) %>% filter(n > 1)
n_genes_multi    <- nrow(age_pre_genes_multi)
genes_multi_txt  <- list_and(paste0("*", age_pre_genes_multi$gene, "*"))

n_age_post       <- nrow(age_post)
n_age_post_red   <- sum(age_post$effect == "Reduced SE")
n_age_both       <- length(intersect(age_pre$target, age_post$target))

# direction of the age effect after training for introns significant at baseline
pre_post <- resA %>% filter(target %in% age_pre$target,
                            contrast %in% c("age_effect_pre", "age_effect_post")) %>%
  select(target, label, contrast, se_effect) %>%
  pivot_wider(names_from = contrast, values_from = se_effect)
n_post_smaller   <- sum(abs(pre_post$age_effect_post) < abs(pre_post$age_effect_pre))
n_post_same_sign <- sum(sign(pre_post$age_effect_post) == sign(pre_post$age_effect_pre))
post_flip_labels <- list_and(ital(pre_post$label[sign(pre_post$age_effect_post) != sign(pre_post$age_effect_pre)]))
age_post_labels  <- list_and(ital(age_post$label))
median_shrink_pct <- fmt_pct(100 * median(1 - abs(pre_post$age_effect_post) / abs(pre_post$age_effect_pre)), 0)

n_tr_old         <- nrow(tr_old)
n_tr_old_imp     <- sum(tr_old$effect == "Improved SE")
n_tr_old_red     <- sum(tr_old$effect == "Reduced SE")
tr_old_labels    <- list_and(ital(tr_old$label))
n_tr_young       <- nrow(tr_young)
n_tr_young_imp   <- sum(tr_young$effect == "Improved SE")
n_tr_young_red   <- sum(tr_young$effect == "Reduced SE")
tr_young_labels  <- list_and(ital(tr_young$label))
n_tr_both        <- length(intersect(tr_old$target, tr_young$target))
tr_young_nmrk2   <- tr_young %>% filter(gene == "NMRK2")
n_tr_young_nmrk2 <- nrow(tr_young_nmrk2)
nmrk2_introns_young <- list_and(sort(as.integer(tr_young_nmrk2$intron)))
nmrk2_young_or_min <- fmt_d(exp(min(tr_young_nmrk2$se_effect)))
nmrk2_young_or_max <- fmt_d(exp(max(tr_young_nmrk2$se_effect)))
nmrk2_age_pre    <- age_pre %>% filter(gene == "NMRK2")
nmrk2_age_pre_labels <- list_and(ital(nmrk2_age_pre$label))
nmrk2_all <- resA %>% filter(gene == "NMRK2")
n_nmrk2_tested   <- n_distinct(nmrk2_all$target)
dapk3_young <- tr_young %>% filter(gene == "DAPK3")
n_age_pre_imp_labels <- list_and(ital(age_pre$label[age_pre$effect == "Improved SE"]))
n_tr_inter       <- nrow(tr_inter)
tr_inter_labels  <- list_and(ital(tr_inter$label))
n_tr_old_also_age <- length(intersect(tr_old$target, age_pre$target))

# global FDR across all five contrasts
global_tab <- resA %>% group_by(contrast) %>%
  summarise(per = sum(fdr < FDR), global = sum(fdr_global < FDR), .groups = "drop")
n_age_pre_global <- global_tab$global[global_tab$contrast == "age_effect_pre"]
n_any_contrast   <- n_distinct(resA$target[resA$fdr < FDR])

# expression adjustment 
c0 <- resC$no_expr; c1 <- resC$expr
gene_exp <- readRDS("data/batch_corrected_genecounts.RDS")
expr_n_samples   <- n_distinct(relief_meta$seq_sample_id[relief_meta$seq_sample_id %in% colnames(gene_exp)])
gene_mean_expr   <- data.frame(gene = gene_exp$gene_name,
                               log2_expr = log2(pmax(rowMeans(as.matrix(gene_exp[, -1]), na.rm = TRUE), 0) + 1))
expr_med_all     <- fmt_d(median(gene_mean_expr$log2_expr), 1)
expr_med_tested  <- fmt_d(median(gene_mean_expr$log2_expr[gene_mean_expr$gene %in% resA$gene]), 1)
n_genes_expr     <- fmt_n(nrow(gene_mean_expr))
rm(gene_exp)
expr_n_introns   <- n_distinct(c1$target)
sigC <- function(d, ct) d$target[d$contrast == ct & d$fdr < FDR]
expr_age_sig0    <- length(sigC(c0, "age_effect_pre"))
expr_age_sig1    <- length(sigC(c1, "age_effect_pre"))
expr_age_both    <- length(intersect(sigC(c0, "age_effect_pre"), sigC(c1, "age_effect_pre")))
expr_age_kept_pct <- fmt_pct(100 * expr_age_both / expr_age_sig0, 0)
expr_cmp <- inner_join(c0 %>% filter(contrast == "age_effect_pre") %>% select(target, est0 = estimate, fdr0 = fdr),
                       c1 %>% filter(contrast == "age_effect_pre") %>% select(target, est1 = estimate, fdr1 = fdr),
                       by = "target")
expr_age_r       <- fmt_d(cor(expr_cmp$est0, expr_cmp$est1))
expr_young_sig0  <- length(sigC(c0, "train_young"))
expr_young_sig1  <- length(sigC(c1, "train_young"))
expr_old_sig0    <- length(sigC(c0, "train_old"))
expr_old_sig1    <- length(sigC(c1, "train_old"))

# replication in the pooled cohort
rep_df <- inner_join(resA %>% filter(contrast == "age_effect_pre") %>%
                       select(target, label, est_relief = estimate, fdr_relief = fdr,
                              se_relief = std.error),
                     resB %>% select(target, est_pool = estimate, fdr_pool = fdr,
                                     se_pool = std.error, p_pool = p.value),
                     by = "target")
rep_n_overlap     <- nrow(rep_df)
rep_relief_sig    <- rep_df %>% filter(fdr_relief < FDR)
rep_n_relief_sig  <- nrow(rep_relief_sig)
rep_n_same_sign   <- sum(sign(rep_relief_sig$est_relief) == sign(rep_relief_sig$est_pool))
rep_sign_p        <- fmt_p(binom.test(rep_n_same_sign, rep_n_relief_sig, 0.5)$p.value)
rep_n_nominal     <- sum(rep_relief_sig$p_pool < 0.05 &
                           sign(rep_relief_sig$est_relief) == sign(rep_relief_sig$est_pool))
rep_nominal_labels <- list_and(ital(rep_relief_sig$label[rep_relief_sig$p_pool < 0.05 &
                                 sign(rep_relief_sig$est_relief) == sign(rep_relief_sig$est_pool)]))
rep_opposite_labels <- list_and(ital(rep_relief_sig$label[sign(rep_relief_sig$est_relief) !=
                                                            sign(rep_relief_sig$est_pool)]))
rep_cor           <- cor.test(rep_df$est_relief, rep_df$est_pool, method = "spearman", exact = FALSE)
rep_rho           <- fmt_d(rep_cor$estimate)
pool_n_sig        <- sum(resB$fdr < FDR)
pool_n_nonlinear  <- sum(resB$nonlinear_fdr < FDR, na.rm = TRUE)
pool_decade_or    <- fmt_d(exp(median(abs(resB$estimate))), 3)
relief_n_age_not_in_pool <- n_age_pre - rep_n_relief_sig



#  GO enrichment 
go_age <- go_res[["age_effect_pre tested_genes"]]
go_age_all <- go_res[["age_effect_pre all_expressed_genes"]]
go_old_all <- go_res[["train_old all_expressed_genes"]]
go_old <- go_res[["train_old tested_genes"]]
n_go_age      <- if (is.null(go_age)) 0 else nrow(go_age)
go_age_terms  <- if (n_go_age) list_and(paste0("*", go_age$Description, "*")) else "none"
go_age_genes  <- if (n_go_age) list_and(paste0("*", strsplit(go_age$geneID[1], "/")[[1]], "*")) else ""
n_go_age_all  <- if (is.null(go_age_all)) 0 else nrow(go_age_all)
n_go_old_all  <- if (is.null(go_old_all)) 0 else nrow(go_old_all)
n_go_old      <- if (is.null(go_old)) 0 else nrow(go_old)
n_tested_genes <- n_distinct(resA$gene)

# sensitivity: zero-inflated beta model on SE values
zi_cmp <- fread("model_check_output/old_vs_new_relief.csv")
zi_age <- zi_cmp[contrast == "age_effect_pre"]
zi_n_sig       <- sum(zi_age$fdr_old < FDR, na.rm = TRUE)
zi_n_both      <- sum(zi_age$fdr_old < FDR & zi_age$fdr_new < FDR, na.rm = TRUE)
zi_both_same   <- with(zi_age[which(fdr_old < FDR & fdr_new < FDR)], sum(sign(est_old) == sign(est_new)))
zi_rho         <- fmt_d(cor(zi_age$est_old, zi_age$est_new, use = "complete.obs", method = "spearman"))


# software
v_R          <- paste(R.version$major, R.version$minor, sep = ".")
v_glmmTMB    <- as.character(packageVersion("glmmTMB"))
v_clusterP   <- as.character(packageVersion("clusterProfiler"))
v_datatable  <- as.character(packageVersion("data.table"))
v_ggplot     <- as.character(packageVersion("ggplot2"))

rm(raw, raw_used, raw_rel)
invisible(gc())
