
#
# All models are beta-binomial GLMMs (glmmTMB) of read counts:
#   cbind(non-split, split) ~ design
# The response is retention, so a positive estimate = MORE retention = LOWER SE.
# Estimates are log odds ratios.
#
#   Model A  : ReLiEf, age group (young/old) x time (pre/post RT)
#   Model B  : pooled replication cohort (4 trials, without ReLiEf), age per decade,
#              plus a spline model for the test of non-linear age trends
#   Model C0 : Model A in the ReLiEf samples with gene expression data
#   Model C1 : Model C0 + log2 host-gene expression

# Outputs:
#   data/model_building/model*_seqwrap.RDS   seqwrapResults objects
#   data/model_building/modelA_relief_raw.RDS, modelA_relief.RDS
#   data/model_building/modelB_pooled_raw.RDS, modelB_pooled.RDS
#   data/model_building/modelC_expression.RDS
#   data/model_building/go_results.RDS
#   model_building_output/                    csv tables and fit log

  library(dplyr)
  library(tidyr)
  library(data.table)
  library(glmmTMB)
  library(seqwrap)
  library(parallel)

# SETTINGS

MIN_READS     <- 5     # min junction reads (split counted once + non-split) for a sample to be counted as an intron
MIN_PASS_REL  <- 0.80  # ReLiEf: fraction of samples that must pass MIN_READS
MIN_PASS_POOL <- 0.70  # pooled: fraction of samples per study that must pass MIN_READS
FDR           <- 0.05
CORES  <- suppressWarnings(as.integer(Sys.getenv("MB_CORES", "")))
if (is.na(CORES)) CORES <- max(1, detectCores() - 1)
N_TEST <- suppressWarnings(as.integer(Sys.getenv("MB_N", "")))

RELIEF_RAW_DIR <- "../relief-paper/data-raw-rnaseq/Relief_SpliceQ_outputs/"

suffix  <- if (is.na(N_TEST)) "" else "_test"
DATA    <- paste0("data/model_building", suffix)
OUT     <- paste0("model_building_output", suffix)
dir.create(DATA, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT,  showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(OUT, "model_building_log.md")
cat("# Model building log\n\n", file = LOG)
log_line <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", file = LOG, append = TRUE, sep = "")
  message(txt)
}
log_line(sprintf("Run: %s. Introns: %s. Cores: %d. Min reads per sample: %d. seqwrap %s, glmmTMB %s.\n",
                 format(Sys.time(), "%Y-%m-%d %H:%M"),
                 ifelse(is.na(N_TEST), "all", paste("random subset of", N_TEST)),
                 CORES, MIN_READS, packageVersion("seqwrap"), packageVersion("glmmTMB")))


# METADATA
# A function to load metadata so it can read each individuala file and extract needed variables
read_meta <- function(f) readRDS(f) %>%
  dplyr::select(study, participant, sex, time, seq_sample_id, age) %>%
  mutate(sex  = factor(sex, levels = c("female", "male")),
         time = factor(time, levels = c("PreExc", "PostExc")))

relief_meta <- read_meta("data/Relief_metadata.RDS") %>%
  mutate(age_group = case_when(age < 40 ~ "Young", age > 40 ~ "Old"),
         age_group = factor(age_group, levels = c("Young", "Old"))) 

pool_meta <- bind_rows(
  read_meta("data/copd_metadata.RDS"),
  read_meta("data/volume_metadata.RDS"),
  read_meta("data/contratrain_metadata.RDS"),
  read_meta("data/Alpha_Omega_metadata.RDS")
) %>%
  mutate(participant = paste0(study, "_", participant),
         study = factor(study, levels = c("vol", "ct", "copd", "Alpha/Omega"))) 


# CANDIDATE INTRONS: introns quantified in all samples
# splicing data (ReLiEf; and all four pooled trials)
complete_ids <- function(files, samples) {
  d <- Reduce(function(a, b) inner_join(a, b, by = "transcript_ID"), lapply(files, readRDS))
  d <- d[, c("transcript_ID", intersect(colnames(d), samples))]
  d$transcript_ID[complete.cases(d)]
}

relief_ids_cand <- complete_ids("data/Relief_splicing_data.RDS", relief_meta$seq_sample_id)
pool_ids_cand   <- complete_ids(c("data/copd_splicing_data.RDS", "data/volume_splicing_data.RDS",
                                  "data/contratrain_splicing_data.RDS",
                                  "data/Alpha_Omega_splicing_data.RDS"),
                                pool_meta$seq_sample_id)
candidate_ids <- union(relief_ids_cand, pool_ids_cand)



# READ COUNTS FROM SPLICE-q
# SPLICE-q counts a split read at both the 5' and the 3' junction. Here each
# split read is counted once (the larger of the two counts); non-split reads at
# the two junctions are different reads and are summed.

read_spliceq_counts <- function(file, keep) {
  dt <- fread(file, select = c("chr", "transcript_ID", "intron_ID",
                               "sj5start", "sj5end", "sj5_cov_nonsplit", "sj5_cov_split",
                               "sj3start", "sj3end", "sj3_cov_nonsplit", "sj3_cov_split",
                               "score"))
  dt <- dt[!duplicated(dt[, .(sj5start, sj5end, sj5_cov_nonsplit, sj5_cov_split,
                              sj3start, sj3end, sj3_cov_nonsplit, sj3_cov_split, score)])]
  dt[, id := paste0(transcript_ID, "_", intron_ID, "_", chr)]
  dt[id %in% keep, .(id,
                     spl   = pmax(sj5_cov_split, sj3_cov_split),
                     unspl = sj5_cov_nonsplit + sj3_cov_nonsplit,
                     score)]
}

raw_sources <- list(
  ReLiEf        = list(dir = RELIEF_RAW_DIR,                         name = function(x) make.names(x)),
  `Alpha/Omega` = list(dir = "data_new/Alpha_Omega_SpliceQ_outputs/", name = function(x) make.names(x)),
  copd          = list(dir = "data_new/COPD_spliceq_outputs/",        name = function(x) make.names(x)),
  ct            = list(dir = "data_new/Contratrain_SpliceQ_output/",  name = function(x) gsub("\\_S\\d+", "", make.names(x))),
  vol           = list(dir = "data_new/Volume_spliceq_outputs/",      name = function(x) gsub(".*?\\.", "", make.names(x)))
)

# If these raw files dont exist, the mc_cache will run
# will be supplied 
raw_cache <- "data/model_building/raw_spliceq_counts.RDS" 
mc_cache  <- "data/model_check/raw_spliceq_counts_v2.RDS" #was built in model_check.R
if (file.exists(raw_cache)) {
  raw <- readRDS(raw_cache)
} else if (file.exists(mc_cache)) {
  raw <- readRDS(mc_cache)
} else {
  all_samples <- c(relief_meta$seq_sample_id, pool_meta$seq_sample_id)
  raw <- rbindlist(lapply(names(raw_sources), function(s) {
    src   <- raw_sources[[s]]
    files <- list.files(src$dir, pattern = "\\.tsv$")
    ids   <- src$name(sub("\\.tsv$", "", files))
    use   <- ids %in% all_samples
    message(s, ": reading ", sum(use), " of ", length(files), " files")
    rbindlist(Map(function(f, sample_name) {
      d <- read_spliceq_counts(file.path(src$dir, f), candidate_ids)
      d[, `:=`(seq_sample_id = sample_name, source = s)]
    }, files[use], ids[use]))
  }))
  dir.create(dirname(raw_cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(raw, raw_cache)
}
raw <- as.data.table(raw)
raw[, total := spl + unspl]


# COUNT MATRICES AND COVERAGE FILTER
relief_meta <- relief_meta %>% filter(seq_sample_id %in% raw$seq_sample_id, !is.na(age_group))
pool_meta   <- pool_meta   %>% filter(seq_sample_id %in% raw$seq_sample_id) %>%
  mutate(age10 = (age - mean(age)) / 10)     # age in decades, centred

make_matrices <- function(meta, ids) {
  d  <- raw[seq_sample_id %in% meta$seq_sample_id & id %in% ids]
  to_mat <- function(v) {
    w  <- dcast(d, id ~ seq_sample_id, value.var = v)
    m  <- as.matrix(w[, -1])[, meta$seq_sample_id, drop = FALSE]
    rownames(m) <- w$id
    m
  }
  list(U = to_mat("unspl"), N = to_mat("total"))
}

as_seqwrap_df <- function(m, ids) {
  data.frame(target = ids, m[ids, , drop = FALSE], check.names = FALSE, row.names = NULL)
}

count_data <- function(mat, ids) {
  U <- mat$U; N <- mat$N
  low <- is.na(N) | N < MIN_READS
  U[low] <- NA; N[low] <- NA
  list(unspl = as_seqwrap_df(U, ids),
       spl   = as_seqwrap_df(N - U, ids))
}

rel_mat  <- make_matrices(relief_meta, relief_ids_cand)
pool_mat <- make_matrices(pool_meta,   pool_ids_cand)

pass_rel  <- rowMeans(!is.na(rel_mat$N) & rel_mat$N >= MIN_READS) >= MIN_PASS_REL
pass_pool <- Reduce(`&`, lapply(split(pool_meta$seq_sample_id, pool_meta$study), function(s)
  rowMeans(!is.na(pool_mat$N[, s, drop = FALSE]) & pool_mat$N[, s, drop = FALSE] >= MIN_READS) >= MIN_PASS_POOL))

rel_ids  <- rownames(rel_mat$N)[pass_rel]
pool_ids <- rownames(pool_mat$N)[pass_pool]
log_line("Coverage filter: ReLiEf ", length(rel_ids), " of ", length(pass_rel),
         " introns; pooled ", length(pool_ids), " of ", length(pass_pool), " introns.")

if (!is.na(N_TEST)) {
  set.seed(1)
  rel_ids  <- sample(rel_ids,  min(N_TEST, length(rel_ids)))
  pool_ids <- sample(pool_ids, min(N_TEST, length(pool_ids)))
  log_line("TEST RUN: random subset of ", N_TEST, " introns per model.")
}


# 
# SEQWRAP SUMMARY FUNCTION
# Returns one row per contrast: estimate, standard error and Wald P from the
# fixed effects and their covariance matrix, plus the number of samples used
# and the log-likelihood (for likelihood ratio tests between models).
make_contrast_summary <- function(contrasts) {
  force(contrasts)
  function(x) {
    b <- glmmTMB::fixef(x)$cond
    V <- as.matrix(stats::vcov(x)$cond)
    L <- t(vapply(contrasts, function(cf) {
      if (!all(names(cf) %in% names(b))) stop("coefficient missing: rank-deficient design")
      v <- stats::setNames(numeric(length(b)), names(b)); v[names(cf)] <- cf; v
    }, numeric(length(b))))
    est <- drop(L %*% b)
    se  <- sqrt(diag(L %*% V %*% t(L)))
    ll  <- stats::logLik(x)
    data.frame(contrast  = names(contrasts),
               estimate  = est,
               std.error = se,
               p.value   = 2 * stats::pnorm(-abs(est / se)),
               n         = stats::nobs(x),
               logLik    = as.numeric(ll),
               df        = attr(ll, "df"),
               row.names = NULL)
  }
}

# Fit one model over all introns with seqwrap and save the seqwrapResults object
fit_seqwrap <- function(name, data, metadata, formula, contrasts) {
  container <- seqwrap_compose(
    modelfun    = glmmTMB::glmmTMB,
    arguments   = list(formula = formula,
                       family  = glmmTMB::betabinomial(link = "logit")),
    data        = data,
    metadata    = metadata,
    samplename  = "seq_sample_id",
    summary_fun = make_contrast_summary(contrasts),
    eval_fun    = seqwrap::generic_evaluation
  )
  message("\n=== Fitting ", name, " (", nrow(data[[1]]), " introns) ===")
  t0  <- Sys.time()
  res <- seqwrap(container, return_models = FALSE, cores = CORES, verbose = FALSE)
  log_line("- ", name, ": fitted in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min.")
  saveRDS(res, file.path(DATA, paste0(name, "_seqwrap.RDS")))
  res
}

# Combine summaries, evaluations and errors from seqwrap into one row per
# intron x contrast. Every fitted intron is kept (errors included), so this is
# the full ('raw') table.
collect_seqwrap <- function(res) {
  s <- seqwrap_summarise(res, verbose = FALSE)
  summ  <- if (!is.null(s$summaries))   as_tibble(s$summaries)   else tibble(target = character())
  evals <- if (!is.null(s$evaluations)) as_tibble(s$evaluations) else tibble(target = character())
  errs  <- if (!is.null(s$errors))      as_tibble(s$errors)      else
    tibble(target = character(), stage = character(), type = character(), message = character())

  cond <- errs %>%
    group_by(target) %>%
    summarise(error   = if (any(type == "error"))
                          paste(unique(paste0(stage, ": ", message[type == "error"])), collapse = " | ")
                        else NA_character_,
              warning = if (any(type == "warning"))
                          paste(unique(message[type == "warning"]), collapse = " | ")
                        else NA_character_,
              .groups = "drop")

  tibble(target = as.character(res@targets)) %>%
    left_join(summ, by = "target") %>%
    left_join(evals %>% transmute(target, converged = converged, pdHess = !singular), by = "target") %>%
    left_join(cond, by = "target") %>%
    mutate(converged = coalesce(converged, FALSE),
           pdHess    = coalesce(pdHess, FALSE))
}

# A fit is used only if it converged, has a positive-definite Hessian, raised
# no error and has finite standard errors (degenerate fits give huge
# estimates with NaN SE).
qc_filter <- function(res_raw, label) {
  per_target <- res_raw %>% group_by(target) %>%
    summarise(error      = any(!is.na(error)) | all(is.na(contrast)),
              degenerate = !error & any(!is.finite(std.error)),
              ok         = all(converged & pdHess) & !error & !degenerate,
              .groups = "drop")
  log_line("  ", label, ": ", nrow(per_target), " introns fitted; ",
           sum(per_target$error), " errors; ", sum(per_target$degenerate),
           " degenerate (non-finite SE); ",
           sum(!per_target$ok & !per_target$error & !per_target$degenerate),
           " convergence problems (not converged or non-positive-definite Hessian); ",
           "all excluded; ", sum(per_target$ok), " used.")
  res_raw %>% filter(target %in% per_target$target[per_target$ok])
}

add_fdr <- function(res) res %>%
  group_by(contrast) %>% mutate(fdr = p.adjust(p.value, "BH")) %>% ungroup() %>%
  mutate(fdr_global = p.adjust(p.value, "BH"),
         effect = case_when(fdr < FDR & estimate < 0 ~ "Improved SE",
                            fdr < FDR & estimate > 0 ~ "Reduced SE",
                            TRUE ~ "ns"))



# MODEL A: ReLiEf, young vs old, before and after RT
log_line("\n## Model A: ReLiEf\n")
log_line("Formula: `cbind(non-split, split) ~ age_group * time + sex + (1 | participant)`.")

relief_contrasts <- list(
  age_effect_pre     = c(age_groupOld = 1),
  age_effect_post    = c(age_groupOld = 1, `age_groupOld:timePostExc` = 1),
  train_young        = c(timePostExc = 1),
  train_old          = c(timePostExc = 1, `age_groupOld:timePostExc` = 1),
  train_old_vs_young = c(`age_groupOld:timePostExc` = 1)
)
f_relief <- cbind(unspl, spl) ~ age_group * time + sex + (1 | participant)

swA <- fit_seqwrap("modelA_relief", count_data(rel_mat, rel_ids), relief_meta,
                   f_relief, relief_contrasts)
resA_raw <- collect_seqwrap(swA)
resA     <- add_fdr(qc_filter(resA_raw, "Model A"))
saveRDS(resA_raw, file.path(DATA, "modelA_relief_raw.RDS"))
saveRDS(resA,     file.path(DATA, "modelA_relief.RDS"))
fwrite(resA, file.path(OUT, "modelA_relief_results.csv"))


# MODEL B: pooled replication cohort without ReLiEf
# Linear age (per decade) is the main model. A natural spline of age is fitted
# to the same data, and a likelihood ratio test compares the two.
log_line("\n## Model B: pooled replication cohort\n")
log_line("Formula: `cbind(non-split, split) ~ age10 + time + sex + study + study:time + (1 | participant)`; ",
         "non-linearity tested against `ns(age10, df = 3)` by likelihood ratio.")

f_pool    <- cbind(unspl, spl) ~ age10 + time + sex + study + study:time + (1 | participant)
f_pool_ns <- cbind(unspl, spl) ~ splines::ns(age10, df = 3) + time + sex + study + study:time + (1 | participant)

pool_data <- count_data(pool_mat, pool_ids)
swB    <- fit_seqwrap("modelB_pooled", pool_data, pool_meta, f_pool,
                      list(age_per_decade = c(age10 = 1)))
# the spline model needs no contrast; the time effect is used only to return logLik
swB_ns <- fit_seqwrap("modelB_pooled_spline", pool_data, pool_meta, f_pool_ns,
                      list(time = c(timePostExc = 1)))

lrt <- collect_seqwrap(swB_ns) %>%
  filter(!is.na(logLik)) %>%
  distinct(target, ll_ns = logLik, df_ns = df)

resB_raw <- collect_seqwrap(swB) %>%
  left_join(lrt, by = "target") %>%
  mutate(nonlinear_age_p = pchisq(pmax(2 * (ll_ns - logLik), 0), df_ns - df, lower.tail = FALSE)) %>%
  select(-ll_ns, -df_ns)
resB <- add_fdr(qc_filter(resB_raw, "Model B")) %>%
  mutate(nonlinear_fdr = p.adjust(nonlinear_age_p, "BH"))
saveRDS(resB_raw, file.path(DATA, "modelB_pooled_raw.RDS"))
saveRDS(resB,     file.path(DATA, "modelB_pooled.RDS"))
fwrite(resB, file.path(OUT, "modelB_pooled_results.csv"))
log_line("  Introns with a non-linear age trend (LRT, FDR < 0.05): ",
         sum(resB$nonlinear_fdr < FDR, na.rm = TRUE), " of ", n_distinct(resB$target), ".")



# MODEL C: ReLiEf adjusted for host-gene expression
# C0 and C1 use the same samples (those with gene expression data); C1 adds
# log2 host-gene expression, passed to seqwrap as a third intron x sample
# data frame so that each intron gets the expression of its own gene.

log_line("\n## Model C: ReLiEf with and without host-gene expression\n")

gene_exp <- readRDS("data/batch_corrected_genecounts.RDS")
annot    <- readRDS("data/ensembl_gene_annotation.RDS") %>%
  distinct(ensembl_transcript_id_version, external_gene_name)
intron_gene <- data.frame(target = unique(c(rownames(rel_mat$N), rownames(pool_mat$N)))) %>%
  mutate(ensembl_transcript_id_version = sub("_\\d+_[^_]+$", "", target)) %>%
  left_join(annot, by = "ensembl_transcript_id_version") %>%
  distinct(target, .keep_all = TRUE)
gene_of <- setNames(intron_gene$external_gene_name, intron_gene$target)

expr_samples <- intersect(relief_meta$seq_sample_id, colnames(gene_exp))
meta_C   <- relief_meta %>% filter(seq_sample_id %in% expr_samples)
expr_mat <- as.matrix(gene_exp[, meta_C$seq_sample_id]); rownames(expr_mat) <- gene_exp$gene_name
expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), , drop = FALSE]
ids_C    <- rel_ids[gene_of[rel_ids] %in% rownames(expr_mat)]
log_line("ReLiEf samples with gene expression: ", nrow(meta_C), " of ", nrow(relief_meta),
         ". Introns whose host gene has expression data: ", length(ids_C), ".")

rel_mat_C <- list(U = rel_mat$U[, meta_C$seq_sample_id, drop = FALSE],
                  N = rel_mat$N[, meta_C$seq_sample_id, drop = FALSE])
data_C0 <- count_data(rel_mat_C, ids_C)
log_expr <- log2(pmax(expr_mat[gene_of[ids_C], meta_C$seq_sample_id, drop = FALSE], 0) + 1)
rownames(log_expr) <- ids_C
data_C1 <- c(data_C0, list(log_expr = as_seqwrap_df(log_expr, ids_C)))

swC0 <- fit_seqwrap("modelC0_relief_no_expr", data_C0, meta_C, f_relief, relief_contrasts)
swC1 <- fit_seqwrap("modelC1_relief_expr",    data_C1, meta_C,
                    update(f_relief, . ~ . + log_expr), relief_contrasts)
resC0 <- add_fdr(qc_filter(collect_seqwrap(swC0), "Model C0 (no expression)"))
resC1 <- add_fdr(qc_filter(collect_seqwrap(swC1), "Model C1 (log2 host-gene expression)"))
saveRDS(list(no_expr = resC0, expr = resC1), file.path(DATA, "modelC_expression.RDS"))

expr_cmp <- full_join(resC0 %>% select(target, contrast, fdr0 = fdr, est0 = estimate),
                      resC1 %>% select(target, contrast, fdr1 = fdr, est1 = estimate),
                      by = c("target", "contrast")) %>%
  group_by(contrast) %>%
  summarise(sig_without_expr = sum(fdr0 < FDR, na.rm = TRUE),
            sig_with_expr    = sum(fdr1 < FDR, na.rm = TRUE),
            sig_in_both      = sum(fdr0 < FDR & fdr1 < FDR, na.rm = TRUE),
            estimate_correlation = cor(est0, est1, use = "complete.obs"), .groups = "drop")
fwrite(expr_cmp, file.path(OUT, "modelC_expression_comparison.csv"))


# SIGNIFICANT INTRONS PER CONTRAST (Model A)

log_line("\n## Significant introns, Model A (FDR < ", FDR, ")\n")
sig_tab <- resA %>% group_by(contrast) %>%
  summarise(introns = n(), sig = sum(fdr < FDR), sig_global = sum(fdr_global < FDR),
            improved_SE = sum(effect == "Improved SE"), reduced_SE = sum(effect == "Reduced SE"),
            .groups = "drop")
fwrite(sig_tab, file.path(OUT, "modelA_significant_per_contrast.csv"))
for (i in seq_len(nrow(sig_tab))) with(sig_tab[i, ], log_line(
  "- ", contrast, ": ", sig, " of ", introns, " (", improved_SE, " higher SE, ", reduced_SE, " lower SE)."))



# GO ENRICHMENT (Model A significant introns), two universes

if (requireNamespace("clusterProfiler", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  tested_genes_rel <- unique(na.omit(gene_of[rel_ids]))
  go_run <- function(genes, universe) {
    if (length(genes) < 10) return(NULL)
    r <- tryCatch(clusterProfiler::enrichGO(genes, keyType = "SYMBOL", universe = universe,
                                            OrgDb = org.Hs.eg.db::org.Hs.eg.db, ont = "BP",
                                            pAdjustMethod = "BH", qvalueCutoff = 0.05),
                  error = function(e) NULL)
    if (is.null(r)) NULL else as.data.frame(r)
  }
  go_all <- list()
  for (ct in c("age_effect_pre", "train_old", "train_young")) {
    genes <- unique(na.omit(gene_of[resA$target[resA$contrast == ct & resA$fdr < FDR]]))
    for (u in c("all_expressed_genes", "tested_genes")) {
      uni <- if (u == "all_expressed_genes") unique(gene_exp$gene_name) else tested_genes_rel
      go_all[[paste(ct, u)]] <- go_run(genes, uni)
    }
  }
  saveRDS(go_all, file.path(DATA, "go_results.RDS"))
} else {
  log_line("clusterProfiler / org.Hs.eg.db not installed: GO enrichment skipped.")
}

#log_line("\nTotal run time: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min.")
