
  library(dplyr)
  library(tidyr)
  library(data.table)
  library(ggplot2)
  library(glmmTMB)
  library(parallel)

# SETTINGS

MIN_READS     <- 5     # min junction reads (split counted once + non-split) for a sample to count for an intron
                       # (SPLICE-q itself requires >= 5 reads per junction)
MIN_PASS_REL  <- 0.80  # ReLiEf: fraction of samples that must pass MIN_READS
MIN_PASS_POOL <- 0.70  # pooled: fraction of samples per study that must pass MIN_READS
FDR           <- 0.05

N_TEST <- suppressWarnings(as.integer(Sys.getenv("MC_N", "")))
CORES  <- suppressWarnings(as.integer(Sys.getenv("MC_CORES", "")))
if (is.na(CORES)) CORES <- max(1, detectCores() - 1)

RELIEF_RAW_DIR <- "../relief-paper/data-raw-rnaseq/Relief_SpliceQ_outputs/"

dir.create("data/model_check", showWarnings = FALSE, recursive = TRUE)
OUT <- "model_check_output"
dir.create(OUT, showWarnings = FALSE)

REPORT <- file.path(OUT, "model_check_report.md")
cat("# Model check report\n\n", file = REPORT)
cat(sprintf("Run: %s. Introns fitted: %s. Cores: %d. Min reads per sample: %d.\n\n",
            format(Sys.time(), "%Y-%m-%d %H:%M"),
            ifelse(is.na(N_TEST), "all", N_TEST), CORES, MIN_READS),
    file = REPORT, append = TRUE)


report <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", file = REPORT, append = TRUE, sep = "")
  message(txt)
}
report_table <- function(df, digits = 3) {
  df <- as.data.frame(df)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(x) signif(x, digits))
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  rows <- apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  cat(c(hdr, sep, rows, ""), file = REPORT, append = TRUE, sep = "\n")
  print(df)
}
section <- function(title) {
  cat("\n## ", title, "\n\n", file = REPORT, append = TRUE, sep = "")
  message("\n=== ", title, " ===")
}





# METADATA

# function to read metadata and extract needed variables
read_meta <- function(f) readRDS(f) %>%
  dplyr::select(study, participant, sex, time, seq_sample_id, age)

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

fix_factors <- function(m) m %>%
  mutate(sex  = factor(sex, levels = c("female", "male")),
         time = factor(time, levels = c("PreExc", "PostExc")))
relief_meta <- fix_factors(relief_meta)
pool_meta   <- fix_factors(pool_meta)




# CANDIDATE INTRONS: the same introns the original analysis used
# (complete across samples in the existing splicing RDS files)
complete_ids <- function(files, samples) {
  d <- Reduce(function(a, b) inner_join(a, b, by = "transcript_ID"),
              lapply(files, readRDS))
  d <- d[, c("transcript_ID", intersect(colnames(d), samples))]
  d$transcript_ID[complete.cases(d)]
}

relief_ids_old <- complete_ids("data/Relief_splicing_data.RDS", relief_meta$seq_sample_id)
pool_ids_old   <- complete_ids(c("data/copd_splicing_data.RDS", "data/volume_splicing_data.RDS",
                                 "data/contratrain_splicing_data.RDS",
                                 "data/Alpha_Omega_splicing_data.RDS"),
                               pool_meta$seq_sample_id)
candidate_ids <- union(relief_ids_old, pool_ids_old)


#
# READ RAW SPLICE-q COUNTS (points 1 and 2)
# SE = split / (split + non-split) over the 5' and 3' junctions

raw_cache <- "data/model_check/raw_spliceq_counts_v2.RDS"   # v2: split reads counted once

read_spliceq_counts <- function(file, keep) {
  dt <- fread(file, select = c("chr", "transcript_ID", "intron_ID",
                               "sj5start", "sj5end", "sj5_cov_nonsplit", "sj5_cov_split",
                               "sj3start", "sj3end", "sj3_cov_nonsplit", "sj3_cov_split",
                               "score"))
  # same de-duplication as read_Splice_Q_updated(): identical coordinates + counts
  dt <- dt[!duplicated(dt[, .(sj5start, sj5end, sj5_cov_nonsplit, sj5_cov_split,
                              sj3start, sj3end, sj3_cov_nonsplit, sj3_cov_split, score)])]
  dt[, id := paste0(transcript_ID, "_", intron_ID, "_", chr)]
  # A split read spans the whole intron, so SPLICE-q counts it at BOTH the 5' and
  # 3' junction (the two split counts are nearly identical). Non-split reads at the
  # two junctions are different reads. For modelling, each split read is counted
  # once (the larger of the two counts); spl_both keeps SPLICE-q's double count,
  # which reproduces its SE score.
  dt[id %in% keep, .(id,
                     spl      = pmax(sj5_cov_split, sj3_cov_split),
                     spl_both = sj5_cov_split + sj3_cov_split,
                     unspl    = sj5_cov_nonsplit + sj3_cov_nonsplit,
                     score)]
}

# folder, and the function that turns a file name into the seq_sample_id used in the metadata
raw_sources <- list(
  ReLiEf        = list(dir = RELIEF_RAW_DIR,
                       name = function(x) make.names(x)),
  `Alpha/Omega` = list(dir = "data_new/Alpha_Omega_SpliceQ_outputs/",
                       name = function(x) make.names(x)),
  copd          = list(dir = "data_new/COPD_spliceq_outputs/",
                       name = function(x) make.names(x)),
  ct            = list(dir = "data_new/Contratrain_SpliceQ_output/",
                       name = function(x) gsub("\\_S\\d+", "", make.names(x))),
  vol           = list(dir = "data_new/Volume_spliceq_outputs/",
                       name = function(x) gsub(".*?\\.", "", make.names(x)))
)

if (file.exists(raw_cache)) {
  raw <- readRDS(raw_cache)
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
  saveRDS(raw, raw_cache)
}
raw[, total := spl + unspl]

missing_relief <- setdiff(relief_meta$seq_sample_id, raw[source == "ReLiEf", unique(seq_sample_id)])
missing_pool   <- setdiff(pool_meta$seq_sample_id, raw[source != "ReLiEf", unique(seq_sample_id)])


# SECTION 1: DIAGNOSTICS

section("1. Data checks")

report("Samples in metadata without a raw SPLICE-q file: ReLiEf ", length(missing_relief),
       ", pooled studies ", length(missing_pool), ".")
report("Candidate introns (as in the original analysis): ReLiEf ", length(relief_ids_old),
       ", pooled (4 studies) ", length(pool_ids_old), ".")

score_check <- raw[spl_both + unspl > 0, max(abs(score - spl_both / (spl_both + unspl)), na.rm = TRUE)]
report("Largest difference between SPLICE-q `score` and (5' + 3' split)/(5' + 3' split + non-split): ",
       signif(score_check, 3), " (confirms SPLICE-q's definition of SE).")
report("Split reads are counted at both junctions by SPLICE-q: 5' and 3' split counts are identical for ",
       round(100 * raw[spl > 0, mean(spl_both == 2 * spl)], 1), "% of measurements. ",
       "Models use each split read once (larger of the two counts) plus non-split reads at both junctions.")

# Point 2: rounding 

section("2. Effect of rounding SE to 2 decimal places (point 2)")
round_tab <- raw[!is.na(score), .(
  n_values             = .N,
  pct_SE1_raw          = 100 * mean(score == 1),
  pct_SE1_rounded      = 100 * mean(round(score, 2) == 1),
  pct_SE0_raw          = 100 * mean(score == 0),
  pct_SE0_rounded      = 100 * mean(round(score, 2) == 0)
), by = source]
report_table(round_tab)
report("Rounding turns values such as 0.996 into exactly 1. The difference between the ",
       "raw and rounded columns is the number of extra 'perfectly spliced' values created by rounding.")

# Point 1: depth 

section("3. Read depth and 'perfect' splicing (point 1)")
depth_tab <- raw[!is.na(score), .(
  depth_bin = cut(total, c(-Inf, 4, 9, 19, 49, 99, Inf),
                  labels = c("0-4", "5-9", "10-19", "20-49", "50-99", "100+")),
  SE1 = score == 1, source)][
    , .(n = .N, pct_SE1 = 100 * mean(SE1)), by = .(source, depth_bin)][order(source, depth_bin)]
report_table(dcast(depth_tab, depth_bin ~ source, value.var = "pct_SE1"))
report("Values are the % of measurements with SE exactly 1, by number of junction reads.")
report("Median junction reads per measurement: ",
       paste(raw[, .(m = median(total)), by = source][, paste0(source, " ", m)], collapse = "; "), ".")
report("Measurements below ", MIN_READS, " reads: ",
       round(100 * raw[, mean(total < MIN_READS)], 1), "%.")
fwrite(depth_tab, file.path(OUT, "depth_vs_perfect_splicing.csv"))

p_depth <- ggplot(depth_tab, aes(depth_bin, pct_SE1, fill = source)) +
  geom_col(position = "dodge") +
  labs(x = "Junction reads (split + non-split)", y = "% of values with SE = 1",
       title = "Perfect splicing is concentrated in low-depth measurements") +
  theme_minimal(base_size = 13)
ggsave(file.path(OUT, "depth_vs_perfect_splicing.png"), p_depth, width = 9, height = 5, dpi = 200)


#  Point 3: SE = 0 and failures in the old models
section("4. Fully retained introns and failures in the original models (point 3)")
old_relief <- readRDS("data/Relief_splicing_data.RDS")
old_relief <- old_relief[old_relief$transcript_ID %in% relief_ids_old,
                         c("transcript_ID", intersect(colnames(old_relief), relief_meta$seq_sample_id))]
n_any_SE0 <- sum(apply(old_relief[, -1] == 0, 1, any))
report("ReLiEf introns (original input) with at least one sample at SE = 0 ",
       "(retention = 1, outside the beta range): ", n_any_SE0, " of ", nrow(old_relief), ".")

old_fail <- NULL
if (requireNamespace("seqwrap", quietly = TRUE)) {
  for (f in c("data/Relief_zi_model_2.RDS", "data/zi_main_results_2.RDS")) {
    if (!file.exists(f)) next
    o  <- readRDS(f)
    e  <- seqwrap::seqwrap_errors(o)
    tg <- S7::prop(o, "targets")
    old_fail <- bind_rows(old_fail, tibble(
      model = basename(f),
      introns = length(tg),
      introns_with_error = n_distinct(e$target[e$type == "error"]),
      introns_with_warning_only = n_distinct(setdiff(e$target[e$type == "warning"],
                                                     e$target[e$type == "error"])),
      convergence_warnings = sum(grepl("convergence|Hessian", e$message))
    ))
    if (basename(f) == "Relief_zi_model_2.RDS") {
      err_ids <- unique(e$target[e$type == "error"])
      se0_ids <- old_relief$transcript_ID[apply(old_relief[, -1] == 0, 1, any)]
      report("Of the ReLiEf introns that errored, ", sum(err_ids %in% se0_ids),
             " had at least one SE = 0 value.")
    }
  }
  report_table(old_fail)
  report("Introns with warnings still produced results in the original summaries, ",
         "so unreliable fits (non-positive-definite Hessian, false convergence) were kept.")
}

#  Point 5: age-study overlap 
section("5. Age range within studies (point 5)")
age_tab <- bind_rows(pool_meta, relief_meta %>% mutate(study = "ReLiEf")) %>%
  distinct(study, participant, age) %>%
  group_by(study) %>%
  summarise(participants = n(), min_age = min(age), median_age = median(age),
            max_age = max(age), sd_age = sd(age), .groups = "drop")
report_table(age_tab)
report("With study as a fixed effect, the pooled age effect is estimated only from the ",
       "within-study spread above. Alpha/Omega and COPD contribute most of it.")


# Point 6: library type 
section("6. Library preparation (point 6)")
report("Library type (poly-A vs total RNA / rRNA depletion) is not recorded in the data ",
       "in this repository. Fill in from the study protocols:")
report_table(data.frame(study = c("ReLiEf", "Alpha/Omega", "COPD", "ContraTrain", "Volume", "SRP102542"),
                        library_type = "to fill in", read_length = "to fill in"))

#  Point 10: SRP102542 and ReLiEf pairing 
section("7. Other data notes (point 10)")
srp <- readRDS("data/SRP102542_metadata.RDS")
report("SRP102542: ", nrow(srp), " samples, ages ", paste(range(srp$age, na.rm = TRUE), collapse = "-"),
       ". Not used in either model; state the reason in the Methods.")
unpaired <- relief_meta %>% group_by(participant) %>%
  summarise(has_post = any(time == "PostExc"), has_pre = any(time == "PreExc")) %>%
  filter(!has_post)
report("ReLiEf participants with PreExc samples but no PostExc sample: ", nrow(unpaired),
       ". In R/Data_extraction/Relief.R the filter `time == \"PreExc\" | time == \"PostExc\" & ",
       "allocation == \"int\"` is read by R as PreExc OR (PostExc AND int), so PreExc samples from ",
       "the control allocation are kept. Check this is intended.")
report("Age exactly 40 gets no age group in the ReLiEf definition (age < 40 / age > 40): ",
       sum(relief_meta$age == 40), " samples affected.")


# SECTION 2: COVERAGE FILTER AND MODEL MATRICES
section("8. Coverage filter")

make_matrices <- function(meta, ids) {
  d <- raw[seq_sample_id %in% meta$seq_sample_id & id %in% ids]
  U <- dcast(d, id ~ seq_sample_id, value.var = "unspl")
  N <- dcast(d, id ~ seq_sample_id, value.var = "total")
  rn <- U$id
  U <- as.matrix(U[, -1])[, meta$seq_sample_id, drop = FALSE]; rownames(U) <- rn
  N <- as.matrix(N[, -1])[, meta$seq_sample_id, drop = FALSE]; rownames(N) <- rn
  list(U = U, N = N)
}

relief_meta <- relief_meta %>% filter(seq_sample_id %in% raw$seq_sample_id, !is.na(age_group))
pool_meta   <- pool_meta   %>% filter(seq_sample_id %in% raw$seq_sample_id)

rel_mat  <- make_matrices(relief_meta, relief_ids_old)
pool_mat <- make_matrices(pool_meta, pool_ids_old)

pass_rel <- rowMeans(!is.na(rel_mat$N) & rel_mat$N >= MIN_READS) >= MIN_PASS_REL
pass_pool <- Reduce(`&`, lapply(split(pool_meta$seq_sample_id, pool_meta$study), function(s)
  rowMeans(!is.na(pool_mat$N[, s, drop = FALSE]) & pool_mat$N[, s, drop = FALSE] >= MIN_READS) >= MIN_PASS_POOL))

report("ReLiEf introns passing the coverage filter: ", sum(pass_rel), " of ", length(pass_rel), ".")
report("Pooled introns passing the coverage filter (every study): ", sum(pass_pool), " of ", length(pass_pool), ".")

rel_ids  <- rownames(rel_mat$N)[pass_rel]
pool_ids <- rownames(pool_mat$N)[pass_pool]
if (!is.na(N_TEST)) {
  set.seed(1)
  rel_ids  <- sample(rel_ids,  min(N_TEST, length(rel_ids)))
  pool_ids <- sample(pool_ids, min(N_TEST, length(pool_ids)))
  report("TEST RUN: fitting a random subset of ", N_TEST, " introns per model.")
}

# SECTION 3: MODELS (beta-binomial on read counts)
# Response: cbind(non-split, split) = retention. Positive estimates = MORE
# retention = LOWER SE. Estimates are log odds ratios.


# Generic per-intron fitter: returns contrast estimates, or the error.
# A fit is flagged 'ok' only if it converged with a positive-definite Hessian.
fit_one <- function(target, U, N, meta, formula, contrasts, extra = NULL, alt_formula = NULL) {
  d <- meta
  d$unspl <- U[target, ]
  d$spl   <- N[target, ] - U[target, ]
  d <- d[!is.na(N[target, ]) & N[target, ] >= MIN_READS, ]
  if (!is.null(extra)) d <- extra(d, target)
  warns <- character()
  res <- tryCatch({
    m <- withCallingHandlers(
      glmmTMB::glmmTMB(formula, data = d, family = glmmTMB::betabinomial(link = "logit")),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
    b <- glmmTMB::fixef(m)$cond
    V <- as.matrix(vcov(m)$cond)
    L <- t(vapply(contrasts, function(cf) {
      if (!all(names(cf) %in% names(b))) stop("coefficient missing: rank-deficient design")
      v <- setNames(numeric(length(b)), names(b)); v[names(cf)] <- cf; v
    }, numeric(length(b))))
    est <- drop(L %*% b)
    se  <- sqrt(diag(L %*% V %*% t(L)))
    lrt_p <- NA_real_
    if (!is.null(alt_formula)) {
      m2 <- suppressWarnings(glmmTMB::glmmTMB(alt_formula, data = d,
                                              family = glmmTMB::betabinomial(link = "logit")))
      lrt   <- 2 * (as.numeric(logLik(m2)) - as.numeric(logLik(m)))
      dfd   <- attr(logLik(m2), "df") - attr(logLik(m), "df")
      lrt_p <- pchisq(max(lrt, 0), dfd, lower.tail = FALSE)
    }
    data.frame(target = target, contrast = names(contrasts), estimate = est, std.error = se,
               p.value = 2 * pnorm(-abs(est / se)), n = nrow(d),
               pdHess = isTRUE(m$sdr$pdHess), converged = m$fit$convergence == 0,
               nonlinear_age_p = lrt_p,
               warning = if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_,
               error = NA_character_, row.names = NULL)
  }, error = function(e) data.frame(target = target, contrast = NA_character_, estimate = NA_real_,
                                    std.error = NA_real_, p.value = NA_real_, n = nrow(d),
                                    pdHess = FALSE, converged = FALSE, nonlinear_age_p = NA_real_,
                                    warning = if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_,
                                    error = conditionMessage(e)))
  res
}

run_models <- function(ids, ...) {
  cl <- makeCluster(CORES)
  on.exit(stopCluster(cl))
  clusterExport(cl, c("fit_one", "MIN_READS"))
  args <- list(...)
  clusterExport(cl, "args", envir = environment())
  # the worker function lives in the global env so the large matrices are not
  # re-serialised with every chunk (they were exported once above)
  worker <- function(t) do.call(fit_one, c(list(target = t), args))
  environment(worker) <- globalenv()
  out <- parLapplyLB(cl, ids, worker, chunk.size = 20)
  bind_rows(out)
}

summarise_fits <- function(res, label) {
  # a fit is used only if it converged, has a positive-definite Hessian and
  # finite standard errors (degenerate fits give huge estimates with NaN SE)
  per_target <- res %>% group_by(target) %>%
    summarise(error = any(!is.na(error)),
              degenerate = !error & any(!is.finite(std.error)),
              ok = all(pdHess & converged, na.rm = TRUE) & !error & !degenerate,
              .groups = "drop")
  report("**", label, "**: ", nrow(per_target), " introns fitted; ",
         sum(per_target$error), " errors; ", sum(per_target$degenerate),
         " degenerate (non-finite SE); ",
         sum(!per_target$ok & !per_target$error & !per_target$degenerate),
         " with convergence problems; all excluded; ", sum(per_target$ok), " used.")
  errs <- res %>% filter(!is.na(error)) %>% count(error, sort = TRUE) %>% head(5)
  if (nrow(errs)) report_table(errs)
  res %>% filter(target %in% per_target$target[per_target$ok])
}

# Reuse saved fits unless MC_REFIT is set (full fitting takes ~2.5 h on 11 cores)
cached <- function(path, expr) {
  if (file.exists(path) && Sys.getenv("MC_REFIT") == "" && is.na(N_TEST)) {
    message("Using saved fits: ", path)
    return(readRDS(path))
  }
  x <- expr
  if (is.na(N_TEST)) saveRDS(x, path)
  x
}

add_fdr <- function(res) res %>%
  group_by(contrast) %>% mutate(fdr = p.adjust(p.value, "BH")) %>% ungroup() %>%
  mutate(fdr_global = p.adjust(p.value, "BH"),
         effect = case_when(fdr < FDR & estimate < 0 ~ "Improved SE",
                            fdr < FDR & estimate > 0 ~ "Reduced SE",
                            TRUE ~ "ns"))

# --- Model A: ReLiEf, young vs old -------------------------------------------
section("9. Model A: ReLiEf young vs old, beta-binomial on counts (points 1-3)")
report("Formula: `cbind(non-split, split) ~ age_group * time + sex + (1 | participant)`.")

relief_contrasts <- list(
  age_effect_pre     = c(age_groupOld = 1),
  age_effect_post    = c(age_groupOld = 1, `age_groupOld:timePostExc` = 1),
  train_young        = c(timePostExc = 1),
  train_old          = c(timePostExc = 1, `age_groupOld:timePostExc` = 1),
  train_old_vs_young = c(`age_groupOld:timePostExc` = 1)
)
f_relief <- cbind(unspl, spl) ~ age_group * time + sex + (1 | participant)

resA_raw <- cached("data/model_check/modelA_relief_raw.RDS",
                   run_models(rel_ids, U = rel_mat$U, N = rel_mat$N, meta = relief_meta,
                              formula = f_relief, contrasts = relief_contrasts))
resA <- add_fdr(summarise_fits(resA_raw, "Model A"))
saveRDS(resA, "data/model_check/modelA_relief.RDS")
fwrite(resA, file.path(OUT, "modelA_relief_results.csv"))


#  Model B: pooled WITHOUT ReLiEf 
section("10. Model B: pooled validation without ReLiEf (points 4 and 5)")
report("Formula: `cbind(non-split, split) ~ age10 + time + sex + study + study:time + (1 | participant)`, ",
       "age10 = age in decades (centred). Non-linearity tested against `ns(age, df = 3)` by likelihood ratio.")

pool_meta <- pool_meta %>% mutate(age10 = (age - mean(age)) / 10)
f_pool     <- cbind(unspl, spl) ~ age10 + time + sex + study + study:time + (1 | participant)
f_pool_ns  <- cbind(unspl, spl) ~ splines::ns(age10, df = 3) + time + sex + study + study:time + (1 | participant)

resB_raw <- cached("data/model_check/modelB_pooled_raw.RDS",
                   run_models(pool_ids, U = pool_mat$U, N = pool_mat$N, meta = pool_meta,
                              formula = f_pool, contrasts = list(age_per_decade = c(age10 = 1)),
                              alt_formula = f_pool_ns))
resB <- add_fdr(summarise_fits(resB_raw, "Model B")) %>%
  mutate(nonlinear_fdr = p.adjust(nonlinear_age_p, "BH"))
saveRDS(resB, "data/model_check/modelB_pooled.RDS")
fwrite(resB, file.path(OUT, "modelB_pooled_results.csv"))

report("Introns with significant non-linear age trend (LRT, FDR < 0.05): ",
       sum(resB$nonlinear_fdr < FDR, na.rm = TRUE), " of ", nrow(resB),
       ". If this is small, a linear age term is adequate and a 3-df spline over-fits.")

#  Model C: expression-adjusted ReLiEf (point 10) 
section("11. Model C: ReLiEf adjusted for host-gene expression (point 10)")
gene_exp <- readRDS("data_new/gene_counts/batch_corrected_genecounts.RDS")
annot    <- readRDS("data/ensembl_gene_annotation.RDS") %>%
  distinct(ensembl_transcript_id_version, external_gene_name)
intron_gene <- data.frame(target = unique(c(rel_ids, pool_ids, rownames(rel_mat$N), rownames(pool_mat$N)))) %>%
  mutate(ensembl_transcript_id_version = sub("_\\d+_[^_]+$", "", target)) %>%
  left_join(annot, by = "ensembl_transcript_id_version") %>%
  distinct(target, .keep_all = TRUE)

expr_samples <- intersect(relief_meta$seq_sample_id, colnames(gene_exp))
meta_C <- relief_meta %>% filter(seq_sample_id %in% expr_samples)
expr_mat <- as.matrix(gene_exp[, meta_C$seq_sample_id]); rownames(expr_mat) <- gene_exp$gene_name
expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), , drop = FALSE]
gene_of  <- setNames(intron_gene$external_gene_name, intron_gene$target)
ids_C    <- rel_ids[gene_of[rel_ids] %in% rownames(expr_mat)]

report("ReLiEf samples with gene expression: ", nrow(meta_C), " of ", nrow(relief_meta),
       ". Introns whose host gene has expression data: ", length(ids_C), ".")

add_expr <- function(d, target) {
  d$log_expr <- log2(pmax(EXPR[GENE_OF[target], d$seq_sample_id], 0) + 1)
  d
}
environment(add_expr) <- list2env(list(EXPR = expr_mat, GENE_OF = gene_of))

U_C <- rel_mat$U[, meta_C$seq_sample_id]; N_C <- rel_mat$N[, meta_C$seq_sample_id]
resC0_raw <- cached("data/model_check/modelC0_raw.RDS",
                    run_models(ids_C, U = U_C, N = N_C, meta = meta_C,
                               formula = f_relief, contrasts = relief_contrasts))
resC1_raw <- cached("data/model_check/modelC1_raw.RDS",
                    run_models(ids_C, U = U_C, N = N_C, meta = meta_C,
                               formula = update(f_relief, . ~ . + log_expr),
                               contrasts = relief_contrasts, extra = add_expr))
resC0 <- add_fdr(summarise_fits(resC0_raw, "Model C0 (same samples, no expression)"))
resC1 <- add_fdr(summarise_fits(resC1_raw, "Model C1 (with log2 host-gene expression)"))
saveRDS(list(no_expr = resC0, expr = resC1), "data/model_check/modelC_expression.RDS")

expr_cmp <- full_join(resC0 %>% select(target, contrast, sig0 = fdr, est0 = estimate),
                      resC1 %>% select(target, contrast, sig1 = fdr, est1 = estimate),
                      by = c("target", "contrast")) %>%
  group_by(contrast) %>%
  summarise(sig_without_expr = sum(sig0 < FDR, na.rm = TRUE),
            sig_with_expr = sum(sig1 < FDR, na.rm = TRUE),
            sig_in_both = sum(sig0 < FDR & sig1 < FDR, na.rm = TRUE),
            estimate_correlation = cor(est0, est1, use = "complete.obs"), .groups = "drop")
report_table(expr_cmp)

#
# SECTION 4: RESULTS AND COMPARISONS
#
section("12. Model A results and multiple testing (point 9)")
fdr_tab <- resA %>% group_by(contrast) %>%
  summarise(introns = n(),
            sig_per_contrast_FDR = sum(fdr < FDR),
            sig_global_FDR = sum(fdr_global < FDR),
            improved_SE = sum(effect == "Improved SE"),
            reduced_SE = sum(effect == "Reduced SE"), .groups = "drop")
report_table(fdr_tab)

# old results: per-anchor FDR vs one FDR across all anchors
# old pooled model: exercise effect (Post - Pre) tested at 11 age anchors
if (file.exists("data/zi_time_effects_2.RDS")) tryCatch({
  te <- readRDS("data/zi_time_effects_2.RDS") %>% filter(!is.na(p.value))
  te <- te %>% group_by(scaled_age) %>% mutate(fdr_anchor = p.adjust(p.value, "BH")) %>% ungroup() %>%
    mutate(fdr_all = p.adjust(p.value, "BH"))
  old_te_tab <- data.frame(
    anchors = n_distinct(te$scaled_age),
    introns = n_distinct(te$target),
    sig_any_anchor_FDR_per_anchor = n_distinct(te$target[te$fdr_anchor < FDR]),
    sig_any_anchor_FDR_all_anchors = n_distinct(te$target[te$fdr_all < FDR]),
    sig_at_2plus_anchors_FDR_per_anchor = sum(table(te$target[te$fdr_anchor < FDR]) >= 2))
  report("Original pooled model (`zi_time_effects_2.RDS`, exercise effect at each age anchor): ",
         "introns significant at any anchor with FDR per anchor (original approach) vs one FDR across all anchors.")
  report_table(old_te_tab)
  report("Neighbouring anchors share the same model and data, so an intron significant at several ",
         "anchors is one finding, not several.")
}, error = function(e) report("Could not re-check old anchor FDR: ", conditionMessage(e)))

#  Comparison with the original ReLiEf ZI-beta results 
section("13. Original ZI-beta (rounded SE) vs new beta-binomial (counts), ReLiEf")
if (requireNamespace("seqwrap", quietly = TRUE) && file.exists("data/Relief_zi_model_2.RDS")) {
  old_sum <- suppressMessages(seqwrap::seqwrap_summarise(readRDS("data/Relief_zi_model_2.RDS"),
                                                          verbose = FALSE))$summaries %>%
    filter(component == "response",
           hypothesis %in% c("age_effect_pre", "age_effect_post", "train_young", "train_old", "train_old_young")) %>%
    mutate(contrast = recode(hypothesis, train_old_young = "train_old_vs_young")) %>%
    group_by(contrast) %>% mutate(fdr_old = p.adjust(p.value, "BH")) %>% ungroup() %>%
    select(target, contrast, est_old = estimate, fdr_old)

  cmp <- full_join(old_sum, resA %>% select(target, contrast, est_new = estimate, fdr_new = fdr),
                   by = c("target", "contrast"))
  cmp_tab <- cmp %>% group_by(contrast) %>%
    summarise(sig_old = sum(fdr_old < FDR, na.rm = TRUE),
              sig_new = sum(fdr_new < FDR, na.rm = TRUE),
              sig_both = sum(fdr_old < FDR & fdr_new < FDR, na.rm = TRUE),
              old_sig_not_tested_new = sum(fdr_old < FDR & is.na(fdr_new), na.rm = TRUE),
              same_direction_pct = round(100 * mean(sign(est_old[which(fdr_old < FDR & fdr_new < FDR)]) ==
                                                      sign(est_new[which(fdr_old < FDR & fdr_new < FDR)])), 1),
              estimate_correlation = cor(est_old, est_new, use = "complete.obs", method = "spearman"),
              .groups = "drop")
  report_table(cmp_tab)
  report("'old_sig_not_tested_new' = introns significant before that fail the coverage filter or ",
         "the convergence check now. Correlation is Spearman between old (response scale) and new ",
         "(log odds) estimates on all introns tested in both.")
  fwrite(cmp, file.path(OUT, "old_vs_new_relief.csv"))
}

#  Point 4: does the independent pooled model replicate ReLiEf? 
section("14. Replication: ReLiEf age effect vs pooled age effect without ReLiEf (point 4)")
rep_df <- inner_join(resA %>% filter(contrast == "age_effect_pre") %>%
                       select(target, est_relief = estimate, fdr_relief = fdr),
                     resB %>% select(target, est_pool = estimate, fdr_pool = fdr),
                     by = "target")
rep_tab <- rep_df %>% summarise(
  introns_in_both = n(),
  relief_sig = sum(fdr_relief < FDR),
  pooled_sig = sum(fdr_pool < FDR),
  both_sig_same_direction = sum(fdr_relief < FDR & fdr_pool < FDR & sign(est_relief) == sign(est_pool)),
  both_sig_opposite = sum(fdr_relief < FDR & fdr_pool < FDR & sign(est_relief) != sign(est_pool)),
  relief_sig_pooled_same_sign_pct = round(100 * mean(sign(est_relief[which(fdr_relief < FDR)]) ==
                                                       sign(est_pool[which(fdr_relief < FDR)])), 1),
  spearman_all = cor(est_relief, est_pool, method = "spearman"))
report_table(rep_tab)
report("Sign agreement expected by chance is about 50%. ReLiEf compares old (60-93) with young; ",
       "the pooled model estimates a per-decade slope mostly within ages 19-79.")
fwrite(rep_df, file.path(OUT, "replication_relief_vs_pooled.csv"))

p_rep <- ggplot(rep_df, aes(est_relief, est_pool)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(aes(colour = fdr_relief < FDR), alpha = 0.4, size = 0.8) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.5) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#d95f02"),
                      labels = c("ns in ReLiEf", "FDR < 0.05 in ReLiEf"), name = NULL) +
  labs(x = "ReLiEf: old vs young at baseline (log OR retention)",
       y = "Pooled without ReLiEf: per decade (log OR retention)",
       title = "Does the pooled data replicate the ReLiEf age effect?") +
  theme_minimal(base_size = 13)
ggsave(file.path(OUT, "replication_relief_vs_pooled.png"), p_rep, width = 8, height = 6, dpi = 200)

#  Volcano plots for Model A
p_volc <- resA %>%
  ggplot(aes(-estimate, -log10(fdr), colour = effect)) +
  geom_point(size = 0.7, alpha = 0.6) +
  geom_hline(yintercept = -log10(FDR), linetype = 2, colour = "grey50") +
  facet_wrap(~contrast, nrow = 1) +
  scale_colour_manual(values = c("Improved SE" = "#1b9e77", "Reduced SE" = "#d95f02", ns = "grey70")) +
  labs(x = "Effect on SE (negative log OR of retention)", y = "-log10 FDR",
       title = "Model A: ReLiEf, beta-binomial on read counts") +
  theme_minimal(base_size = 12)
ggsave(file.path(OUT, "modelA_volcano.png"), p_volc, width = 16, height = 5, dpi = 200)

#  Point 7: selection bias toward highly expressed genes 
section("15. Which genes are tested (point 7)")
mean_expr <- data.frame(gene = gene_exp$gene_name,
                        log2_expr = log2(rowMeans(as.matrix(gene_exp[, -1]), na.rm = TRUE) + 1))
tested_genes_rel  <- unique(na.omit(gene_of[rel_ids]))
tested_genes_pool <- unique(na.omit(gene_of[pool_ids]))
bias_tab <- data.frame(
  gene_set = c("All genes in expression data", "Genes with tested ReLiEf introns",
               "Genes with tested pooled introns"),
  genes = c(nrow(mean_expr), sum(mean_expr$gene %in% tested_genes_rel), sum(mean_expr$gene %in% tested_genes_pool)),
  median_log2_expr = c(median(mean_expr$log2_expr),
                       median(mean_expr$log2_expr[mean_expr$gene %in% tested_genes_rel]),
                       median(mean_expr$log2_expr[mean_expr$gene %in% tested_genes_pool])))
report_table(bias_tab)

#  Point 8: GO universe 
section("16. GO enrichment: universe choice (point 8)")
if (requireNamespace("clusterProfiler", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  go_run <- function(genes, universe) {
    if (length(genes) < 10) return(NULL)
    r <- tryCatch(clusterProfiler::enrichGO(genes, keyType = "SYMBOL", universe = universe,
                                            OrgDb = org.Hs.eg.db::org.Hs.eg.db, ont = "BP",
                                            pAdjustMethod = "BH", qvalueCutoff = 0.05),
                  error = function(e) NULL)
    if (is.null(r)) NULL else as.data.frame(r)
  }
  go_tab <- NULL; go_all <- list()
  for (ct in c("age_effect_pre", "train_old", "train_young")) {
    genes <- unique(na.omit(gene_of[resA$target[resA$contrast == ct & resA$fdr < FDR]]))
    for (u in c("all_expressed_genes", "tested_genes")) {
      uni <- if (u == "all_expressed_genes") unique(gene_exp$gene_name) else tested_genes_rel
      r <- go_run(genes, uni)
      go_all[[paste(ct, u)]] <- r
      go_tab <- bind_rows(go_tab, data.frame(contrast = ct, universe = u, sig_genes = length(genes),
                                             enriched_terms = if (is.null(r)) 0 else nrow(r),
                                             top_term = if (is.null(r) || !nrow(r)) "-" else r$Description[1]))
    }
  }
  report_table(go_tab)
  report("Terms that appear only with the all-genes universe probably reflect which genes have ",
         "enough coverage to be tested, not ageing or training.")
  saveRDS(go_all, "data/model_check/go_results.RDS")
}

section("Run time")
report(round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " minutes.")
