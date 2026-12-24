# Flow chart of the data and analysis pipeline (Figure 1 of the manuscript).
# Uses the numbers computed in R/New_manuscript_data.R, so it updates with the data.

make_flowchart <- function() {
  fmt <- function(x) formatC(x, big.mark = ",", format = "d")

  col_data <- "#EEEEEE"   # data and processing
  col_rel  <- "#D6E4F5"   # ReLiEf (primary analysis)
  col_rep  <- "#DDEFE3"   # replication cohort
  col_out  <- "#FBE7D3"   # downstream analyses
  border   <- "grey25"

  # boxes: centre (x, y), width, height, bold title and body text
  box <- function(id, x, y, w, h, title, body, fill) {
    data.frame(id, x, y, w, h, title, body, fill)
  }
  boxes <- rbind(
    box("star", 50, 113, 70, 9,
        "Alignment and quality control",
        "STAR 2.7.9a two-pass alignment to GRCh38 (GENCODE v47 primary)\nMultiQC; samples with few reads at annotated junctions excluded",
        col_data),
    box("rsem", 12, 96, 22, 9, "RSEM 1.3.3", "Gene expression", col_data),
    box("spliceq", 61, 96, 66, 9, "SPLICE-q",
        "Split (spliced) and non-split (retained) junction reads per intron",
        col_data),
    box("relief", 43, 78.5, 37, 13,
        "Primary cohort: ReLiEf",
        paste0(relief_n_part, " participants: young (", relief_young_min, "-",
               relief_young_max, " y) and older (", relief_old_min, "-",
               relief_old_max, " y)\n", relief_n_samples,
               " samples before and after training\n",
               fmt(relief_n_candidate), " introns quantified in all samples"),
        col_rel),
    box("pool", 81.5, 78.5, 35, 13,
        "Replication cohort",
        paste0(n_studies - 1, " trials; ", pool_n_part, " participants (",
               pool_age_min, "-", pool_age_max, " y)\n", pool_n_samples,
               " samples before and after training\n",
               fmt(pool_n_candidate), " introns quantified in all samples"),
        col_rep),
    box("model_rel", 43, 60, 37, 13,
        "Beta-binomial mixed model per intron",
        paste0("retention ~ age group \u00d7 time + sex\n+ (1 | participant)\n",
               "Model-fit checks: ", fmt(relief_n_used), " introns analysed"),
        col_rel),
    box("model_pool", 81.5, 60, 35, 13,
        "Beta-binomial mixed model per intron",
        paste0("retention ~ age + time + sex + study\n+ study \u00d7 time + (1 | participant)\n",
               "Model-fit checks: ", fmt(pool_n_used), " introns analysed"),
        col_rep),
    box("contrasts", 43, 41.5, 37, 13,
        "Five contrasts, BH-adjusted FDR < 0.05",
        paste0("Age before and after training; training\nin young and older; age \u00d7 training\n",
               n_age_pre, " age-associated introns before training"),
        col_rel),
    box("replication", 81.5, 41.5, 35, 13,
        "Replication",
        paste0(rep_n_relief_sig, " of the ", n_age_pre,
               " age-associated introns tested\nDirection of effect (sign test)\nFDR-adjusted age effect"),
        col_rep),
    box("sens", 12, 41.5, 22, 13, "Sensitivity analyses",
        "Host-gene expression\nas covariate\nZero-inflated beta\nregression of SE",
        col_out),
    box("go", 43, 24, 37, 9, "Gene ontology enrichment",
        "Biological process terms (clusterProfiler)",
        col_out)
  )
  boxes$xmin <- boxes$x - boxes$w / 2
  boxes$xmax <- boxes$x + boxes$w / 2
  boxes$ymin <- boxes$y - boxes$h / 2
  boxes$ymax <- boxes$y + boxes$h / 2
  b <- split(boxes, boxes$id)

  # trials at the top
  trials <- data.frame(
    label = c("ReLiEf", "Alpha & Omega", "COPD", "ContraTrain", "Volume"),
    x = c(12, 31.5, 50.5, 69.5, 88.5), y = 129,
    fill = c(col_rel, rep(col_rep, 4)))

  # connectors: seg(x, y, xend, yend); `lines` have no arrow head, `arrows` do
  top <- function(id) b[[id]]$ymax
  bot <- function(id) b[[id]]$ymin
  seg <- function(x, y, xend, yend) data.frame(x, y, xend, yend)
  trial_x <- trials$x
  lines <- rbind(
    seg(trial_x, 125.5, trial_x, 121),            # trials down to a common bar
    seg(min(trial_x), 121, max(trial_x), 121),
    seg(50, bot("star"), 50, 104),                # alignment splits to RSEM / SPLICE-q
    seg(12, 104, 61, 104),
    seg(b$model_rel$xmin, 60, 16, 60)             # ReLiEf model to sensitivity analyses
  )
  arrows <- rbind(
    seg(50, 121, 50, top("star")),
    seg(12, 104, 12, top("rsem")),
    seg(61, 104, 61, top("spliceq")),
    seg(43, bot("spliceq"), 43, top("relief")),
    seg(81.5, bot("spliceq"), 81.5, top("pool")),
    seg(43, bot("relief"), 43, top("model_rel")),
    seg(81.5, bot("pool"), 81.5, top("model_pool")),
    seg(43, bot("model_rel"), 43, top("contrasts")),
    seg(81.5, bot("model_pool"), 81.5, top("replication")),
    seg(b$contrasts$xmax, 41.5, b$replication$xmin, 41.5),
    seg(8, bot("rsem"), 8, top("sens")),           # gene expression to sensitivity
    seg(16, 60, 16, top("sens")),
    seg(43, bot("contrasts"), 43, top("go"))
  )

  key <- data.frame(y = c(29, 25, 21),
                    fill = c(col_rel, col_rep, col_out),
                    label = c("Primary analysis (ReLiEf)", "Replication analysis",
                              "Secondary and sensitivity analyses"))

  arw <- grid::arrow(length = grid::unit(1.6, "mm"), type = "closed")

  ggplot() +
    geom_segment(data = lines, aes(x, y, xend = xend, yend = yend),
                 colour = border, linewidth = 0.35) +
    geom_segment(data = arrows, aes(x, y, xend = xend, yend = yend),
                 colour = border, linewidth = 0.35, arrow = arw,
                 arrow.fill = border) +
    geom_label(data = trials, aes(x, y, label = label, fill = I(fill)),
               size = 2.6, linewidth = 0, label.r = grid::unit(0, "mm"),
               label.padding = grid::unit(1.6, "mm"), fontface = "bold") +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                                fill = I(fill)), colour = border, linewidth = 0.35) +
    geom_text(data = boxes, aes(x, ymax - 1.3, label = title),
              vjust = 1, fontface = "bold", size = 2.5) +
    geom_text(data = boxes, aes(x, ymax - 4.3, label = body),
              vjust = 1, size = 2.25, lineheight = 0.95) +
    annotate("text", x = 50, y = 135, size = 2.6, parse = TRUE,
             label = paste0("'", n_studies, " resistance training trials: '*italic('vastus lateralis')*",
                            "' biopsies before and after training, paired-end Illumina RNA sequencing'")) +
    geom_rect(data = key, aes(xmin = 66, xmax = 69, ymin = y - 1.2, ymax = y + 1.2,
                              fill = I(fill)), colour = border, linewidth = 0.3) +
    geom_text(data = key, aes(70.5, y, label = label), hjust = 0, size = 2.3) +
    coord_cartesian(xlim = c(0, 100), ylim = c(18.5, 137), expand = FALSE) +
    theme_void()
}
