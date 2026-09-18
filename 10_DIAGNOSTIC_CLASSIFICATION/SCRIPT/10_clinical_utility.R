#!/usr/bin/env Rscript
# =============================================================================
# 10_clinical_utility.R -- clinical-utility evaluation of each sex's
# majority-vote CpG panel: nomogram, calibration, decision curve (Vickers net
# benefit) and clinical-impact curve, composed into one 2 x 2 figure per sex
# (same layout as 08_MODEL_EVALUATION/SCRIPT/04_testing_blood_clinical_utility.R
# in the transcriptomics chapter).
#   model        rms::lrm logistic regression on panel M-values (granulocyte-
#                adjusted frozen internal data, 03_celltype_adjust_internal.R),
#                fitted on the TRAINING fold of the saved split only
#   nomogram     from that fit (points -> risk of RA)
#   calibration  (i) bootstrap-corrected calibration on the training fold
#                (rms::calibrate, B=200); (ii) calibration of the locked
#                model on the internal-test fold (intercept, slope, Brier)
#   decision     net benefit across threshold probabilities on the internal-
#                test fold, against treat-all and treat-none
#   impact       number high-risk and number high-risk with RA per 1,000,
#                internal-test fold, with bootstrap 95% bands
# Run after 05_diagnostic_panel_male.R (needs the adjusted internal data
# and the panels in 09_FEATURE_SELECTION/TABLE/ensemble_votes_{sex}.csv).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(rms); library(data.table); library(magick); library(pROC) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FS_TAB <- file.path(ROOT, "09_FEATURE_SELECTION", "TABLE")
adj <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
eps <- 1e-6; to_m <- function(b) log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))

dca <- function(y, p, th) {
  n <- length(y); ev <- mean(y == 1)
  model <- sapply(th, function(pt) { pos <- p >= pt; sum(pos & y == 1) / n - (sum(pos & y == 0) / n) * (pt / (1 - pt)) })
  all <- sapply(th, function(pt) ev - (1 - ev) * (pt / (1 - pt)))
  list(model = model, all = all)
}

one <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s ===", SEX_LABEL))
  panel <- fread(file.path(FS_TAB, sprintf("ensemble_votes_%s.csv", SEX_LABEL)))[n_votes >= 2, cpg]
  panel <- panel[panel %in% rownames(adj$beta)]
  ph <- as.data.table(adj$pheno)[sex == SEX_LVL]
  split_dt <- readRDS(split_file); ph <- merge(ph, split_dt, by = "gsm")
  M <- t(to_m(adj$beta[panel, ph$gsm, drop = FALSE])); colnames(M) <- make.names(panel)
  df <- data.frame(M, check.names = FALSE); df$RA <- as.integer(ph$group == "RA"); df$fold <- ph$fold
  tr <- df[df$fold == "train", ]; te <- df[df$fold == "test", ]
  form <- as.formula(paste("RA ~", paste(make.names(panel), collapse = " + ")))
  assign("dd", datadist(tr[, make.names(panel), drop = FALSE]), envir = .GlobalEnv); options(datadist = "dd")
  fit <- tryCatch(lrm(form, data = tr, x = TRUE, y = TRUE), error = function(e) NULL)
  pen <- 0
  if (is.null(fit) || any(is.na(coef(fit)))) { pen <- 5; fit <- lrm(form, data = tr, x = TRUE, y = TRUE, penalty = pen); log(sprintf("%s: unpenalised lrm failed/separated; penalty=%d used", SEX_LABEL, pen)) }
  p_tr <- plogis(predict(fit)); p_te <- plogis(predict(fit, newdata = te))
  ## calibration on internal test: logistic recalibration intercept/slope, Brier
  cal_te <- suppressWarnings(glm(te$RA ~ qlogis(p_te), family = binomial))
  slope_fit <- suppressWarnings(glm(te$RA ~ offset(qlogis(p_te)), family = binomial))
  brier <- mean((p_te - te$RA)^2)
  auc_tr <- as.numeric(auc(roc(tr$RA, p_tr, quiet = TRUE))); auc_te <- as.numeric(auc(roc(te$RA, p_te, quiet = TRUE)))
  fwrite(data.table(sex = SEX_LABEL, n_train = nrow(tr), n_test = nrow(te), n_cpgs = length(panel), penalty = pen,
                    AUC_train = round(auc_tr, 3), AUC_internal_test = round(auc_te, 3),
                    calib_intercept_test = round(coef(slope_fit)[1], 3), calib_slope_test = round(coef(cal_te)[2], 3), brier_test = round(brier, 4)),
         file.path(DIR$tab, sprintf("clinical_utility_summary_%s.csv", SEX_LABEL)))
  fwrite(data.table(term = names(coef(fit)), coef = as.numeric(coef(fit))), file.path(DIR$tab, sprintf("nomogram_coefficients_%s.csv", SEX_LABEL)))
  th <- seq(0.01, 0.99, 0.01); d_te <- dca(te$RA, p_te, th); d_tr <- dca(tr$RA, p_tr, th)
  fwrite(data.table(threshold = th, NB_panel_internal_test = d_te$model, NB_all_internal_test = d_te$all, NB_panel_train = d_tr$model, NB_all_train = d_tr$all, NB_none = 0),
         file.path(DIR$tab, sprintf("decision_curve_%s.csv", SEX_LABEL)))
  ## clinical impact on internal test with bootstrap bands
  N <- 1000; B <- 500
  nhigh <- sapply(th, function(pt) mean(p_te >= pt) * N); nevent <- sapply(th, function(pt) mean(p_te >= pt & te$RA == 1) * N)
  bh <- matrix(NA_real_, length(th), B); be <- bh
  for (b in seq_len(B)) { set.seed(b); idx <- sample(nrow(te), replace = TRUE); pb <- p_te[idx]; yb <- te$RA[idx]
    bh[, b] <- sapply(th, function(pt) mean(pb >= pt) * N); be[, b] <- sapply(th, function(pt) mean(pb >= pt & yb == 1) * N) }
  q <- function(Mx, pr) apply(Mx, 1, quantile, pr, na.rm = TRUE)
  fwrite(data.table(threshold = th, n_high_risk_per_1000 = nhigh, lo = q(bh, .025), hi = q(bh, .975), n_high_risk_with_RA_per_1000 = nevent, lo_RA = q(be, .025), hi_RA = q(be, .975)),
         file.path(DIR$tab, sprintf("clinical_impact_%s.csv", SEX_LABEL)))

  ## Composite canvas: 3000 x 2850 px at 300 dpi (10 x 9.5 in). The four panels are
  ## rendered directly at their tile sizes (row 1: A 1600 + B 1400; row 2: C 1500 +
  ## D 1500; both rows 1425 px tall) so no resampling is needed. pointsize = 9 keeps
  ## the text-to-canvas ratio close to the previous 200-dpi rendering.
  tmp <- function(x) file.path(DIR$fig, sprintf(".tmp_%s_%s.png", SEX_LABEL, x))
  PS <- 9
  stopifnot(1600 + 1400 == FIG$w, 1500 + 1500 == FIG$w, 1425 * 2 == FIG$h)
  png(tmp("A"), width = 1600, height = 1425, res = FIG$res, pointsize = PS); par(mar = c(2, 1, 3, 1))
  plot(nomogram(fit, fun = plogis, funlabel = "Risk of RA", fun.at = c(0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99)))
  title(main = sprintf("A   %s nomogram (%d CpGs, training fold)", SEX_LABEL, length(panel)), adj = 0, cex.main = 1.2); dev.off()
  png(tmp("B"), width = 1400, height = 1425, res = FIG$res, pointsize = PS); par(mar = c(4, 4, 3, 1)); set.seed(PARAM$seed)
  cal <- tryCatch(calibrate(fit, B = 200), error = function(e) NULL)
  if (!is.null(cal)) plot(cal, xlab = "Predicted probability", ylab = "Actual probability", subtitles = FALSE, main = "") else plot.new()
  title(main = sprintf("B   Calibration (bootstrap, train); test slope %.2f, Brier %.3f", coef(cal_te)[2], brier), adj = 0, cex.main = 1.0); dev.off()
  cb_at <- c(1/101, 0.2, 0.4, 0.6, 0.8, 100/101); cb_lab <- c("1:100", "1:4", "2:3", "3:2", "4:1", "100:1")
  add_cb <- function() { axis(1, at = cb_at, labels = cb_lab, line = 3.2, cex.axis = 0.85); mtext("Cost:Benefit Ratio", side = 1, line = 5.4) }
  png(tmp("C"), width = 1500, height = 1425, res = FIG$res, pointsize = PS); par(mar = c(7.5, 4, 3, 1))
  ymax <- max(c(d_te$model, mean(te$RA))) * 1.1
  plot(th, d_te$model, type = "l", col = "#C0392B", lwd = 2.5, ylim = c(-0.05, ymax), xlab = "", ylab = "Net benefit", main = "")
  mtext("Threshold probability", side = 1, line = 2.2); lines(th, d_te$all, col = "grey55", lwd = 1.5); abline(h = 0, lwd = 1.2); add_cb()
  legend("topright", c("Panel CpGs", "Treat all", "Treat none"), col = c("#C0392B", "grey55", "black"), lwd = c(2.5, 1.5, 1.2), bty = "n")
  title(main = "C   Decision curve (internal test)", adj = 0, cex.main = 1.2); dev.off()
  png(tmp("D"), width = 1500, height = 1425, res = FIG$res, pointsize = PS); par(mar = c(7.5, 4, 3, 1))
  plot(th, nhigh, type = "l", col = "#C0392B", lwd = 2.5, ylim = c(0, N), xlab = "", ylab = "Number high risk (per 1000)", main = "")
  mtext("High-risk threshold", side = 1, line = 2.2)
  lines(th, q(bh, .025), col = "#C0392B", lwd = 0.8); lines(th, q(bh, .975), col = "#C0392B", lwd = 0.8)
  lines(th, nevent, col = "#2E86C1", lwd = 2.5, lty = 2); lines(th, q(be, .025), col = "#2E86C1", lwd = 0.8, lty = 3); lines(th, q(be, .975), col = "#2E86C1", lwd = 0.8, lty = 3); add_cb()
  legend("topright", c("Number high risk", "Number high risk with RA", "95% CI (bootstrap)"), col = c("#C0392B", "#2E86C1", "grey40"), lwd = c(2.5, 2.5, 0.8), lty = c(1, 2, 1), bty = "n")
  title(main = "D   Clinical impact (internal test)", adj = 0, cex.main = 1.2); dev.off()
  sc <- function(x) image_read(x)
  comp <- image_append(c(image_append(c(sc(tmp("A")), sc(tmp("B")))), image_append(c(sc(tmp("C")), sc(tmp("D"))))), stack = TRUE)
  image_write(comp, file.path(DIR$fig, sprintf("clinical_utility_%s.png", SEX_LABEL)), density = sprintf("%dx%d", FIG$res, FIG$res))
  file.remove(tmp("A"), tmp("B"), tmp("C"), tmp("D"))
  log(sprintf("%s: AUC train %.3f, internal test %.3f; calibration slope %.2f, Brier %.3f; wrote clinical_utility_%s.png", SEX_LABEL, auc_tr, auc_te, coef(cal_te)[2], brier, SEX_LABEL))
}
one("F", "female", F$split_female_rds); one("M", "male", F$split_male_rds); log("DONE")
