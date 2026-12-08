# 方向F 第二层：谁被称重（MIMIC-IV 与 eICU）
#
# Part A  患者日层面混合效应 logistic 模型
#         结局：当日是否记录每日体重；敏感性结局：当日为"新测值"（与上一次记录不同）
#         随机截距：患者（MIMIC）；医院 + 患者（eICU，嵌套）
#         报告：固定效应 OR（Wald 95% CI）、随机效应方差、中位比值比（MOR）、潜变量尺度 ICC
# Part B  患者层面：第 1–6 天称重密度（无 / 稀疏 / 密集）的基线特征与 28 天死亡（粗率与校正 OR）
#
# 输出标签用英文，避免 Windows 控制台编码问题。

suppressPackageStartupMessages(library(lme4))
args <- commandArgs(trailingOnly = TRUE)
dir_res <- if (length(args)) args[1] else "results"
set.seed(20261109)

mor <- function(v) exp(sqrt(2 * v) * qnorm(0.75))

or_table <- function(fit, db, outcome) {
  b <- fixef(fit)
  se <- sqrt(diag(as.matrix(vcov(fit))))
  data.frame(db = db, outcome = outcome, term = names(b), OR = exp(b),
             lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), row.names = NULL)
}

re_table <- function(fit, db, outcome) {
  vc <- as.data.frame(VarCorr(fit))
  tot <- sum(vc$vcov) + pi^2 / 3
  data.frame(db = db, outcome = outcome, group = vc$grp, variance = vc$vcov,
             MOR = mor(vc$vcov), ICC_latent = vc$vcov / tot)
}

prep_common <- function(d) {
  d$day_cat <- factor(cut(d$icu_day, c(-1, 0, 1, 2, 6, 13), labels = c("d0", "d1", "d2", "d3-6", "d7-13")),
                      levels = c("d1", "d0", "d2", "d3-6", "d7-13"))
  for (v in c("weighed", "weighed_new", "vent", "vaso", "crrt", "loop_diuretic", "surgical", "death_28d"))
    d[[v]] <- as.integer(d[[v]] %in% c("t", "true", "TRUE", TRUE, 1))
  d$age10 <- d$age / 10
  d$bmi_cat <- factor(ifelse(is.na(d$bmi), "missing", ifelse(d$bmi < 18.5, "<18.5", ifelse(d$bmi < 30, "18.5-30", ">=30"))),
                      levels = c("18.5-30", "<18.5", ">=30", "missing"))
  d
}

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
ors <- list(); res <- list()

# ------------------------------------------------------------------ MIMIC
m <- read.csv(file.path(dir_res, "mimic_pt_day.csv"))
m <- prep_common(m)
m$male <- as.integer(m$gender == "M")
m$sepsis <- as.integer(m$sepsis3 %in% c("t", "true", "TRUE"))
m$sofa_day <- ifelse(is.na(m$sofa_day), m$sofa_d1, m$sofa_day)
m$sofa_day[is.na(m$sofa_day)] <- median(m$sofa_day, na.rm = TRUE)
m$sofa2 <- m$sofa_day / 2
m$charlson[is.na(m$charlson)] <- median(m$charlson, na.rm = TRUE)
top <- names(sort(table(m$first_careunit), decreasing = TRUE))[1:7]
m$unit <- factor(ifelse(m$first_careunit %in% top, m$first_careunit, "Other"))
m$unit <- relevel(m$unit, ref = "Cardiac Vascular Intensive Care Unit (CVICU)")
cat(sprintf("MIMIC patient-days: %d, patients: %d, weighed %.1f%%, new value %.1f%%\n",
            nrow(m), length(unique(m$stay_id)), 100 * mean(m$weighed), 100 * mean(m$weighed_new)))

fm <- ~ day_cat + vent + vaso + crrt + loop_diuretic + sofa2 + age10 + male + bmi_cat + surgical + sepsis + charlson + unit
for (y in c("weighed", "weighed_new")) {
  f <- update(fm, as.formula(paste(y, "~ . + (1 | stay_id)")))
  t0 <- Sys.time()
  fit <- glmer(f, data = m, family = binomial, nAGQ = 0, control = ctrl)
  cat(sprintf("MIMIC %s fitted in %.1f min\n", y, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  ors[[length(ors) + 1]] <- or_table(fit, "MIMIC-IV", y)
  res[[length(res) + 1]] <- re_table(fit, "MIMIC-IV", y)
}

# ------------------------------------------------------------------ eICU
e <- read.csv(file.path(dir_res, "eicu_pt_day.csv"))
e <- prep_common(e)
e$male <- as.integer(e$gender == "Male")
e$sepsis <- as.integer(e$sepsis %in% c("t", "true", "TRUE"))
e$complete_hosp <- as.integer(e$complete_hosp %in% c("t", "true", "TRUE"))
e$apache_miss <- as.integer(is.na(e$apache))
e$apache[is.na(e$apache)] <- median(e$apache, na.rm = TRUE)
e$apache10 <- e$apache / 10
e$age[is.na(e$age)] <- median(e$age, na.rm = TRUE)
e$age10 <- e$age / 10
topu <- names(sort(table(e$unittype), decreasing = TRUE))[1:6]
e$unit <- factor(ifelse(e$unittype %in% topu, e$unittype, "Other"))
e$unit <- relevel(e$unit, ref = "Med-Surg ICU")
hosp_any <- tapply(e$weighed, e$hospitalid, max)
cat(sprintf("eICU patient-days: %d, patients: %d, hospitals: %d (%d never chart a weight), weighed %.1f%%\n",
            nrow(e), length(unique(e$patientunitstayid)), length(hosp_any), sum(hosp_any == 0), 100 * mean(e$weighed)))
e_w <- e[e$hospitalid %in% names(hosp_any)[hosp_any == 1], ]   # 只纳入至少有过称重记录的医院

fe <- ~ day_cat + vent + vaso + crrt + loop_diuretic + apache10 + apache_miss + age10 + male + bmi_cat + surgical + sepsis + unit
for (y in c("weighed", "weighed_new")) {
  f <- update(fe, as.formula(paste(y, "~ . + (1 | hospitalid) + (1 | hospitalid:patientunitstayid)")))
  t0 <- Sys.time()
  fit <- glmer(f, data = e_w, family = binomial, nAGQ = 0, control = ctrl)
  cat(sprintf("eICU %s fitted in %.1f min\n", y, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  ors[[length(ors) + 1]] <- or_table(fit, "eICU", y)
  res[[length(res) + 1]] <- re_table(fit, "eICU", y)
  if (y == "weighed") {
    # 医院层面称重率（随机截距 + 固定效应在平均协变量下的预测），用于描述医院间差异
    re_h <- ranef(fit)$hospitalid[, 1]
    p_h <- plogis(fixef(fit)[1] + re_h)
    cat(sprintf("eICU hospital-level predicted weighing probability (reference profile): median %.2f, IQR %.2f-%.2f, range %.2f-%.2f\n",
                median(p_h), quantile(p_h, .25), quantile(p_h, .75), min(p_h), max(p_h)))
  }
}

ors <- do.call(rbind, ors); res <- do.call(rbind, res)
write.csv(ors, file.path(dir_res, "layer2_weighing_or.csv"), row.names = FALSE)
write.csv(res, file.path(dir_res, "layer2_random_effects.csv"), row.names = FALSE)
cat("\n== Fixed effects (outcome = weighed) ==\n")
print(format(ors[ors$outcome == "weighed" & ors$term != "(Intercept)", ], digits = 3), row.names = FALSE)
cat("\n== Random effects ==\n")
print(format(res, digits = 3), row.names = FALSE)

# ------------------------------------------------------------------ Part B：称重密度与结局
# 人群：ICU 第 1–6 天中至少有 3 天在 ICU 的患者；按这些天的称重比例分组
#   dense ≥ 2/3；sparse > 0 且 < 2/3；none = 0
density_table <- function(d, id, db, sev, adj_terms, hosp_fe = FALSE) {
  d1 <- d[d$icu_day >= 1 & d$icu_day <= 6, ]
  key <- d1[[id]]
  agg <- function(v, f) tapply(v, key, f)
  pt <- data.frame(id = names(agg(d1$weighed, length)),
                   n_days = as.vector(agg(d1$weighed, length)), frac = as.vector(agg(d1$weighed, mean)),
                   vent = as.vector(agg(d1$vent, max)), vaso = as.vector(agg(d1$vaso, max)),
                   crrt = as.vector(agg(d1$crrt, max)), loop = as.vector(agg(d1$loop_diuretic, max)),
                   sev = as.vector(agg(d1[[sev]], function(x) x[1])), age = as.vector(agg(d1$age, function(x) x[1])),
                   male = as.vector(agg(d1$male, function(x) x[1])), surgical = as.vector(agg(d1$surgical, function(x) x[1])),
                   sepsis = as.vector(agg(d1$sepsis, function(x) x[1])), death = as.vector(agg(d1$death_28d, function(x) x[1])),
                   unit = as.vector(agg(as.character(d1$unit), function(x) x[1])),
                   hosp = if ("hospitalid" %in% names(d1)) as.vector(agg(d1$hospitalid, function(x) x[1])) else NA)
  pt <- pt[pt$n_days >= 3, ]
  pt$group <- factor(ifelse(pt$frac == 0, "none", ifelse(pt$frac < 2 / 3, "sparse", "dense")),
                     levels = c("dense", "sparse", "none"))
  vars <- c("age", "male", "sev", "vent", "vaso", "crrt", "loop", "surgical", "sepsis", "death")
  desc <- do.call(rbind, lapply(split(pt, pt$group), function(x)
    data.frame(n = nrow(x), t(sapply(vars, function(v) mean(x[[v]], na.rm = TRUE))))))
  desc <- cbind(db = db, group = rownames(desc), desc)
  f <- paste("death ~ group +", adj_terms, if (hosp_fe) "+ factor(hosp)" else "")
  fit <- glm(as.formula(f), data = pt, family = binomial)
  co <- summary(fit)$coefficients
  k <- grepl("^group", rownames(co))
  adj <- data.frame(db = db, term = rownames(co)[k], OR = exp(co[k, 1]),
                    lo = exp(co[k, 1] - 1.96 * co[k, 2]), hi = exp(co[k, 1] + 1.96 * co[k, 2]))
  crude <- glm(death ~ group, data = pt, family = binomial)
  cc <- summary(crude)$coefficients
  kc <- grepl("^group", rownames(cc))
  adj$crude_OR <- exp(cc[kc, 1])
  list(desc = desc, adj = adj)
}

m$sofa_d1_fill <- ifelse(is.na(m$sofa_d1), median(m$sofa_d1, na.rm = TRUE), m$sofa_d1)
adj_terms <- "age + male + sev + vent + vaso + crrt + loop + surgical + sepsis + unit"
bm <- density_table(m, "stay_id", "MIMIC-IV", "sofa_d1_fill", adj_terms)
be <- density_table(e_w, "patientunitstayid", "eICU", "apache", adj_terms, hosp_fe = TRUE)
desc <- rbind(bm$desc, be$desc); adj <- rbind(bm$adj, be$adj)
write.csv(desc, file.path(dir_res, "layer2_density_baseline.csv"), row.names = FALSE)
write.csv(adj, file.path(dir_res, "layer2_density_mortality.csv"), row.names = FALSE)
cat("\n== Weighing density (days 1-6): baseline means / proportions ==\n")
print(format(desc, digits = 3), row.names = FALSE)
cat("\n== 28-day mortality by weighing density (ref = dense) ==\n")
print(format(adj, digits = 3), row.names = FALSE)
