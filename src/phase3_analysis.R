# ============================================================
# Phase 3 Analysis: Sampling, Confidence Intervals, and Hypothesis Testing
# NHANES 2021-2023 | Smoking and Elevated Blood Pressure
# ============================================================

# --- 0. تنظیم مسیر و بارگذاری پکیج‌ها ---
setwd("D:/nhanes-smoking-bp")

if (!require("haven")) install.packages("haven")
if (!require("dplyr")) install.packages("dplyr")
if (!require("survey")) install.packages("survey")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("boot")) install.packages("boot")

library(haven)
library(dplyr)
library(survey)
library(ggplot2)
library(boot)

# --- 1. بارگذاری و ادغام داده‌ها ---
cat("--- Loading and Merging Data ---\n")
demo <- read_xpt("raw_data/DEMO_L.xpt")
bpxo <- read_xpt("raw_data/BPXO_L.xpt")
smq  <- read_xpt("raw_data/SMQ_L.xpt")

df <- demo %>%
  left_join(bpxo, by = "SEQN") %>%
  left_join(smq, by = "SEQN") %>%
  mutate(
    sys_mean = rowMeans(select(., BPXOSY1, BPXOSY2, BPXOSY3), na.rm = TRUE),
    dia_mean = rowMeans(select(., BPXODI1, BPXODI2, BPXODI3), na.rm = TRUE),
    BP_HIGH = if_else(sys_mean >= 130 | dia_mean >= 80, 1, 0, missing = NA_real_),
    SMOKER = case_when(
      SMQ040 %in% c(1, 2) ~ 1,
      SMQ040 == 3 ~ 0,
      SMQ020 == 2 ~ 0,
      TRUE ~ NA_real_
    ),
    sex = factor(RIAGENDR, levels = c(1, 2), labels = c("Male", "Female"))
  )

df_final <- df %>%
  filter(RIDAGEYR >= 20, !is.na(WTMEC2YR), WTMEC2YR > 0,
         !is.na(BP_HIGH), !is.na(SMOKER))

cat("Final analytic sample:", nrow(df_final), "\n\n")

# ============================================================
# شروع تحلیل‌های فاز ۳
# ============================================================
cat("========================================\n")
cat("PHASE 3 ANALYSES START HERE\n")
cat("========================================\n\n")

# --- 1. توزیع نمونه‌گیری ---
cat("--- 1. Sampling Distribution ---\n")
cat("Simulating sampling distribution of proportion of High BP (n=100)...\n")
set.seed(123)
props <- replicate(1000, mean(sample(df_final$BP_HIGH, 100, replace = TRUE)))
cat("Mean of simulated proportions:", round(mean(props), 4), "\n")
cat("Standard Error of simulated proportions:", round(sd(props), 4), "\n\n")

# --- 2. برآورد نقطه‌ای و فاصله اطمینان Wald ---
cat("--- 2. Point Estimates and Wald Confidence Intervals ---\n")

# نسبت سیگاری‌ها
p_smoker <- mean(df_final$SMOKER == 1)
n_smoker <- sum(df_final$SMOKER == 1)
se_smoker <- sqrt((p_smoker * (1 - p_smoker)) / n_smoker)
ci_smoker_lower <- p_smoker - 1.96 * se_smoker
ci_smoker_upper <- p_smoker + 1.96 * se_smoker
cat("Proportion of Smokers:", round(p_smoker, 4),
    "| 95% CI: [", round(ci_smoker_lower, 4), ",", round(ci_smoker_upper, 4), "]\n")

# نسبت فشار خون بالا
p_bp <- mean(df_final$BP_HIGH == 1)
n_bp <- sum(df_final$BP_HIGH == 1)
se_bp <- sqrt((p_bp * (1 - p_bp)) / n_bp)
ci_bp_lower <- p_bp - 1.96 * se_bp
ci_bp_upper <- p_bp + 1.96 * se_bp
cat("Proportion of High BP:", round(p_bp, 4),
    "| 95% CI: [", round(ci_bp_lower, 4), ",", round(ci_bp_upper, 4), "]\n\n")

# --- 3. فاصله اطمینان Bootstrap برای تفاوت نسبت‌ها ---
cat("--- 3. Bootstrap Confidence Interval for Difference in Proportions ---\n")

diff_prop <- function(data, indices) {
  d <- data[indices, ]
  p_smoke <- mean(d$BP_HIGH[d$SMOKER == 1] == 1)
  p_nonsmoke <- mean(d$BP_HIGH[d$SMOKER == 0] == 1)
  return(p_smoke - p_nonsmoke)
}

set.seed(123)
boot_results <- boot(data = df_final, statistic = diff_prop, R = 1000)
boot_ci <- boot.ci(boot_results, type = "perc")
cat("Difference in proportions (Smoker - Non-smoker):", round(boot_results$t0, 4), "\n")
cat("95% Bootstrap Percentile CI: [", round(boot_ci$percent[4], 4), ",",
    round(boot_ci$percent[5], 4), "]\n\n")

# --- 4. آزمون فرض دو نسبت ---
cat("--- 4. Hypothesis Testing (Two-Sample Proportion Test) ---\n")
cat("H0: P(High BP | Smoker) = P(High BP | Non-smoker)\n")
cat("H1: P(High BP | Smoker) != P(High BP | Non-smoker)\n\n")

x1 <- sum(df_final$BP_HIGH[df_final$SMOKER == 1] == 1)
n1 <- sum(df_final$SMOKER == 1)
p1 <- x1 / n1

x2 <- sum(df_final$BP_HIGH[df_final$SMOKER == 0] == 1)
n2 <- sum(df_final$SMOKER == 0)
p2 <- x2 / n2

p_pool <- (x1 + x2) / (n1 + n2)
se_diff <- sqrt(p_pool * (1 - p_pool) * (1/n1 + 1/n2))
z_stat <- (p1 - p2) / se_diff
p_value <- 2 * pnorm(-abs(z_stat))

cat("p1 (Smoker):", round(p1, 4), "| n1:", n1, "\n")
cat("p2 (Non-smoker):", round(p2, 4), "| n2:", n2, "\n")
cat("Pooled proportion:", round(p_pool, 4), "\n")
cat("Z-statistic:", round(z_stat, 4), "\n")
cat("P-value:", format.pval(p_value, digits = 4), "\n")
if (p_value < 0.05) {
  cat("Result: Reject H0 at alpha = 0.05.\n")
} else {
  cat("Result: Fail to reject H0 at alpha = 0.05.\n")
}

# --- 5. الزام الف: تحلیل وزن‌دار ---
cat("\n--- 5. Weighted Analysis (Path A Requirement) ---\n")

design <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                    weights = ~WTMEC2YR, data = df_final, nest = TRUE)

# نسبت وزن‌دار فشار خون بالا
w_bp <- svymean(~BP_HIGH, design, na.rm = TRUE)
cat("Weighted P(High BP):", round(coef(w_bp), 4),
    "| SE:", round(SE(w_bp), 4), "\n")
ci_w_bp <- confint(w_bp)
cat("95% CI (weighted): [", round(ci_w_bp[1], 4), ",", round(ci_w_bp[2], 4), "]\n\n")

# نسبت وزن‌دار به تفکیک سیگار
cat("Weighted P(High BP) by smoking status:\n")
w_by <- svyby(~BP_HIGH, ~SMOKER, design, svymean, na.rm = TRUE)
print(w_by)

# آزمون وزن‌دار تفاوت دو نسبت
cat("\nWeighted test for difference in proportions:\n")
w_diff <- svyglm(BP_HIGH ~ SMOKER, design = design, family = quasibinomial())
print(summary(w_diff))

cat("\n========================================\n")
cat("PHASE 3 COMPLETE.\n")
cat("========================================\n")