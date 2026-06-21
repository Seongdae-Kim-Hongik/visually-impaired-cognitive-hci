# ==============================================================================
# Survey analysis: demographics (Table 0) and mixed-effects models (Tables 1-3)
# ------------------------------------------------------------------------------
# Mobile government app (Gov24) usability study, visually impaired vs. sighted.
# NOTE: This script must read the SAME dataset version and apply the SAME subject
#       exclusions as 01_bayesian_brain_behavior.R, otherwise group sizes and
#       results will diverge between the two analyses.
# ==============================================================================
library(readxl)
library(tidyverse)
library(lme4)
library(lmerTest)
library(emmeans)
library(car)

# ------------------------------------------------------------------------------
# Site-specific data cleaning (de-identified) - keep consistent with script 01.
#   Define EXCLUDE_FNIRS_IDS in a local, untracked `config_local.R` to reproduce
#   the published exclusions. Empty by default (keeps all subjects).
# ------------------------------------------------------------------------------
EXCLUDE_FNIRS_IDS <- character(0)
if (file.exists("config_local.R")) source("config_local.R")

# 1. Data loading and preprocessing
file_path <- "data/dataset_gov24.xlsx"
df_raw <- read_excel(file_path)

force_numeric <- function(x) {
  case_when(
    str_detect(x, "매우 동의하지 않음") ~ 1,
    str_detect(x, "동의하지 않음") ~ 2,
    str_detect(x, "보통") ~ 3,
    str_detect(x, "동의함") ~ 4,
    str_detect(x, "매우 동의함") ~ 5,
    TRUE ~ as.numeric(as.character(gsub("[^0-9.]", "", x)))
  )
}

df_final <- df_raw %>%
  filter(Group %in% c("장애인", "비장애인")) %>%
  filter(!(`fNIRS NAME` %in% EXCLUDE_FNIRS_IDS)) %>%
  mutate(
    Group = factor(Group, levels = c("비장애인", "장애인"), labels = c("Normal", "Disabled")),
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    Edu_1 = factor(Edu_1, levels = c(1, 2), labels = c("High School or Below", "Univ. Enrolled or Above")),
    Smart = factor(Smart, levels = 1:6, labels = c("Level 1", "Level 2", "Level 3", "Level 4", "Level 5", "Level 6")),
    App = factor(App, levels = c(1, 2), labels = c("Yes", "No")),
    Phone_Model = factor(`휴대폰 기종`, levels = c("G", "I"), labels = c("Android", "iOS")),
    AGE = as.numeric(AGE),
    ID = factor(`fNIRS NAME`)
  ) %>%
  mutate(across(matches("^[A-C]_(SEC|TOTAL|Usability|Learnability|Positive|Negative|11)"), force_numeric)) %>%
  mutate(A_Success = ifelse(`A과제 성공여부` == "O", 1, 0),
         B_Success = ifelse(`B과제 성공여부` == "O", 1, 0),
         C_Success = ifelse(`C과제 성공여부` == "O", 1, 0))

# Group sizes derived from the data (not hard-coded)
n_normal   <- sum(df_final$Group == "Normal")
n_disabled <- sum(df_final$Group == "Disabled")

metrics_list <- list("SEC"="Completion time", "TOTAL"="Overall score", "Usability"="Usability", "Negative"="Negative affect", "11"="Q11")
target_covs <- c("AGE", "SEX", "Edu_1", "Smart", "App", "Phone_Model")

# ------------------------------------------------------------------------------
# [TABLE 0] Demographic characteristics and group comparison
# ------------------------------------------------------------------------------
cat("\n\n========================================================================================\n")
cat("### [TABLE 0] Demographic Characteristics & Group Comparison ###\n")
cat("========================================================================================\n")
cat(sprintf("%-20s | %-25s | %-18s | %-18s | %-10s\n", "Variable", "Levels",
            sprintf("Normal (N=%d)", n_normal), sprintf("Disabled (N=%d)", n_disabled), "p-value"))
cat(paste0(rep("-", 100), collapse = ""), "\n")

# Age (t-test)
a_s <- df_final %>% group_by(Group) %>% summarise(m=mean(AGE, na.rm=T), s=sd(AGE, na.rm=T))
t_p <- t.test(AGE ~ Group, data=df_final)$p.value
cat(sprintf("%-20s | %-25s | %-6.2f +- %-7.2f | %-6.2f +- %-7.2f | %-10.3f\n",
            "Age (years)", "Mean +- SD", a_s$m[1], a_s$s[1], a_s$m[2], a_s$s[2], t_p))
cat(paste0(rep("-", 100), collapse = ""), "\n")

# Categorical variables
cat_names <- list(SEX="Gender", Edu_1="Education Level", Smart="Smartphone use time", App="Gov24 App Exp.", Phone_Model="Phone OS")

for (v in names(cat_names)) {
  tbl <- table(df_final[[v]], df_final$Group, useNA = "no")
  # Monte Carlo p-value (chi-square approximation is unreliable with sparse cells)
  p_val <- tryCatch(chisq.test(tbl, simulate.p.value = TRUE)$p.value, error = function(e) NA)

  lvls <- rownames(tbl)
  for (i in 1:length(lvls)) {
    n1 <- tbl[i,1]; p1 <- if (n_normal > 0) (n1/n_normal)*100 else NA
    n2 <- tbl[i,2]; p2 <- if (n_disabled > 0) (n2/n_disabled)*100 else NA

    cat(sprintf("%-20s | %-25s | %2d (%5.1f%%)      | %2d (%5.1f%%)      | %-10s\n",
                if(i==1) cat_names[[v]] else "",
                lvls[i], n1, p1, n2, p2,
                if(i==1) sprintf("%.3f", p_val) else ""))
  }
  cat(paste0(rep("-", 100), collapse = ""), "\n")
}

# ------------------------------------------------------------------------------
# [TABLE 1, 2] omitted here (unchanged from the working analysis)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# [TABLE 3] Covariate influence, ranked by effect size
#   Eta2 reported here is a partial-eta2-style index derived from the type-III
#   F test of each covariate in the linear mixed model: eta2 = F*df1 / (F*df1+df2).
# ------------------------------------------------------------------------------
cat("\n\n### [TABLE 3] Covariate Influence (Ranked by Effect Size) ###\n")
cat(sprintf("%-12s | %-4s | %-12s | %-18s | %-10s | %-8s\n", "Metric", "Rank", "Covariate", "F(df1,df2)", "p", "Eta2"))
cat(paste0(rep("-", 90), collapse = ""), "\n")

for (m in names(metrics_list)) {
  cols <- paste0(c("A_", "B_", "C_"), m)
  df_l <- df_final %>% select(ID, Group, all_of(target_covs), all_of(cols)) %>%
    pivot_longer(cols=all_of(cols), names_to="Task", values_to="Score") %>% filter(!is.na(Score))
  lmm_m <- lmer(Score ~ AGE + SEX + Edu_1 + Smart + App + Phone_Model + Group * Task + (1 | ID), data=df_l)
  a_m <- as.data.frame(anova(lmm_m))
  f_c <- grep("F.val|F val", colnames(a_m), value=T)[1]; p_c <- grep("Pr", colnames(a_m), value=T)[1]

  cov_results <- list()
  for (cv in target_covs) {
    f_v <- a_m[cv, f_c]; p_m <- a_m[cv, p_c]; d1 <- a_m[cv, "NumDF"]; d2 <- a_m[cv, "DenDF"]
    e2 <- (f_v * d1) / (f_v * d1 + d2)
    cov_results[[cv]] <- list(f=f_v, p=p_m, d1=d1, d2=d2, e2=e2)
  }

  sorted_indices <- order(sapply(cov_results, function(x) x$e2), decreasing = TRUE)
  sorted_names <- names(cov_results)[sorted_indices]

  for (i in 1:length(sorted_names)) {
    cv_n <- sorted_names[i]; r <- cov_results[[cv_n]]
    cat(sprintf("%-12s | %-4d | %-12s | %-18s | %-10.3f | %-8.4f\n",
                if(i==1) m else "", i, cv_n, sprintf("%.2f(%d,%.1f)", r$f, r$d1, r$d2), r$p, r$e2))
  }
  cat(paste0(rep("-", 90), collapse = ""), "\n")
}
