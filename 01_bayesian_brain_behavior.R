# ==============================================================================
# Bayesian fNIRS brain-behavior correlation analysis
# ------------------------------------------------------------------------------
# Mobile government app (Gov24) usability study: prefrontal-cortex activation
# (fNIRS) vs. self-reported HCI measures, in visually impaired vs. sighted users.
#
# ANALYSIS SCOPE / INTERPRETATION NOTE
#   This is an EXPLORATORY screen. For each group, the script tests every
#   combination of 8 prefrontal regions x 7 survey measures x 3 tasks
#   (= up to 336 correlations across both groups). A Bayes factor of BF10 >= 3
#   is used only as a *screening* threshold to flag candidate associations.
#   Because many comparisons are run, screened hits — especially "Moderate"
#   ones (3 <= BF10 < 10) — are NOT confirmatory and must be interpreted with
#   the full number of comparisons in mind. The script reports results for both
#   groups symmetrically; it does not pre-select a group or a measure.
# ==============================================================================

# Required libraries
library(readxl)
library(tidyverse)
library(BayesFactor)
library(ggplot2)
library(patchwork)

# ------------------------------------------------------------------------------
# Site-specific data cleaning (de-identified)
#   Participant identifiers are NOT stored in this public repository. The
#   original analysis applied two data-cleaning steps before the join:
#     (a) excluded one fNIRS subject for data-quality reasons, and
#     (b) corrected one name-spelling mismatch so the survey/fNIRS keys aligned.
#   To reproduce exactly, place a local, untracked file `config_local.R` next to
#   this script defining:
#     EXCLUDE_FNIRS_IDS <- c("<id>")                 # subject(s) to drop
#     NAME_FIXES        <- c("<as in fNIRS>" = "<as in survey>")
#   Leaving these empty keeps ALL subjects and applies no renaming, which will
#   change the results relative to the published analysis. Document the
#   exclusion rationale in the manuscript.
# ------------------------------------------------------------------------------
EXCLUDE_FNIRS_IDS <- character(0)
NAME_FIXES        <- character(0)
if (file.exists("config_local.R")) source("config_local.R")

# ==============================================================================
# 1-3. Data loading
# ==============================================================================
# NOTE: scripts 01 and 02 must read the SAME dataset version. Set the path here.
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

df_survey <- df_raw %>%
  filter(Group %in% c("장애인", "비장애인")) %>%
  filter(!(`fNIRS NAME` %in% EXCLUDE_FNIRS_IDS)) %>%
  mutate(
    Group = factor(Group, levels = c("비장애인", "장애인"),
                   labels = c("Normal", "Disabled")),
    SEX = factor(SEX),
    Edu = factor(Edu_1),
    Smart_Time = as.numeric(Smart),
    App_Exp = factor(App),
    Phone_OS = factor(`휴대폰 기종`),
    AGE = as.numeric(AGE)
  ) %>%
  mutate(across(matches("^[A-C]_(SEC|TOTAL|Usability|Learnability|Positive|Negative|11)"),
                force_numeric)) %>%
  rename(A_Satisfaction = A_11, B_Satisfaction = B_11, C_Satisfaction = C_11)

brain_file <- "data/brain_features_brodmann.xlsx"

df_brain <- read_excel(brain_file) %>%
  rename(fNIRS_NAME = `Subject Name`) %>%
  mutate(
    fNIRS_NAME = recode(fNIRS_NAME, !!!NAME_FIXES),
    Task = str_extract(Type, "[ABC]")
  ) %>%
  group_by(fNIRS_NAME, Task) %>%
  slice(1) %>%
  ungroup() %>%
  dplyr::select(fNIRS_NAME, Task,
                `Left DLPFC`, `Right DLPFC`, `Left FPC`, `Right FPC`,
                `Left VLPFC`, `Right VLPFC`, `Left OFC`, `Right OFC`) %>%
  rename_with(~str_replace_all(., " ", "_"), .cols = -c(fNIRS_NAME, Task))

df_survey_long <- df_survey %>%
  pivot_longer(
    cols = matches("^[ABC]_(SEC|TOTAL|Usability|Learnability|Positive|Negative|Satisfaction)$"),
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(
    Task = str_extract(variable, "^[ABC]"),
    Survey_var = str_extract(variable, "(SEC|TOTAL|Usability|Learnability|Positive|Negative|Satisfaction)$")
  ) %>%
  pivot_wider(
    names_from = Survey_var,
    values_from = value
  )

df_total_match <- df_survey_long %>%
  left_join(df_brain, by = c("fNIRS NAME" = "fNIRS_NAME", "Task" = "Task"))

cat("Integrated dataset:", nrow(df_total_match), "rows\n")
cat("Disabled:", sum(df_total_match$Group == "Disabled"), "rows\n")
cat("Normal:", sum(df_total_match$Group == "Normal"), "rows\n\n")

# ==============================================================================
# 4. Bayesian correlation - no covariate control
# ==============================================================================
set.seed(42)

groups <- c("Disabled", "Normal")
tasks <- c("A", "B", "C")
brain_vars <- c("Left_DLPFC", "Right_DLPFC", "Left_FPC", "Right_FPC",
                "Left_VLPFC", "Right_VLPFC", "Left_OFC", "Right_OFC")
survey_vars <- c("SEC", "TOTAL", "Usability", "Learnability",
                 "Positive", "Negative", "Satisfaction")

final_results_raw <- list()
n_tests_raw <- 0   # track total comparisons run, for multiplicity-aware reading

cat("===== [Stage 1] Analysis without covariate control =====\n\n")

for (gp in groups) {
  for (tk in tasks) {
    df_cell <- df_total_match %>% filter(Group == gp, Task == tk)
    if(nrow(df_cell) < 5) next

    for (b_v in brain_vars) {
      for (s_v in survey_vars) {
        dat <- df_cell %>%
          dplyr::select(all_of(b_v), all_of(s_v)) %>%
          drop_na()

        if(nrow(dat) > 5) {
          n_tests_raw <- n_tests_raw + 1
          bf_corr <- correlationBF(dat[[b_v]], dat[[s_v]])
          bf_val <- extractBF(bf_corr)$bf

          if(bf_val >= 3) {
            post_samples <- posterior(bf_corr, iterations = 2000)
            r_mean <- mean(post_samples[, "rho"])

            final_results_raw[[paste(gp, tk, b_v, s_v)]] <- data.frame(
              Group = gp, Task = tk, Brain = b_v, Survey = s_v,
              N = nrow(dat),
              r = round(r_mean, 3), BF10 = round(bf_val, 2),
              Evidence = case_when(
                bf_val >= 100 ~ "Decisive",
                bf_val >= 30 ~ "Very Strong",
                bf_val >= 10 ~ "Strong",
                TRUE ~ "Moderate"
              )
            )

            cat(sprintf("[hit] %s-%s: %s x %s (N=%d, r=%.3f, BF=%.2f)\n",
                        gp, tk, b_v, s_v, nrow(dat), r_mean, bf_val))
          }
        }
      }
    }
  }
}

if(length(final_results_raw) > 0) {
  Table_X_raw <- do.call(rbind, final_results_raw) %>% arrange(desc(BF10))

  cat("\n===== Table X (no covariate control) =====\n")
  print(Table_X_raw)
  cat(sprintf("\n%d hits (BF10 >= 3) out of %d comparisons run.\n\n",
              nrow(Table_X_raw), n_tests_raw))
} else {
  cat(sprintf("\nNo hit (BF10 >= 3) out of %d comparisons run.\n\n", n_tests_raw))
  Table_X_raw <- data.frame()
}

# ==============================================================================
# 5. Bayesian correlation - with covariate control
# ==============================================================================
cat("\n===== [Stage 2] Covariate-controlled analysis (6 variables) =====\n")
cat("Control variables: AGE, SEX, Edu, Smart_Time, App_Exp, Phone_OS\n\n")

final_results_controlled <- list()
n_tests_controlled <- 0

for (gp in groups) {
  for (tk in tasks) {
    df_cell <- df_total_match %>% filter(Group == gp, Task == tk)
    if(nrow(df_cell) < 10) next

    for (b_v in brain_vars) {
      for (s_v in survey_vars) {
        dat <- df_cell %>%
          dplyr::select(all_of(b_v), all_of(s_v),
                       AGE, SEX, Edu, Smart_Time, App_Exp, Phone_OS) %>%
          drop_na()

        if(nrow(dat) < 10) next

        tryCatch({
          covariates_numeric <- dat %>%
            mutate(
              SEX_num = as.numeric(SEX),
              Edu_num = as.numeric(Edu),
              App_Exp_num = as.numeric(App_Exp),
              Phone_OS_num = as.numeric(Phone_OS)
            ) %>%
            dplyr::select(AGE, Smart_Time, SEX_num, Edu_num,
                         App_Exp_num, Phone_OS_num)

          formula_brain <- as.formula(paste(b_v, "~ AGE + Smart_Time + SEX_num + Edu_num + App_Exp_num + Phone_OS_num"))
          model_brain <- lm(formula_brain, data = cbind(dat[b_v], covariates_numeric))
          resid_brain <- residuals(model_brain)

          formula_survey <- as.formula(paste(s_v, "~ AGE + Smart_Time + SEX_num + Edu_num + App_Exp_num + Phone_OS_num"))
          model_survey <- lm(formula_survey, data = cbind(dat[s_v], covariates_numeric))
          resid_survey <- residuals(model_survey)

          n_tests_controlled <<- n_tests_controlled + 1
          bf_corr <- correlationBF(resid_brain, resid_survey)
          bf_val <- extractBF(bf_corr)$bf

          if(bf_val >= 3) {
            post_samples <- posterior(bf_corr, iterations = 2000)
            r_mean <- mean(post_samples[, "rho"])

            final_results_controlled[[paste(gp, tk, b_v, s_v)]] <<- data.frame(
              Group = gp, Task = tk, Brain = b_v, Survey = s_v,
              N = nrow(dat),
              r_controlled = round(r_mean, 3),
              BF10_controlled = round(bf_val, 2),
              Evidence = case_when(
                bf_val >= 100 ~ "Decisive",
                bf_val >= 30 ~ "Very Strong",
                bf_val >= 10 ~ "Strong",
                TRUE ~ "Moderate"
              )
            )

            cat(sprintf("[hit] %s-%s: %s x %s (N=%d, r=%.3f, BF=%.2f)\n",
                        gp, tk, b_v, s_v, nrow(dat), r_mean, bf_val))
          }
        }, error = function(e) {})
      }
    }
  }
}

if(length(final_results_controlled) > 0) {
  Table_X_controlled <- do.call(rbind, final_results_controlled) %>%
    arrange(desc(BF10_controlled))

  cat("\n===== Table X (covariate-controlled) =====\n")
  print(Table_X_controlled)
  cat(sprintf("\n%d hits (BF10 >= 3) out of %d comparisons run.\n\n",
              nrow(Table_X_controlled), n_tests_controlled))
} else {
  cat(sprintf("\nNo hit (BF10 >= 3) out of %d comparisons run.\n\n", n_tests_controlled))
  Table_X_controlled <- NULL
}

# ==============================================================================
# 6. Comparison (factual counts only)
# ==============================================================================
cat("\n===== Comparison =====\n")
cat("Hits without covariate control:", nrow(Table_X_raw), "\n")

if(!is.null(Table_X_controlled) && nrow(Table_X_controlled) > 0) {
  cat("Hits with covariate control:", nrow(Table_X_controlled), "\n\n")

  if(nrow(Table_X_raw) > 0) {
    raw_keys <- paste(Table_X_raw$Group, Table_X_raw$Task,
                      Table_X_raw$Brain, Table_X_raw$Survey)
    controlled_keys <- paste(Table_X_controlled$Group, Table_X_controlled$Task,
                            Table_X_controlled$Brain, Table_X_controlled$Survey)
    common <- intersect(raw_keys, controlled_keys)

    cat("-> Hits present in both (robust to covariate control):", length(common), "\n")
    if(length(common) > 0) cat("  ", common, "\n")
    cat("-> Only before control:", length(setdiff(raw_keys, controlled_keys)), "\n")
    cat("-> Only after control:", length(setdiff(controlled_keys, raw_keys)), "\n")
  }
} else {
  cat("Hits with covariate control: 0\n")
}

# ==============================================================================
# 7. Visualization - top covariate-controlled hits (data-driven, not hand-picked)
# ==============================================================================
academic_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA)
  )

# Build a covariate-controlled residual scatterplot for one results-table row.
make_resid_plot <- function(row) {
  d <- df_total_match %>%
    filter(Group == row$Group, Task == row$Task) %>%
    dplyr::select(all_of(c(row$Brain, row$Survey)),
                  AGE, SEX, Edu, Smart_Time, App_Exp, Phone_OS) %>%
    drop_na() %>%
    mutate(across(c(SEX, Edu, App_Exp, Phone_OS), as.numeric))

  fx <- as.formula(paste(row$Brain,  "~ AGE + Smart_Time + SEX + Edu + App_Exp + Phone_OS"))
  fy <- as.formula(paste(row$Survey, "~ AGE + Smart_Time + SEX + Edu + App_Exp + Phone_OS"))
  rx <- residuals(lm(fx, data = d))
  ry <- residuals(lm(fy, data = d))

  ggplot(data.frame(x = rx, y = ry), aes(x = x, y = y)) +
    geom_point(alpha = 0.6, size = 3) +
    geom_smooth(method = "lm") +
    labs(title = paste0(row$Group, " group: Task ", row$Task),
         subtitle = sprintf("%s vs. %s (BF10 = %.2f, %s)",
                            row$Brain, row$Survey, row$BF10_controlled, row$Evidence),
         x = paste(row$Brain, "(residual)"),
         y = paste(row$Survey, "(residual)")) +
    academic_theme
}

if(!is.null(Table_X_controlled) && nrow(Table_X_controlled) >= 1) {
  top_rows <- Table_X_controlled %>% slice(1:min(2, n()))
  plots <- lapply(seq_len(nrow(top_rows)), function(i) make_resid_plot(top_rows[i, ]))
  final_plot <- wrap_plots(plots, ncol = length(plots))
  print(final_plot)
  ggsave("Figure_Top_Bayesian_Correlations.png", final_plot,
         width = 6 * length(plots), height = 5, dpi = 300)
  cat("\nPlot saved: Figure_Top_Bayesian_Correlations.png\n")
  cat("NOTE: highlighting the highest-BF hits is descriptive; it does not imply",
      "these survive correction for the number of comparisons.\n")
} else {
  cat("\nNo covariate-controlled hit to plot.\n")
}

# ==============================================================================
# 8. Summary (counts only)
# ==============================================================================
cat("\n\n===== Summary =====\n")
cat("Subjects (rows / 7 tasks-per-subject):\n")
cat("  Disabled ~", sum(df_total_match$Group == "Disabled") / 7, "\n")
cat("  Normal   ~", sum(df_total_match$Group == "Normal") / 7, "\n")
cat("Hits before covariate control:", nrow(Table_X_raw),
    "/", n_tests_raw, "comparisons\n")
if(!is.null(Table_X_controlled)) {
  cat("Hits after covariate control:", nrow(Table_X_controlled),
      "/", n_tests_controlled, "comparisons\n")
}
cat("Done.\n")
