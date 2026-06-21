# Bayesian fNIRS brain-behavior correlation analysis
# Gov24 mobile app usability: prefrontal activation (fNIRS) vs. HCI measures,
# in visually impaired vs. sighted users.

library(readxl)
library(tidyverse)
library(BayesFactor)
library(ggplot2)
library(patchwork)

# ---- Data ----
df_raw <- read_excel("data/survey.xlsx")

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

df_brain <- read_excel("data/brain_features.xlsx") %>%
  rename(fNIRS_NAME = `Subject Name`) %>%
  mutate(Task = str_extract(Type, "[ABC]")) %>%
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
    names_to = "variable", values_to = "value"
  ) %>%
  mutate(
    Task = str_extract(variable, "^[ABC]"),
    Survey_var = str_extract(variable, "(SEC|TOTAL|Usability|Learnability|Positive|Negative|Satisfaction)$")
  ) %>%
  pivot_wider(names_from = Survey_var, values_from = value)

df_total_match <- df_survey_long %>%
  left_join(df_brain, by = c("fNIRS NAME" = "fNIRS_NAME", "Task" = "Task"))

# ---- Settings ----
set.seed(42)

groups <- c("Disabled", "Normal")
tasks <- c("A", "B", "C")
brain_vars <- c("Left_DLPFC", "Right_DLPFC", "Left_FPC", "Right_FPC",
                "Left_VLPFC", "Right_VLPFC", "Left_OFC", "Right_OFC")
survey_vars <- c("SEC", "TOTAL", "Usability", "Learnability",
                 "Positive", "Negative", "Satisfaction")

evidence_label <- function(bf) {
  case_when(bf >= 100 ~ "Decisive", bf >= 30 ~ "Very Strong",
            bf >= 10 ~ "Strong", TRUE ~ "Moderate")
}

# ---- Bayesian correlation: no covariate control ----
res_raw <- list()
for (gp in groups) for (tk in tasks) {
  df_cell <- df_total_match %>% filter(Group == gp, Task == tk)
  if (nrow(df_cell) < 5) next
  for (b_v in brain_vars) for (s_v in survey_vars) {
    dat <- df_cell %>% dplyr::select(all_of(b_v), all_of(s_v)) %>% drop_na()
    if (nrow(dat) <= 5) next
    bf_val <- extractBF(correlationBF(dat[[b_v]], dat[[s_v]]))$bf
    if (bf_val >= 3) {
      r_mean <- mean(posterior(correlationBF(dat[[b_v]], dat[[s_v]]), iterations = 2000)[, "rho"])
      res_raw[[paste(gp, tk, b_v, s_v)]] <- data.frame(
        Group = gp, Task = tk, Brain = b_v, Survey = s_v, N = nrow(dat),
        r = round(r_mean, 3), BF10 = round(bf_val, 2), Evidence = evidence_label(bf_val))
    }
  }
}
Table_raw <- if (length(res_raw)) do.call(rbind, res_raw) %>% arrange(desc(BF10)) else data.frame()
cat("\n== Without covariate control ==\n"); print(Table_raw)

# ---- Bayesian correlation: covariate-controlled (residualized) ----
covs <- c("AGE", "SEX", "Edu", "Smart_Time", "App_Exp", "Phone_OS")
res_ctrl <- list()
for (gp in groups) for (tk in tasks) {
  df_cell <- df_total_match %>% filter(Group == gp, Task == tk)
  if (nrow(df_cell) < 10) next
  for (b_v in brain_vars) for (s_v in survey_vars) {
    dat <- df_cell %>% dplyr::select(all_of(b_v), all_of(s_v), all_of(covs)) %>% drop_na()
    if (nrow(dat) < 10) next
    tryCatch({
      d <- dat %>% mutate(across(c(SEX, Edu, App_Exp, Phone_OS), as.numeric))
      rb <- residuals(lm(as.formula(paste(b_v, "~ AGE + Smart_Time + SEX + Edu + App_Exp + Phone_OS")), d))
      rs <- residuals(lm(as.formula(paste(s_v, "~ AGE + Smart_Time + SEX + Edu + App_Exp + Phone_OS")), d))
      bf_val <- extractBF(correlationBF(rb, rs))$bf
      if (bf_val >= 3) {
        r_mean <- mean(posterior(correlationBF(rb, rs), iterations = 2000)[, "rho"])
        res_ctrl[[paste(gp, tk, b_v, s_v)]] <- data.frame(
          Group = gp, Task = tk, Brain = b_v, Survey = s_v, N = nrow(dat),
          r_controlled = round(r_mean, 3), BF10_controlled = round(bf_val, 2),
          Evidence = evidence_label(bf_val))
      }
    }, error = function(e) {})
  }
}
Table_ctrl <- if (length(res_ctrl)) do.call(rbind, res_ctrl) %>% arrange(desc(BF10_controlled)) else NULL
cat("\n== Covariate-controlled ==\n"); print(Table_ctrl)

# ---- Plot: top covariate-controlled correlations ----
academic_theme <- theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "gray80", fill = NA))

make_resid_plot <- function(row) {
  d <- df_total_match %>%
    filter(Group == row$Group, Task == row$Task) %>%
    dplyr::select(all_of(c(row$Brain, row$Survey)), all_of(covs)) %>%
    drop_na() %>%
    mutate(across(c(SEX, Edu, App_Exp, Phone_OS), as.numeric))
  rx <- residuals(lm(as.formula(paste(row$Brain,  "~ AGE + Smart_Time + SEX + Edu + App_Exp + Phone_OS")), d))
  ry <- residuals(lm(as.formula(paste(row$Survey, "~ AGE + Smart_Time + SEX + Edu + App_Exp + Phone_OS")), d))
  ggplot(data.frame(x = rx, y = ry), aes(x, y)) +
    geom_point(alpha = 0.6, size = 3) +
    geom_smooth(method = "lm") +
    labs(title = paste0(row$Group, " group: Task ", row$Task),
         subtitle = sprintf("%s vs. %s (BF10 = %.2f, %s)",
                            row$Brain, row$Survey, row$BF10_controlled, row$Evidence),
         x = paste(row$Brain, "(residual)"), y = paste(row$Survey, "(residual)")) +
    academic_theme
}

if (!is.null(Table_ctrl) && nrow(Table_ctrl) >= 1) {
  top_rows <- Table_ctrl %>% slice(1:min(2, n()))
  plots <- lapply(seq_len(nrow(top_rows)), function(i) make_resid_plot(top_rows[i, ]))
  final_plot <- wrap_plots(plots, ncol = length(plots))
  print(final_plot)
  ggsave("Figure_Top_Bayesian_Correlations.png", final_plot,
         width = 6 * length(plots), height = 5, dpi = 300)
}
