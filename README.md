# Cognitive Science and HCI of Visually Impaired Users: A Bayesian fNIRS Brain–Behavior Analysis

Analysis code for a study examining the usability of a mobile government service
application (Gov24) in **visually impaired** versus sighted users, integrating
**cognitive-science** measures (prefrontal-cortex activation recorded with fNIRS)
with **human–computer interaction (HCI)** outcomes (usability, learnability,
affect, satisfaction, and task-completion metrics).

## Scripts

| File | Purpose |
|------|---------|
| [`01_bayesian_brain_behavior.R`](01_bayesian_brain_behavior.R) | Bayesian correlation (`BayesFactor::correlationBF`) between prefrontal fNIRS activation (DLPFC, FPC, VLPFC, OFC; left/right) and self-reported HCI measures, with and without covariate control (residualization on age, sex, education, smartphone-use time, app experience, phone OS). Top covariate-controlled correlations are plotted. |
| [`02_survey_demographics_mixed_models.R`](02_survey_demographics_mixed_models.R) | Demographics and group comparison (Table 0), and linear mixed-effects models (`lme4`/`lmerTest`) with covariate effect-size ranking (Table 3). |

## Data

The scripts read two Excel files (survey + fNIRS features) from a `data/` folder.
The raw data are not included here as they contain human-subjects information;
they are available from the authors on reasonable request.

## Requirements

R (>= 4.1) with: `readxl`, `tidyverse`, `BayesFactor`, `ggplot2`, `patchwork`,
`lme4`, `lmerTest`, `emmeans`, `car`.

## License

MIT — see [`LICENSE`](LICENSE).
