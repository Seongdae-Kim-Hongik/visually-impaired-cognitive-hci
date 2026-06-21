# Cognitive Science and HCI of Visually Impaired Users: A Bayesian fNIRS Brain–Behavior Analysis

Analysis code for a study examining the usability of a mobile government service
application (Gov24) in **visually impaired** versus sighted users, integrating
**cognitive-science** measures (prefrontal-cortex activation recorded with fNIRS)
with **human–computer interaction (HCI)** outcomes (usability, learnability,
affect, satisfaction, and task-completion metrics).

## Overview

The repository contains the two R scripts used for the statistical analysis:

| File | Purpose |
|------|---------|
| [`01_bayesian_brain_behavior.R`](01_bayesian_brain_behavior.R) | Bayesian correlation (`BayesFactor::correlationBF`) between prefrontal fNIRS activation (DLPFC, FPC, VLPFC, OFC; left/right) and self-reported HCI measures, across three tasks (A/B/C) and both groups. Run both without and with covariate control (residualization on AGE, SEX, education, smartphone-use time, app experience, phone OS). Top findings are visualized as covariate-controlled residual scatterplots. |
| [`02_survey_demographics_mixed_models.R`](02_survey_demographics_mixed_models.R) | Demographic characterization and group comparison (Table 0), and linear mixed-effects models (`lme4`/`lmerTest`) with covariate effect-size ranking (Table 3) for the behavioral/HCI metrics. |

## Data

The scripts read two Excel files (survey + fNIRS Brodmann-area features),
expected under `data/` (git-ignored). The raw data are **not** included in this
repository because they contain identifiable human-subjects information. Both
scripts must point to the **same** dataset version. Access to the de-identified
data may be available from the authors on reasonable request, subject to ethics
approval.

## Reproducing the published exclusions (de-identification)

Participant identifiers are kept out of this public repository. The original
analysis excluded one fNIRS subject (data-quality reasons) and applied one
name-spelling correction before merging the survey and fNIRS tables. To
reproduce this exactly, copy `config_local.example.R` to `config_local.R`
(git-ignored) and fill in the identifiers. Leaving it empty keeps all subjects
and applies no renaming, which will change the results relative to the
manuscript — so document the exclusion rationale in the paper.

## Analysis-scope note (important)

The Bayesian script is an **exploratory screen**: it tests up to 336 region ×
measure × task × group correlations and flags those with `BF10 >= 3`. This
threshold is a screening filter, not a confirmatory test. Screened hits —
especially "Moderate" ones (`3 <= BF10 < 10`) — must be read in light of the
large number of comparisons, and apply symmetrically to both groups.

## Requirements

- R (>= 4.1)
- Packages: `readxl`, `tidyverse`, `BayesFactor`, `ggplot2`, `patchwork`,
  `lme4`, `lmerTest`, `emmeans`, `car`

```r
install.packages(c("readxl", "tidyverse", "BayesFactor", "ggplot2",
                   "patchwork", "lme4", "lmerTest", "emmeans", "car"))
```

## Reproducibility

The Bayesian analysis uses `set.seed(42)` before posterior sampling. Adjust the
hard-coded `file_path` / `brain_file` variables to your local data location and
source each script in order.

## Citation

If you use this code, please cite the archived release (see the Zenodo DOI badge
once minted) and the associated publication.

## License

Released under the MIT License — see [`LICENSE`](LICENSE).
