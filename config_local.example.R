# Local, site-specific configuration. Copy to `config_local.R` (which is
# git-ignored) and fill in real participant identifiers. This keeps personally
# identifiable information OUT of the public repository while allowing exact
# reproduction of the published analysis.

# Subject(s) excluded from the analysis, by fNIRS name/ID, with a documented
# reason in the manuscript (e.g. fNIRS signal-quality failure).
EXCLUDE_FNIRS_IDS <- c(
  # "<subject id>"
)

# Spelling corrections so the survey and fNIRS join keys align
# (named vector: c("name as in fNIRS file" = "name as in survey file")).
NAME_FIXES <- c(
  # "<as in fNIRS>" = "<as in survey>"
)
