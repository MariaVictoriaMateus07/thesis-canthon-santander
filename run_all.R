# Runs the analyses of every Results subsection in order, in one R session.
# Requires the data files listed in README.md under data/.
scripts <- sort(list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE))
for (f in scripts) {
  message("Running ", basename(f))
  source(f, echo = FALSE)
}
