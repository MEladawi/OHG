# Some tests give a weight with few null draws, or drop duplicates on purpose, and check
# something unrelated to the warning that follows. They call through this wrapper to keep
# the output of the suite clean.
ohg_enrichment_quiet <- function(...) suppressMessages(suppressWarnings(ohg_enrichment(...)))
