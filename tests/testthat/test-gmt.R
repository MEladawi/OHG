test_that("read_gmt parses name, description, and genes; drops blanks", {
  gmt <- tempfile(fileext = ".gmt")
  writeLines(c(
    "SET_A\tdescription A\tg1\tg2\tg3",
    "SET_B\thttp://example.org\tg2\tg4"
  ), gmt)

  res <- read_gmt(gmt)

  expect_type(res, "list")
  expect_named(res, c("SET_A", "SET_B"))
  expect_identical(res$SET_A, c("g1", "g2", "g3"))
  expect_identical(res$SET_B, c("g2", "g4"))
  expect_identical(attr(res, "descriptions")[["SET_A"]], "description A")
})

test_that("read_gmt tolerates trailing empty fields and blank lines", {
  gmt <- tempfile(fileext = ".gmt")
  writeLines(c("SET_A\tdesc\tg1\tg2\t\t", "", "SET_B\tdesc\tg3"), gmt)
  res <- read_gmt(gmt)
  expect_identical(res$SET_A, c("g1", "g2"))
  expect_named(res, c("SET_A", "SET_B"))
})

test_that("coerce_gene_sets unifies list, .gmt path, and GeneSetCollection", {
  lst <- list(SET_A = c("g1", "g2", "g3"), SET_B = c("g2", "g4"))
  expect_identical(coerce_gene_sets(lst), lapply(lst, unique))

  gmt <- tempfile(fileext = ".gmt")
  writeLines(c("SET_A\tdesc\tg1\tg2\tg3", "SET_B\tdesc\tg2\tg4"), gmt)
  from_path <- coerce_gene_sets(gmt)
  expect_identical(unname(from_path[["SET_A"]]), c("g1", "g2", "g3"))

  skip_if_not_installed("GSEABase")
  gs_a <- GSEABase::GeneSet(c("g1", "g2", "g3"), setName = "SET_A")
  gs_b <- GSEABase::GeneSet(c("g2", "g4"), setName = "SET_B")
  gsc <- GSEABase::GeneSetCollection(list(gs_a, gs_b))
  from_gsc <- coerce_gene_sets(gsc)
  expect_named(from_gsc, c("SET_A", "SET_B"))
  expect_identical(sort(from_gsc[["SET_A"]]), sort(c("g1", "g2", "g3")))
})

test_that("coerce_gene_sets errors on unnamed list and bad type", {
  expect_error(coerce_gene_sets(list(c("g1"), c("g2"))), "named")
  expect_error(coerce_gene_sets(42), "named list|GeneSetCollection|.gmt")
})

test_that("coerce_gene_sets disambiguates duplicate set names with a warning", {
  expect_warning(
    out <- coerce_gene_sets(list(X = c("g1", "g2"), X = c("g3", "g4"))),
    "[Dd]uplicate"
  )
  expect_length(out, 2L)
  expect_setequal(names(out), c("X", "X.1"))
  expect_identical(out[["X"]], c("g1", "g2"))
})

test_that("a GMT file is read as UTF-8 whatever the locale", {
  f <- tempfile(fileext = ".gmt")
  on.exit(unlink(f))
  writeLines("S\u00e9t\u00a0\td\tg1\u00a0\t\u03b2-gene\tg3", f, useBytes = TRUE)
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", old), add = TRUE)
  for (loc in c(old, "C")) {
    if (!nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) next
    x <- read_gmt(f)
    # bytes, because the comparison itself must not depend on the locale
    expect_identical(charToRaw(names(x)), charToRaw("S\u00e9t"), label = loc)
    expect_identical(
      lapply(x[[1]], charToRaw), lapply(c("g1", "\u03b2-gene", "g3"), charToRaw), label = loc
    )
  }
})

test_that("a GMT file in another encoding is an error that names the line", {
  f <- tempfile(fileext = ".gmt")
  on.exit(unlink(f))
  writeBin(c(charToRaw("A\td\tg1\nB\td\tg"), as.raw(c(0xe9, 0x0a))), f) # Latin-1 e-acute
  expect_error(read_gmt(f), "not valid UTF-8: 2")
})

test_that("a GMT line with an embedded NUL byte is an error that names the line", {
  # readLines() would cut the line at the NUL and return a plausible, shorter set
  f <- tempfile(fileext = ".gmt")
  bytes <- c(
    charToRaw("OK\td\tg1\tg2\n"), charToRaw("CUT\td\tg1\tg2\tg3"), as.raw(0L),
    charToRaw("\tg4\tg5\tg6\n")
  )
  writeBin(bytes, f)
  expect_error(read_gmt(f), "embedded NUL byte: 2\\.")
  expect_error(coerce_gene_sets(f), "embedded NUL")
})

test_that("a GMT line whose gene fields are blank is dropped like one without them", {
  f <- tempfile(fileext = ".gmt")
  writeLines(c("A\tdesc\tg1", "B\tdesc\t", "C\tdesc\t \t\u00a0", "D\tdesc"), f, useBytes = TRUE)
  expect_warning(x <- read_gmt(f), "without a gene .* dropped: 2, 3, 4\\.")
  expect_named(x, "A")
  expect_identical(attr(x, "descriptions"), c(A = "desc"))
})

test_that("a GMT file without any gene is an error, and a missing final newline is fine", {
  f <- tempfile(fileext = ".gmt")
  writeLines(c("A\tdesc", "B\tdesc\t "), f)
  expect_error(read_gmt(f), "no line with a gene")
  writeBin(charToRaw("A\tdesc\tg1\tg2"), f)
  expect_identical(read_gmt(f)$A, c("g1", "g2"))
})
