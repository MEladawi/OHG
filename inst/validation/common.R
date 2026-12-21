# Shared by the validation scripts: arguments, workers, honest status reporting and
# the exact null distribution of the mHG statistic. Source it first.
#
# Every script ends with finish(), which prints each check and quits with status 1
# if any check failed, so a failed validation cannot pass unnoticed.

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))

# --name=value arguments over defaults (all defaults are character, integer or
# numeric; the value takes the type of its default).
parse_args <- function(defaults) {
  given <- commandArgs(TRUE)
  for (a in given) {
    m <- regmatches(a, regexec("^--([a-z_]+)=(.*)$", a))[[1]]
    if (length(m) != 3L || !m[2] %in% names(defaults)) stop("Unknown argument: ", a)
    defaults[[m[2]]] <- methods::as(m[3], class(defaults[[m[2]]]))
  }
  if (nzchar(defaults$lib)) .libPaths(c(defaults$lib, .libPaths()))
  defaults
}

start_workers <- function(n, lib) {
  cl <- parallel::makeCluster(n)
  parallel::clusterCall(cl, function(lib) {
    if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
    loadNamespace("OHG")
    NULL
  }, lib)
  cl
}

# MD5 of the value of an R object.
md5_of <- function(x) {
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(utils::capture.output(dput(x, control = "digits17")), f)
  unname(tools::md5sum(f))
}

# MD5 of the code of the installed package, so that a cache notices another build.
package_md5 <- function() {
  f <- Filter(is.function, mget(ls(asNamespace("OHG"), all.names = TRUE), asNamespace("OHG")))
  md5_of(lapply(f, function(f) list(as.list(formals(f)), body(f))))
}

# Results kept on disk between runs. `cached(what, depends, compute)` returns the stored
# result for the same `what` and the same content of `depends`, and otherwise computes
# and stores it. `depends` must hold everything the result depends on: a result made
# from other inputs, settings or code then has another key and is never returned.
open_cache <- function(path) {
  items <- if (file.exists(path)) readRDS(path) else list()
  function(what, depends, compute) {
    key <- paste(what, md5_of(depends))
    if (is.null(items[[key]])) {
      items[[key]] <<- compute()
      saveRDS(items, path)
    }
    items[[key]]
  }
}

# One replicate, never silently: `status` is "ok" (rows returned), "empty" (a
# legitimate result without any eligible leading edge) or "error" (with message).
# A failed run is kept apart from an empty one, which means p = 1 for every pathway.
run_replicate <- function(expr) {
  tryCatch(
    {
      r <- suppressMessages(suppressWarnings(expr))
      list(status = if (nrow(r) == 0L) "empty" else "ok", res = r, msg = NA_character_)
    },
    error = function(e) list(status = "error", res = NULL, msg = conditionMessage(e))
  )
}

.checks <- new.env()
.checks$ok <- logical(0)
check <- function(label, ok) {
  .checks$ok[label] <- isTRUE(ok)
  cat(if (isTRUE(ok)) "PASS " else "FAIL ", label, "\n", sep = "")
}

# Errors of a run: count them, show the first seeds and messages, fail the check.
check_errors <- function(status, seeds, msg, label) {
  bad <- which(status == "error")
  for (i in utils::head(bad, 5)) cat("  seed", seeds[i], ":", msg[i], "\n")
  check(sprintf("%s: no errors (%d of %d replicates failed; %d empty)", label,
    length(bad), length(status), sum(status == "empty")), length(bad) == 0L)
}

finish <- function() {
  n <- sum(!.checks$ok)
  cat(sprintf("%d of %d checks passed\n", sum(.checks$ok), length(.checks$ok)))
  quit(status = if (n > 0L || length(.checks$ok) == 0L) 1L else 0L)
}

# Exact distribution of the mHG statistic for a random placement of m hits among N
# ranks, by forward recursion over the ranks (no simulation). For every attainable
# score s the probability P(log_stat <= s) is found by following the hit count down
# the list and absorbing a path at the first tie-block end k <= L where it has at
# least X hits and a tail at most s. Returns the scores, their exact p-values
# q = P(statistic at least as extreme) and probabilities. Scores within the tie
# tolerance of the package (1e-12) are one score.
exact_null <- function(N, m, L, X = 1L, boundaries = seq_len(N)) {
  j <- seq_len(m)
  tail_at <- function(k) stats::phyper(j - 1, m, N - m, k, lower.tail = FALSE, log.p = TRUE)
  ends <- boundaries[boundaries <= L]
  tails <- lapply(ends, tail_at)
  s <- sort(unique(c(0, unlist(tails))))
  s <- s[is.finite(s)]
  group <- cumsum(c(TRUE, diff(s) > 1e-12 * pmax(1, abs(s[-1]))))
  score <- as.vector(tapply(s, group, min))
  limit <- as.vector(tapply(s, group, max))
  alive <- matrix(0, m + 1L, length(score)) # rows: 0..m hits so far
  alive[1L, ] <- 1
  hit <- numeric(length(score))
  e <- 0L
  for (k in seq_len(L)) {
    move <- alive * ((m:0) / (N - k + 1))
    alive <- alive - move
    alive[-1L, ] <- alive[-1L, ] + move[-(m + 1L), ]
    if (k %in% ends) {
      e <- e + 1L
      stop_here <- outer(tails[[e]], limit, "<=") & j >= X
      hit <- hit + colSums(alive[-1L, , drop = FALSE] * stop_here)
      alive[-1L, ][stop_here] <- 0
    }
  }
  hit[score == 0] <- 1 # no eligible cutoff: the statistic is 1
  data.frame(score = score, q = pmin(1, hit), mass = diff(c(0, hit)))
}

# P(p <= t) for one pathway whose exact p-value is q, under the package's rule:
# p = h / L_hit when the h-th exceedance comes within b draws, else (c + 1)/(b + 1).
# For t >= h / b, p <= t means fewer than h exceedances in the first ceiling(h/t) - 1
# draws; below that only capped rows can qualify.
p_at_most <- function(t, q, h, b) {
  eps <- 1e-9
  if (t >= h / b) {
    stats::pbinom(h - 1, ceiling(h / t - eps) - 1, q)
  } else {
    stats::pbinom(floor(t * (b + 1) + eps) - 1, b, q)
  }
}
