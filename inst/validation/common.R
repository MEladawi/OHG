# Shared by the validation scripts: arguments, workers, honest status reporting and
# the exact null distribution of the mHG statistic. Source it first; the scripts set
# `script_dir`, the directory they are in.
#
# Every script ends with finish(), which prints each check and quits with status 1
# if any check failed, so a failed validation cannot pass unnoticed.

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

# MD5 of the value of an R object, names included.
md5_of <- function(x) {
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(utils::capture.output(dput(x, control = c("digits17", "niceNames"))), f)
  unname(tools::md5sum(f))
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
# ranks, by forward recursion over the ranks (no simulation). An independent check of the
# package's .exact_p(): it applies the definition at every tie block, without critical
# cutoffs, so it is far too slow for real lists. The thresholds are the tails of every hit
# count at every tie-block end k <= L. For each threshold s, P(log_stat <= s) is found by
# following the hit count down the list and absorbing a path at the first end where it has
# at least X hits and a tail at most s. Returns the thresholds `score`, their exact p-values
# `q`, the probability `mass` between neighboring thresholds, and `attained`: whether some
# placement has this score (many thresholds are the best tail of no placement, and with
# X > 1 the tails of fewer hits never count). Scores within the tie tolerance of the
# package (.LOG_TOL) are one score.
exact_null <- function(N, m, L, X = 1L, boundaries = seq_len(N)) {
  j <- seq_len(m)
  tail_at <- function(k) stats::phyper(j - 1, m, N - m, k, lower.tail = FALSE, log.p = TRUE)
  ends <- boundaries[boundaries <= L]
  tails <- lapply(ends, tail_at)
  s <- sort(unique(c(0, unlist(tails))))
  s <- s[is.finite(s)]
  group <- cumsum(c(TRUE, diff(s) > OHG:::.LOG_TOL * pmax(1, abs(s[-1]))))
  score <- as.vector(tapply(s, group, min))
  limit <- as.vector(tapply(s, group, max))
  alive <- matrix(0, m + 1L, length(score)) # rows: 0..m hits so far
  alive[1L, ] <- 1
  hit <- numeric(length(score))
  # The same walk without probabilities. above: a path can be here with every tail so far
  # beyond the threshold; at: with the threshold as its best tail.
  above <- alive > 0
  at <- alive < 0
  step <- function(x, k) {
    x[0:m < k - (N - m), ] <- FALSE # more misses than there are
    x
  }
  e <- 0L
  for (k in seq_len(L)) {
    move <- alive * ((m:0) / (N - k + 1))
    alive <- alive - move
    alive[-1L, ] <- alive[-1L, ] + move[-(m + 1L), ]
    above <- step(above | rbind(FALSE, above[-(m + 1L), , drop = FALSE]), k)
    at <- step(at | rbind(FALSE, at[-(m + 1L), , drop = FALSE]), k)
    if (k %in% ends) {
      e <- e + 1L
      stop_here <- outer(tails[[e]], limit, "<=") & j >= X
      hit <- hit + colSums(alive[-1L, , drop = FALSE] * stop_here)
      alive[-1L, ][stop_here] <- 0
      beyond <- outer(tails[[e]], score, "<") & j >= X
      at[-1L, ] <- (at[-1L, ] | (above[-1L, ] & stop_here)) & !beyond
      above[-1L, ] <- above[-1L, ] & !stop_here
    }
  }
  hit[score == 0] <- 1 # no eligible cutoff: the statistic is 1
  data.frame(
    score = score, q = pmin(1, hit), mass = diff(c(0, hit)),
    attained = colSums(at) > 0 | (score == 0 & colSums(above) > 0)
  )
}
