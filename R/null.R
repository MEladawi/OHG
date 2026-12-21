# The null draws behind NLES: random gene sets of a given size. Internal.
#
# Only the hits within the top L matter. Their number is hypergeometric and, given the
# number, their positions are a uniform sample of the top L. Drawing these two is the same
# as placing all m hits among the N ranks and dropping those below L, without the cost of
# placing them.

# The number of hits within the top L of B random sets of size m. Internal.
.null_counts <- function(N, m, B, L) {
  stats::rhyper(B, m, N - m, L)
}

# The hit positions of random sets with `counts` hits within the top L. Internal.
.null_hits <- function(counts, L) {
  lapply(counts, function(k) sample.int(L, k))
}

# A chunk number per draw: about two million hit positions a chunk, and at most 50000
# draws. Bounds memory only; the results do not depend on it. Internal.
.null_chunks <- function(counts) {
  cumsum(as.double(counts) + 40) %/% 2e6
}

# One L'Ecuyer-CMRG stream per set size, named by the size: the size-th stream after the
# one that `seed` opens (parallel::nextRNGStream(), steps of 2^127 numbers). A stream
# depends on the seed and the size only, so the draws are the same whichever other
# pathways are tested and on any number of workers. The first element of a stream is the
# kind of the generator, "Rejection" sampling included, so assigning it to .Random.seed
# sets both. Changes the generator of the session; see .save_rng(). Internal.
.size_streams <- function(seed, sizes) {
  set.seed(seed, kind = "L'Ecuyer-CMRG", sample.kind = "Rejection")
  stream <- get(".Random.seed", envir = .GlobalEnv)
  out <- list()
  for (m in seq_len(max(sizes))) {
    stream <- parallel::nextRNGStream(stream)
    if (m %in% sizes) out[[as.character(m)]] <- stream
  }
  out
}

# Returns the function that puts the generator of the session back: its kind, then its
# state (removed if there was none), because RNGkind() itself changes the state. It warns
# about the old "Rounding" sampler, which the caller chose. Internal.
.save_rng <- function() {
  state <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()
  function() {
    suppressWarnings(do.call(RNGkind, as.list(kind)))
    if (is.null(state)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", state, envir = .GlobalEnv)
    }
  }
}
