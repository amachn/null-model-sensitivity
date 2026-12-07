# ~~~ src/nullsens/r/nulls/gc.R ~~~
# - prepares genome sequence indexes for GC matching
# - computes GC and N fractions for genomic intervals
# - validates candidate regions against the GC content of their originals

# resolve native GC backend relative to this file
nulls_dir <- dirname(
  normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE))

# compiled GC-index functions are cached for the lifetime of the R process
gc_lib <- new.env(parent = emptyenv())

gc_get_lib <- function() {
  if (is.null(gc_lib$fns)) {
    if (!requireNamespace("Rcpp", quietly = TRUE)) {
      stop("GC matching requires the Rcpp package.", call. = FALSE)
    }

    env <- new.env(parent = globalenv())

    tryCatch(
      Rcpp::sourceCpp(file = file.path(nulls_dir, "gc_index.cpp"), env = env),
      error = function(err) {
        stop(
          "GC matching requires a working C++ compiler for Rcpp.\n",
          conditionMessage(err), call. = FALSE
        )
      }
    )

    gc_lib$fns <- env
  }

  gc_lib$fns
}

# window indexes, shared by all randomizers in one R session
gc_index_store <- new.env(parent = emptyenv())

prepare_gc <- function(genome, tolerance = 0.02, flank = 0L, max_n = 0.1) {
  if (!is.numeric(tolerance) || length(tolerance) != 1L || tolerance <= 0) {
    stop(
      "GC tolerance must be a single number > 0, got: ",
      paste(tolerance, collapse = ", ")
    )
  }

  if (!is.numeric(flank) || length(flank) != 1L || flank < 0) {
    stop(
      "GC flank must be a single number >= 0, got: ",
      paste(flank, collapse = ", ")
    )
  }

  if (!is.numeric(max_n) || length(max_n) != 1L || max_n < 0 || max_n > 1) {
    stop(
      "GC max_n must be between 0 and 1, got: ",
      paste(max_n, collapse = ", ")
    )
  }

  # GC is computed from the genome sequence, so a BSgenome is required
  sequences <- if (inherits(genome, "BSgenome") || methods::is(genome, "DNAStringSet")) {
    genome
  } else {
    if (!requireNamespace("BSgenome", quietly = TRUE)) {
      stop("GC matching requires the BSgenome package.")
    }
    tryCatch(
      suppressWarnings(
        suppressMessages(
          BSgenome::getBSgenome(genome, masked = FALSE)
        )
      ),
      error = function(err) {
        stop(
          "GC matching could not load a BSgenome for '", genome, "'.\n",
          conditionMessage(err), "\n",
          "Run: nullsens genomes install ", genome
        )
      }
    )
  }

  genome_seqs <- if (inherits(sequences, "BSgenome")) {
    GenomeInfoDb::seqlengths(sequences)
  } else {
    stats::setNames(as.numeric(Biostrings::width(sequences)), names(sequences))
  }

  # compile the C++ backend during GC setup
  lib <- gc_get_lib()

  # chromosome indexes are built lazily and cached
  index_cache <- new.env(parent = emptyenv())
  source_name <- if (is.character(genome)) genome else NULL

  fetch_index <- function(chr) {
    key <- if (is.null(source_name)) NULL else paste(source_name, chr, sep = "|")
    hit <- if (is.null(key)) index_cache[[chr]] else gc_index_store[[key]]

    if (is.null(hit)) {
      seq <- sequences[[chr]]
      if (methods::is(seq, "MaskedDNAString")) seq <- Biostrings::unmasked(seq)
      hit <- lib$gc_build_index(charToRaw(as.character(seq)))
      if (is.null(key)) index_cache[[chr]] <- hit else gc_index_store[[key]] <- hit
    }

    hit
  }

  list(
    fetch_index  = fetch_index,
    window_stats = lib$gc_window_stats,
    orig_cache   = new.env(parent = emptyenv()),  # added: cached GC of the originals (used by the samplers)
    seqnames     = names(genome_seqs),
    seq_lengths  = genome_seqs,
    source       = if (is.character(genome)) genome else class(genome)[1],
    tolerance    = tolerance,
    flank        = as.integer(flank),
    max_n        = max_n,
    n_sequences  = length(genome_seqs)
  )
}

# compute GC and N fractions for each interval (+/- flank), preserving order
gc_content <- function(context, regions) {
  n <- length(regions)
  gc <- rep(NA_real_, n)
  n_frac <- rep(1, n)
  if (n == 0L) return(list(gc = gc, n_frac = n_frac))

  chroms <- as.character(GenomicRanges::seqnames(regions))
  chrom_lengths <- unname(context$seq_lengths[chroms])

  left <- pmax(1L, GenomicRanges::start(regions) - context$flank)
  right <- pmin(chrom_lengths, GenomicRanges::end(regions) + context$flank)

  # skip windows that are off the chromosome
  usable <- !is.na(chrom_lengths) & left <= right
  if (!any(usable)) return(list(gc = gc, n_frac = n_frac))

  used_chroms <- unique(chroms[usable])
  indexes <- lapply(used_chroms, context$fetch_index)
  chr_ids <- match(chroms[usable], used_chroms)
  counts <- context$window_stats(
    indexes, chr_ids, as.integer(left[usable]), as.integer(right[usable])
  )

  widths <- right[usable] - left[usable] + 1L
  called <- widths - counts$n

  gc[usable] <- ifelse(called > 0, counts$gc / called, NA_real_)
  n_frac[usable] <- counts$n / widths

  list(gc = gc, n_frac = n_frac)
}

validate_gc <- function(context, original, candidate, original_gc = NULL) {
  if (length(original) != length(candidate)) {
    stop("validate_gc: original and candidate must have the same length and order.")
  }

  # calculate original GC only when it wasn't precomputed
  if (is.null(original_gc)){
    original_gc <- gc_content(context, original)$gc
  }

  if (length(original_gc) != length(original)) {
    stop("validate_gc: original_gc must contain one value per original region.")
  }

  # candidate sequence changes every proposal, so this still needs calculation
  candidate_content <- gc_content(context, candidate)

  valid <- (
    abs(candidate_content$gc - original_gc) <= context$tolerance &
    candidate_content$n_frac <= context$max_n
  )

  # an original with no called bases has no GC to match; any low-N candidate is fine
  no_gc <- is.na(original_gc)
  valid[no_gc] <- candidate_content$n_frac[no_gc] <= context$max_n

  valid[is.na(valid)] <- FALSE
  valid
}

gc_region_keys <- function(regions) {
  paste(
    as.character(GenomicRanges::seqnames(regions)),
    GenomicRanges::start(regions), GenomicRanges::end(regions), sep = ":"
  )
}

# like gc_content(), but each original region is computed only once
gc_content_original <- function(context, regions) {
  cache <- context$orig_cache
  if (is.null(cache) || length(regions) == 0L) {
    return(gc_content(context, regions))
  }
  keys <- gc_region_keys(regions)
  n_keys <- paste0("n|", keys)
  hit <- mget(keys, envir = cache, ifnotfound = list(NULL))
  miss <- vapply(hit, is.null, logical(1))
  gc <- numeric(length(keys))
  n_frac <- numeric(length(keys))
  if (any(!miss)) {
    gc[!miss] <- unlist(hit[!miss], use.names = FALSE)
    n_frac[!miss] <- unlist(mget(n_keys[!miss], envir = cache), use.names = FALSE)
  }
  if (any(miss)) {
    fresh <- gc_content(context, regions[miss])
    gc[miss] <- fresh$gc
    n_frac[miss] <- fresh$n_frac
    first <- !duplicated(keys[miss])
    list2env(stats::setNames(as.list(fresh$gc[first]), keys[miss][first]), envir = cache)
    list2env(stats::setNames(as.list(fresh$n_frac[first]), n_keys[miss][first]), envir = cache)
  }
  list(gc = gc, n_frac = n_frac)
}

# original_gc: GC of each original, if the caller already has it (build_randomizer does)

# Draw each region straight from windows that pass validate_gc, instead of propose-and-retry.
#   make_gc_exact_sampler(context, proposal_genome, mask, cores)  -> function(region): one region, or NULL
#   make_gc_proposal_sampler(proposal_genome, mask)               -> function(A): one window per region
gc_registry <- new.env(parent = emptyenv())
gc_registry$entries <- list()

gc_find_entry <- function(proposal_genome, mask) {
  for (candidate in rev(gc_registry$entries)) {
    if (identical(candidate$genome, proposal_genome) && identical(candidate$mask, mask)) {
      return(candidate)
    }
  }
  NULL
}

# one GC-compatible window per region
make_gc_proposal_sampler <- function(proposal_genome, mask = NULL) {
  function(A) {
    if (length(A) == 0L) return(A)
    entry <- gc_find_entry(proposal_genome, mask)
    if (is.null(entry)) {
      stop("make_gc_exact_sampler() must be called with the same genome and mask before the proposal sampler is used.")
    }
    drawn <- entry$draw_many(A)
    if (any(!drawn$found)) {
      failed <- which(!drawn$found)
      failed_labels <- paste0(
        as.character(GenomicRanges::seqnames(A[failed])), ":",
        GenomicRanges::start(A[failed]), "-",
        GenomicRanges::end(A[failed])
      )

      stop(
        "GC direct sampler could not find a valid proposal for ",
        length(failed), " region(s).\nFailed region(s): ",
        paste(utils::head(failed_labels, 10L), collapse = ", "),
        if (length(failed) > 10L) " ..." else ""
      )
    }

    GenomicRanges::GRanges(
      seqnames = drawn$chromosome,
      ranges = IRanges::IRanges(
        start = drawn$start,
        width = GenomicRanges::width(A)
      ),
      seqinfo = GenomeInfoDb::seqinfo(proposal_genome)
    )
  }
}

# cores is only checked, not used
# extra (optional): function(original, candidate, original_indices) -> TRUE/FALSE per window, for the other constraints
# (mappability, chromatin). Windows are drawn uniformly among those that pass GC AND extra. `regions` is the full
# prepared original set; original_indices are found by matching coordinates against it.
make_gc_exact_sampler <- function(context, proposal_genome, mask = NULL, cores = 1L, extra = NULL, regions = NULL) {
  if (!is.null(extra) && is.null(regions)) stop("regions is needed when extra is given.")
  if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores) ||
      cores < 1L || cores != as.integer(cores)) {
    stop("cores must be a positive integer.")
  }
  lib <- gc_get_lib()

  chroms <- unique(as.character(GenomicRanges::seqnames(proposal_genome)))
  chroms <- chroms[chroms %in% context$seqnames]
  genome_ranges <- stats::setNames(lapply(chroms, function(chrom) {
    keep <- as.character(GenomicRanges::seqnames(proposal_genome)) == chrom
    IRanges::reduce(GenomicRanges::ranges(proposal_genome[keep]))
  }), chroms)
  mask_ranges <- stats::setNames(lapply(chroms, function(chrom) {
    if (is.null(mask)) return(IRanges::IRanges())
    keep <- as.character(GenomicRanges::seqnames(mask)) == chrom
    IRanges::reduce(GenomicRanges::ranges(mask[keep]))
  }), chroms)
  has_mask <- any(lengths(mask_ranges) > 0L)

  indexes <- NULL
  load_indexes <- function() {
    if (is.null(indexes)) indexes <<- lapply(chroms, context$fetch_index)
  }

  # all legal starts for each width, with cumulative counts for uniform draws
  legal_cache <- new.env(parent = emptyenv())
  get_legal_index <- function(w) {
    key <- as.character(w)
    ix <- legal_cache[[key]]
    if (!is.null(ix)) return(ix)
    st <- list(); ch <- list(); wd <- list()
    for (ci in seq_along(chroms)) {
      gr <- genome_ranges[[ci]]
      first <- IRanges::start(gr)
      last <- IRanges::end(gr) - w + 1L
      keep <- last >= first
      if (any(keep)) {
        st[[length(st) + 1L]] <- first[keep]
        wd[[length(wd) + 1L]] <- last[keep] - first[keep] + 1L
        ch[[length(ch) + 1L]] <- rep(ci, sum(keep))
      }
    }
    ix <- if (length(st) == 0L) {
      list(total = 0)
    } else {
      wd <- unlist(wd)
      list(starts = unlist(st), chrom = unlist(ch), cumulative = cumsum(as.double(wd)), total = sum(as.double(wd)))
    }
    legal_cache[[key]] <- ix
    ix
  }

  drop_masked <- function(chrom_i, starts, width) {
    keep <- rep(TRUE, length(starts))
    if (has_mask && length(starts) > 0L) {
      for (ci in unique(chrom_i)) {
        masks <- mask_ranges[[ci]]
        if (length(masks) == 0L) next
        here <- which(chrom_i == ci)
        keep[here] <- !IRanges::overlapsAny(
          IRanges::IRanges(start = starts[here], width = if (length(width) == 1L) width else width[here]), masks)
      }
    }
    keep
  }

  # try random legal starts (16 per region, then 8x more each round); keep the first that passes the GC test and avoids the mask
  fast_draw <- function(widths, target, orig = NULL, idx = NULL) {
    n <- length(widths)
    chrom_i <- integer(n); start <- integer(n); found <- logical(n)
    pending <- seq_len(n)
    tries <- 16L
    while (length(pending) > 0L && tries <= 524288L) {
      per_chunk <- max(1L, as.integer(floor(3e6 / tries)))
      for (chunk in split(pending, (seq_along(pending) - 1L) %/% per_chunk)) {
        reg <- list(); pos_start <- list(); pos_chrom <- list()
        for (group in split(chunk, widths[chunk])) {
          ix <- get_legal_index(widths[group[1L]])
          if (ix$total == 0) next
          r <- rep(group, each = tries)
          draws <- floor(stats::runif(length(r)) * ix$total)
          ri <- findInterval(draws, ix$cumulative) + 1L
          prev <- numeric(length(ri))
          has_prev <- ri > 1L
          prev[has_prev] <- ix$cumulative[ri[has_prev] - 1L]
          reg[[length(reg) + 1L]] <- r
          pos_start[[length(pos_start) + 1L]] <- ix$starts[ri] + as.integer(draws - prev)
          pos_chrom[[length(pos_chrom) + 1L]] <- ix$chrom[ri]
        }
        if (length(reg) == 0L) next
        reg <- unlist(reg, use.names = FALSE)
        pos_start <- unlist(pos_start, use.names = FALSE)
        pos_chrom <- unlist(pos_chrom, use.names = FALSE)
        w <- widths[reg]
        ok <- lib$gc_window_ok(indexes, pos_chrom, pos_start, w, target[reg],
                               context$tolerance, context$max_n, context$flank)
        survivors <- which(ok)
        if (length(survivors) > 0L) {
          ok[survivors] <- drop_masked(pos_chrom[survivors], pos_start[survivors], w[survivors])
        }
        if (!is.null(extra)) {
          survivors <- which(ok)
          if (length(survivors) > 0L) {
            cand <- GenomicRanges::GRanges(
              chroms[pos_chrom[survivors]],
              IRanges::IRanges(start = pos_start[survivors], width = w[survivors]),
              seqinfo = GenomeInfoDb::seqinfo(proposal_genome))
            ok[survivors] <- extra(orig[reg[survivors]], cand, idx[reg[survivors]])
          }
        }
        hit <- which(ok)
        if (length(hit) > 0L) {
          first_hit <- hit[!duplicated(reg[hit])]
          r <- reg[first_hit]
          found[r] <- TRUE
          start[r] <- pos_start[first_hit]
          chrom_i[r] <- pos_chrom[first_hit]
        }
      }
      pending <- pending[!found[pending]]
      tries <- tries * 8L
    }
    list(chrom = chrom_i, start = start, found = found)
  }

  # rare targets: list every compatible window once and draw from that list
  rare <- new.env(parent = emptyenv())
  rare_keys <- character(0)
  target_key <- function(width, target) {
    paste(width, ifelse(is.na(target), "NA", sprintf("%.17g", target)), sep = ":")
  }
  rare_pool <- function(width, target) {
    key <- target_key(width, target)
    pool <- rare[[key]]
    if (is.null(pool)) {
      scan_chromosome <- function(ci) {
        gr <- genome_ranges[[ci]]
        starts <- integer(0)
        for (k in seq_along(gr)) {
          first <- IRanges::start(gr)[k]
          last <- IRanges::end(gr)[k] - width + 1L
          if (last < first) next
          found <- lib$gc_all_compatible_starts(indexes, ci, first, last, width, target,
                                                context$tolerance, context$max_n, context$flank, 1000000L)
          if (found$overflow) {
            # with extra rules the list would have to be checked window by window, so give up on this region instead
            if (!is.null(extra)) return(NULL)
            stop("too many compatible windows to list for width ", width, " bp")
          }
          starts <- c(starts, found$starts)
        }
        starts
      }
      per_chrom <- lapply(seq_along(chroms), scan_chromosome)
      if (any(vapply(per_chrom, is.null, TRUE))) {
        pool <- list(overflow = TRUE)
        rare[[key]] <- pool
        return(pool)
      }
      chrom_i <- rep(seq_along(chroms), lengths(per_chrom))
      starts <- unlist(per_chrom, use.names = FALSE)
      keep <- drop_masked(chrom_i, starts, width)
      pool <- list(chrom = chrom_i[keep], start = starts[keep])
      rare[[key]] <- pool
    }
    pool
  }

  # one uniform draw per region
  draw_many <- function(original) {
    n <- length(original)
    chromosome <- character(n); start <- integer(n); found <- logical(n)
    if (n == 0L) return(list(chromosome = chromosome, start = start, found = found))
    load_indexes()
    widths <- as.integer(GenomicRanges::width(original))
    target <- gc_content_original(context, original)$gc
    key <- target_key(widths, target)
    idx <- NULL
    if (!is.null(extra)) {
      idx <- match(gc_region_keys(original), gc_region_keys(regions))
      if (anyNA(idx)) stop("a region passed to the sampler is not in the prepared region set.")
    }

    try_fast <- which(!(key %in% rare_keys))
    if (length(try_fast) > 0L) {
      res <- fast_draw(widths[try_fast], target[try_fast], original[try_fast], idx[try_fast])
      f <- which(res$found)
      found[try_fast[f]] <- TRUE
      start[try_fast[f]] <- res$start[f]
      chromosome[try_fast[f]] <- chroms[res$chrom[f]]
    }
    for (i in which(!found)) {
      rare_keys <<- union(rare_keys, key[i])
      pool <- rare_pool(widths[i], target[i])
      if (isTRUE(pool$overflow)) next
      m <- length(pool$start)
      if (!is.null(extra) && m > 0L) {
        cand <- GenomicRanges::GRanges(
          chroms[pool$chrom],
          IRanges::IRanges(start = pool$start, width = widths[i]),
          seqinfo = GenomeInfoDb::seqinfo(proposal_genome))
        keep <- which(extra(original[rep(i, m)], cand, rep(idx[i], m)))
        pool <- list(chrom = pool$chrom[keep], start = pool$start[keep])
        m <- length(keep)
      }
      if (m == 0L) next
      pick <- if (m == 1L) 1L else sample.int(m, 1L)
      chromosome[i] <- chroms[pool$chrom[pick]]
      start[i] <- pool$start[pick]
      found[i] <- TRUE
    }
    list(chromosome = chromosome, start = start, found = found)
  }

  # one region at a time; NULL if there is no compatible window
  sampler <- function(original) {
    if (length(original) != 1L) {
      stop("The exact GC sampler accepts one original region at a time.")
    }
    drawn <- draw_many(original)
    if (!drawn$found[1L]) {
      return(NULL)
    }
    GenomicRanges::GRanges(
      seqnames = drawn$chromosome,
      ranges = IRanges::IRanges(start = drawn$start, width = GenomicRanges::width(original)),
      seqinfo = GenomeInfoDb::seqinfo(proposal_genome)
    )
  }

  gc_registry$entries <- c(
    utils::tail(gc_registry$entries, 7L),
    list(list(genome = proposal_genome, mask = mask, draw_many = draw_many))
  )
  sampler
}