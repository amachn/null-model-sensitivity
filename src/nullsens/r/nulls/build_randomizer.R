# ~~~ src/nullsens/r/nulls/build_randomizer.R ~~~
# - builds one regioneR-compatible randomization function from the
#   requested null constraints
#
# - at build time:
#   - prepare enabled null-model contexts
#   - construct candidate validators
#   - select the appropriate proposal mechanism
# - at permutation time:
#   - generate exact-width candidate regions
#   - validate enabled mappability, GC, and chromatin constraints
#   - resample only failed regions until every region passes

# run enabled validators on candidates that passed every previous validator
# - original_indices maps each candidate back to its index in the complete
#   original region set prepared by build_randomizer
validate_candidates <- function(
  original, candidate, original_indices, validators
) {
  if (length(original) != length(candidate) ||
      length(original_indices) != length(candidate)) {
    stop(
      "Candidate validation requires matching original, candidate, ",
      "and original-index vectors."
    )
  }

  valid <- rep(TRUE, length(candidate))

  for (name in names(validators)) {
    # don't spend time evaluating later constraints on candidates that have
    # already failed an earlier constraint
    active <- which(valid)
    if (length(active) == 0L) { break }

    result <- validators[[name]](
      original[active], candidate[active], original_indices[active]
    )

    if (!is.logical(result) || length(result) != length(active)) {
      stop(
        "Null validator '", name,
        "' must return one TRUE/FALSE value per candidate region."
      )
    }

    # an indeterminate result can't be accepted
    result[is.na(result)] <- FALSE
    valid[active] <- result
  }

  valid
}

# verify invariants required of every nullsens randomization
# - the randomized set must:
#   - contain exactly one candidate per original region
#   - preserve the exact width of each corresponding original region
# - maintaining index order is important because GC/chromatin matching
#   compare candidate[i] against original[i]
validate_randomization <- function(original, randomized) {
  if (length(original) != length(randomized)) {
    stop("Randomization changed the number of regions.")
  }
  
  if (
    !all(GenomicRanges::width(original) == GenomicRanges::width(randomized))
  ) {
    stop("Randomization failed to preserve exact region widths.")
  }
  
  invisible(TRUE)
}

# prepare an interval workspace for exact-width random placement
prepare_workspace_sampler <- function(workspace, genome_gr) {
  workspace <- GenomicRanges::reduce(
    GenomicRanges::intersect(workspace, genome_gr))
  workspace <- workspace[GenomicRanges::width(workspace) > 0L]

  if (length(workspace) == 0L) {
    stop("Randomization workspace contains no usable sequence.")
  }

  workspace_widths <- as.numeric(GenomicRanges::width(workspace))
  order_idx <- order(workspace_widths, decreasing = TRUE)

  workspace <- workspace[order_idx]
  workspace_widths <- workspace_widths[order_idx]

  list(
    chromosomes  = as.character(GenomicRanges::seqnames(workspace)),
    starts       = as.integer(GenomicRanges::start(workspace)),
    widths       = workspace_widths,
    prefix_width = cumsum(workspace_widths),
    max_width    = max(workspace_widths),
    seqinfo      = GenomeInfoDb::seqinfo(genome_gr)
  )
}

# fail immediately when an original region can't fit anywhere in a workspace
preflight_workspace <- function(sampler, regions, label = "workspace") {
  region_widths <- as.numeric(GenomicRanges::width(regions))
  impossible <- which(region_widths > sampler$max_width)

  if (length(impossible) == 0L) { return(invisible(TRUE)) }

  failed_regions <- regions[impossible]
  failed_labels <- paste0(
    as.character(GenomicRanges::seqnames(failed_regions)), ":",
    GenomicRanges::start(failed_regions), "-",
    GenomicRanges::end(failed_regions),
    " (", GenomicRanges::width(failed_regions), " bp)"
  )

  stop(
    "Preflight failed: ", length(impossible),
    " region(s) cannot fit anywhere in the ", label, ".\n",
    "Longest contiguous allowed segment: ",
    sampler$max_width, " bp.\n",
    "Failed region(s): ",
    paste(utils::head(failed_labels, 10L), collapse = ", "),
    if (length(impossible) > 10L) " ..." else ""
  )
}

# sample exact-width regions uniformly from all valid starts with input order
propose_workspace <- function(sampler, regions) {
  n_regions <- length(regions)
  if (n_regions == 0L) { return(regions) }

  region_widths <- as.numeric(GenomicRanges::width(regions))
  chromosomes <- character(n_regions)
  starts <- integer(n_regions)

  # regions of the same width share the same eligible workspace intervals
  width_groups <- split(seq_len(n_regions), region_widths)

  for (indices in width_groups) {
    region_width <- region_widths[indices[1]]

    # sampler widths are sorted decreasingly
    n_eligible <- findInterval(-region_width, -sampler$widths)
    if (n_eligible < 1L) {
      stop(
        "Interval workspace-sampling error: no interval can fit a ",
        region_width, " bp region."
      )
    }

    eligible_total_width <- sampler$prefix_width[n_eligible]

    # total number of valid exact-width start positions
    total_placements <- eligible_total_width - n_eligible * (region_width - 1)
    if (total_placements <= 0) {
      stop(
        "Interval workspace-sampling error: no valid start positions for ",
        region_width, " bp."
      )
    }

    expected_acceptance <- total_placements / eligible_total_width

    # for small eligible pools, or when rejection would be inefficient,
    # directly sample intervals proportional to their valid start counts
    if (n_eligible <= 10000L || expected_acceptance < 0.25) {
      placement_weights <- (
        sampler$widths[seq_len(n_eligible)] -
        region_width + 1
      )

      selected <- sample.int(
        n_eligible,
        size = length(indices),
        replace = TRUE,
        prob = placement_weights
      )
    } else {
      # for large pools and relatively short regions:
      # propose intervals proportional to interval length, then accept with
      # probability (valid starts / interval length)
      selected <- integer(length(indices))
      pending <- seq_along(indices)

      while (length(pending) > 0L) {
        tickets <- stats::runif(length(pending)) * eligible_total_width

        proposals <- findInterval(tickets, sampler$prefix_width) + 1L
        proposal_widths <- sampler$widths[proposals]

        accept_probability <- (
          proposal_widths - region_width + 1
        ) / proposal_widths

        accepted <- stats::runif(length(pending)) < accept_probability

        if (any(accepted)) {
          selected[pending[accepted]] <- proposals[accepted]
        }

        pending <- pending[!accepted]
      }
    }

    valid_start_counts <- sampler$widths[selected] - region_width + 1
    offsets <- floor(stats::runif(length(indices)) * valid_start_counts)

    chromosomes[indices] <- sampler$chromosomes[selected]
    starts[indices] <- as.integer(sampler$starts[selected] + offsets)
  }

  GenomicRanges::GRanges(
    seqnames = chromosomes,
    ranges = IRanges::IRanges(
      start = starts,
      width = as.integer(region_widths)
    ),
    seqinfo = sampler$seqinfo
  )
}

# build one randomization function for one null-model config
# - `regions` is kept because it is the original region set
#   - future impls may use it to precompute original-region properties once
#     rather than repeatedly
build_randomizer <- function(
  config, refs, regions, genome, max_attempts = 10000L, diagnostics = FALSE
) {
  # ----
  # 0 -> preflight checks
  # ----
  if (max_attempts < 1L) { stop("max_attempts must be an integer >= 1.") }

  genome_gr <- as_genome_gr(genome)

  # generic whole-genome sampler
  # - this replaces regioneR::randomizeRegions for baseline/GC proposals so
  #   retry batches always preserve one-to-one region order
  genome_sampler <- prepare_workspace_sampler(
    workspace = genome_gr,
    genome_gr = genome_gr
  )

  preflight_workspace(
    genome_sampler,
    regions,
    label = "genome"
  )

  # ----
  # 1 -> prepare context, candidate validators, and diagnostics
  # ----
  # these context objects need to exist outside of their if statements
  mappability_context <- NULL
  chromatin_context <- NULL

  # enabled null-model validators are stored here
  validators <- list()

  # diagnostic states are kept and reported here
  diagnostic_state <- new.env(parent = emptyenv())
  diagnostic_state$reported <- FALSE

  emit_retry_diagnostics <- function(
    attempts, initial_failed, generated_candidates
  ) {
    if (
      !isTRUE(diagnostics) ||
      isTRUE(diagnostic_state$reported) ||
      length(attempts) == 0L
    ) { return(invisible(NULL)) }

    message("DIAGNOSTICS randomizer PID = ", Sys.getpid())

    message(
      "DIAGNOSTICS retry initial_failed = ",
      initial_failed, " / ", length(attempts)
    )

    message("DIAGNOSTICS retry remaining_after_5 = ", sum(attempts > 5L))
    message("DIAGNOSTICS retry remaining_after_25 = ", sum(attempts > 25L))
    message("DIAGNOSTICS retry remaining_after_100 = ", sum(attempts > 100L))
    message("DIAGNOSTICS retry remaining_after_500 = ", sum(attempts > 500L))

    message("DIAGNOSTICS retry max_attempts_used = ", max(attempts))
    message("DIAGNOSTICS retry logical_attempts = ", sum(attempts))

    message("DIAGNOSTICS retry generated_candidates = ", generated_candidates)

    diagnostic_state$reported <- TRUE

    invisible(NULL)
  }

  # ----
  # 2 -> prepare mappability filtering
  # ----
  # mappability is enforced through post-proposal validation
  # - regioneR::randomizeRegions can preserve the overall set of widths while
  #   reordering masked candidates, which breaks the required one-to-one
  #   correspondence between original[i] and candidate[i]
  # - candidates are thus proposed w/o a regioneR mask and rejected if they
  #   overlap the configured excluded regions
  if (isTRUE(config$mappability$enabled)) {
    if (is.null(refs$mappability)) {
      stop("Mappability masking is enabled but no reference was provided.")
    }

    mappability_context <- prepare_mappability(
      mappability_bed     = refs$mappability,
      genome              = genome_gr,
      threshold           = config$mappability$threshold,
      inclusion_workspace = config$mappability$inclusion_workspace
    )

    mappability_original_bp <- mappable_bp(mappability_context, regions)
    mappability_widths <- as.numeric(GenomicRanges::width(regions))

    mappability_delta_bp <- config$mappability$tolerance * mappability_widths

    # convert the fraction tolerance into the exact integer base-count range
    # accepted for each original region
    mappability_min_bp <- pmax(
      0,
      ceiling(mappability_original_bp - mappability_delta_bp - 1e-9)
    )

    mappability_max_bp <- pmin(
      mappability_widths,
      floor(mappability_original_bp + mappability_delta_bp + 1e-9)
    )

    validators$mappability <- function(original, candidate, original_indices) {
      validate_mappability(
        context   = mappability_context,
        candidate = candidate,
        min_bp    = mappability_min_bp[original_indices],
        max_bp    = mappability_max_bp[original_indices]
      )
    }
  }

  # ----
  # 3 -> prepare GC matching
  # ----
  # gc is region-specific: 
  # candidate[i] must have approx. the same GC fraction as original[i].
  # because of this, it becomes a validator used during rejection/resampling.
  if (isTRUE(config$gc$enabled)) {
    gc_context <- prepare_gc(
      genome,
      tolerance = config$gc$tolerance,
      flank     = config$gc$flank,
      max_n     = config$gc$max_n
    )

    # original regions never change between permutations, so calculate
    # their GC content only one time
    gc_original_content <- gc_content(gc_context, regions)

    validators$gc <- function(original, candidate, original_indices) {
      validate_gc(
        context     = gc_context,
        original    = original,
        candidate   = candidate,
        original_gc = gc_original_content$gc[original_indices]
      )
    }
  }

  # ----
  # 4 -> prepare chromatin-context matching
  # ----
  # like gc, chromatin depends on the corresponding original interval, so it
  # is also represented by a validator rather than a static mask.
  if (isTRUE(config$chromatin$enabled)) {
    if (is.null(refs$chromatin)) {
      stop("Chromatin matching is enabled but no reference was provided.")
    }

    chromatin_context <- prepare_chromatin(
      refs$chromatin, genome_gr,
      padding   = config$chromatin$padding,
      label_col = config$chromatin$label_col,
      priority  = config$chromatin$priority
    )

    # keep validation even though the proposer is already chromatin-aware.
    validators$chromatin <- function(original, candidate, original_indices) {
      validate_chromatin(
        context   = chromatin_context,
        original  = original,
        candidate = candidate,
        strict    = isTRUE(config$chromatin$strict)
      )
    }
  }

  # ----
  # 4b -> GC sampler
  # ----
  gc_proposal_sampler <- NULL
  gc_exact_sampler <- NULL
  if (isTRUE(config$gc$enabled) &&
      exists("make_gc_exact_sampler", mode = "function")) {
    other <- validators[setdiff(names(validators), "gc")]
    extra <- if (length(other) > 0L) {
      function(original, candidate, original_indices) {
        validate_candidates(original, candidate, original_indices, other)
      }
    } else NULL
    gc_exact_sampler <- make_gc_exact_sampler(
      gc_context, genome_gr, NULL, extra = extra, regions = regions
    )
    gc_proposal_sampler <- make_gc_proposal_sampler(genome_gr, NULL)
  }

  # ----
  # 5 -> define the randomization proposer
  # ----
  propose <- function(A, genome, ...) {
    if (!is.null(gc_proposal_sampler)) {
      return(gc_proposal_sampler(A))
    }
    if (!is.null(chromatin_context)) {
      return(propose_chromatin(chromatin_context, A))
    }

    propose_workspace(genome_sampler, A)
  }

  # everything above happens ONCE when the analysis is constructed
  # ----
  # 6 -> return the regioneR-compatible randomization closure
  # ----
  # everything below happens repeatedly, once per permutation
  function(A, genome, ...) {
    # -----
    # 6A -> generate one candidate for every original region
    # -----
    randomized <- propose(A = A, genome = genome, ...)
    validate_randomization(A, randomized)

    # -----
    # 6B -> if no region-specific constraints are enabled, finish here
    # -----
    if (length(validators) == 0L) {
      return(randomized)
    }


    # -----
    # 6C -> check the first set of proposals
    # -----
    valid <- validate_candidates(
      original         = A,
      candidate        = randomized,
      original_indices = seq_along(A),
      validators       = validators
    )

    # initial proposal counts as attempt 1
    attempts <- rep(1L, length(A))

    initial_failed <- sum(!valid)

    # actual # of candidates generated/evaluated, including ones later
    # in a batch that occur after its first successful proposal
    generated_candidates <- length(A)

    # -----
    # 6D -> resample only failed candidates
    # -----
    while(any(!valid)) {
      failed <- which(!valid)

      # number of attempts each failed region still has available
      remaining <- max_attempts - attempts[failed]

      # stop before making another proposal for regions that have already
      # reached the allowed attempt count
      exceeded <- failed[remaining <= 0L]
      if (length(exceeded) > 0L && !is.null(gc_exact_sampler)) {
        for (i in exceeded) {
          for (try in seq_len(50L)) {
            cand <- gc_exact_sampler(A[i])
            if (is.null(cand)) break
            if (validate_candidates(A[i], cand, i, validators)) {
              randomized[i] <- cand
              valid[i] <- TRUE
              break
            }
          }
        }
        failed <- which(!valid)
        if (length(failed) == 0L) break
        remaining <- max_attempts - attempts[failed]
        exceeded <- failed[remaining <= 0L]
      }

      if (length(exceeded) > 0L) {
        failed_regions <- A[exceeded]

        failed_labels <- paste0(
          as.character(GenomicRanges::seqnames(failed_regions)), ":",
          GenomicRanges::start(failed_regions), "-",
          GenomicRanges::end(failed_regions)
        )

        emit_retry_diagnostics(attempts, initial_failed, generated_candidates)

        stop(
          "Unable to place ", length(exceeded),
          " region(s) after ", max_attempts,
          " attempts under the requested null-model constraints.",
          "\nFailed region(s): ",
          paste(utils::head(failed_labels, 10L), collapse = ", "),
          if (length(exceeded) > 10L) " ..." else ""
        )
      }

      # use small batches for the easy majority, then increasingly large
      # vectorized batches for the rejection-sampling tail
      batch_sizes <- ifelse(
        attempts[failed] < 5L,
        4L,
        ifelse(
          attempts[failed] < 25L,
          8L,
          ifelse(
            attempts[failed] < 100L,
            32L,
            ifelse(
              attempts[failed] < 500L,
              64L,
              128L
            )
          )
        )
      )

      # number of proposals generated for each currently failed region
      batch_sizes <- pmin(batch_sizes, remaining)

      # group index within `failed`
      group_indices <- rep(seq_along(failed), times = batch_sizes)

      # original A index corresponding to every generated candidate
      source_indices <- failed[group_indices]

      # position of each proposal in its original region's rejection sequence
      position_in_group <- sequence(batch_sizes)

      batch_original <- A[source_indices]

      # generate all retry candidates in one proposal call
      replacements <- propose(A = batch_original, genome = genome, ...)
      validate_randomization(batch_original, replacements)

      generated_candidates <- generated_candidates + length(replacements)

      # test the replacement candidates against every enabled constraint
      replacement_valid <- validate_candidates(
        original         = batch_original,
        candidate        = replacements,
        original_indices = source_indices,
        validators       = validators
      )

      # assume every region consumed the entire batch unless a valid
      # proposal occurred earlier
      attempt_increments <- batch_sizes

      valid_replacement_indices <- which(replacement_valid)

      if (length(valid_replacement_indices) > 0L) {
        valid_groups <- group_indices[valid_replacement_indices]

        # because proposals are stored in rejection-sampling order within each
        # group, the first occurrence is the first successful proposal
        first_success <- !duplicated(valid_groups)

        accepted_groups <- valid_groups[first_success]
        accepted_replacements <- valid_replacement_indices[first_success]

        attempt_increments[accepted_groups] <-
          position_in_group[accepted_replacements]

        accepted_originals <- failed[accepted_groups]

        randomized[accepted_originals] <- replacements[accepted_replacements]
        valid[accepted_originals] <- TRUE
      }

      attempts[failed] <- attempts[failed] + attempt_increments
    }

    # -----
    # 6E -> final invariant check and return
    # -----
    emit_retry_diagnostics(attempts, initial_failed, generated_candidates)

    validate_randomization(A, randomized)

    randomized
  }
}
