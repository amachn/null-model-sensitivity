# ~~~ src/nullsens/r/nulls/mappability.R ~~~
# - prepares forbidden genomic regions for mappability-constrained randomization
prepare_mappability <- function(
  mappability_bed, genome, threshold = NULL, inclusion_workspace = FALSE
) {
  if (is.null(mappability_bed) || !file.exists(mappability_bed)) {
    stop("Mappability reference not found: ", mappability_bed)
  }

  # 1 -> load reference + genome
  track <- rtracklayer::import(mappability_bed)
  genome_gr <- as_genome_gr(genome)

  GenomicRanges::strand(genome_gr) <- "*"
  GenomicRanges::strand(track) <- "*"

  # 2 -> optional score filtering
  has_score <- "score" %in% names(S4Vectors::mcols(track))
  if (!is.null(threshold) && has_score) {
    track <- track[S4Vectors::mcols(track)$score < threshold]
  }

  # 3 -> reconcile chromosome names w/ requested genome
  genome_seqs <- GenomeInfoDb::seqlevels(genome_gr)
  track_seqs <- GenomeInfoDb::seqlevels(track)
  common <- intersect(track_seqs, genome_seqs)

  if (length(common) == 0L) {
    stop(
      "Mappability reference shares no chromosome names with the genome.\n",
      "  reference chromosomes: ",
      paste(utils::head(track_seqs, 5), collapse = ", "), " ...\n",
      "  genome chromosomes:    ",
      paste(utils::head(genome_seqs, 5), collapse = ", "), " ...\n",
      "Check genome build and chr-prefix consistency for '",
      mappability_bed, "'."
    )
  }

  dropped <- setdiff(track_seqs, genome_seqs)

  if (length(dropped) > 0) {
    warning(
      length(dropped), " chromosome(s) in '", mappability_bed,
      "' are not in the genome and will be dropped: ",
      paste(utils::head(dropped, 5), collapse = ", "),
      if (length(dropped) > 5) " ..." else ""
    )
  }

  # keep only chromosomes that actually exist in the requested genome
  track <- GenomeInfoDb::keepSeqlevels(track, common, pruning.mode = "coarse")

  # 4 -> explicitly intersect the reference with chromosome bounds
  # - done before assigned the genome Seqinfo so OOB refs don't trigger warns
  chromosomes <- as.character(GenomicRanges::seqnames(track))
  chromosome_lengths <- as.integer(
    GenomeInfoDb::seqlengths(genome_gr)[chromosomes])

  # drop intervals lying completely outside a chromosome
  inside_chromosome <- (
    !is.na(chromosome_lengths) &
    GenomicRanges::end(track) >= 1L &
    GenomicRanges::start(track) <= chromosome_lengths
  )

  n_outside <- sum(!inside_chromosome)

  track <- track[inside_chromosome]
  chromosome_lengths <- chromosome_lengths[inside_chromosome]

  # clip intervals that only partially extend beyond a chromosome boundary
  old_start <- GenomicRanges::start(track)
  old_end <- GenomicRanges::end(track)

  clipped_start <- pmax(1L, old_start)
  clipped_end <- pmin(old_end, chromosome_lengths)

  n_clipped <- sum(clipped_start != old_start | clipped_end != old_end)

  GenomicRanges::ranges(track) <- IRanges::IRanges(
    start = clipped_start,
    end = clipped_end
  )

  # now attaching chromosome lengths is safe
  GenomeInfoDb::seqinfo(track) <- GenomeInfoDb::seqinfo(genome_gr)[
    GenomeInfoDb::seqlevels(track)]

  GenomicRanges::strand(track) <- "*"
  track <- GenomicRanges::reduce(track)

  # 5 -> construct the allowed workspace
  if (isTRUE(inclusion_workspace)) {
    # the supplied BED already describes high-mappability / allowed sequence
    workspace <- track
  } else {
    # the supplied BED represents forbidden sequence
    workspace <- GenomicRanges::setdiff(genome_gr, track)
    workspace <- GenomicRanges::reduce(workspace)
  }

  # 6 -> create mappability coverage
  coverage_widths <- GenomeInfoDb::seqlengths(genome_gr)[
    GenomeInfoDb::seqlevels(workspace)]

  workspace_coverage <- GenomicRanges::coverage(
    workspace, width = coverage_widths)

  # overall fraction of the genome represented by allowed workspace
  genome_width <- sum(
    as.numeric(GenomeInfoDb::seqlengths(genome_gr)), na.rm = TRUE)
  workspace_width <- sum(
    as.numeric(GenomicRanges::width(workspace)))

  list(
    workspace             = workspace,
    workspace_coverage    = workspace_coverage,
    source                = mappability_bed,
    threshold             = threshold,
    inclusion_workspace   = inclusion_workspace,
    n_workspace_intervals = length(workspace),
    frac_genome_mappable  = workspace_width / genome_width,
    n_outside_genome      = n_outside,
    n_clipped_to_genome   = n_clipped
  )
}

# count bases in each region that overlap the allowed mappability workspace
mappable_bp <- function(context, regions) {
  counts <- numeric(length(regions))
  if (length(regions) == 0L) return(counts)

  chromosomes <- as.character(GenomicRanges::seqnames(regions))
  region_starts <- GenomicRanges::start(regions)
  region_ends <- GenomicRanges::end(regions)

  for (chr in unique(chromosomes)) {
    indices <- which(chromosomes == chr)

    # no allowed workspace on this chromosome means 0 mappable bases
    if (!chr %in% names(context$workspace_coverage)) {
      counts[indices] <- 0
      next
    }

    views <- IRanges::Views(
      context$workspace_coverage[[chr]],
      start = region_starts[indices],
      end = region_ends[indices]
    )

    counts[indices] <- as.numeric(IRanges::viewSums(views))
  }

  counts
}

# convenience helper for reporting/diagnostics
mappability_fraction <- function(context, regions) {
  if (length(regions) == 0L) return(numeric(0))

  mappable_bp(context, regions) / as.numeric(GenomicRanges::width(regions))
}

# how to treat "hard" originals (the original is so blacklisted that no fully
# mappable window can match its min/max bounds, i.e. max_bp < width)
# - they are the regions that can make the build stop w/ "unable to place ..."
# - a candidate is accepted if it meets the normal bounds
#   (original +/- tolerance), OR, for a hard original, the relaxed rule below
# - the relaxed rule only ever ADDS accepted windows, it never removes any
#
# rules:
# - "mappable": the candidate is fully mappable (the forbidden-mask rule)
# - "free":     any candidate
# - "none":     no relaxed rule at all
# - note: the mappability_hard_region_rule should be set to "mappable" by default, "free" and "none" are for testing only
mappability_hard_region_rule <- "mappable"

# validate candidate regions against precomputed allowed mappable-base ranges
validate_mappability <- function(context, candidate, min_bp, max_bp) {
  if (length(candidate) != length(min_bp) ||
      length(candidate) != length(max_bp)) {
    stop(
      "Mappability validation requires one min/max base-count bound ",
      "per candidate region."
    )
  }

  candidate_bp <- mappable_bp(context, candidate)
  candidate_width <- as.numeric(GenomicRanges::width(candidate))

  within_bounds <- candidate_bp >= min_bp & candidate_bp <= max_bp

  hard <- max_bp < candidate_width - 1e-9
  relaxed <- if (identical(mappability_hard_region_rule, "free")) {
    rep(TRUE, length(candidate))
  } else if (identical(mappability_hard_region_rule, "none")) {
    rep(FALSE, length(candidate))
  } else {
    candidate_bp >= candidate_width - 1e-9
  }

  valid <- within_bounds | (hard & relaxed)
  valid[is.na(valid)] <- FALSE

  valid
}
