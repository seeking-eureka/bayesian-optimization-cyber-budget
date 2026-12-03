# Control response curves, effect map and multipliers.

#' Effect delivered by a control at a given incremental spend.
#' Diminishing returns: the remaining gap above the current baseline closes
#' as spend / (spend + k50).
#' @param spend incremental spend (USD)
#' @param max_effect maximum achievable reduction (share, e.g. EDR_FREQ_MAX)
#' @param k50 spend that closes half of the remaining gap (e.g. EDR_K50)
#' @param baseline share of maximum effect already in place (e.g. EDR_BASELINE)
#' @return incremental reduction (share) relative to today
response_effect <- function(spend, max_effect, k50, baseline = 0) {
  achieved_today <- baseline
  achieved_new   <- baseline + (1 - baseline) * spend / (spend + k50)
  max_effect * (achieved_new - achieved_today)
}

#' Split an `applies_to` field into scenario codes, expanding "all".
#' @param x applies_to string, e.g. "RAN; DB" or "all"
#' @param scenarios all scenario codes
#' @return character vector
parse_applies <- function(x, scenarios) {
  s <- trimws(strsplit(x, ";")[[1]])
  if (identical(s, "all")) scenarios else s
}

#' Lever-to-scenario effect map built from the register's control_effect rows.
#' A row is a frequency effect if its ID contains "_FREQ_", severity if "_SEV_".
#' @param reg assumptions register
#' @param cfg study configuration
#' @param levers levers to include (default: active levers only)
#' @return data frame with lever, param_id, type ("freq"/"sev"), scenario
effect_map <- function(reg, cfg, levers = active_levers(cfg)) {
  r <- reg[reg$block == "control_effect" & reg$lever %in% levers, ]
  sc <- scenario_codes(cfg)
  rows <- lapply(seq_len(nrow(r)), function(i) {
    type <- if (grepl("_FREQ_", r$param_id[i])) "freq" else if (grepl("_SEV_", r$param_id[i])) "sev" else NA
    data.frame(lever = r$lever[i], param_id = r$param_id[i], type = type,
               scenario = parse_applies(r$applies_to[i], sc))
  })
  out <- do.call(rbind, rows)
  out[!is.na(out$type), ]
}

#' Overlap pairs from the register's interaction rows.
#' OVERLAP_HARD_PATCH applies to frequency, OVERLAP_EDR_LOG to severity.
#' @param reg assumptions register
#' @return list of list(type, a, b, w)
overlap_pairs <- function(reg) {
  list(list(type = "freq", a = "HARD", b = "PATCH", w = param(reg, "OVERLAP_HARD_PATCH")),
       list(type = "sev",  a = "EDR",  b = "LOG",   w = param(reg, "OVERLAP_EDR_LOG")))
}

#' Symmetric combined reduction of two overlapping levers.
#' r_pair = (1 - w) (1 - (1 - rA)(1 - rB)) + w max(rA, rB): w = 0 is independence,
#' w = 1 credits only the larger effect. The result does not depend on lever order.
#' @param ra,rb individual reductions
#' @param w overlap weight in [0, 1]
#' @return combined reduction
pair_reduction <- function(ra, rb, w) (1 - w) * (1 - (1 - ra) * (1 - rb)) + w * max(ra, rb)

#' Combine per-lever reductions into a multiplier, removing double counting.
#' Each overlapping pair present in `reductions` is replaced by its symmetric pair
#' reduction; the result is then combined multiplicatively with the other levers.
#' @param reductions named numeric vector of reductions (shares) by lever
#' @param overlaps list of list(a, b, w)
#' @return multiplier, in (0, 1]
combine_to_multiplier <- function(reductions, overlaps = list()) {
  for (o in overlaps) {
    if (all(c(o$a, o$b) %in% names(reductions))) {
      rp <- pair_reduction(reductions[[o$a]], reductions[[o$b]], o$w)
      reductions <- c(reductions[setdiff(names(reductions), c(o$a, o$b))], stats::setNames(rp, paste(o$a, o$b, sep = "+")))
    }
  }
  prod(1 - reductions)
}

#' Alias kept from the skeleton: total reduction 1 - multiplier, with an
#' optional overlap weight applied symmetrically to a pair of reductions.
#' @param reductions numeric vector of reductions
#' @param overlap overlap weight for a pair of reductions
#' @return combined reduction (share)
combine_reductions <- function(reductions, overlap = 0) {
  if (is.null(names(reductions))) names(reductions) <- paste0("l", seq_along(reductions))
  ov <- if (length(reductions) == 2 && overlap > 0)
    list(list(a = names(reductions)[1], b = names(reductions)[2], w = overlap)) else list()
  1 - combine_to_multiplier(reductions, ov)
}

#' Convert a budget allocation into frequency and severity multipliers by scenario.
#' Levers missing from `alloc` count as zero spend.
#' @param alloc named numeric vector of USD by lever
#' @param reg assumptions register
#' @param cfg study configuration
#' @param levers levers whose effects are modeled (default: active levers)
#' @param emap optional precomputed effect_map()
#' @return list(freq_mult, sev_mult), named vectors by scenario in (0, 1]
allocation_to_multipliers <- function(alloc, reg, cfg, levers = active_levers(cfg),
                                      emap = effect_map(reg, cfg, levers)) {
  sc <- scenario_codes(cfg)
  spend <- stats::setNames(numeric(length(levers)), levers)
  common <- intersect(names(alloc), levers)
  spend[common] <- pmax(alloc[common], 0)
  emap$r <- mapply(function(lv, pid) {
    response_effect(spend[[lv]], param(reg, pid), param(reg, paste0(lv, "_K50")),
                    param(reg, paste0(lv, "_BASELINE")))
  }, emap$lever, emap$param_id)
  ov <- overlap_pairs(reg)
  mult <- function(type) {
    vapply(sc, function(s) {
      e <- emap[emap$type == type & emap$scenario == s, ]
      if (!nrow(e)) return(1)
      combine_to_multiplier(stats::setNames(e$r, e$lever), Filter(function(o) o$type == type, ov))
    }, numeric(1))
  }
  list(freq_mult = mult("freq"), sev_mult = mult("sev"))
}

#' Lever-by-scenario matrix for the Model page: which effects each lever has.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param levers levers to show (default: active plus candidate)
#' @return data frame, one row per lever, one column per scenario
lever_scenario_matrix <- function(reg, cfg,
                                  levers = active_levers(cfg, include = candidate_levers(cfg))) {
  em <- effect_map(reg, cfg, levers)
  sc <- scenario_codes(cfg)
  cell <- function(lv, s) {
    e <- em[em$lever == lv & em$scenario == s, ]
    parts <- c(
      if (any(e$type == "freq")) sprintf("Frequency %.0f%%", 100 * param(reg, e$param_id[e$type == "freq"][1])),
      if (any(e$type == "sev"))  sprintf("Severity %.0f%%",  100 * param(reg, e$param_id[e$type == "sev"][1])))
    if (length(parts)) paste(parts, collapse = "; ") else "—"
  }
  out <- data.frame(Lever = vapply(levers, function(l) cfg$levers[[l]]$label, ""),
                    Status = vapply(levers, function(l) cfg$levers[[l]]$status, ""))
  for (s in sc) out[[s]] <- vapply(levers, cell, "", s = s)
  rownames(out) <- NULL
  out
}
