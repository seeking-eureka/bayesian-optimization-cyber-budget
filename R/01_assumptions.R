# Assumptions register: read, validate, look up and display.

register_cols <- c("param_id", "block", "lever", "parameter", "applies_to", "unit",
                   "base", "low", "high", "uncertainty_dist", "evidence_grade",
                   "sources", "rationale", "status", "freq_basis")
grade_levels  <- c("strong", "moderate", "weak", "expert", "gap", "design")
status_levels <- c("active", "candidate", "excluded", "cross-check")
dist_levels   <- c("fixed", "uniform", "loguniform", "triangular")
share_units   <- c("share", "quantile")
freq_bases    <- c("insurance", "public_disclosure", "survey")

read_register <- function(path) {
  reg <- utils::read.csv(path, stringsAsFactors = FALSE, na.strings = "",
                         check.names = FALSE)
  reg[is.na(reg)] <- ""
  for (k in c("base", "low", "high")) reg[[k]] <- as.numeric(reg[[k]])
  reg
}

#' Validate the register. Returns a data frame of problems (empty if clean)
#' and stops on hard errors so a bad register never renders silently.
validate_register <- function(reg, bib_path = NULL) {
  issues <- list()
  add <- function(id, msg) issues[[length(issues) + 1]] <<- data.frame(param_id = id, issue = msg)

  miss <- setdiff(register_cols, names(reg))
  if (length(miss)) stop("Register is missing columns: ", paste(miss, collapse = ", "))
  dup <- reg$param_id[duplicated(reg$param_id)]
  if (length(dup)) stop("Duplicate param_id values: ", paste(dup, collapse = ", "))

  for (i in seq_len(nrow(reg))) {
    r <- reg[i, ]
    if (any(is.na(c(r$base, r$low, r$high)))) add(r$param_id, "non-numeric base, low or high")
    else if (!(r$low <= r$base && r$base <= r$high)) add(r$param_id, "requires low <= base <= high")
    if (!r$evidence_grade %in% grade_levels) add(r$param_id, paste("unknown evidence grade:", r$evidence_grade))
    if (!r$status %in% status_levels) add(r$param_id, paste("unknown status:", r$status))
    if (!r$uncertainty_dist %in% dist_levels) add(r$param_id, paste("unknown distribution:", r$uncertainty_dist))
    if (r$unit %in% share_units && (r$low < 0 || r$high > 1)) add(r$param_id, "share outside [0, 1]")
    if (r$uncertainty_dist == "loguniform" && r$low <= 0) add(r$param_id, "loguniform needs low > 0")
    if (!r$evidence_grade %in% c("design", "expert", "gap") && r$sources == "")
      add(r$param_id, "evidence graded above expert judgment but no source given")
  }

  # Under-reporting corrections apply only to public-disclosure counts (review M2).
  fr <- reg[grepl("^FREQ_", reg$param_id), ]
  for (k in seq_len(nrow(fr))) {
    s <- sub("^FREQ_", "", fr$param_id[k])
    if (!fr$freq_basis[k] %in% freq_bases) add(fr$param_id[k], paste("unknown or missing freq_basis:", fr$freq_basis[k]))
    u <- reg$base[reg$param_id == paste0("UNDERREPORT_", s)]
    if (!length(u)) stop("Missing UNDERREPORT_", s, " row for ", fr$param_id[k])
    if (fr$freq_basis[k] == "insurance" && u != 1)
      stop(fr$param_id[k], " is insurance-based, so UNDERREPORT_", s, " must equal 1 (it is ", u, ").")
  }

  if (!is.null(bib_path) && file.exists(bib_path)) {
    bib <- readLines(bib_path, warn = FALSE)
    keys <- sub("^@[A-Za-z]+\\{([^,]+),.*$", "\\1", grep("^@", bib, value = TRUE))
    used <- unique(trimws(unlist(strsplit(reg$sources[reg$sources != ""], ";"))))
    for (k in setdiff(used, keys)) add("(sources)", paste("citation key not in references.bib:", k))
  }

  out <- if (length(issues)) do.call(rbind, issues) else data.frame(param_id = character(), issue = character())
  hard <- grepl("low <= base|non-numeric|share outside|loguniform", out$issue)
  if (any(hard)) stop("Register failed validation:\n",
                      paste(out$param_id[hard], out$issue[hard], sep = ": ", collapse = "\n"))
  out
}

#' Look up one parameter value. which = "base", "low" or "high".
param <- function(reg, id, which = "base") {
  v <- reg[reg$param_id == id, which]
  if (!length(v)) stop("Unknown parameter: ", id)
  v
}

#' Draw parameter sets for robustness runs (Plan Section 12).
#' Returns an n x p matrix of draws for the active, uncertain parameters.
draw_parameters <- function(reg, n, status = c("active")) {
  r <- reg[reg$status %in% status & reg$uncertainty_dist != "fixed", ]
  draw1 <- function(lo, mode, hi, dist) switch(dist,
    uniform    = stats::runif(n, lo, hi),
    loguniform = exp(stats::runif(n, log(lo), log(hi))),
    triangular = { u <- stats::runif(n); c <- (mode - lo) / (hi - lo)
                   ifelse(u < c, lo + sqrt(u * (hi - lo) * (mode - lo)),
                                 hi - sqrt((1 - u) * (hi - lo) * (hi - mode))) })
  m <- mapply(draw1, r$low, r$base, r$high, r$uncertainty_dist)
  m <- matrix(m, nrow = n); colnames(m) <- r$param_id
  m
}

fmt_value <- function(x, unit) {
  if (unit == "USD") {
    if (abs(x) >= 1e9) return(sprintf("$%.2fB", x / 1e9))
    if (abs(x) >= 1e6) return(sprintf("$%.2fM", x / 1e6))
    if (abs(x) >= 1e3) return(sprintf("$%.0fK", x / 1e3))
    return(sprintf("$%.0f", x))
  }
  if (unit %in% c("share", "quantile")) return(sprintf("%.0f%%", 100 * x))
  if (unit == "events/yr") return(sprintf("%.3f", x))
  format(x, big.mark = ",", trim = TRUE)
}

#' Pandoc citation string from a "key1; key2" source field.
cite_sources <- function(s) {
  if (s == "") return("")
  keys <- trimws(strsplit(s, ";")[[1]])
  paste0("[", paste0("@", keys, collapse = "; "), "]")
}

#' Display table for one or more register blocks.
register_table <- function(reg, blocks, caption = NULL) {
  r <- reg[reg$block %in% blocks, ]
  d <- data.frame(
    ID        = paste0("`", r$param_id, "`"),
    Parameter = r$parameter,
    Applies   = r$applies_to,
    Base      = mapply(fmt_value, r$base, r$unit),
    Range     = paste(mapply(fmt_value, r$low, r$unit), "to", mapply(fmt_value, r$high, r$unit)),
    Evidence  = paste0("[", r$evidence_grade, "]{.grade-", r$evidence_grade, "}"),
    Sources   = vapply(r$sources, cite_sources, character(1)),
    Status    = r$status,
    check.names = FALSE, stringsAsFactors = FALSE)
  knitr::kable(d, caption = caption, row.names = FALSE)
}

#' Rationale table (kept separate so the main tables stay readable).
rationale_table <- function(reg, blocks) {
  r <- reg[reg$block %in% blocks, ]
  knitr::kable(data.frame(ID = paste0("`", r$param_id, "`"), Rationale = r$rationale),
               row.names = FALSE)
}

#' Count of parameters by evidence grade and block.
grade_summary <- function(reg) {
  tab <- table(factor(reg$block, levels = unique(reg$block)),
               factor(reg$evidence_grade, levels = grade_levels))
  d <- as.data.frame.matrix(tab)
  d <- cbind(Block = rownames(d), d, Total = rowSums(d))
  knitr::kable(d, row.names = FALSE)
}

#' Parameters the evidence does not support (for the executive summary box).
gap_rows <- function(reg) reg[reg$evidence_grade %in% c("gap", "expert") & reg$status == "active" &
                              reg$block %in% c("control_effect", "severity", "frequency", "interaction"), ]

#' Levers that enter the main search. Every lever list goes through here so
#' candidate (ID) and excluded (TRAIN) levers cannot leak into the optimization.
#' @param cfg study configuration
#' @param include extra levers to add (e.g. "ID" for the identity case)
#' @return character vector of lever codes
active_levers <- function(cfg, include = character()) {
  st <- vapply(cfg$levers, function(l) l$status, "")
  c(names(st)[st == "active"], setdiff(include, names(st)[st == "active"]))
}

#' Levers held as candidates (sensitivity cases only).
#' @param cfg study configuration
#' @return character vector of lever codes
candidate_levers <- function(cfg) {
  st <- vapply(cfg$levers, function(l) l$status, "")
  names(st)[st == "candidate"]
}

#' Apply one robustness draw to the register by replacing base values.
#' @param reg assumptions register
#' @param draw named numeric vector (one row of draw_parameters())
#' @return register with the drawn values as base
apply_draw <- function(reg, draw) {
  i <- match(names(draw), reg$param_id)
  if (anyNA(i)) stop("Unknown parameters in draw: ", paste(names(draw)[is.na(i)], collapse = ", "))
  reg$base[i] <- unname(draw)
  reg
}

#' Risk appetite on TVaR95 under the configured rule.
#' "fixed" uses ORG_APPETITE_TVAR95; "ratio" uses appetite$ratio x zero-spend TVaR95.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param zero_tvar zero-spend TVaR95 (USD), needed for the ratio rule
#' @return appetite (USD)
appetite_value <- function(reg, cfg, zero_tvar = NULL) {
  rule <- cfg$appetite$rule %||% "fixed"
  if (rule == "ratio") {
    if (is.null(zero_tvar)) stop("The ratio appetite rule needs the zero-spend TVaR95.")
    return(cfg$appetite$ratio * zero_tvar)
  }
  param(reg, "ORG_APPETITE_TVAR95")
}

`%||%` <- function(a, b) if (is.null(a)) b else a
