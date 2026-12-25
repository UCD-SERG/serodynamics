#' @title Describe an `sr_model` object when it is printed
#' @description
#'  `tbl_sum.sr_model()` supplies the header that [tibble::tbl_df]'s print
#'  method shows above the first rows of an `sr_model` object, so that printing
#'  the output of [run_serodynamics()] reports how the samples were drawn
#'  instead of only how many rows the tibble has.
#'
#'  The header reports the dimensions of the sample; the sampler settings that
#'  [run_serodynamics()] records on the object, namely its `nchain` argument,
#'  the retained draws per chain (`nmc`), the iterations JAGS discarded before
#'  the first retained draw (`nadapt` and `nburn` together), and the thinning
#'  interval (`niter` divided by `nmc`); the parameters, antigen-isotypes,
#'  subjects, and strata present; the decay function; and which of the optional
#'  attributes ([run_serodynamics()]'s `with_post` and `with_pop_params`, among
#'  others) are attached.
#'
#'  It deliberately omits the `nParameters` attribute, which counts monitored
#'  nodes. For a stratified model that attribute describes only the last
#'  stratum fitted, so it cannot be reported as a property of the whole object.
#'
#'  Lines whose information is not present are omitted rather than shown empty,
#'  so a subset of an `sr_model` that no longer carries, say, a
#'  `Stratification` column prints without a strata line.
#' @param x An `sr_model` object returned by [run_serodynamics()].
#' @param ... Not used; present for consistency with [tibble::tbl_sum()].
#' @returns A named [character] vector of header lines. Each element is printed
#'  as `# <name>: <value>`.
#' @examples
#' nepal_sees_jags_output
#' @importFrom tibble tbl_sum
#' @export
tbl_sum.sr_model <- function(x, ...) {
  lines <- c(
    "An sr_model" = sr_model_dims(x),
    "Posterior draws" = sr_model_draws(x),
    "Parameters" = sr_model_values(x, "Parameter"),
    "Antigen-isotypes" = sr_model_values(x, "Iso_type"),
    "Subjects" = sr_model_values(x, "Subject"),
    "Strata" = sr_model_strata(x),
    "Decay" = sr_model_scalar(attr(x, "decay_type")),
    "Also attached" = sr_model_extras(x)
  )
  lines[!is.na(lines)]
}

sr_model_dims <- function(x) {
  paste(
    format(NROW(x), big.mark = ","),
    "x",
    format(ncol(x), big.mark = ",")
  )
}

# The sampler settings that every stratum of a fit shares, because
# run_serodynamics() passes the same arguments to each. `nParameters` is left
# out on purpose: it counts monitored nodes, which differ by stratum, and only
# the last stratum's value survives into the returned object.
sr_model_draws <- function(x) {
  parts <- c(
    chains = sr_model_count(x, "nChains", "chain"),
    draws = sr_model_count(
      x, "nIterations",
      "retained draw per chain", "retained draws per chain"
    ),
    discarded = sr_model_count(
      x, "nBurnin",
      "iteration discarded (adaptation and burn-in)",
      "iterations discarded (adaptation and burn-in)"
    ),
    thin = sr_model_label(x, "nThin", "thinned by")
  )
  parts <- parts[!is.na(parts)]
  if (length(parts) == 0) {
    return(NA_character_)
  }
  paste(parts, collapse = ", ")
}

# "2 chains", "1 chain". Both forms are given rather than derived, because the
# head word of a phrase like "retained draw per chain" is not its last word.
sr_model_count <- function(
  x,
  attribute,
  singular,
  plural = paste0(singular, "s")
) {
  value <- sr_model_scalar(attr(x, attribute))
  if (is.na(value)) {
    return(NA_character_)
  }
  paste(value, if (value == "1") singular else plural)
}

# "thinned by 2"; NA when the attribute is absent or not a single value.
sr_model_label <- function(x, attribute, label) {
  value <- sr_model_scalar(attr(x, attribute))
  if (is.na(value)) {
    return(NA_character_)
  }
  paste(label, value)
}

# One attribute as a single string, or NA_character_ when it is absent, empty,
# longer than one element, or itself missing. A print method must not abort on a
# malformed object, so every attribute the header reads passes through here.
sr_model_scalar <- function(value) {
  if (length(value) != 1 || is.na(value)) {
    return(NA_character_)
  }
  format(value, big.mark = ",", trim = TRUE)
}

# The distinct values of one column, truncated so that a model with hundreds of
# subjects does not print hundreds of IDs.
sr_model_values <- function(x, column, max_shown = 5) {
  if (!column %in% names(x)) {
    return(NA_character_)
  }
  values <- unique(x[[column]])
  if (length(values) == 0) {
    return(NA_character_)
  }
  listed <- paste(utils::head(values, max_shown), collapse = ", ")
  if (length(values) > max_shown) {
    listed <- paste0(
      listed, ", and ", format(length(values) - max_shown, big.mark = ","),
      " more"
    )
  }
  paste0(format(length(values), big.mark = ","), " (", listed, ")")
}

# The stratification variable is an attribute and the strata themselves are a
# column, so the line names the variable where the object remembers it. An
# unstratified fit still carries a `Stratification` column, holding
# `prep_strat_list()`'s pseudo-stratum "None", and reports no strata at all.
sr_model_strata <- function(x) {
  strat <- sr_model_scalar(attr(x, "strat"))
  present <- as.character(unique(x[["Stratification"]]))
  if (is.na(strat) && identical(present, "None")) {
    return(NA_character_)
  }
  strata <- sr_model_values(x, "Stratification")
  if (is.na(strata) || is.na(strat)) {
    return(strata)
  }
  paste0(strat, ": ", strata)
}

# The optional attributes, which are large enough that whether they are present
# is worth stating: `jags.post` (with_post), `population_params`
# (with_pop_params), `original_data`, and `priors`.
sr_model_extras <- function(x) {
  optional <- c("jags.post", "population_params", "original_data", "priors")
  present <- optional[optional %in% names(attributes(x))]
  if (length(present) == 0) {
    return(NA_character_)
  }
  paste(present, collapse = ", ")
}
