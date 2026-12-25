#' @title Describe an `sr_model` object when it is printed
#' @description
#'  `tbl_sum.sr_model()` supplies the header that [tibble::tbl_df]'s print
#'  method shows above the first rows of an `sr_model` object, so that printing
#'  the output of [run_serodynamics()] reports how the samples were drawn
#'  instead of only how many rows the tibble has.
#'
#'  The header reports the dimensions of the sample, the MCMC settings
#'  ([run_serodynamics()]'s `nchain`, `nmc`, `nadapt`, and `niter`, as recorded
#'  in the object's attributes), the parameters, antigen-isotypes, subjects,
#'  and strata present, the decay function, and which optional attributes
#'  ([run_serodynamics()]'s `with_post` and `with_pop_params`, among others)
#'  are attached.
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
    "Decay" = attr(x, "decay_type"),
    "Also attached" = sr_model_extras(x)
  )
  lines[!is.na(lines)]
}

# `NROW()` rather than `nrow()`, so that a zero-column sr_model still reports a
# row count rather than NULL.
sr_model_dims <- function(x) {
  paste(
    format(NROW(x), big.mark = ","),
    "x",
    format(ncol(x), big.mark = ",")
  )
}

# The ggmcmc-style attributes that run_serodynamics() records. `nParameters`
# counts monitored nodes (one per subject, parameter and antigen-isotype), which
# is not the number of distinct entries in the `Parameter` column, so it is
# reported here with the other sampler settings rather than beside them.
sr_model_draws <- function(x) {
  settings <- c("nChains", "nIterations", "nBurnin", "nThin", "nParameters")
  if (!any(settings %in% names(attributes(x)))) {
    return(NA_character_)
  }
  parts <- c(
    chains = sr_model_count(x, "nChains", "chain"),
    iterations = sr_model_count(x, "nIterations", "iteration"),
    burnin = sr_model_label(x, "nBurnin", "burn-in"),
    thin = sr_model_label(x, "nThin", "thinned by"),
    monitored = sr_model_count(x, "nParameters", "monitored node")
  )
  paste(parts[!is.na(parts)], collapse = ", ")
}

# "2 chains", "1 chain"; NA when the attribute is absent.
sr_model_count <- function(x, attribute, noun) {
  value <- attr(x, attribute)
  if (is.null(value)) {
    return(NA_character_)
  }
  paste(
    format(value, big.mark = ","),
    if (value == 1) noun else paste0(noun, "s")
  )
}

# "burn-in 199"; NA when the attribute is absent.
sr_model_label <- function(x, attribute, label) {
  value <- attr(x, attribute)
  if (is.null(value)) {
    return(NA_character_)
  }
  paste(label, format(value, big.mark = ","))
}

# The distinct values of one column, truncated so that a model with hundreds of
# subjects does not print hundreds of IDs.
sr_model_values <- function(x, column, max_shown = 5) {
  if (!column %in% names(x)) {
    return(NA_character_)
  }
  values <- unique(x[[column]])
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
# column, so the line names the variable where the object remembers it.
sr_model_strata <- function(x) {
  strata <- sr_model_values(x, "Stratification")
  strat <- attr(x, "strat")
  if (is.na(strata) || length(strat) != 1 || is.na(strat)) {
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
