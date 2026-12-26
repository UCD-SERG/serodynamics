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
#'  Two of those counts leave out a value that is an artifact of the fit rather
#'  than a feature of the study. The subjects line omits `"newperson"`, the
#'  predictive distribution for a subject with no observed data, and the strata
#'  line omits `prep_strat_list()`'s `"None"`.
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
  dims <- sr_model_dims(x)
  draws <- sr_model_draws(x)
  parameters <- sr_model_values(x, "Parameter")
  isotypes <- sr_model_values(x, "Iso_type")
  # "newperson" is the predictive distribution for a subject with no observed
  # data, not one of the people in the study, so it is left out of the count
  # and the listed IDs, as the strata line leaves out the "None"
  # pseudo-stratum.
  subjects <- sr_model_values(x, "Subject", exclude = "newperson")
  strata <- sr_model_strata(x)
  decay <- attr(x, "decay_type") |>
    sr_model_scalar()
  extras <- sr_model_extras(x)

  lines <- c(
    "An sr_model" = dims,
    "Posterior draws" = draws,
    "Parameters" = parameters,
    "Antigen-isotypes" = isotypes,
    "Subjects" = subjects,
    "Strata" = strata,
    "Decay" = decay,
    "Also attached" = extras
  )
  present <- !is.na(lines)
  lines[present]
}

sr_model_dims <- function(x) {
  rows <- NROW(x) |>
    format(big.mark = ",")
  columns <- ncol(x) |>
    format(big.mark = ",")
  paste(rows, "x", columns)
}

# The sampler settings that every stratum of a fit shares, because
# run_serodynamics() passes the same arguments to each. `nParameters` is left
# out on purpose: it counts monitored nodes, which differ by stratum, and only
# the last stratum's value survives into the returned object.
sr_model_draws <- function(x) {
  chains <- sr_model_count(x, "nChains", "chain")
  draws <- sr_model_count(
    x, "nIterations",
    "retained draw per chain",
    "retained draws per chain"
  )
  discarded <- sr_model_discarded(x)
  thin <- sr_model_label(x, "nThin", "thinned by")

  parts <- c(chains, draws, discarded, thin)
  recorded <- !is.na(parts)
  parts <- parts[recorded]
  nothing_recorded <- length(parts) == 0
  if (nothing_recorded) {
    return(NA_character_)
  }
  paste(parts, collapse = ", ")
}

# The iterations JAGS ran before the first retained draw. This is one more than
# `nBurnin` for every thinning interval above 1: `ggmcmc` sets `nBurnin` to the
# first retained iteration minus `nThin`, so the attribute alone understates the
# discarded iterations by `nThin - 1`. Measured over start values 101, 201 and
# 1,001 crossed with thinning intervals 1, 2, 5 and 10, `nBurnin + nThin - 1`
# equalled the first retained iteration minus one in every case.
sr_model_discarded <- function(x) {
  burnin <- sr_model_number(x, "nBurnin")
  unrecorded <- is.na(burnin)
  if (unrecorded) {
    return(NA_character_)
  }

  # An object with no `nThin` is read as unthinned, which is what reporting
  # `nBurnin` by itself assumed.
  thin <- sr_model_number(x, "nThin")
  thin_unrecorded <- is.na(thin)
  if (thin_unrecorded) {
    thin <- 1
  }

  discarded <- burnin + thin - 1
  count <- format(discarded, big.mark = ",", trim = TRUE)
  exactly_one <- discarded == 1
  noun <- if (exactly_one) {
    "iteration discarded (adaptation and burn-in)"
  } else {
    "iterations discarded (adaptation and burn-in)"
  }
  paste(count, noun)
}

# One attribute as a single number, or NA when it is absent, missing, not a
# number, or longer than one element. The numeric counterpart of
# sr_model_scalar(), for the one line that does arithmetic on two attributes
# rather than printing one.
sr_model_number <- function(x, attribute) {
  value <- attr(x, attribute)
  not_one_value <- length(value) != 1
  if (not_one_value) {
    return(NA_real_)
  }
  not_a_number <- !is.numeric(value)
  if (not_a_number) {
    return(NA_real_)
  }
  missing_value <- is.na(value)
  if (missing_value) {
    return(NA_real_)
  }
  as.numeric(value)
}

# "2 chains", "1 chain". Both forms are given rather than derived, because the
# head word of a phrase like "retained draw per chain" is not its last word.
sr_model_count <- function(x, attribute, singular, plural = NULL) {
  value <- attr(x, attribute) |>
    sr_model_scalar()
  unrecorded <- is.na(value)
  if (unrecorded) {
    return(NA_character_)
  }
  no_plural_given <- is.null(plural)
  if (no_plural_given) {
    plural <- paste0(singular, "s")
  }
  exactly_one <- value == "1"
  noun <- if (exactly_one) singular else plural
  paste(value, noun)
}

# "thinned by 2"; NA when the attribute is absent or not a single value.
sr_model_label <- function(x, attribute, label) {
  value <- attr(x, attribute) |>
    sr_model_scalar()
  unrecorded <- is.na(value)
  if (unrecorded) {
    return(NA_character_)
  }
  paste(label, value)
}

# One attribute as a single string, or NA_character_ when it is absent, empty,
# longer than one element, or itself missing. A print method must not abort on a
# malformed object, so every attribute the header reads passes through here.
sr_model_scalar <- function(value) {
  not_one_value <- length(value) != 1
  if (not_one_value) {
    return(NA_character_)
  }
  missing_value <- is.na(value)
  if (missing_value) {
    return(NA_character_)
  }
  format(value, big.mark = ",", trim = TRUE)
}

# The distinct values of one column, truncated so that a model with hundreds of
# subjects does not print hundreds of IDs. `exclude` drops a pseudo-value that
# is an artifact of how the model was fitted rather than one of the things the
# line counts.
sr_model_values <- function(x, column, max_shown = 5, exclude = character()) {
  columns <- names(x)
  absent <- !column %in% columns
  if (absent) {
    return(NA_character_)
  }

  values <- x[[column]]
  values <- unique(values)
  values <- setdiff(values, exclude)
  count <- length(values)
  none <- count == 0
  if (none) {
    return(NA_character_)
  }

  shown <- utils::head(values, max_shown)
  listed <- paste(shown, collapse = ", ")
  truncated <- count > max_shown
  if (truncated) {
    hidden <- count - max_shown
    hidden <- format(hidden, big.mark = ",")
    listed <- paste0(listed, ", and ", hidden, " more")
  }

  total <- format(count, big.mark = ",")
  paste0(total, " (", listed, ")")
}

# The stratification variable is an attribute and the strata themselves are a
# column, so the line names the variable where the object remembers it. An
# unstratified fit still carries a `Stratification` column, holding
# `prep_strat_list()`'s pseudo-stratum "None", and reports no strata at all.
sr_model_strata <- function(x) {
  strat <- attr(x, "strat") |>
    sr_model_scalar()
  no_strat <- is.na(strat)

  column <- x[["Stratification"]]
  column <- unique(column)
  column <- as.character(column)
  pseudo_stratum <- identical(column, "None")

  unstratified <- no_strat && pseudo_stratum
  if (unstratified) {
    return(NA_character_)
  }

  strata <- sr_model_values(x, "Stratification")
  no_column <- is.na(strata)
  unnamed <- no_column || no_strat
  if (unnamed) {
    return(strata)
  }
  paste0(strat, ": ", strata)
}

# The optional attributes, which are large enough that whether they are present
# is worth stating: `jags.post` (with_post), `population_params`
# (with_pop_params), `original_data`, and `priors`.
sr_model_extras <- function(x) {
  optional <- c("jags.post", "population_params", "original_data", "priors")
  attached <- attributes(x)
  attached <- names(attached)
  present <- optional[optional %in% attached]
  none <- length(present) == 0
  if (none) {
    return(NA_character_)
  }
  paste(present, collapse = ", ")
}
