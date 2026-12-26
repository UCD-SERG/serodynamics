#' Prepare data for Stan
#'
#' @param dataframe a [data.frame] containing case data
#' @param biomarker_column [character] string indicating
#' which column contains antigen-isotype names
#' @param verbose whether to produce verbose messaging
#'
#' @returns a `prepped_stan_data` object (a named [list]) with the following
#'   elements ready for passing to CmdStanR:
#'   - `nsubj`: integer, number of subjects
#'   - `n_antigen_isos`: integer, number of antigen-isotype combinations
#'   - `n_params`: integer, number of curve parameters (always 5: y0, y1, t1,
#'     alpha, shape)
#'   - `nsmpl`: integer vector of length `nsubj`, number of observations per
#'     subject
#'   - `max_nsmpl`: integer, maximum of `nsmpl` (determines array dimensions)
#'   - `smpl_t`: numeric matrix `[nsubj, max_nsmpl]` of observation times.
#'     Positions beyond `nsmpl[subj]` are padded with **0** (not `NA`).
#'   - `logy`: numeric array `[nsubj, max_nsmpl, n_antigen_isos]` of log
#'     antibody values. Positions beyond `nsmpl[subj]` are padded with **0**.
#'     Unlike the JAGS output from [prep_data()], which uses `NA` for padding,
#'     Stan requires numeric values; the model ignores padded entries by
#'     looping only up to `nsmpl[subj]`.
#' @export
#'
#' @examples
#' set.seed(1)
#' raw_data <-
#'   serocalculator::typhoid_curves_nostrat_100 |>
#'   sim_case_data(n = 5)
#' prepped_data <- prep_data_stan(raw_data)
#'
#' @seealso [sample_predictive_stan()] for posterior predictive
#'   sampling with Stan models
prep_data_stan <- function(
  dataframe,
  biomarker_column = get_biomarker_names_var(dataframe),
  verbose = FALSE
) {
  # First use existing prep_data function to get the base structure
  jags_data <- prep_data(
    dataframe = dataframe,
    biomarker_column = biomarker_column,
    verbose = verbose,
    add_newperson = FALSE  # Force FALSE for Stan
  )

  # jags_data arrays are padded with NA, so look for NA in the original data
  check_no_missing_input(dataframe)
  check_any_observations(jags_data$nsmpl)

  nsmpl <- as.integer(jags_data$nsmpl)
  max_nsmpl <- max(nsmpl)
  smpl_t <- pad_stan_times(jags_data, max_nsmpl)
  logy <- pad_stan_logy(jags_data, max_nsmpl)

  stan_class <- c("prepped_stan_data", "list")
  list(
    nsubj = jags_data$nsubj,
    n_antigen_isos = jags_data$n_antigen_isos,
    n_params = 5,  # y0, y1, t1, alpha, shape
    nsmpl = nsmpl,
    max_nsmpl = max_nsmpl,
    smpl_t = smpl_t,
    logy = logy
  ) |>
    structure(
      class = stan_class,
      # Kept in the order the model uses, for predictions
      antigens = attributes(jags_data)$antigens,
      n_antigens = attributes(jags_data)$n_antigens,
      ids = attributes(jags_data)$ids
    )
}
