#' @title Rebuild a precision matrix from its long-format rows
#'
#' @description
#' `unpack_jags()` encodes the two indices of `prec.par`
#' by pasting the recoded parameter names together with `", "`,
#' so a diagonal entry appears as `"log(alpha), log(alpha)"`.
#' This function reverses that encoding
#' and returns the matrix for a single posterior draw.
#'
#' @param rows A [data.frame] of `prec.par` rows
#'   for a single posterior draw,
#'   with columns `Parameter` and `value`.
#' @param par_names A character vector giving the parameter order,
#'   taken from the `mu.par` rows of the same draw.
#' @inheritParams draw_new_individual_params
#'
#' @returns A square numeric matrix with dimnames `par_names`.
#'
#' @keywords internal
#' @noRd
rebuild_prec_matrix <- function(rows,
                                par_names,
                                call = rlang::caller_env()) {
  n_par <- length(par_names)
  n_cells <- n_par^2
  n_rows <- nrow(rows)
  wrong_row_count <- n_rows != n_cells
  
  if (wrong_row_count) {
    cli::cli_abort(
      "Expected {.val {n_cells}} {.field prec.par} entries
       but found {.val {n_rows}}.",
      class = "rebuild_prec_matrix_wrong_count_error",
      call = call
    )
  }
  
  label_parts <- strsplit(rows$Parameter, ", ", fixed = TRUE)
  
  n_label_parts <- lengths(label_parts)
  malformed <- n_label_parts != 2L
  any_malformed <- any(malformed)
  if (any_malformed) {
    malformed_msg <- c(
      "Could not split {.val {sum(malformed)}} {.field prec.par}
       label{?s} into two parameter names.",
      "i" = "First offending label:
             {.val {rows$Parameter[malformed][1]}}."
    )
    cli::cli_abort(
      malformed_msg,
      class = "rebuild_prec_matrix_malformed_label_error",
      call = call
    )
  }
  
  label_names <- unlist(label_parts)
  label_positions <- match(label_names, par_names)
  # Each label contributes its row name, then its column name.
  row_then_col <- c(TRUE, FALSE)
  is_row_name <- rep(row_then_col, times = n_cells)
  row_position <- label_positions[is_row_name]
  col_position <- label_positions[!is_row_name]
  # Column-major position of each label's cell in the matrix.
  cell_position <- row_position + n_par * (col_position - 1L)
  
  has_unknown_name <- anyNA(cell_position)
  if (has_unknown_name) {
    cli::cli_abort(
      "Some {.field prec.par} labels name parameters
       absent from {.field mu.par}.",
      class = "rebuild_prec_matrix_unknown_parameter_error",
      call = call
    )
  }
  
  # The count check above cannot catch a repeated cell,
  # which would leave another cell of the matrix unfilled.
  has_repeated_cell <- anyDuplicated(cell_position) > 0L
  if (has_repeated_cell) {
    cli::cli_abort(
      "Each {.field prec.par} cell must appear exactly once.",
      class = "rebuild_prec_matrix_repeated_cell_error",
      call = call
    )
  }
  
  # The checks above make `cell_position` cover every cell exactly once,
  # so sorting by it puts `value` in the order `matrix()` fills.
  fill_order <- order(cell_position)
  ordered_values <- rows$value[fill_order]
  par_dimnames <- list(par_names, par_names)
  precision <- matrix(ordered_values, nrow = n_par, dimnames = par_dimnames)
  
  return(precision)
}
