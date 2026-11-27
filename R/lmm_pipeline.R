#' Fit, select, predict, and plot a linear mixed model trajectory
#'
#' Runs a linear mixed model trajectory pipeline. The function can optionally
#' select the functional form of time, test candidate time interactions or a
#' user-supplied set of candidate terms, fit the final model, estimate marginal
#' predicted trajectories averaged over the observed covariate distribution, and
#' plot the results.
#'
#' @param df A data frame containing all variables used in the model.
#' @param d_var Character string giving the dependent variable.
#' @param terms_to_keep Character vector of fixed-effect terms that should always
#'   be retained in the model. If exposure-specific trajectories are desired,
#'   the exposure main effect should usually be included here.
#' @param re Character string giving the random-effects part of the model, for
#'   example `"(1 | idauniq)"` or `"(time | idauniq)"`.
#' @param term_df Optional data frame of candidate fixed-effect terms for
#'   backward selection. Rows define the order of testing, from lower-order to
#'   higher-order terms. Columns group related terms that should be retained
#'   together if the highest-order term is selected. Cannot be supplied together
#'   with `time_interactions`.
#' @param time_var Character string giving the time variable.
#' @param poly_degrees Integer vector of length two or more giving the range of
#'   polynomial time terms to test, using the minimum and maximum values. For
#'   example, `c(2, 3)` tests quadratic and cubic time terms while retaining
#'   linear time outside the selection step.
#' @param time_interactions Optional character vector of variables for which
#'   interactions with selected time terms should be tested. Cannot be supplied
#'   together with `term_df`.
#' @param time_vals Numeric vector of time values at which marginal predictions
#'   should be estimated.
#' @param exposure Character string giving the exposure or grouping variable for
#'   marginal predictions and plotting. This variable is not automatically added
#'   to the model; include it in `terms_to_keep` if exposure-specific trajectories
#'   are required.
#' @param exposure_vals Vector of exposure values at which marginal predictions
#'   should be estimated.
#' @param x_min Minimum x-axis value for the trajectory plot. Defaults to `0`.
#' @param x_max Maximum x-axis value for the trajectory plot.
#' @param y_min Minimum y-axis value for the trajectory plot. Defaults to `0`.
#' @param y_max Maximum y-axis value for the trajectory plot.
#' @param x_lab Character string giving the x-axis label. Defaults to `""`.
#' @param y_lab Character string giving the y-axis label. Defaults to `""`.
#' @param cols Vector of colours for trajectory groups. Defaults to black for all
#'   exposure values.
#' @param cis Logical. If `TRUE`, confidence intervals are plotted. Defaults to
#'   `TRUE`.
#' @param transparency Numeric value passed to [plot_traj()] controlling
#'   confidence interval transparency. Defaults to `14`.
#' @param cex_text Numeric value passed to [plot_traj()] controlling text size.
#'   Defaults to `1`.
#' @param time_select Logical. If `TRUE`, candidate polynomial time terms are
#'   selected using [bselection()]. If `FALSE`, all time terms up to the maximum
#'   polynomial degree are retained. Defaults to `FALSE`.
#' @param all_interactions Logical. Only used when `time_interactions` is
#'   supplied. If `FALSE`, interactions with time terms outside the tested
#'   polynomial range are retained, and interactions with tested time terms are
#'   selected. If `TRUE`, interactions with all retained time terms are tested.
#'   Defaults to `FALSE`.
#'
#' @return A list with three elements:
#' \describe{
#'   \item{keep_terms}{Character vector of fixed-effect terms retained in the
#'   final model.}
#'   \item{margins}{Marginal predicted trajectories from
#'   [marginaleffects::avg_predictions()].}
#'   \item{fit}{The final fitted model object returned by [lmerTest::lmer()].}
#' }
#'
#' @details
#' The function runs the model-fitting workflow in several stages.
#'
#' First, polynomial terms for `time_var` are constructed up to the maximum value
#' in `poly_degrees`. For example, if `time_var = "time"` and
#' `poly_degrees = c(2, 3)`, the candidate time terms are `"I(time^2)"` and
#' `"I(time^3)"`. Terms below the minimum polynomial degree are treated as
#' always retained. Thus, with `poly_degrees = c(2, 3)`, the linear time term is
#' retained and the quadratic and cubic terms are tested. With
#' `poly_degrees = c(1, 3)`, the linear, quadratic, and cubic time terms are all
#' tested.
#'
#' If `time_select = TRUE`, the candidate time terms are passed to
#' [bselection()] to select the functional form of time. If `time_select = FALSE`,
#' all time terms up to the maximum polynomial degree are retained.
#'
#' Second, the function determines which additional terms should be tested. This
#' can be done in one of two ways. If `time_interactions` is supplied, the
#' function constructs interactions between each variable in `time_interactions`
#' and the selected time terms. If `all_interactions = FALSE`, interactions with
#' time terms below the tested polynomial range are retained, while interactions
#' with the tested time terms are passed to [bselection()]. If
#' `all_interactions = TRUE`, interactions with all retained time terms are
#' passed to [bselection()]. Alternatively, users can supply `term_df` directly
#' to define the candidate terms for backward selection. `time_interactions` and
#' `term_df` cannot both be supplied.
#'
#' Third, the final set of retained terms is used to fit a linear mixed-effects
#' model using [lmerTest::lmer()]. The fixed-effect formula is constructed from
#' `d_var`, the selected terms, and the terms supplied in `terms_to_keep`; the
#' random-effects structure is supplied through `re`.
#'
#' Finally, marginal predicted trajectories are estimated using
#' [marginaleffects::avg_predictions()] and [marginaleffects::datagrid()] with
#' `grid_type = "counterfactual"`. This gives predictions at the requested
#' values of `exposure` and `time_var`, averaged over the observed covariate
#' distribution. Random effects are excluded from these predictions using
#' `re.form = NA`. The predicted trajectories are then passed to [plot_traj()].
#'
#' The `exposure` argument is used for prediction and plotting; it is not
#' automatically added to the model. If exposure-specific trajectories are
#' required, the exposure main effect should usually be included in
#' `terms_to_keep`.
#'
#' Either `time_interactions` or `term_df` must be supplied, but not both.
#'
#' @examples
#' \dontrun{
#' results <- lmm_pipeline(
#'   df = elsa_df,
#'   d_var = "hdl",
#'   terms_to_keep = c(
#'     "ragender",
#'     "cage0",
#'     "pa"
#'   ),
#'   re = "(1 | idauniq)",
#'   time_var = "time",
#'   poly_degrees = c(2, 3),
#'   time_interactions = c("ragender", "qimd", "qwealth"),
#'   time_vals = 0:10,
#'   exposure = "ragender",
#'   exposure_vals = c(0, 1),
#'   x_min = 0,
#'   x_max = 10,
#'   y_min = 1,
#'   y_max = 2,
#'   x_lab = "Years since baseline",
#'   y_lab = "Predicted HDL",
#'   cols = c("#000000", "#666666"),
#'   cis = TRUE,
#'   time_select = TRUE,
#'   all_interactions = FALSE
#' )
#'
#' results$keep_terms
#' results$margins
#' summary(results$fit)
#' }
#'
#' @importFrom lmerTest lmer
#' @importFrom marginaleffects avg_predictions datagrid
#' @importFrom stats as.formula
#'
#' @export
#' @family mbUtils

lmm_pipeline <- function(df,d_var, terms_to_keep, re, term_df=NULL,
                         time_var, poly_degrees, time_interactions=NULL, time_vals,
                         exposure, exposure_vals,
                         x_min = 0, x_max, y_min = 0, y_max,
                         x_lab="",y_lab="",cols=rep("#000000",times=length(exposure_vals)),
                         cis=TRUE,transparency=14,cex_text=1,time_select=FALSE,
                         all_interactions=FALSE) {

  # STOP FUNCTION IF...
  if(!is.null(time_interactions) && !is.null(term_df)) {
    stop("Cannot run with both time interactions and pre-specified testing terms.")
  }

  if (is.null(time_interactions) && is.null(term_df)) {
    stop("Choose either time interactions or user specified terms for testing.")
  }

  if (!(exposure %in% terms_to_keep)) {
    warning("`exposure` is not in `terms_to_keep`. If you want exposure-specific trajectories, include the exposure main effect in `terms_to_keep`.")
  }

  # Create time terms
  time_terms <- c(time_var)
  max_poly <- max(poly_degrees)
  min_poly <- min(poly_degrees)

  for (i in seq_len(max_poly)[-1]) {
    time_terms <- c(time_terms,
                    paste0("I(",time_var,"^",i,")"))
  }

  # Which of these terms should be tested?
  time_terms_to_test <- time_terms[min_poly:max_poly]

  # Which time terms are always kept?
  time_terms_to_keep <- setdiff(time_terms,time_terms_to_test)

  #### FUNCTIONAL FORM ####
  # If user wants to select functional form...
  if (time_select == TRUE) {
    # Run bselection with time terms
    term_df_ff <- data.frame(cbind(time_terms_to_test))

    if (length(time_terms_to_keep) == 0) {
      print("Selecting functional form.")
      time_vars_keep <- bselection(df,d_var,term_df_ff,re)
    } else {
      print("Selecting functional form.")
      time_vars_keep <- bselection(df,d_var,term_df_ff,re,time_terms_to_keep)
    }

  } else {
    # Otherwise, all time terms are kept.
    time_vars_keep <- time_terms
  }

  # Save tested time terms that were kept
  tested_time_terms <- intersect(time_vars_keep,time_terms_to_test)

  # Add time terms to terms to keep
  terms_to_keep <- c(time_vars_keep,terms_to_keep)

  #### TIME INTERACTIONS ####
  # If user has specified variables for which time interactions should be
  # tested...
  if (!is.null(time_interactions)) {

    # User can either test interactions with all time_vars_keep
    # or test interactions only for tested_time_terms and save
    # the rest in terms_to_keep
    if (all_interactions==FALSE) {
      keep_interactions <- as.vector(outer(time_interactions,
                                           time_terms_to_keep,paste,sep=":"))
      terms_to_keep <- c(terms_to_keep,keep_interactions)

      # term_df for backwards selection is based on interaction terms with time
      term_df <- as.data.frame(matrix(NA,nrow=length(tested_time_terms),
                                      ncol=length(time_interactions)))
      for (i in 1:length(time_interactions)) {
        term_df[,i] <- paste(time_interactions[i],tested_time_terms,sep=":")
      }

    } else if (all_interactions==TRUE) {
      # term_df for backwards selection is based on interaction terms with time
      term_df <- as.data.frame(matrix(NA,nrow=length(time_vars_keep),
                                      ncol=length(time_interactions)))
      for (i in 1:length(time_interactions)) {
        term_df[,i] <- paste(time_interactions[i],time_vars_keep,sep=":")
      }

    }

  }

  # If no time interactions are specified, bselection proceeds based on
  # user-specified term_df


  #### Backwards selection ####
  print("Selecting full model.")
  keep_terms <- bselection(df,d_var,term_df,re,terms_to_keep)

  # Keep unique terms to avoid duplicates
  keep_terms <- unique(keep_terms)

  #### Plot results ####
  model <- paste(d_var,paste(keep_terms,collapse=" + "),sep=" ~ ")
  model <- as.formula(paste(model,re,sep=" + "))

  # Run the full model and save
  fit <- lmerTest::lmer(model, data = df)

  # Run margins
  grid_args <- setNames(
    list(exposure_vals, time_vals),
    c(exposure, time_var)
  )

  newdata_grid <- do.call(
    marginaleffects::datagrid,
    c(
      grid_args,
      list(
        model = fit,
        grid_type = "counterfactual"
      )
    )
  )

  print("Running margins.")
  margins <- marginaleffects::avg_predictions(
    fit,
    newdata = newdata_grid,
    by = c(exposure, time_var),
    re.form = NA
  )

  # Plot margins
  x_var <- time_var
  y_var <- "estimate"
  ll_var <- "conf.low"
  ul_var <- "conf.high"
  group_var <- exposure

  plot_traj(
    x_var,
    y_var,
    ll_var,
    ul_var,
    group_var,
    margins,
    x_min,
    x_max,
    y_min,
    y_max,
    x_lab,
    y_lab,
    cols,
    cis,
    transparency,
    cex_text
  )

  return_list <- list(
    keep_terms = keep_terms,
    margins = margins,
    fit = fit
  )
  return(return_list)

}
