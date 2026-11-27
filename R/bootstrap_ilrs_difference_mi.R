#' Differences in Absolute Time Use with Multiple Imputation and Bootstrap Confidence Intervals
#'
#' Estimates differences in absolute time use (minutes/day) between specified
#' values of a grouping variable, relative to a reference category, using
#' multiple imputation and bootstrapping. Fits ILR regression models,
#' back-transforms predictions into absolute time use, and pools estimates
#' across imputations using Rubin's rules.
#'
#' @details
#' Missing values are imputed using multiple imputation by chained equations
#' (MICE), with imputation methods specified separately for each variable.
#' Variables designated as non-imputed are retained as predictors in the
#' imputation models and must have no missing values.
#'
#' Within each imputed dataset, separate linear regression models are fitted
#' for each ILR coordinate. Predicted ILR values are generated at the specified
#' values of the grouping variable, holding the distribution of other
#' covariates at their observed values in the completed dataset. Mean predicted
#' ILR values are back-transformed into absolute time use, and differences
#' relative to the first specified group are calculated.
#'
#' Bootstrap resampling is performed within each imputed dataset to estimate
#' standard errors for the differences in minutes/day. Predictions are
#' standardised to the covariate distribution of the original completed dataset,
#' rather than the bootstrap sample. Bootstrap standard errors are calculated
#' as the standard deviation of estimates across replicates.
#'
#' Point estimates and bootstrap variances are pooled across imputations
#' using Rubin's rules, with 95 percent confidence intervals calculated using
#' the pooled standard errors and adjusted degrees of freedom.
#'
#' @param data Data frame with one row per participant, including ILR
#'   coordinates, grouping variable, covariates, and participant identifier.
#' @param R Integer. Number of bootstrap replicates per imputed dataset.
#' @param group_var String. Column name of the grouping variable for which
#'   differences in absolute time use are estimated.
#' @param at_vals Vector. Values of \code{group_var} at which predictions are
#'   generated. The first value is treated as the reference category.
#' @param model String. Right-hand side of the ILR regression model.
#' @param ilr_cols Character vector. Column names of the ILR coordinates
#'   in \code{data}.
#' @param id String. Column name of the unique participant identifier
#'   used for bootstrap resampling.
#' @param total_time Numeric. Total number of hours to which the
#'   composition should sum.
#' @param imputations Integer. Number of imputed datasets to generate.
#' @param imputed_vars Character vector. Column names of variables to be
#'   imputed using MICE.
#' @param non_imputed_vars Character vector. Column names of variables to
#'   include as predictors in the imputation models without imputing them.
#'   These variables must contain no missing values. Defaults to \code{NA}.
#' @param methods Character vector. MICE imputation methods corresponding
#'   to the variables in \code{imputed_vars}, in the same order.
#' @param seed Integer. Random seed used for reproducibility. If \code{NA},
#'   a seed is generated automatically and returned with the results.
#'
#' @return A named list containing four elements:
#' \describe{
#'   \item{imp_results}{A list of matrices, one per imputation,
#'     containing point estimates (\code{b_1}, \code{b_2}, etc.)
#'     and bootstrap standard errors (\code{se_1}, \code{se_2}, etc.)
#'     for each group and movement behaviour.}
#'   \item{pooled_results}{A data frame containing pooled point estimates,
#'     standard errors, lower and upper 95 percent confidence limits,
#'     and formatted estimates for each group and movement behaviour.}
#'   \item{table}{A publication-ready data frame with groups
#'     in rows and movement behaviours in columns, showing differences
#'     in minutes/day with 95 percent confidence intervals.}
#'   \item{seed}{The random seed used for the analysis.}
#' }
#'
#' @examples
#' \dontrun{
#' results <- bootstrap_ilrs_difference_mi(
#'   data = df,
#'   R = 1000,
#'   group_var = "raeducl",
#'   at_vals = 1:3,
#'   model = "raeducl + rdrink",
#'   ilr_cols = c("ilr1", "ilr2", "ilr3"),
#'   id = "idauniq",
#'   total_time = 24,
#'   imputations = 20,
#'   imputed_vars = "raeducl",
#'   non_imputed_vars = c("rdrink", "ilr1", "ilr2", "ilr3"),
#'   methods = "pmm",
#'   seed = 12345
#' )
#'
#' # View imputation-specific estimates and bootstrap SEs
#' results$imp_results
#'
#' # View pooled estimates and confidence intervals
#' results$pooled_results
#'
#' # View formatted publication-ready table
#' results$table
#'
#' # Retrieve seed for reproducibility
#' results$seed
#' }
#'
#' @export
#' @family mbUtils


bootstrap_ilrs_difference_mi <- function(data, R, group_var,at_vals,model,ilr_cols,id, total_time,
                                         imputations,imputed_vars,non_imputed_vars=NA,methods,seed=NA) {

  # Set seed to random number if not specified
  if(is.na(seed)) {
    seed <- round(runif(1,min=0,max=10000))
  }

  # Remove NA entries from non-imputed variables
  non_imputed_vars <- non_imputed_vars[!is.na(non_imputed_vars)]

  # combine imputed vars and non-imputed vars into one vector
  mice_vars <- c(imputed_vars,non_imputed_vars)
  mice_vars <- mice_vars[!is.na(mice_vars)]

  ## Check inputs

  # Check number of imputation methods
  if (length(methods) != length(imputed_vars)) {
    stop("Number of methods must equal number of imputed variables.")
  }

  # Check number of imputations and bootstrap replicates
  if (imputations < 2 || R < 2) {
    stop("At least 2 imputations and 2 bootstrap replicates are required.")
  }

  # Check for duplicated variable names
  if (anyDuplicated(mice_vars)) {
    stop("Duplicate variables in imputed_vars and non_imputed_vars.")
  }

  # Check for required variables in data
  model_vars <- all.vars(as.formula(paste("~", model)))

  required_vars <- unique(c(
    mice_vars, group_var, ilr_cols, id, model_vars
  ))

  missing_vars <- setdiff(required_vars, names(data))

  if (length(missing_vars) > 0) {
    stop("Variables missing from data: ",
         paste(missing_vars, collapse = ", "))
  }

  # Check that all analysis variables are included in MICE
  missing_mice_vars <- setdiff(
    unique(c(group_var, ilr_cols, model_vars)), mice_vars
  )

  if (length(missing_mice_vars) > 0) {
    stop("Analysis variables not included in imputation dataset: ",
         paste(missing_mice_vars, collapse = ", "))
  }

  # Check participant IDs
  if (id %in% mice_vars) {
    stop("Participant ID should not be included in mice_vars.")
  }

  if (anyNA(data[[id]]) || anyDuplicated(data[[id]])) {
    stop("Participant IDs must be unique and non-missing.")
  }

  # Check non-imputed variables have no missing data
  if (anyNA(data[,non_imputed_vars,drop=FALSE])) {
    stop("Non-imputed variables contain missing values.")
  }

  # Define methods based on specified parameters
  method <- mice::make.method(
    data[,mice_vars,drop=FALSE]
  )

  for (i in 1:length(imputed_vars)) {
    method[imputed_vars[i]] <- methods[i]
  }

  # Define predictor matrix based on specified parameters
  pred <- mice::make.predictorMatrix(
    data[,mice_vars,drop=FALSE]
  )

  if (length(non_imputed_vars) > 0) {
    for (i in 1:length(non_imputed_vars)) {
      method[non_imputed_vars[i]] <- ""
    }
  }

  # Run MICE and save output
  imp_df <- mice::mice(
    data[,mice_vars,drop=FALSE],
    m=imputations,
    method=method,
    predictorMatrix = pred,
    seed=seed
  )

  ## Loop through imputed datasets and run bootstrapping
  # Initialise list for all results
  imp_results <- list()

  for (n in 1:imputations) {

    # Use imputation n
    imp_n <- mice::complete(imp_df, n)

    # Check for missing values remaining after imputation
    if (anyNA(imp_n)) {
      stop("Missing values remain after imputation ",n)
    }

    # Add ID to imp_n
    col_id <- which(colnames(data)==id)

    imp_n <- cbind(data[,col_id], imp_n)
    colnames(imp_n)[1] <- id

    # Set groups to be equal to the number of at_vals
    groups <- length(at_vals)

    # Create list comp_diffs to contain estimates for differences
    comp_diffs <- c()

    for (i in 1:R) {

      ## Select new sample and produce data frame with sample data
      col_id <- which(colnames(imp_n)==id)
      new_sample_ids <- sample(imp_n[[col_id]],
                               size=nrow(imp_n),replace=T)
      sample_data <- imp_n[match(new_sample_ids, imp_n[[col_id]]), ]

      ## Run each ILR model and save to a list
      ilr_models <- c()
      model_clean <- gsub("\\s+", " ", model) # strip line breaks out of model

      for (j in 1:length(ilr_cols)) {
        formula <- paste(ilr_cols[j],"~",model_clean,sep="")
        ilr_models[[j]] <- lm(formula,data=sample_data)
      }

      # Prediction
      dfs <- replicate(groups, imp_n, simplify = FALSE)
      names(dfs) <- paste0("df_p", 1:groups) # assign names to dfs

      # Identify values for each group
      group_col <- which(colnames(imp_n)==group_var)

      # For group_var, replace values with at_vals
      for(j in seq_along(dfs)) {
        dfs[[j]][,group_col] <- at_vals[j]
      }

      # Initalise data frame for predicted values
      df_preds <- list()

      # Predict ILR outcomes at specified values
      for (j in seq_along(dfs)) {
        for (k in seq_along(ilr_models)) {
          pred_name <- paste0("pred_p", j, "_model", k)
          df_preds[[pred_name]] <- predict(ilr_models[[k]], newdata = dfs[[j]])
        }
      }

      # convert df_preds back to data frame for calculating mean
      df_preds <- as.data.frame(df_preds)

      # Take means of predicted values
      df_means <- c()
      end_index <- length(ilr_cols)-1
      for (j in seq(1,ncol(df_preds),by=length(ilr_cols))) {
        df_means <- rbind(df_means,colMeans(df_preds[,j:(j+end_index)]))
      }

      # Back transform ILRs
      comp <- t(apply(df_means,1,compositions::ilrInv))*total_time

      # Produce differences
      comp_diff <- sweep(comp, 2, comp[1, ], FUN = "-")

      # Differences in minutes
      comp_diff <- comp_diff*60

      if (i==1) {
        for (r in 1:groups) {
          comp_diffs[[r]] <- comp_diff[r,]
        }
      } else {
        for (r in 1:groups) {
          comp_diffs[[r]] <- rbind(comp_diffs[[r]],comp_diff[r,])
        }
      }

      if (i %% 10 == 0) {
        message("Imputation ", n, "/", imputations,
                ": ", i, "/", R, " bootstrap replicates completed")
      }

    }

    ##### Add main estimate
    ## Run each ILR model and save to a list
    ilr_models <- c()

    for (j in 1:length(ilr_cols)) {
      formula <- paste(ilr_cols[j],"~",model_clean,sep="")
      ilr_models[[j]] <- lm(formula,data=imp_n)
    }

    # Prediction
    dfs <- replicate(groups, imp_n, simplify = FALSE)
    names(dfs) <- paste0("df_p", 1:groups) # assign names to dfs

    # For group_var, replace values with at_vals
    for(j in seq_along(dfs)) {
      dfs[[j]][,group_col] <- at_vals[j]
    }

    # Initalise data frame for predicted values
    df_preds <- list()

    # Predict ILR outcomes at specified values
    for (j in seq_along(dfs)) {
      for (k in seq_along(ilr_models)) {
        pred_name <- paste0("pred_p", j, "_model", k)
        df_preds[[pred_name]] <- predict(ilr_models[[k]], newdata = dfs[[j]])
      }
    }

    # convert df_preds back to data frame for calculating mean
    df_preds <- as.data.frame(df_preds)

    # Take means of predicted values
    df_means <- c()
    end_index <- length(ilr_cols)-1
    for (j in seq(1,ncol(df_preds),by=length(ilr_cols))) {
      df_means <- rbind(df_means,colMeans(df_preds[,j:(j+end_index)]))
    }

    # Back transform ILRs
    comp <- t(apply(df_means,1,compositions::ilrInv))*total_time

    # Produce differences
    comp_diff <- sweep(comp, 2, comp[1, ], FUN = "-")

    # Differences in minutes
    comp_diff <- comp_diff*60
    colnames(comp_diff) <- paste0("b_",1:(length(ilr_cols)+1))

    # Calculate bootstrap standard error
    comp_se <- matrix(NA,nrow=groups,ncol=ncol(comp_diff))

    for (j in 1:groups) {
      comp_se[j,] <- apply(comp_diffs[[j]],2,sd)
    }
    colnames(comp_se) <- paste0("se_",1:ncol(comp_diff))
    n_results <- cbind(comp_diff,comp_se)

    imp_results[[n]] <- n_results

  }

  ## Combine results using Rubin's rules
  # All combinations of education groups and behaviours
  n_ilrs <- length(ilr_cols) + 1

  combos <- expand.grid(
    group = at_vals,
    behaviour = 1:n_ilrs
  )

  # Pool each contrast
  pooled <- lapply(seq_len(nrow(combos)), function(i) {

    # Match actual group value to row position
    g <- match(combos$group[i], at_vals)
    b <- combos$behaviour[i]

    # Extract estimates across imputations
    Q <- sapply(imp_results, function(x) x[g, paste0("b_", b)])

    # Extract and square bootstrap SEs
    U <- sapply(imp_results, function(x) x[g, paste0("se_", b)]^2)

    # Apply Rubin's rules
    p <- mice::pool.scalar(Q = Q, U = U)

    # Calculate 95% CI
    se <- sqrt(p$t)
    ci <- p$qbar + c(-1, 1) * qt(0.975, df = p$df) * se

    data.frame(
      group = combos$group[i],
      behaviour = b,
      estimate = p$qbar,
      se = se,
      lower = ci[1],
      upper = ci[2]
    )
  })

  # Combine into one table
  pooled_results <- do.call(rbind, pooled)

  # Create nice estimate
  pooled_results$clean_estimate <- paste0(round(pooled_results$estimate)," (",
                                          round(pooled_results$lower), " to ",
                                          round(pooled_results$upper),")")
  pooled_results$clean_estimate[is.nan(pooled_results$lower)] <- "Reference"

  wide_table <- tidyr::pivot_wider(
    pooled_results,
    id_cols = group,
    names_from = behaviour,
    values_from = clean_estimate,
    names_prefix = "b_"
  )

  final_results <- list(
    imputation_results = imp_results,
    pooled_results = pooled_results,
    table = wide_table,
    seed = seed
  )

  return(final_results)

}
