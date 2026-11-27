#' Bootstrapped ILR Predictions with Confidence Intervals
#'
#' Estimates absolute time use (back-transformed from ILRs) for specified values
#' of a grouping variable, with 95% bootstrap confidence intervals. Mixed model
#' with a random intercept at the individual level.
#'
#' @param data Data frame with one row per participant, including ILR variables.
#' @param R Integer. Number of bootstrap replicates.
#' @param group_var String. Column name of grouping variable for which values will be set.
#' @param at_vals Numeric vector. Values of \code{group_var} at which predictions are generated.
#' @param model String. Right-hand side of the ILR regression model.
#' @param ilr_cols Character vector. Column names of ILR variables in \code{data}.
#' @param id String. Column name of participant identifier used for resampling.
#' @param total_time Numeric. Number of hours composition should sum to.
#'
#' @return A list with two elements: values (data frame with point estimates and confidence intervals) and table (formatted publication-ready data frame).
#'
#' @export
#' @family mbUtils
bootstrap_ilrs_lmm <- function(data, R, group_var,at_vals,model,ilr_cols,id,time_var,total_time) {

  # Set groups to be equal to the number of at_vals
  groups <- length(at_vals)

  # Create list comps to contain estimates
  comps <- c()

  for (i in 1:R) {

    # Get the vector of original participant IDs
    original_ids <- unique(data[[id]])

    # Resample participants (clusters) with replacement
    resampled_ids <- sample(original_ids, size = length(original_ids), replace = TRUE)


    # For each sampled participant, pull all their rows and assign new unique ID
    sampled_list <- lapply(seq_along(resampled_ids), function(i) {
      this_id <- resampled_ids[i]
      d <- data[data[[id]] == this_id, ]         # get *all rows* for this person
      d[[id]] <- paste0("boot_", i)              # assign new ID so lmer treats it as new cluster
      row.names(d) <- NULL
      return(d)
    })

    # Stack into single dataframe
    sample_data <- data.table::rbindlist(sampled_list)

    ## Run each ILR model and save to a list
    ilr_models <- c()
    model_clean <- gsub("\\s+", " ", model) # strip line breaks out of model

    for (j in 1:length(ilr_cols)) {
      formula <- as.formula(paste0(ilr_cols[j], " ~ ", model_clean, " + (1|", id, ")"))
      ilr_models[[j]] <- lme4::lmer(formula, data = sample_data,REML=F)
    }

    # Prediction
    dfs <- replicate(groups, data, simplify = FALSE)
    names(dfs) <- paste0("df_p", 1:groups) # assign names to dfs

    # Identify values for each group
    group_col <- which(colnames(data)==group_var)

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
        df_preds[[pred_name]] <- predict(ilr_models[[k]], newdata = dfs[[j]],re.form=NA)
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
    comp <- t(apply(df_means,1,ilrInv))*total_time

    if (i==1) {
      for (r in 1:groups) {
        comps[[r]] <- comp[r,]
      }
    } else {
      for (r in 1:groups) {
        comps[[r]] <- rbind(comps[[r]],comp[r,])
      }
    }
  }

  # Initialise data frames for confidence intervals
  cis <- as.data.frame(matrix(data=NA,nrow=groups,ncol=((length(ilr_cols)+1)*2)))
  colnames(cis) <- paste0(c("11_","ul_"), rep(1:(length(ilr_cols)+1),each=2))

  # Hours to minutes
  convert_to_hours_minutes <- function(decimal_hours) {
    hours <- floor(abs(decimal_hours))
    minutes <- round((abs(decimal_hours) - hours) * 60)
    if (any(minutes==60)) {
      hours[which(minutes==60)] <- hours[which(minutes==60)] + 1
      minutes[which(minutes==60)] <- 0
    }
    sprintf("%02d:%02d", hours, minutes)
  }

  # Make table of CIs
  for (r in 1:groups) {
    # memory
    percentiles <- apply(comps[[r]], 2, quantile, probs = c(0.025,.975), na.rm = TRUE)
    percentiles <- t(percentiles)
    cis[r, ] <- as.vector(t(percentiles))
  }

  ##### Add main estimate
  ## Run each ILR model and save to a list
  ilr_models <- c()

  for (j in 1:length(ilr_cols)) {
    formula <- as.formula(paste0(ilr_cols[j], " ~ ", model_clean, " + (1|", id, ")"))
    ilr_models[[j]] <- lme4::lmer(formula, data = data, REML = FALSE)
  }

  # Prediction
  dfs <- replicate(groups, data, simplify = FALSE)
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
      df_preds[[pred_name]] <- predict(ilr_models[[k]], newdata = dfs[[j]],re.form=NA)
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
  comp <- t(apply(df_means,1,ilrInv))*total_time

  colnames(comp) <- paste0("b_",1:(length(ilr_cols)+1))

  # Add estimate to cis
  cis <- cbind(comp,cis)
  row.names(cis) <- paste(group_var,at_vals)

  # Produce neat table of estimates
  cis_table <- cis
  cis_table <- apply(cis_table,c(1,2),convert_to_hours_minutes)

  # Produce data frames with upper and lower limits stored
  cis_ll <- cis_table[,(length(ilr_cols)+2):ncol(cis_table)]
  cis_ll <- cis_ll[ , seq(1, ncol(cis_ll), by = 2)]
  cis_ul <- cis_table[,(length(ilr_cols)+2):ncol(cis_table)]
  cis_ul <- cis_ul[ , seq(2, ncol(cis_ul), by = 2)]

  for (c in 1:(length(ilr_cols)+1)) {
    cis_table[,c] <- paste(cis_table[,c]," (",cis_ll[,c],
                           " to ",
                           cis_ul[,c],
                           ")",sep="")
  }

  cis_table <- cis_table[,1:(length(ilr_cols)+1)]
  tables <- list(cis,cis_table)
  names(tables) <- c("values","table")

  return(tables)

}

