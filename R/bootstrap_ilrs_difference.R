#' Differences in Absolute Time Use with Bootstrap Confidence Intervals
#'
#' Estimates differences in absolute time use (minutes/day) between specified
#' values of a grouping variable, relative to a reference category, with 95%
#' bootstrap confidence intervals. Fits ILR models, back-transforms predictions,
#' and returns both raw values and a formatted publication-ready table.
#'
#' @param data Data frame with one row per participant, including ILR variables.
#' @param R Integer. Number of bootstrap replicates.
#' @param group_var String. Column name of grouping variable to set at specified values.
#' @param at_vals Numeric vector. Values of \code{group_var} at which predictions are generated; the first value is treated as the reference category.
#' @param model String. Right-hand side of the ILR regression model.
#' @param ilr_cols Character vector. Column names of ILR variables in \code{data}.
#' @param id String. Column name of participant identifier used for resampling.
#' @param total_time Numeric. Number of hours composition should sum to.
#' @return A list with two elements: "values" (data frame with point estimates and 95% CIs in minutes/day) and "table" (publication-ready data frame with differences and confidence intervals formatted).
#' @export
#' @family mbUtils
bootstrap_ilrs_difference <- function(data, R, group_var,at_vals,model,ilr_cols,id, total_time) {

# Set groups to be equal to the number of at_vals
groups <- length(at_vals)

# Create list comp_diffs to contain estimates for differences
comp_diffs <- c()

for (i in 1:R) {

  ## Select new sample and produce data frame with sample data
  col_id <- which(colnames(data)==id)
  new_sample_ids <- sample(data[[col_id]],
                           size=nrow(data),replace=T)
  sample_data <- data[match(new_sample_ids, data[[col_id]]), ]

  ## Run each ILR model and save to a list
  ilr_models <- c()
  model_clean <- gsub("\\s+", " ", model) # strip line breaks out of model

  for (j in 1:length(ilr_cols)) {
    formula <- paste(ilr_cols[j],"~",model_clean,sep="")
    ilr_models[[j]] <- lm(formula,data=sample_data)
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
  comp <- t(apply(df_means,1,ilrInv))*total_time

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
}

# Initialise data frames for confidence intervals
cis <- as.data.frame(matrix(data=NA,nrow=groups,ncol=((length(ilr_cols)+1)*2)))
colnames(cis) <- paste0(c("11_","ul_"), rep(1:(length(ilr_cols)+1),each=2))

# Make table of CIs
for (r in 1:groups) {
  # memory
  percentiles <- apply(comp_diffs[[r]], 2, quantile, probs = c(0.025,.975), na.rm = TRUE)
  percentiles <- t(percentiles)
  cis[r,] <- as.vector(t(percentiles))
}

##### Add main estimate
## Run each ILR model and save to a list
ilr_models <- c()

for (j in 1:length(ilr_cols)) {
  formula <- paste(ilr_cols[j],"~",model_clean,sep="")
  ilr_models[[j]] <- lm(formula,data=data)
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
comp <- t(apply(df_means,1,ilrInv))*total_time

# Produce differences
comp_diff <- sweep(comp, 2, comp[1, ], FUN = "-")

# Differences in minutes
comp_diff <- comp_diff*60
colnames(comp_diff) <- paste0("b_",1:(length(ilr_cols)+1))

# Add estimate to cis
cis <- cbind(comp_diff,cis)
row.names(cis) <- paste(group_var,at_vals)

# Produce neat table of estimates
cis_table <- round(cis)
cis_table[cis_table > 0] <- paste("+",cis_table[cis_table >0],sep="")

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
cis_table[cis_table == "0 (0 to 0)"] <- "Reference"
tables <- list(cis,cis_table)
names(tables) <- c("values","table")

return(tables)

}
