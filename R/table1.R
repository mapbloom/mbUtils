#' Create a Publication-Ready Table 1
#'
#' Generates a descriptive baseline characteristics table ("Table 1") summarising
#' categorical and continuous variables by levels of a grouping variable. For
#' categorical variables, produces counts and percentages with chi-squared test
#' p-values. For continuous variables, produces means and standard deviations,
#' with t-tests (for 2 groups) or ANOVA (for >2 groups) p-values.
#'
#' @param df Data frame containing all variables to summarise.
#' @param cat Character vector. Names of categorical variables to include.
#' @param cont Character vector. Names of continuous variables to include.
#' @param over String. Name of the grouping variable (stratification variable).
#' @param asterisks Logical. If TRUE, replaces p-values with significance
#'   asterisks (**** for p < 0.0001, *** for p < 0.001, ** for p < 0.01, * for p < 0.05).
#'   Defaults to FALSE; p-values are reported to two significant figures if p > 0.001,
#'   one significant figure if p < 0.001 and p > 0.0001, and "p < 0.0001" otherwise.
#'
#' @return A data frame combining categorical and continuous variable summaries.
#' Columns include variable names, descriptive statistics for each group, and p-values.
#'
#' @examples
#' # Example with categorical and continuous variables
#' df <- data.frame(
#'   sex = factor(c("Male","Female","Male","Female")),
#'   age = c(65, 70, 75, 80),
#'   smoker = factor(c("Yes","No","Yes","No")),
#'   group = c(1, 1, 2, 2)
#' )
#' tab1(df, cat = c("sex","smoker"), cont = "age", over = "group")
#'
#' @export
#' @family mbUtils
tab1 <- function(df,cat,cont,over,asterisks=F) {
  tab_cat <- list()
  n <- 1
  df_cat <- which(colnames(df) %in% cat)
  df_cont <- which(colnames(df) %in% cont)
  by_cat <- unlist(unique(df[which(colnames(df) == over)]))
  by_cat <- by_cat[order(by_cat)]
  p_cat <- c()
  p_cont <-c()
  # Categorical variables
  if (length(df_cat) > 0) {
    for (i in df_cat) {
      ntab <- as.data.frame(cbind(df[i],df[which(colnames(df) == over)]))
      if (sum(is.na(ntab[1])) < nrow(ntab[1])) {
        tab <- table(ntab)
        x2 <- chisq.test(tab)
        if (asterisks == T) {
          if (x2$p.value < 0.0001) {
            p_cat <- c(p_cat,"****")
          } else if (x2$p.value <0.001) {
            p_cat <- c(p_cat,"***")
          } else if (x2$p.value <0.01) {
            p_cat <- c(p_cat,"**")
          } else if (x2$p.value <0.05) {
            p_cat <- c(p_cat,"*")
          } else {
            p_cat <- c(p_cat," ")
          }
        } else {
          if (x2$p.value < 0.0001) {
            p_cat <- c(p_cat,"<0.0001")
          } else if (x2$p.value <0.001) {
            p_cat <- c(p_cat, as.character(signif(x2$p.value, 1)))
          } else if (x2$p.value > 0.99) {
            p_cat <- c(p_cat,">0.99")
          } else {
            p_cat <- c(p_cat, as.character(signif(x2$p.value, 2)))
          }
        }

        tab_cat[[n]] <- tab
        names(tab_cat)[n] <- colnames(df[i])
        n <- n + 1
      } else {
        tab_cat[[n]] <- as.table(matrix("No data",2,2))
        n <- n+1
        p_cat <- c(p_cat," ")
      }
    }

    # Percentages for categorical variables
    for (i in 1:length(tab_cat)) {
      if (sum(tab_cat[[i]]=="No data") != nrow(tab_cat[[i]])*ncol(tab_cat[[i]])) {
        tab_cat[[i]] <- as.matrix(rbind(tab_cat[[i]],colSums(tab_cat[[i]])))
        perc <- (t(t(tab_cat[[i]])/tab_cat[[i]][nrow(tab_cat[[i]]),]))*100
        tab_cat[[i]] <- tab_cat[[i]][1:nrow(tab_cat[[i]])-1,]
        perc <- perc[1:nrow(perc)-1,]
        for (j in 1:ncol(tab_cat[[i]])) {
          tab_cat[[i]][,j] <- paste(tab_cat[[i]][,j],
                                    " (",sprintf("%.1f",round(perc[,j],1)),")",sep="")
        }
      }
    }

    # Add p-values to tables
    for (i in 1:length(tab_cat)) {
      p <- c(" ",p_cat[i],rep(" ",nrow(tab_cat[[i]])-2))
      tab_cat[[i]] <- cbind(tab_cat[[i]],p)
    }
  }


  # Continuous variables
  if (length(df_cont) > 0) {
    nrow <-c()
    tab_cont <-c()
    for (i in df_cont) {
      ntab <- na.omit(as.data.frame(cbind(df[i],df[which(colnames(df) == over)])))
      if (nrow(ntab) > 0) {
        for (j in by_cat) {
          ntab_j <- ntab[ntab[2] == j,]
          mean <- colMeans(ntab_j[1])
          sd <- sd(ntab_j[,1])
          if (round(mean,1) >= 1) {
            mean <- sprintf("%.1f",round(mean,1))
          } else {
            mean <- sprintf("%.2f",round(mean,2))
          }
          if (round(sd,1) >= 1) {
            sd <- sprintf("%.1f",round(sd,1))
          } else {
            sd <- sprintf("%.2f",round(sd,2))
          }
          nrow <- cbind(nrow,rbind(paste(mean," (",sd,")",sep="")))
        }
        if (length(by_cat) == 2) {
          p_cont <- t.test(ntab[1][ntab[2] == by_cat[1],], ntab[1][ntab[2] == by_cat[2],])$p.value

          if (asterisks == T) {
            if (p_cont < 0.0001) {
              p_cont <- "****"
            } else if (p_cont <0.001) {
              p_cont <- "***"
            } else if (p_cont <0.01) {
              p_cont <- "**"
            } else if (p_cont <0.05) {
              p_cont <- "*"
            } else {
              p_cont <- " "
            }
          } else {
            if (p_cont < 0.0001) {
              p_cont <- "<0.0001"
            } else if (p_cont <0.001) {
              p_cont <- as.character(signif(p_cont, 1))
            } else if (p_cont > 0.99) {
              p_cont <- ">0.99"
            } else {
              p_cont <- as.character(signif(p_cont, 2))
            }
          }


        } else if (length(by_cat) > 2) {
          aov_tab <- ntab
          colnames(aov_tab) <- c("y","x")
          sum_aov <- summary(aov(y~x,data=aov_tab))
          sum_aov <- sum_aov[[1]]
          p_cont <- sum_aov$`Pr(>F)`[1]

          if (asterisks == T) {
            if (p_cont < 0.0001) {
              p_cont <- "****"
            } else if (p_cont <0.001) {
              p_cont <- "***"
            } else if (p_cont <0.01) {
              p_cont <- "**"
            } else if (p_cont <0.05) {
              p_cont <- "*"
            } else {
              p_cont <- " "
            }
          } else {
            if (p_cont < 0.0001) {
              p_cont <- "<0.0001"
            } else if (p_cont <0.001) {
              p_cont <- as.character(signif(p_cont, 1))
            } else if (p_cont > 0.99) {
              p_cont <- ">0.99"
            } else {
              p_cont <- as.character(signif(p_cont, 2))
            }
          }
        }
        tab_cont <- rbind(tab_cont,cbind(colnames(df)[i],nrow,p_cont))
        nrow <-c()
      } else {
        nrow <- cbind(nrow,"No data","No data")
        tab_cont <- rbind(tab_cont,cbind(colnames(df)[i],nrow," "))
        nrow <-c()
      }
    }
    colnames(tab_cont) <- c("cov",by_cat,"p-value")

  }


  if (length(df_cat) > 0 & length(df_cont) > 0) {
    tab1 <- c()
    for (i in 1:length(tab_cat)) {
      new <- c(names(tab_cat[i]),rownames(tab_cat[[i]]))
      tab_cat[[i]] <- rbind(rep(" ",ncol(tab_cat[[i]])),tab_cat[[i]])
      tab_cat[[i]] <- cbind(new,tab_cat[[i]])
      tab1 <- rbind(tab1,tab_cat[[i]])
    }

    tab1 <- rbind(tab_cont,tab1)
    return(tab1)
  } else if (length(df_cat) > 0) {
    tab1 <- c()
    for (i in 1:length(tab_cat)) {
      new <- c(names(tab_cat[i]),rownames(tab_cat[[i]]))
      tab_cat[[i]] <- rbind(rep(" ",ncol(tab_cat[[i]])),tab_cat[[i]])
      tab_cat[[i]] <- cbind(new,tab_cat[[i]])
      tab1 <- rbind(tab1,tab_cat[[i]])
    }
    return(tab1)
  } else if (length(df_cont) > 0) {
    tab1 <- tab_cont
    return(tab1)
  }
}
