#' Produce a Heat Map with Coloured Cells and Text Labels
#'
#' Creates a heat map plot where cell colours represent numeric estimates and
#' cell text displays associated values (e.g., estimates with confidence intervals).
#'
#' @param data Numeric data frame. Estimates used to determine the fill colour of each cell.
#' @param text Data frame of same dimensions as \code{data}. Text labels to be printed in each cell.
#' @param heat_interval Numeric vector. Breakpoints defining colour intervals for the heat map.
#' @param interval_step Numeric. Width of each interval in \code{heat_interval}.
#' @param col Character vector. Colours corresponding to each interval defined by \code{heat_interval}.
#' @param col_labels Character vector. Labels for the columns; defaults to \code{colnames(text)}.
#' @param row_labels Character vector. Labels for the rows; defaults to \code{rownames(text)}.
#' @param x_lab_shift Numeric. Horizontal offset for row labels (default is -0.1).
#' @param y_lab_shift Numeric. Vertical offset for column labels (default is 0.3).
#'
#' @return NULL. Generates a base R plot of the heat map with coloured cells and printed text.
#'
#' @export
#' @family mbUtils
heat_map <- function(data,text,heat_interval,interval_step,col,
                     col_labels=colnames(text),
                     row_labels=rownames(text),x_lab_shift=-0.1,
                     y_lab_shift=0.3) {

  # Save number of rows and number of columns
  rows <- nrow(text)
  cols <- ncol(text)

  # Start plot and finish plot(equiv to xlim and ylim)
  xstart <- .5
  ystart <- .5
  xend <- cols + .5
  yend <- rows + .5

  # Initialise plot window
  plot(x=1,y=1,xlim=c(xstart,xend),ylim=c(ystart,yend),type='n',bty='n',
       xaxt='n',yaxt='n',xlab=" ",ylab=" ")

  # Go column by column and make heat map
  for (i in 1:cols) {
    new <- data[,i, drop=F]
    colnames(new) <- "b"
    new$text <- text[,i]

    # Assign x and y values
    new$x1 <- i-.5
    new$x2 <- i+.5
    new$y1 <- (rows:1)-.5
    new$y2 <- (rows:1)+.5
    new$y <- rows:1
    new$x <- i

    # Assign colours
    k <- 1
    for (j in heat_interval) {
      if (any(new$b >= j & new$b < (j+ interval_step))) {
        new$colour[new$b >= j & new$b < (j+ interval_step)] <- col[k]
      }
      k <- k + 1
    }

    # Plot polygons
    for (j in 1:nrow(new)) {
      poly_df <- as.data.frame(new[j,])
      polygon(x=poly_df[c("x1","x2","x2","x1")], y=poly_df[c("y1","y1","y2","y2")],
              col=poly_df$colour,
              xpd=T,border="white",lwd=5)
      text(x=poly_df$x,y=poly_df$y,poly_df$text,cex=1.2)
    }

  }

  # Add text
  text(x=xstart+x_lab_shift,
       y=rows:1,row_labels,xpd=NA,cex=1.2,adj=1)
  text(x=1:cols,
       y=yend+y_lab_shift,col_labels,xpd=NA,cex=1.2)

}
