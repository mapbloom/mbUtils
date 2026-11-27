#' Plot Trajectories with Optional Confidence Bands (Base R)
#'
#' Draws group-specific trajectories (lines) of an outcome over an x-variable,
#' with optional confidence bands (polygons) for lower/upper limits. Uses base
#' graphics for maximal control and minimal dependencies.
#'
#' @param x_var String. Column name (or unique pattern) in \code{df} for the x-axis.
#' @param y_var String. Column name (or unique pattern) in \code{df} for the outcome.
#' @param ll_var String. Column name (or unique pattern) for the lower CI bound.
#' @param ul_var String. Column name (or unique pattern) for the upper CI bound.
#' @param group_var String. Column name (or unique pattern) for the grouping variable
#'   (one line—and CI band if requested—per group).
#' @param df Data frame containing all required columns. Columns are selected with
#'   \code{grep()}, so each pattern should match exactly one column.
#' @param x_min Numeric. Left x-axis limit (default = 0).
#' @param x_max Numeric. Right x-axis limit (no default; must be supplied).
#' @param y_min Numeric. Lower y-axis limit (default = 0).
#' @param y_max Numeric. Upper y-axis limit (no default; must be supplied).
#' @param x_lab String. X-axis label (default = \code{""}).
#' @param y_lab String. Y-axis label (default = \code{""}).
#' @param cols Character vector of hex colours (e.g., \code{"#1f77b4"}). One per group;
#'   recycled if shorter than the number of groups (default = \code{"#000000"}).
#' @param cis Logical. If \code{TRUE}, draw confidence bands using \code{ll_var}/\code{ul_var}
#'   (default = \code{TRUE}).
#' @param transparency Character scalar of two-digit hex alpha to append to each colour
#'   for CI fill (e.g., \code{"14"} ~ ~8\% opacity, \code{"33"} ~ 20\%, \code{"80"} ~ 50\%).
#'   Default = \code{"14"}.
#' @param cex_text Numeric. Scaling for axis and label text passed to \code{cex.axis}
#'   and \code{cex.lab} (default = 1).
#' @param lty Numeric. Line type. One per group; recycled if shorter than number
#'   of groups (default = \code{"1"}).
#' @param lwd Numeric. Line width One per group; recycled if shorter than number
#'   of groups (default = \code{"1"}).
#'
#' @details
#' The function internally rebuilds a minimal data frame with columns \code{x}, \code{y},
#' \code{ll}, \code{ul}, and \code{group_var} by selecting columns via \code{grep()} on
#' the provided patterns. Ensure each pattern uniquely matches one column. Lines are
#' drawn per unique value of \code{group_var}; CI polygons are drawn when \code{cis = TRUE}.
#' Data are plotted in the existing order; if needed, pre-sort \code{df} by \code{x} within
#' each group.
#'
#' @return \code{NULL}. Produces a base R plot as a side effect.
#'
#' @examples
#' # Toy example
#' set.seed(1)
#' df_ex <- data.frame(
#'   time = rep(0:4, 2),
#'   est  = c(seq(0.1, 0.3, length.out = 5),
#'            seq(0.08, 0.26, length.out = 5)),
#'   ll   = c(seq(0.08, 0.24, length.out = 5),
#'            seq(0.06, 0.21, length.out = 5)),
#'   ul   = c(seq(0.12, 0.36, length.out = 5),
#'            seq(0.10, 0.31, length.out = 5)),
#'   grp  = rep(c("A","B"), each = 5)
#' )
#' plot_traj(
#'   x_var = "time", y_var = "est", ll_var = "ll", ul_var = "ul",
#'   group_var = "grp", df = df_ex,
#'   x_min = 0, x_max = 4, y_min = 0, y_max = 0.4,
#'   x_lab = "Time", y_lab = "Estimate",
#'   cols = c("#1f77b4", "#d62728"), cis = TRUE, transparency = "33"
#' )
#'
#' @export
#' @family mbUtils
plot_traj <- function(x_var,y_var,ll_var,ul_var,group_var,df,x_min=0,
                      x_max,y_min=0,y_max,x_lab="",y_lab="",cols,
                      cis=TRUE,transparency=14,cex_text=1,lty=NULL,lwd=NULL) {
  df <- data.frame(cbind(df[,grep(x_var,colnames(df))],
                         df[,grep(y_var,colnames(df))],
                         df[,grep(ll_var,colnames(df))],
                         df[,grep(ul_var,colnames(df))],
                         df[,grep(group_var,colnames(df))]))
  colnames(df) <- c("x","y","ll","ul","group_var")
  n_groups <- length(unique(df$group_var))

  # Plot
  plot(x=1,y=1,xlim=c(x_min,x_max),ylim=c(y_min,y_max),
       type='n',xlab=x_lab,ylab=y_lab,cex.axis=cex_text,
       cex.lab=cex_text)

  if (is.null(cols)) {
    cols <- rep("#000000",times=n_groups)
  }

  if (is.null(lty)) {
    lty <- rep(1,times=n_groups)
  }

  if (is.null(lwd)) {
    lwd <- rep(1,times=n_groups)
  }

  for (i in 1:n_groups) {

    lines(x=df$x[df$group_var==unique(df$group_var)[i]],
          y=df$y[df$group_var==unique(df$group_var)[i]],
          col=cols[i],lty=lty[i],lwd=lwd[i])

    if (cis) {
      polygon(x=c(df$x[df$group_var==unique(df$group_var)[i]],
                  rev(df$x[df$group_var==unique(df$group_var)[i]])),
              y=c(df$ll[df$group_var==unique(df$group_var)[i]],
                  rev(df$ul[df$group_var==unique(df$group_var)[i]])),
              col=paste0(cols[i],transparency),border=F)
    }
  }
}
