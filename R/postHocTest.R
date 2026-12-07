
#' Post Hoc Tests for Multiple Comparisons Following Anova
#'
#' Provides a unified interface for several parametric post hoc tests
#' following a significant ANOVA. The function computes pairwise
#' comparisons of group means with different methods for controlling
#' the family-wise error rate.
#'
#' @details
#' Post hoc tests differ in how strongly they control type I error.
#' Conservative methods reduce false positives but have lower power,
#' while more liberal methods increase power at the cost of a higher
#' false positive rate.
#'
#' **LSD (Fisher)**: \verb{   }No adjustment for multiple testing;
#'   highest power but inflated type I error. Mainly suitable for a small
#'   number of groups.
#'
#' **Bonferroni** (Dunn's (Bonferroni) t-test): \verb{   }Adjusts p-values 
#'   by the number of comparisons;
#'   simple and robust, but often overly conservative.
#'
#' **Tukey HSD**: \verb{   }Controls the family-wise error rate for all
#'   pairwise comparisons; widely used and generally recommended for balanced
#'   designs.
#'
#' **Newman-Keuls**: \verb{   }Stepwise procedure with more power than Tukey,
#'   but weaker error control; may inflate type I error.
#'
#' **Duncan**: \verb{   }Similar to Newman-Keuls but more liberal; provides
#'   higher power at the cost of increased false positives.
#'
#'  **Scheffé**: \verb{   }Very conservative; suitable for both pairwise and
#'   complex (contrast-based) comparisons.
#' 
#' **Guidance**\cr
#' Tukey HSD is typically a good default for pairwise comparisons.
#' Bonferroni is useful when strict error control is required.
#' Scheffé is appropriate for more complex contrasts.
#'
#' **Tables** \cr
#' For tables pairwise chi-square tests can be performed,
#' either without correction or with correction for multiple testing following
#' the logic in [p.adjust()]. 
#' 
#' @name postHoc
#' @aliases postHocTest postHocTest.aov postHocTest.table postHocTest.matrix print.postHocTest plot.postHocTest
#' 
#' @param x an object of class `aov`.
#' @param method one of `"hsd"`, `"bonferroni"`, `"lsd"`,
#' `"scheffe"`, `"newman-keuls"`, `"duncan"`, defining the
#' method for the pairwise comparisons (may be abbreviated).
#' @param p.adjust.method for the post hoc test of tables: the method used
#' to adjust the p-values, one of the methods of [p.adjust()]. Defaults to
#' `"none"`.
#' @param which a character vector listing terms in the fitted model for which
#' the intervals should be calculated. Defaults to all the terms. 
#' @param conf.level a numeric value between zero and one giving the
#' family-wise confidence level to use.  If this is set to NA, just a matrix
#' with the p-values will be returned. 
#' @param ordered a logical value indicating if the levels of the factor should
#' be ordered according to increasing average in the sample before taking
#' differences. If ordered is `TRUE` then the calculated differences in
#' the means will all be positive. The significant differences will be those
#' for which the lower end point is positive. \cr This argument will be ignored
#' if method is not either `hsd` or `newman-keuls`.
#' @param digits controls the number of fixed digits to print.
#' @param \dots further arguments, not used so far.
#'  
#' @return An object of class `"PostHocTest"`: a list of data frames
#' containing the mean difference, lower and upper confidence interval bounds,
#' and p-value when `conf.level` is not `NA`; otherwise, a list of
#' p-value matrices.
#' 
#' @seealso [TukeyHSD()], [aov()],
#' [pairwise.t.test()], [scheffeTest()] 
#' 
#' @examples
#' 
#' postHocTest(aov(breaks ~ tension, data = warpbreaks), method = "lsd")
#' postHocTest(aov(breaks ~ tension, data = warpbreaks), method = "hsd")
#' postHocTest(aov(breaks ~ tension, data = warpbreaks), method = "scheffe")
#' 
#' r.aov <- aov(breaks ~ tension, data = warpbreaks)
#' 
#' # compare p-values:
#' round(cbind(
#'     lsd= postHocTest(r.aov, method="lsd")$tension[,"p.value"]
#'   , bonf=postHocTest(r.aov, method="bonf")$tension[,"p.value"]
#' ), 4)
#' 
#' # only p-values by setting conf.level to NA
#' postHocTest(aov(breaks ~ tension, data = warpbreaks), method = "hsd",
#'             conf.level=NA)
#' 
#' @rdname postHoc
#' @family test.posthoc
#' @concept post-hoc
#'
#' @export
postHocTest <- function (x, ...) {
  .stopIfWeighted(NULL, ...)
  UseMethod("postHocTest")
}



#' @rdname postHoc
#' @export
postHocTest.aov <- function (x, which = NULL,
                             method=c("hsd","bonferroni","lsd","scheffe",
                                      "newman-keuls","duncan"),
                             conf.level = 0.95, ordered = FALSE, ...) {
  
  method <- match.arg(method)
  checkConfLevel(conf.level)
  
  .stopIfCovariates(x)

  # the MSE below comes from unweighted residuals
  .stopIfWeighted(x)
  
  FUN_MAP <- list(
    bonferroni = .bonferroni,
    lsd = .lsd,
    hsd = .hsd,
    "newman-keuls" = .newmankeuls,
    duncan = .duncan,
    scheffe = .scheffe
  )
  
  mm <- model.tables(x, "means")
  if (is.null(mm$n))
    stop("no factors in the fitted model")
  
  tabs <- mm$tables[-1L]
  
  if(is.null(which)) which <- seq_along(tabs)
  tabs <- tabs[which]
  
  nn <- mm$n[names(tabs)]
  nn_na <- is.na(nn)
  
  if (all(nn_na))
    stop("'which' specified no factors")
  
  if (any(nn_na)) {
    warning("'which' specified some non-factors which will be dropped")
    tabs <- tabs[!nn_na]
    nn <- nn[!nn_na]
  }
  
  out <- setNames(vector("list", length(tabs)), names(tabs))
  estimates <- out
  MSE <- sum(x$residuals^2)/x$df.residual
  
  for (nm in names(tabs)) {
    
    tab <- tabs[[nm]]
    means <- as.vector(tab)
    
    nms <- if (length(dim(tab)) > 1L) {
      dn <- dimnames(tab)
      apply(do.call("expand.grid", dn), 1L, paste, collapse = ":")
    } else names(tab)
    
    n <- nn[[nm]]
    if (length(n) < length(means))
      n <- rep.int(n, length(means))
    
    if (method %in% c("hsd", "newman-keuls", "duncan") && isTRUE(ordered)) {
      ord <- order(means)
      means <- means[ord]
      n <- n[ord]
      if (!is.null(nms)) nms <- nms[ord]
    }
    
    estimates[[nm]] <- setNames(means, nms)
    
    center_mat <- outer(means, means, "-")
    keep <- lower.tri(center_mat)
    center <- center_mat[keep]
    
    k <- length(means)
    fun <- FUN_MAP[[method]]
    
    res <- if (method %in% c("newman-keuls", "duncan")) {
      fun(center = center, means = means, n = n,
          MSE = MSE, df = x$df.residual, conf.level = conf.level)
    } else {
      fun(center = center, n = n,
          MSE = MSE, df = x$df.residual,
          k = k, conf.level = conf.level)
    }
    
    width <- res$width
    pvals <- res$pvals
    method.str <- res$method.str
    
    if (!is.null(conf.level) && !is.na(conf.level)) {
      
      dnames <- list(NULL, c("diff", "lci", "uci", "p.value"))
      if (!is.null(nms))
        dnames[[1L]] <- outer(nms, nms, paste, sep = "-")[keep]
      
      out[[nm]] <- array(
        c(center, center - width, center + width, pvals),
        c(length(width), 4L),
        dnames
      )
      
    } else {
      
      mat <- matrix(NA, nrow = length(means), ncol = length(means))
      mat[lower.tri(mat)] <- pvals
      dimnames(mat) <- list(nms, nms)
      out[[nm]] <- mat[-1, -ncol(mat), drop = FALSE]
    }
  }
  
  class(out) <- "PostHocTest"
  attr(out, "orig.call") <- x$call
  attr(out, "conf.level") <- conf.level
  attr(out, "ordered") <- ordered
  # kept on the list, not on its matrices, where they would be printed
  attr(out, "estimates") <- estimates
  attr(out, "method") <- method.str
  attr(out, "method.str") <- gettextf(
    "\n  Posthoc multiple comparisons of means : %s \n",
    method.str
  )
  
  return(out)
}




#' @rdname postHoc
#' @export
postHocTest.matrix <- function(x, p.adjust.method = c("none","fdr","BH","BY","bonferroni","holm","hochberg","hommel"),
                               conf.level = NA, ...) {
  
  # http://support.sas.com/resources/papers/proceedings14/1544-2014.pdf
  
  # NA default: the table method forwards conf.level explicitly, so a
  # missing() test fired the warning on every call via a table
  if (!is.na(conf.level))
    warning("conf.level is not supported for postHocTest.matrix; ",
            "only p-values are returned")
  
  # no conf.level supported so far
  conf.level  <- NA
  
  p.adjust.method <- match.arg(p.adjust.method)
  
  pvals <- pairApply(t(as.matrix(x)), 
                     FUN = function(y1, y2) 
                       chisq.test(cbind(y1,y2))$p.value, symmetric=TRUE)
  
  pvals[upper.tri(pvals, diag=TRUE)] <- NA
  
  if(p.adjust.method != "none")
    pvals[] <- p.adjust(pvals, method=p.adjust.method)
  
  #  pvals[] <- format.pval(pvals, digits = 2, na.form = "-")
  pvals <- pvals[-1, -ncol(pvals), drop = FALSE]
  out <- list()
  out[[deparse1(substitute(x))]] <- pvals
  
  class(out) <- c("PostHocTest")
  attr(out, "orig.call") <- "table"
  attr(out, "conf.level") <- conf.level
  attr(out, "ordered") <- FALSE
  attr(out, "method") <- p.adjust.method
  attr(out, "method.str") <- gettextf("\n  Posthoc multiple comparisons on chi-square test : %s \n", attr(out, "method"))
  
  return(out)
  
}


#' @rdname postHoc
#' @export
postHocTest.table <- function(x, p.adjust.method = c("none","fdr","BH","BY","bonferroni","holm","hochberg","hommel"),
                              conf.level = NA, ...) {
  class(x) <- "matrix"
  postHocTest(x, p.adjust.method=p.adjust.method, conf.level=conf.level, ...)
}




#' @rdname postHoc
#' @export
print.PostHocTest <- function(x, digits = getOption("digits", 3), ...) {
  
  method_str <- attr(x, "method.str")
  conf_level <- attr(x, "conf.level")
  ordered <- attr(x, "ordered")
  orig_call <- attr(x, "orig.call")
  
  cat(method_str)
  
  if (!is.null(conf_level) && !is.na(conf_level)) {
    cat("    ", format(100 * conf_level, digits = 2),
        "% family-wise confidence level\n", sep = "")
  }
  
  if (isTRUE(ordered)) {
    cat("    factor levels have been ordered\n")
  }
  
  if (!is.null(orig_call)) {
    cat("\nFit: ", deparse(orig_call, width.cutoff = 500L), "\n\n", sep = "")
  } else {
    cat("\n")
  }
  
  xx <- unclass(x)
  
  attributes(xx)[c("orig.call", "conf.level", "ordered", "method.str", "method",
                   "estimates")] <- NULL
  xx[["data.name"]] <- NULL
  
  if (!is.null(conf_level) && !is.na(conf_level)) {
    
    xx <- lapply(xx, function(xi) as.data.frame(xi))
    
    for (nm in names(xx)) {
      if ("p.value" %in% names(xx[[nm]])) {
        xx[[nm]]$signif <- fm(xx[[nm]]$p.value, fmt = "*")
        xx[[nm]]$p.value <- fm(xx[[nm]]$p.value, fmt = "p")
      }
    }
    
    print.default(xx, digits = digits, ...)
    .printSignifCodes()

  } else {
    
    for (nm in names(xx)) {
      # naForm, not na.form: the latter is the argument of format.pval(),
      # from which this branch was ported (see the commented line above).
      # fm() has no na.form, so it landed in '...' and aborted the print
      # method - only in this branch, which no example but the last one
      # reaches.
      xx[[nm]][] <- fm(xx[[nm]], fmt = "p", naForm = "-")
    }
    
    print(xx, digits = digits, quote = FALSE, ...)
  }
  
  cat("\n")
  
  invisible(x)
}




#' Plot Routine for Posthoc Tests Results
#' 
#' The plot method visualizes pairwise comparisons from a `PostHocTest` object 
#' using dot plots.
#' Each component of `x` is plotted separately, showing estimated differences
#' along with confidence intervals. A vertical reference line at zero is added.
#'
#'
#' @param x an object of class `"PostHocTest"`, typically returned by
#'   [postHocTest()].
#' @param ... additional graphical parameters passed to
#'   [pharos::plotDot()] and base plotting functions.
#'
#' @details
#' For each factor in `x`, a dot plot is produced displaying pairwise
#' differences in means and their confidence intervals. The confidence level
#' is taken from the `"conf.level"` attribute of `x`.
#'
#' @return
#' Invisibly returns `NULL`.
#'
#' @seealso [pharos::plotDot()]
#'
#' @method plot PostHocTest
#' @family test.posthoc
#' @concept multiple-comparisons
#'
#' @export
plot.PostHocTest <- function(x, ...){
  for (i in seq_along(x)) {
    
    xi <- x[[i]][, -4L, drop = FALSE]
    
    plotDot(xi, items=rownames(xi), ...)
    
    abline(v = 0, lty = 2, lwd = 0.5, ...)
    title(main = paste0(format(100 * attr(x, "conf.level"), digits = 2L), 
                        "% family-wise confidence level\n"),
          xlab = paste("Differences in mean levels of", names(x)[i]))
  }
}



# == internal helper functions ================================================


.bonferroni <- function(center, n, MSE, df, k, conf.level) {
  se <- sqrt(MSE * outer(1/n, 1/n, "+"))
  keep <- lower.tri(se)
  
  # two-sided Bonferroni: alpha is split over the m = k*(k-1)/2 pairs AND
  # the two tails, i.e. qt(1 - alpha/(2m)) - the k*(k-1) of the original
  # was right. The p-values below use the same correction, so the interval
  # excludes 0 exactly when pval < alpha.
  m <- k * (k - 1) / 2
  width <- qt(1 - (1 - conf.level) / (2 * m), df) * se[keep]
  est <- center / se[keep]
  pvals <- pmin(2 * pt(abs(est), df = df, lower.tail = FALSE) * m, 1)
  
  list(width=width, est=est, pvals=pvals, method.str="Bonferroni")
}


.lsd <- function(center, n, MSE, df, k, conf.level) {
  se <- sqrt(MSE * outer(1/n, 1/n, "+"))
  keep <- lower.tri(se)
  
  width <- qt(1 - (1 - conf.level)/2, df) * se[keep]
  est <- center / se[keep]
  pvals <- 2 * pt(abs(est), df = df, lower.tail = FALSE)
  
  list(width=width, est=est, pvals=pvals, method.str="Fisher LSD")
}


.hsd <- function(center, n, MSE, df, k, conf.level) {
  se <- sqrt((MSE/2) * outer(1/n, 1/n, "+"))
  keep <- lower.tri(se)
  
  width <- qtukey(conf.level, k, df) * se[keep]
  est <- center / se[keep]
  pvals <- ptukey(abs(est), k, df, lower.tail = FALSE)
  
  list(width=width, est=est, pvals=pvals, method.str="Tukey HSD")
}


.newmankeuls <- function(center, means, n, MSE, df, conf.level) {
  se <- sqrt((MSE/2) * outer(1/n, 1/n, "+"))
  keep <- lower.tri(se)
  
  nmean <- (abs(outer(rank(means), rank(means), "-")) + 1)[keep]
  
  width <- qtukey(conf.level, nmean, df) * se[keep]
  est <- center / se[keep]
  pvals <- ptukey(abs(est), nmean, df, lower.tail = FALSE)
  
  list(width=width, est=est, pvals=pvals, method.str="Newman-Keuls")
}


.duncan <- function(center, means, n, MSE, df, conf.level) {
  se <- sqrt((MSE/2) * outer(1/n, 1/n, "+"))
  keep <- lower.tri(se)
  
  nmean <- (abs(outer(rank(means), rank(means), "-")) + 1)[keep]
  
  width <- qtukey(conf.level^(nmean-1), nmean, df) * se[keep]
  est <- center / se[keep]
  pvals <- 1 - (1 - ptukey(abs(est), nmean, df, lower.tail = FALSE))^(1/(nmean - 1))
  
  list(width=width, est=est, pvals=pvals,
       method.str="Duncan's new multiple range test")
}


.scheffe <- function(center, n, MSE, df, k, conf.level) {
  se <- sqrt(MSE * outer(1/n, 1/n, "+"))
  keep <- lower.tri(se)
  
  Fcrit <- qf(conf.level, k - 1, df)
  width <- sqrt((k - 1) * Fcrit) * se[keep]
  est <- center / se[keep]
  pvals <- pf(est^2/(k - 1), k - 1, df, lower.tail = FALSE)
  
  list(width=width, est=est, pvals=pvals, method.str="Scheff\u00e9")
}


