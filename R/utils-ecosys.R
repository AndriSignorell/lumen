

# internal utilities for the DescToolsX ecosystem
#    (to be used in every package, where needed)


#' @keywords internal
.printSignifCodes <- function() {
  cat(
    "---\n",
    "Signif. codes:  ",
    "0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n",
    sep = ""
  )
}


