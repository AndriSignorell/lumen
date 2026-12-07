# .printSignifCodes() ---------------------------------------------------------

test_that(".printSignifCodes prints the legend", {
  expect_output(lumen:::.printSignifCodes(),
                "Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1",
                fixed = TRUE)
  expect_output(lumen:::.printSignifCodes(), "^---")
})
