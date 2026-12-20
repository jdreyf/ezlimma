test_that("works on tibbles", {
  v1 <- combine_pvalues(eztt)
  v2 <- tibble::as_tibble(eztt) |> combine_pvalues()
  v3 <- eztt |> tibble::rowid_to_column("gene") |> combine_pvalues()
  expect_equal(setNames(v1, nm=NULL), v2)
  expect_equal(v2, v3)
})

# Stouffer, calculated by hand from one-sided p-values
stouffer <- function(p) pnorm(sum(qnorm(p, lower.tail = FALSE))/sqrt(length(p)), lower.tail = FALSE)

test_that("one-sided alternative transforms all p columns", {
  tab <- data.frame(a.p=c(0.01, 0.2), a.logFC=c(1, 1), b.p=c(0.001, 0.3), b.logFC=c(-3, 1))
  expect_equal(combine_pvalues(tab, alternative = "Up"), c(stouffer(c(0.005, 0.9995)), stouffer(c(0.1, 0.15))))
  expect_equal(combine_pvalues(tab, alternative = "Down"), c(stouffer(c(0.995, 0.0005)), stouffer(c(0.9, 0.85))))
})

test_that("one-sided works when a column name is a suffix of another", {
  tab <- data.frame(x.p=c(0.01, 0.2), x.logFC=c(1, 1), p=c(0.001, 0.3), logFC=c(-3, 1))
  expect_equal(combine_pvalues(tab, alternative = "Up"), c(stouffer(c(0.005, 0.9995)), stouffer(c(0.1, 0.15))))
  expect_equal(unname(combine_pvalues(as.matrix(tab), alternative = "Up")), combine_pvalues(tab, alternative = "Up"))
  expect_equal(unname(combine_pvalues(tibble::as_tibble(tab), alternative = "Up")), combine_pvalues(tab, alternative = "Up"))
})

test_that("NAs are omitted per row", {
  tab <- data.frame(a.p=c(0.01, 0.2, NA), b.p=c(NA, 0.3, NA), c.p=c(0.04, 0.5, NA))
  cp <- combine_pvalues(tab)
  expect_equal(cp[1:2], c(stouffer(c(0.01, 0.04)), stouffer(c(0.2, 0.3, 0.5))))
  expect_true(is.na(cp[3]))
  cp2 <- combine_pvalues(tab[1:2,], only.p = FALSE)
  expect_false(anyNA(cp2))
  
  # one-sided, where 2nd contrast is missing for a row & all other stats match alternative
  tab2 <- data.frame(a.p=c(0.01, 0.2), a.logFC=c(1, 1), b.p=c(NA, 0.3), b.logFC=c(NA, 1))
  expect_equal(combine_pvalues(tab2, alternative = "Up"), c(0.005, stouffer(c(0.1, 0.15))))
  tab3 <- data.frame(a.p=c(0.01, 0.2), a.Direction=c("Up", "Up"), b.p=c(NA, 0.3), b.Direction=c(NA, "Down"))
  expect_equal(combine_pvalues(tab3, alternative = "Up"), c(0.005, stouffer(c(0.1, 0.85))))
})

test_that("zeros are replaced when there are NAs", {
  tab <- data.frame(a.p=c(0, 0.2, 0.5), b.p=c(0.01, NA, 0.3))
  expect_warning(cp <- combine_pvalues(tab), "0.005")
  expect_equal(cp, c(stouffer(c(0.005, 0.01)), 0.2, stouffer(c(0.5, 0.3))))
  # zeros are also replaced when one-sided
  tab1 <- data.frame(a.p=c(0, 0.2), a.logFC=c(1, 1), b.p=c(0.01, 0.3), b.logFC=c(1, 1))
  expect_warning(cp1 <- combine_pvalues(tab1, alternative = "Up"))
  expect_equal(cp1[1], stouffer(c(0.0025, 0.005)))
})
