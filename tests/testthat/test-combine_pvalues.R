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
  expect_warning(cp <- combine_pvalues(tab), "1e-15")
  expect_equal(cp, c(stouffer(c(1e-15, 0.01)), 0.2, stouffer(c(0.5, 0.3))))
  # zeros are also replaced when one-sided
  tab1 <- data.frame(a.p=c(0, 0.2), a.logFC=c(1, 1), b.p=c(0.01, 0.3), b.logFC=c(1, 1))
  expect_warning(cp1 <- combine_pvalues(tab1, alternative = "Up"))
  expect_equal(cp1[1], stouffer(c(5e-16, 0.005)))
})

test_that("zeros are the most significant", {
  # all are zero
  for (tab in list(data.frame(a.p=0), data.frame(a.p=c(0, 0), b.p=c(0, 0)))){
    expect_warning(cp <- combine_pvalues(tab), "1e-15")
    expect_true(all(cp > 0 & cp <= 2e-15))
  }
  # positive p-values below 1e-15
  for (small in c(1e-50, 1e-300, 5e-324)){
    expect_warning(cp <- combine_pvalues(data.frame(a.p=c(0.5, small, 0))))
    expect_lte(cp[3], cp[2])
    expect_lt(cp[2], cp[1])
    expect_warning(cp1 <- combine_pvalues(data.frame(a.p=c(0.5, small, 0), a.logFC=1), alternative="Up"))
    expect_false(anyNA(cp1))
    expect_lte(cp1[3], cp1[2])
  }
})

test_that("p & stat columns are paired by prefix", {
  tab <- data.frame(a.p=c(0.01, 0.2), b.p=c(0.5, 0.3), a.logFC=c(1, 1), b.logFC=c(-1, 1))
  cp <- combine_pvalues(tab, alternative="Up")
  expect_equal(cp, c(stouffer(c(0.005, 0.75)), stouffer(c(0.1, 0.15))))
  expect_equal(combine_pvalues(tab[, c(1, 2, 4, 3)], alternative="Up"), cp)
  expect_equal(two2one_tailed(tab[, c(1, 2, 4, 3)]), two2one_tailed(tab))
  expect_equal(combine_pvalues(tab[, c(1, 2, 4, 3)], p.cols="a.p|b.p", stat.cols="a.logFC|b.logFC", alternative="Up"), cp)
  # indices are paired by order
  expect_equal(combine_pvalues(tab[, c(1, 2, 4, 3)], p.cols=1:2, stat.cols=4:3, alternative="Up"), cp)
  # prefixes don't match
  colnames(tab)[4] <- "c.logFC"
  expect_error(combine_pvalues(tab, alternative="Up"), "b.p")
  expect_error(two2one_tailed(tab), "b.p")
  # 2nd p-value column has no stat
  expect_error(two2one_tailed(tab[, 1:3]), "must match")
})

test_that("missing stat gives missing one-sided p-value", {
  tab <- data.frame(a.p=c(0.01, 0.2), a.logFC=c(NA, 1))
  for (alt in c("greater", "less")){
    for (nperm in list(NULL, 999)){
      pv <- two2one_tailed(tab, alternative=alt, nperm=nperm)
      expect_equal(is.na(pv[, 1]), c(TRUE, FALSE))
    }
    expect_equal(is.na(combine_pvalues(tab, alternative=alt)), c(TRUE, FALSE))
  }
})

test_that("row of NAs gives NA if one-sided or two-sided", {
  tab <- data.frame(a.p=c(0.1, NA), a.logFC=c(1, NA))
  expect_equal(combine_pvalues(tab), c(0.1, NA))
  expect_equal(combine_pvalues(tab, alternative="Up"), c(0.05, NA))
})

test_that("matrix with one row", {
  tab <- data.frame(a.p=0.01, b.p=0.04)
  expect_equal(unname(combine_pvalues(as.matrix(tab))), stouffer(c(0.01, 0.04)))
})

test_that("zeros are never weaker than 1e-15", {
  tab <- data.frame(A.p=c(0, 0.3, 0.5), B.p=c(0.6, 0.4, 0.5))
  expect_warning(cp <- combine_pvalues(tab), "1e-15")
  expect_equal(cp[1], stouffer(c(1e-15, 0.6)))
  expect_equal(order(cp), 1:3)
  tab2 <- data.frame(A.p=c(0, 1e-6, 0.5), B.p=c(0.6, 1e-6, 0.5))
  expect_equal(suppressWarnings(combine_pvalues(tab2))[1], stouffer(c(1e-15, 0.6)))
  # half of the smallest positive p-value, if that's smaller
  expect_warning(cp3 <- combine_pvalues(data.frame(A.p=c(0, 1e-20, 0.5))), "5e-21")
  expect_equal(cp3[1], 5e-21)
})
