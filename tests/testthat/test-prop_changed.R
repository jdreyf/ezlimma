context("prop changed")

test_that("proportions", {
  tab <- data.frame(stat=c(1, -1, 2, 3, NA), p=c(0.01, 0.02, 0.5, NA, 0.01), row.names=letters[1:5])
  sets <- list(s1=c("a", "b", "c"), s2=c("a", "b", "c", "d", "e"), s3=c("d", "e"))
  pc <- ezlimma:::prop_changed(tab, sets)
  expect_equal(pc["s1",], c(PropUpP05=1/3, PropDownP05=1/3))
  # missing values are ignored
  expect_equal(pc["s2",], pc["s1",])
  expect_true(all(is.na(pc["s3",])))
  tab$p[1] <- 1.5
  expect_error(ezlimma:::prop_changed(tab, sets))
})
