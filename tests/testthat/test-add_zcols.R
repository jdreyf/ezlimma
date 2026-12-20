context('add z cols')

# if fit holds > 1 comparison, eztoptab yields F-stat
test_that("one comparison w/ prefix", {
  eztt1 <- ezlimma:::eztoptab(fit, prefix = 'abc', cols = c("t", "logFC", "P.Value"))
  eztt1.z <- add_zcols(eztt1)
  expect_true("abc.z" %in% colnames(eztt1.z))
  expect_lte(which(colnames(eztt1.z) == "abc.z"), which(colnames(eztt1.z) == "abc.t"))
  expect_true(all(abs(eztt1.z$abc.z) <= abs(eztt1.z$abc.t)))
  
  eztt1.z2 <- add_zcols(eztt1, stat.suffix = "logFC")
  # allowed vector inputs
  expect_equal(eztt1.z$abc.z, eztt1.z2$abc.z)
})

test_that("one comparison w/o prefix", {
  eztt2 <- ezlimma:::eztoptab(fit, cols = c("t", "P.Value"))
  eztt2.z <- add_zcols(eztt2)
  expect_true("z" %in% colnames(eztt2.z))
  expect_lte(which(colnames(eztt2.z) == "z"), which(colnames(eztt2.z) == "t"))
  expect_true(all(abs(eztt2.z$z) <= abs(eztt2.z$t)))
})

test_that(">1 comparisons w/ prefix  for logFC", {
  eztt.z <- add_zcols(eztt, stat.suffix = "logFC")
  expect_true(all(c("First3.z", "Last3.z", "Last3vsFirst3.z") %in% colnames(eztt.z)))
  expect_true(all(sign(eztt.z$First3.z) <= sign(eztt.z$First3.logFC)))
})

test_that("preserves rownames", {
  eztt.z <- add_zcols(eztt, stat.suffix = "logFC")
  expect_equal(rownames(eztt), rownames(eztt.z))
})

test_that("errors if stat.suffix and p.suffix don't match", {
  expect_error(add_zcols(eztt, stat.suffix = "logFC", p.suffix = "P.Value"))
  expect_error(add_zcols(eztt, stat.suffix = "t", p.suffix = "P.Value"))
})

test_that("works on tibbles", {
  eztt.tib <- tibble::as_tibble(eztt, rownames = "gene")
  eztt.tib.z <- add_zcols(eztt.tib, stat.suffix = "logFC")
  eztt.z <- add_zcols(eztt, stat.suffix = "logFC")
  expect_lte(which(colnames(eztt.tib.z) == "First3.z"), which(colnames(eztt.tib.z) == "First3.logFC"))
  expect_equal(sign(eztt.tib.z$First3.z), sign(eztt.tib.z$First3.logFC))
  expect_equal(rownames(eztt), eztt.tib.z$gene)
  expect_equal(eztt.z$First3.z, eztt.tib.z$First3.z)
})

test_that("one row", {
  tab <- data.frame(a.t=c(2, -1), a.p=c(0.05, 0.3), b.t=c(1, 3), b.p=c(0.4, 0.01), row.names=c("g1", "g2"))
  expect_equal(ezlimma:::add_zcols(tab[1,]), ezlimma:::add_zcols(tab)[1,])
})
