context("write_gmt")

# also tested in test_read_gmt

test_that("write bad gmt.lst", {
  expect_error(write_gmt(G[[1]]))
})

test_that("file is replaced & NULL descriptions are kept", {
  ff <- tempfile(fileext = ".gmt")
  gmt <- list(list(name="a", description=NULL, genes=c("g1", "g2", "g3")), list(name="b", description="desc", genes="g4"))
  write_gmt(gmt, ff)
  write_gmt(gmt, ff)
  rg <- read_gmt(ff)
  expect_equal(names(rg), c("a", "b"))
  expect_equal(rg$a$genes, c("g1", "g2", "g3"))
  expect_equal(rg$b, list(name="b", description="desc", genes="g4"))
  unlink(ff)
})
