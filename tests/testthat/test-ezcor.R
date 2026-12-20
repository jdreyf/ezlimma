context("ezcor")

test_that("matches cor", {
  #make separate apply calls to ensure no bugs
  m.r <- apply(M, 1, function(v){
    cor(v, pheno.v)
  })
  m.p <- apply(M, 1, function(v){
    cor.test(v, pheno.v)$p.value
  })
  res1 <- ezcor(M, pheno.v, method="pearson", reorder.rows = FALSE)
  expect_equal(res1[,"cor"], m.r)
  expect_equal(res1[,"p"], m.p)
  
  #make separate apply calls to ensure no bugs
  m.r <- apply(M, 1, function(v){
    cor(v, pheno.v, method = "kendall")
  })
  m.p <- apply(M, 1, function(v){
    cor.test(v, pheno.v, method = "kendall")$p.value
  })
  res1 <- ezcor(M, pheno.v, method="kendall", reorder.rows = FALSE)
  expect_equal(res1[,"tau"], m.r)
  expect_equal(res1[,"p"], m.p)
  
  #pheno2 has NAs
  res2 <- ezcor(M, pheno2, method="pearson", reorder.rows = TRUE, adjust.method = "BY")
  #cor.test but not cor handles NAs
  m.r2 <- apply(M, 1, function(v){
    cor.test(v, pheno2)$p.value
  })
  expect_equal(res2[rownames(M), "p"], m.r2)
  #reorder
  expect_false(rownames(res2)[1] == "gene1")
  expect_equal(colnames(res2)[3], "BY")
})

test_that("one feature", {
  res <- ezcor(M[1,, drop=FALSE], pheno.v, prefix="a")
  expect_equal(dimnames(res), list("gene1", c("a.cor", "a.p", "a.FDR")))
  expect_equal(res[1, "a.p"], cor.test(M[1,], pheno.v)$p.value)
})

test_that("features with too few values are NA", {
  mm <- M
  mm[1, 1:4] <- NA
  mm[2, 1:5] <- NA
  for (meth in c("pearson", "kendall", "spearman")){
    res <- ezcor(mm, pheno.v, method=meth, reorder.rows=FALSE)
    expect_equal(colnames(res), colnames(ezcor(M, pheno.v, method=meth)))
    expect_true(all(is.na(res[2,])))
    expect_equal(is.na(res[1, "p"]), meth=="pearson")
    expect_equal(res[-(1:2), "p"], ezcor(M, pheno.v, method=meth, reorder.rows=FALSE)[-(1:2), "p"])
  }
  expect_error(ezcor(M, setNames(c(1, 2, NA, NA, NA, NA), colnames(M))), "phenotype")
})
