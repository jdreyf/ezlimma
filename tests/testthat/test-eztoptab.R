context('eztoptab')

test_that("adjust.method none", {
  eztt.none <- ezlimma:::eztoptab(fit, adjust.method = 'none', prefix = 'abc')
  expect_false(any(grepl('adj\\.P\\.Val', colnames(eztt.none))))
  expect_true(all(grepl('abc', colnames(eztt.none))))
  expect_equal(eztt.none$abc.p, eztt.none$abc.none)
})

test_that("adjust.method holm", {
  eztt.holm <- ezlimma:::eztoptab(fit, adjust.method = 'holm', prefix = 'a-b')
  expect_false(any(grepl('adj\\.P\\.Val', colnames(eztt.holm))))
  expect_true(all(grepl('a-b', colnames(eztt.holm), fixed = TRUE)))
  expect_true(all(eztt.holm$`a-b.p` <= eztt.holm$`a-b.holm`))
})

test_that("z", {
  eztt <- ezlimma:::eztoptab(fit, prefix = 'abc', cols=c("z", "t"))
  expect_true( all(abs(eztt$abc.z) <= abs(eztt$abc.t)) )
  
  eztt2 <- ezlimma:::eztoptab(fit, prefix = 'abc', cols=c("z"), adjust.method="BH", coef=NULL)
  expect_false("abc.t" %in% colnames(eztt2))
  
  eztt3 <- ezlimma:::eztoptab(fit, prefix = 'abc', cols=c("z", "logFC"), adjust.method="BH", coef=NULL)
  expect_false("abc.t" %in% colnames(eztt3))
  expect_gte(ncol(eztt3), 2)
})

test_that("F-test drops per-coefficient columns", {
  et <- ezlimma:::eztoptab(fit2, coef = 1:2, cols = c("F", "P.Value", "adj.P.Val"))
  et2 <- ezlimma:::eztoptab(fit2, coef = 1:2, 
                            cols = c("F", "P.Value", "adj.P.Val", "logFC", "t", "z", "SE", "CI.L", "CI.R", "B"))
  expect_equal(colnames(et2), c("F", "p", "FDR"))
  expect_equal(et2, et)
})

test_that("SE matches limma", {
  fit3 <- contrasts.fit(lmFit(M, design), c(-1, 1))
  se.ols <- drop(fit3$stdev.unscaled)*fit3$sigma
  fit.eb <- eBayes(fit3)
  se.eb <- drop(fit3$stdev.unscaled)*sqrt(fit.eb$s2.post)
  lc <- function(...) limma_contrasts(M, grp=grp, contrast.v=contr.v[3], cols=c("logFC", "SE", "t", "P.Value"), ...)
  for (lfc in list(NULL, 0.1, 5)){
    res <- lc(treat.lfc=lfc)
    expect_equal(setNames(res$Last3vsFirst3.SE, rownames(res))[rownames(M)], setNames(se.eb, rownames(M)))
  }
  res <- lc(moderated=FALSE)
  expect_equal(setNames(res$Last3vsFirst3.SE, rownames(res))[rownames(M)], setNames(se.ols, rownames(M)))
  # no row names
  fit.nonm <- eBayes(contrasts.fit(lmFit(unname(M), design), c(-1, 1)))
  tt <- eztoptab(fit.nonm, coef=1, cols=c("logFC", "SE", "t"))
  expect_equal(tt$SE, tt$logFC/tt$t)
})
