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

test_that("confidence intervals of unmoderated statistics match OLS", {
  res <- limma_contrasts(M, grp=grp, contrast.v=contr.v[3], moderated=FALSE, cols=c("logFC", "CI.L", "CI.R", "P.Value"))
  tt <- t.test(M["gene1", grp=="Last3"], M["gene1", grp=="First3"], var.equal=TRUE)
  expect_equal(unlist(res["gene1", c("Last3vsFirst3.CI.L", "Last3vsFirst3.CI.R")], use.names=FALSE), as.numeric(tt$conf.int))
  # moderated isn't changed
  res <- limma_contrasts(M, grp=grp, contrast.v=contr.v[3], cols=c("logFC", "CI.L", "CI.R", "P.Value"))
  lim <- topTable(eBayes(contrasts.fit(lmFit(M, design), c(-1, 1))), number=Inf, confint=TRUE)
  expect_equal(res[rownames(lim), "Last3vsFirst3.CI.L"], lim$CI.L)
})

test_that("cols that aren't available", {
  expect_error(limma_contrasts(M, grp=grp, contrast.v=contr.v[3], moderated=FALSE, cols=c("logFC", "B")), "moderated")
  expect_error(limma_contrasts(M, grp=grp, contrast.v=contr.v[3], treat.lfc=0.1, cols=c("logFC", "B")), "moderated")
})

test_that("z & SE with one feature", {
  cols <- c("logFC", "t", "z", "SE", "P.Value")
  f <- function(x) limma_contrasts(x, grp=grp, contrast.v=contr.v[3], moderated=FALSE, cols=cols)["gene1",]
  expect_equal(f(M["gene1",, drop=FALSE]), f(M))
})

test_that("adjust.method NULL is BH", {
  expect_equal(limma_contrasts(M, grp=grp, contrast.v=contr.v, adjust.method=NULL), limma_contrasts(M, grp=grp, contrast.v=contr.v))
  expect_equal(limma_cor(M, pheno.v, adjust.method=NULL), limma_cor(M, pheno.v))
  expect_equal(ezcor(M, pheno.v, adjust.method=NULL), ezcor(M, pheno.v))
  f.tost <- function(...) limma_tost(M, grp=grp, contrast.v=contr.v[3], tost.lfc=0.3, ...)
  expect_equal(f.tost(adjust.method=NULL), f.tost())
  f.rc <- function(...) roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3], ...)
  expect_equal(f.rc(adjust.method=NULL), f.rc())
  f.cor <- function(...) roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, ...)
  expect_equal(f.cor(adjust.method=NULL), f.cor())
  f.fe <- function(...) fisher_enrichment(list(top=rownames(eztt)[1:20]), G=G, feat.tab=eztt, ...)
  expect_equal(f.fe(adjust.method=NULL), f.fe())
  f.cam <- function(...) ezcamerapr(M[, 1:2], G=G, feat.tab=eztt, ...)
  expect_equal(f.cam(adjust.method=NULL), f.cam())
})
