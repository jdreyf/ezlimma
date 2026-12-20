context("multi_cor")

test_that("matches ezcor", {
  res.ez <- ezcor(M, pheno2, method="spearman", reorder.rows = TRUE)
  expect_lte(res.ez[1, "p"], min(res.ez[-1, "p"]))
  res.mc <- multi_cor(M, cbind(a=pheno.v, b=pheno2), method="spearman", reorder.rows = FALSE)
  expect_equal(as.numeric(res.ez[rownames(M), "p"]), as.numeric(res.mc[,"b.p"]))
  expect_error(multi_cor(M, pheno.v, method="limma", reorder.rows = FALSE))
})

test_that("matches limma", {
  res.lc <- limma_cor(M, pheno.v, reorder.rows = FALSE, prefix = colnames(pheno.v), cols = c('AveExpr', 'P.Value', 'adj.P.Val', 'logFC'))
  res.mc2 <- multi_cor(M, cbind(a=pheno.v, b=pheno.v), method="limma", reorder.rows = FALSE)
  res.lc <- res.lc[rownames(res.mc2),]
  res.lc.pval <- setNames(res.lc$p,rownames(res.lc))
  expect_equal(as.numeric(res.lc.pval), as.numeric(res.mc2[,"b.p"]))
  
  # with NAs
  pheno2.nona <- na.omit(pheno2)
  expect_error(res.mc.na <- multi_cor(M, cbind(a=pheno2, b=pheno.v, c=rep(NA, length(pheno.v))), method="limma", reorder.rows = FALSE))
  res.lc2 <- limma_cor(M[, !is.na(pheno2)], pheno2.nona, reorder.rows = FALSE, prefix = colnames(pheno.v), cols = c('AveExpr', 'P.Value', 'adj.P.Val', 'logFC'))
  res.mc3 <- multi_cor(M, cbind(a=pheno2, b=pheno.v), method="limma", reorder.rows = FALSE)
  expect_equal(res.mc3[rownames(res.mc2), "b.p"], res.mc2$b.p)
  expect_equal(res.mc3[rownames(res.lc2), "a.p"], res.lc2$p)
  
  # with block
  block.tmp <- c("a", letters[1:5])
  res.lc3 <- limma_cor(M, phenotype = pheno.v, block = block.tmp, correlation = -0.5, reorder.rows = FALSE)
  res.mc4 <- multi_cor(M, cbind(a=pheno2, b=pheno2, c=pheno.v, d=pheno.v), method="limma", block = block.tmp, 
                       correlation = c(0, 0.9, -0.5, 0.5), reorder.rows = FALSE)
  expect_equal(res.lc3$p, res.mc4$c.p)
  expect_equal(res.lc3$slope, res.mc4$c.slope)
  # block should matter for pheno.v but not for pheno2, since it only one sample per block
  expect_equal(res.mc4$a.p, res.mc4$b.p)
  expect_true(res.mc4$c.p[1] != res.mc4$d.p[1])
})

test_that("rows get reordered", {
  res.mc2 <- multi_cor(M, cbind(a=pheno.v, b=pheno.v), method="limma", reorder.rows = FALSE)
  res.mc3 <- multi_cor(M, cbind(a=pheno.v, b=pheno.v), method="limma", reorder.rows = TRUE)
  expect_false(all(order(rownames(res.mc3)) == order(rownames(res.mc2))))
})

test_that("covars", {
  des.lc <- model.matrix(~1+design[,"Last3Arrays"]+covar)
  lc <- limma_cor(M, design = des.lc, prefix = "Last3Arrays")
  mc <- multi_cor(object=M, pheno.tab = design[,"Last3Arrays", drop=FALSE], method = "limma", covariates = covar)
  expect_equal(mc, lc)
  
  covar.mat <- cbind(covar, rnorm(length(covar)))
  des.lc <- model.matrix(~1+design[,"Last3Arrays"]+covar.mat)
  lc <- limma_cor(M, design = des.lc, prefix = "Last3Arrays")
  mc <- multi_cor(object=M, pheno.tab = design[,"Last3Arrays", drop=FALSE], method = "limma", covariates = covar.mat)
  expect_equal(mc, lc)
  
  covar.df <- data.frame(covar, rnorm(length(covar)))
  expect_error(multi_cor(object=M, pheno.tab = design[,"Last3Arrays", drop=FALSE], method = "limma", covariates = covar.df))
  
  expect_warning(multi_cor(object=M, pheno.tab = design[,"Last3Arrays", drop=FALSE], covariates = covar))
  
  # w/ NAs
  des.lc2 <- model.matrix(~1+pheno2+covar)
  lc2 <- limma_cor(M[, -1], design = des.lc2, prefix = "pheno2")
  mc2 <- multi_cor(object=M, pheno.tab = data.frame(pheno2), method = "limma", covariates = covar, check.names = FALSE)
  expect_equal(mc2, lc2)
})

test_that("adjust.method & check.names are used", {
  ph <- cbind(a=pheno.v, b=rev(pheno.v))
  rownames(ph) <- colnames(M)
  mc <- multi_cor(M, ph, method="limma", adjust.method = "bonferroni", reorder.rows = FALSE)
  expect_equal(mc$a.bonferroni, pmin(1, mc$a.p*nrow(M)))
  expect_false(any(grepl("FDR", colnames(mc))))
  mc.cov <- multi_cor(M, ph, method="limma", adjust.method = "bonferroni", reorder.rows = FALSE, covariates = covar)
  expect_equal(mc.cov$b.bonferroni, pmin(1, mc.cov$b.p*nrow(M)))
  
  ph.bad <- ph
  rownames(ph.bad) <- paste0("other", 1:nrow(ph))
  for (meth in c("limma", "pearson")){
    expect_error(multi_cor(M, ph.bad, method=meth))
    expect_equal(multi_cor(M, ph.bad, method=meth, check.names = FALSE), multi_cor(M, ph, method=meth))
  }
})

test_that("one feature", {
  ph <- data.frame(a=pheno.v, b=rev(pheno.v), row.names=colnames(M))
  for (meth in c("pearson", "spearman", "kendall", "limma")){
    all.f <- multi_cor(M, ph, method=meth)
    one.f <- multi_cor(M["gene1",, drop=FALSE], ph, method=meth)
    expect_equal(dimnames(one.f), list("gene1", colnames(all.f)))
    est <- grep("cor$|rho$|tau$|slope$", colnames(all.f))
    expect_equal(one.f[, est], all.f["gene1", est])
  }
  ct <- cor.test(M["gene1",], ph$b)
  expect_equal(multi_cor(M["gene1",, drop=FALSE], ph)$b.p, ct$p.value)
})

test_that("phenotypes that aren't numeric, with covariates", {
  ph <- data.frame(stage=rep(c("I", "II", "III"), each=2), grp=grp, row.names=colnames(M))
  expect_error(multi_cor(M, ph[, 1, drop=FALSE], method="limma", covariates=covar), "stage")
  ph$stage <- factor(ph$stage)
  expect_error(multi_cor(M, ph[, 1, drop=FALSE], method="limma", covariates=covar), "stage")
  # two levels have one coefficient
  mc <- multi_cor(M, ph[, 2, drop=FALSE], method="limma", covariates=covar)
  mc.num <- multi_cor(M, data.frame(grp=as.numeric(grp=="Last3"), row.names=colnames(M)), method="limma", covariates=covar)
  expect_equal(mc, mc.num)
})

test_that("missing covariates", {
  covar.na <- covar
  covar.na[2] <- NA
  ph <- data.frame(a=pheno.v, b=pheno2, row.names=colnames(M))
  expect_message(mc <- multi_cor(M, ph, method="limma", covariates=covar.na, reorder.rows=FALSE), "1 samples")
  expect_equal(mc$a.p, limma_cor(M[, -2], design=model.matrix(~1+pheno.v[-2]+covar[-2]), reorder.rows=FALSE)$p)
  ok <- !is.na(pheno2) & !is.na(covar.na)
  expect_equal(mc$b.p, limma_cor(M[, ok], design=model.matrix(~1+pheno2[ok]+covar[ok]), reorder.rows=FALSE)$p)
  # block stays aligned
  block <- c("a", "a", "b", "b", "c", "c")
  expect_message(mc.b <- multi_cor(M, ph[, 1, drop=FALSE], method="limma", covariates=covar.na, reorder.rows=FALSE, block=block, 
                                   correlation=0.3))
  expect_equal(mc.b$a.p, limma_cor(M[, -2], design=model.matrix(~1+pheno.v[-2]+covar[-2]), reorder.rows=FALSE, block=block[-2], 
                                   correlation=0.3)$p)
})
