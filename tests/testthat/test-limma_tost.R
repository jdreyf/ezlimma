context("limma tost")

test_that("tost", {
  # gene 1
  lt <- limma_tost(object=M, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2))
  expect_gte(lt["gene1", "Last3vsFirst3_tost.p"], 0.9)
  expect_gte(lt["gene1", "Last3vsFirst3_tost.t"], max(lt[setdiff(rownames(lt), "gene1"), "Last3vsFirst3_tost.t"]))

  # only gene94
  # TOSTER::TOSTtwo.raw(m1=lt["gene94", "First3.avg"], m2=lt["gene94", "Last3.avg"], 
  #                     sd1=sd(M["gene94", grp=="First3"]), sd2=sd(M["gene94", grp=="Last3"]),
  #                     n1=3, n2=3, low_eqbound=-log2(1.2), high_eqbound=log2(1.2), alpha=0.05, var.equal = TRUE)
  # gives p = 0.0425!
  
  lt2 <- limma_tost(object=M["gene94",,drop=FALSE], grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE)
  expect_equal(as.numeric(signif(lt2[1, "Last3vsFirst3_tost.p"], 3)), 0.0425)
  
  # errors
  expect_error(limma_tost(object=M["gene94",], grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE))
  expect_error(limma_tost(object=rbind(g94=M["gene94",], g94=M["gene94",]), grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE))
  
  obj.tmp <- rbind(g94=M["gene94",], tmp=M["gene94",])
  rownames(obj.tmp)[2] <- ""
  expect_error(limma_tost(object=obj.tmp, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE))
  
  # weights
  expect_error(limma_tost(object=M["gene94",, drop=FALSE], grp = grp, weights = 1:2, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE))
  lt3 <- limma_tost(object=M["gene94",, drop=FALSE], grp = grp, weights = rep(1, 6), contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE)
  expect_equal(as.numeric(signif(lt3[1, "Last3vsFirst3_tost.p"], 3)), 0.0425)
  
  lt4 <- limma_tost(object=M["gene94",,drop=FALSE], grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = TRUE)
  expect_equal(as.numeric(signif(lt4[1, "Last3vsFirst3_tost.p"], 3)), 0.0425)
})

test_that("tost matrix weights", {
  lt <- limma_tost(object=M, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2))
  lt.w1 <- limma_tost(object=M, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), weights = matrix(1, nrow(M), ncol(M)))
  expect_equal(lt.w1, lt)
  # matrix weights should match same weights in EList
  lt.ww <- limma_tost(object=M, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), weights = ww, add.means = FALSE)
  lt.el <- limma_tost(object=el, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), add.means = FALSE)
  expect_equal(lt.ww, lt.el)
  expect_true(any(lt.ww[rownames(lt), "Last3vsFirst3_tost.p"] != lt[, "Last3vsFirst3_tost.p"]))
  # wrong dimensions
  expect_error(limma_tost(object=M, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), weights = ww[, -1]))
})

test_that("weights NA, NULL & supplied match limma", {
  ez <- function(...) limma_tost(..., grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2))[rownames(M), "Last3vsFirst3_tost.p"]
  lim <- function(...){
    fit <- eBayes(contrasts.fit(lmFit(..., design=design), c(-1, 1)))
    se <- drop(fit$stdev.unscaled)*sqrt(fit$s2.post)
    setNames(pt((abs(drop(fit$coefficients)) - log2(1.2))/se, df=fit$df.total), rownames(M))
  }
  ww2 <- ww[, ncol(ww):1]
  expect_silent(p.null <- ez(el, weights=NULL))
  expect_equal(p.null, lim(el))
  expect_equal(ez(el, weights=NA), lim(el))
  expect_warning(p.w <- ez(el, weights=ww2), "being ignored")
  expect_equal(p.w, lim(M, weights=ww2))
  expect_equal(ez(M, weights=NULL), lim(M))
})

test_that("adjusted p-value column is named by adjust.method", {
  lt <- limma_tost(M, grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2), adjust.method = "holm")
  expect_false(any(grepl("FDR", colnames(lt))))
  expect_equal(lt[, "Last3vsFirst3_tost.holm"], p.adjust(lt[, "Last3vsFirst3_tost.p"], method = "holm"))
})

test_that("one-row data frame", {
  lt <- limma_tost(as.data.frame(M)["gene94",], grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2))
  expect_equal(lt, limma_tost(M["gene94",, drop=FALSE], grp = grp, contrast.v = contr.v[3], tost.lfc = log2(1.2)))
  expect_equal(lt[1, "First3.avg"], mean(M["gene94", 1:3]))
})
