des1 <- cbind(Int=1, design[, 1, drop=FALSE])
des2 <- cbind(Int=1, design[, 1, drop=FALSE], covar=1:6)

test_that("one phenotype", {
  # covar
  pheno.tab <- design[, 1, drop=FALSE]
  rc.des1 <- roast_cor(M, G=G, feat.tab=eztt, fun="fry", design = des1, prefix = "First3Arrays")
  rc.des2 <- roast_cor(M, G=G, feat.tab=eztt, fun="fry", design = des2, prefix = "First3Arrays")
  rmc.des1 <- roast_multi_cor(object=M, G=G, feat.tab=eztt, fun="fry", pheno.tab = pheno.tab)
  rmc.des2 <- roast_multi_cor(M, G=G, feat.tab=eztt, fun="fry", pheno.tab = pheno.tab, covariates = 1:6)
  expect_true(any(grepl("First3Arrays", colnames(rmc.des1))))
  expect_equal(colnames(rmc.des1), colnames(rmc.des2))
  expect_true(all(rmc.des1$p != rmc.des2$p))
  expect_equal(rc.des1, rmc.des1)
  expect_equal(rc.des2, rmc.des2)
  # weights
  res.rc <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=1:6, prefix = "abc")
  res.rmc <- roast_multi_cor(M, G=G, feat.tab=eztt, pheno.tab=data.frame(abc = pheno.v), fun="fry", weights=1:6, check.names = FALSE)
  expect_true(all(grepl(pattern = "abc", x = colnames(res.rmc)[-1])))
  expect_equal(res.rc, res.rmc)
  # NA
  pheno2.df <- data.frame(pheno2 = pheno2)
  expect_message(rcr.mw2 <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno2, fun="mroast", weights=1:6, prefix="pheno2"))
  expect_message(rmcr.mw2 <- roast_multi_cor(M, G=G, feat.tab=eztt, pheno.tab=pheno2.df, fun="mroast", weights=1:6))
  expect_equal(rcr.mw2, rmcr.mw2)
  # fun
  rmc.des3 <- roast_multi_cor(object=M, G=G, feat.tab=eztt, pheno.tab = pheno.tab)
  expect_equal(rmc.des3, rmc.des1)
})

test_that("multiple pheno", {
  # NA
  mph <- data.frame(design, pheno2=pheno2)
  # message is "1 NAs in pheno2 removed"
  # expect_message(rmc.multi <- roast_multi_cor(object=M, G=G, feat.tab=eztt, pheno.tab=mph, name = "mph")) # to test writing to file
  expect_message(rmc.multi <- roast_multi_cor(object=M, G=G, feat.tab=eztt, pheno.tab=mph))
  
  rc.des1 <- roast_cor(M, G=G, feat.tab=eztt, fun="fry", design = des1, prefix = "First3Arrays")
  expect_equal(rmc.multi[, 1:6], rc.des1)
  expect_message(rc.pheno2 <- roast_cor(object=M, G=G, feat.tab=eztt, pheno=pheno2, prefix = "pheno2"))
  expect_equal(rmc.multi[, grep("pheno2", colnames(rmc.multi))], rc.pheno2[rownames(rmc.multi), -1])
  
  # covar & weights
  expect_message(rmc.multi2 <- roast_multi_cor(object=M, G=G, feat.tab=eztt, pheno.tab=mph, covariates = covar, weights=1:6))
  des.last3 <- model.matrix(~1 + design[,2] + covar)
  rc.des2b <- roast_cor(object=M, G=G, feat.tab=eztt, design = des.last3, prefix = "Last3Arrays", weights=1:6)
  expect_equal(rmc.multi2[, grep("Last3Arrays", colnames(rmc.multi2))], rc.des2b[rownames(rmc.multi2), -1])
  
  ## NA & covar & weights
  des.ph2 <- model.matrix(~1 + pheno2 + covar)
  ## rm first weight b/c pheno2[1] is NA
  rc.pheno2b <- roast_cor(object=M[, !is.na(pheno2)], G=G, feat.tab=eztt, design = des.ph2, prefix = "pheno2", weights=2:6)
  expect_equal(rmc.multi2[, grep("pheno2", colnames(rmc.multi2))], rc.pheno2b[rownames(rmc.multi2), -1])
})

test_that("NAs in one phenotype do not affect the next", {
  set.seed(1)
  N <- matrix(rnorm(100*12), nrow=100, dimnames=list(paste0("gene", 1:100), paste0("s", 1:12)))
  block <- rep(letters[1:6], each=2)
  # a & b miss different samples, and c is complete
  ph <- cbind(a=rnorm(12), b=rnorm(12), c=rnorm(12))
  rownames(ph) <- colnames(N)
  ph[3, "a"] <- NA
  ph[12, "b"] <- NA
  rmc <- function(cols, ...){
    suppressMessages(roast_multi_cor(N, G=G, feat.tab=eztt, pheno.tab=ph[, cols, drop=FALSE], ...))[paste0("pwy", 1:3),]
  }
  arg.lst <- list(block = list(block=block, correlation=0.3), sample.weights = list(weights=seq(0.5, 6, by=0.5)), 
                  matrix.weights = list(weights=matrix(rexp(1200), nrow=100)), feat.weights = list(weights=1:100))
  for (nm in names(arg.lst)){
    # silently used wrong samples for b
    ab <- do.call(rmc, c(list(c("a", "b")), arg.lst[[nm]]))
    b <- do.call(rmc, c(list("b"), arg.lst[[nm]]))
    expect_equal(ab[, colnames(b)], b, info = nm)
    # each phenotype should match testing only its own samples
    abc <- do.call(rmc, c(list(c("a", "b", "c")), arg.lst[[nm]]))
    cc <- do.call(rmc, c(list("c"), arg.lst[[nm]]))
    expect_equal(abc[, colnames(cc)], cc, info = nm)
  }
  ok <- !is.na(ph[, "b"])
  rc.b <- roast_cor(N[, ok], G=G, feat.tab=eztt, pheno=ph[ok, "b"], block=block[ok], correlation=0.3, prefix="b")
  expect_equal(rmc(c("a", "b"), block=block, correlation=0.3)[, colnames(rc.b)], rc.b[paste0("pwy", 1:3),])
})

test_that("each phenotype gets its own correlation", {
  ph <- data.frame(a=pheno.v, b=rev(pheno.v), row.names=colnames(M))
  block <- rep(1:3, each=2)
  rmc <- function(corr) roast_multi_cor(M, G=G, pheno.tab=ph, feat.tab=eztt, block=block, correlation=corr)[names(fl), ]
  both <- rmc(c(0.1, 0.8))
  expect_equal(both$a.p, rmc(0.1)$a.p)
  expect_equal(both$b.p, rmc(0.8)$b.p)
  expect_false(isTRUE(all.equal(both$b.p, rmc(0.1)$b.p)))
  expect_error(rmc(c(0.1, 0.2, 0.3)), "correlation")
})

test_that("adjusted p-values use adjust.method", {
  ph <- data.frame(a=pheno.v, b=rev(pheno.v), row.names=colnames(M))
  rmc <- roast_multi_cor(M, G=G, pheno.tab=ph, feat.tab=eztt, adjust.method="holm")
  expect_equal(rmc$b.holm, p.adjust(rmc$b.p, method="holm"))
})
