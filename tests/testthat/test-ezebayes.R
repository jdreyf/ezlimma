context("ezebayes")

test_that("ezebayes", {
  object=M; contrast.v = contr.v
  design=NULL;weights=NA;block=NULL;
  correlation=NULL;adjust.method="BH";add.means=!is.null(grp);treat.lfc=NULL;
  cols=c("P.Value","adj.P.Val","logFC")
  design <- stats::model.matrix(~0+grp)
  colnames(design) <- sub("grp", "", colnames(design), fixed=TRUE)
  fit <- limma::lmFit(object, design=design, block = block, correlation = correlation)
  contr.mat <- limma::makeContrasts(contrasts=contrast.v, levels=design)
  fit <- limma::contrasts.fit(fit, contr.mat)
  fit2.ez <- ezebayes(fit = fit, moderated = FALSE)
  
  # warning when !moderated & trend
  expect_error(ezebayes(fit = fit, moderated = FALSE, trend = TRUE))
  
  # get correct components
  expect_true("t" %in% names(fit2.ez))
  expect_true("F" %in% names(fit2.ez))
  
  # get values as calculated
  g1.lmfit.t <- (fit$coefficients / fit$stdev.unscaled / fit$sigma)[1, 3]
  expect_equal(fit2.ez$t["gene1", 3], g1.lmfit.t)
  
  # different from eBayes when !moderated
  fit2.eb <- ezebayes(fit = fit, moderated = TRUE)
  expect_true(all(fit2.eb$t != fit2.ez$t))
  expect_true(all(fit2.eb$F != fit2.ez$F))
  expect_false("df.total" %in% names(fit2.ez))
  
  # t & p = OLS estimate
  # only test two-group comparison, since limma looks at all samples to cal var
  g1.t <- t.test(x=M["gene1", grp=="Last3"], y=M["gene1", grp=="First3"], var.equal = TRUE)
  expect_equal(setNames(fit2.ez$t["gene1", 3], nm="t"), g1.t$statistic)
  expect_equal(fit2.ez$p.value["gene1", 3], g1.t$p.value)
  
  # errors
  fit.err.cf <- fit
  fit.err.cf$coefficients <- NULL
  expect_error(ezebayes(fit = fit.err.cf, moderated = FALSE))
  
  fit.err.df <- fit
  fit.err.df$df.residual <- rep(0, length(fit$df.residual))
  expect_error(ezebayes(fit = fit.err.df, moderated = FALSE))
  
  fit.err.s <- fit
  fit.err.s$sigma <- rep(Inf, length(fit$sigma))
  expect_error(ezebayes(fit = fit.err.s, moderated = FALSE))
})

test_that("unmoderated F-test matches OLS", {
  x1 <- c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1)
  x2 <- c(1, 0.2, -0.7, 0.5, 1.9, -1.1)
  des <- model.matrix(~x1+x2)
  # subset of coefficients
  ols <- apply(M, 1, function(y) anova(lm(y~1), lm(y~x1+x2))[2, "Pr(>F)"])
  lc.f <- limma_cor(M, design = des, coef = 2:3, moderated = FALSE, cols = c("F", "P.Value"), reorder.rows = FALSE)
  expect_equal(lc.f$p, unname(ols))
  # all coefficients
  ols.all <- apply(M, 1, function(y) anova(lm(y~0), lm(y~x1+x2))[2, "Pr(>F)"])
  lc.all <- limma_cor(M, design = des, coef = 1:3, moderated = FALSE, cols = c("F", "P.Value"), reorder.rows = FALSE)
  expect_equal(lc.all$p, unname(ols.all))
  # single coefficient
  ols.t <- apply(M, 1, function(y) summary(lm(y~x1+x2))$coefficients["x1", "Pr(>|t|)"])
  lc.t <- limma_cor(M, design = des, coef = 2, moderated = FALSE, reorder.rows = FALSE)
  expect_equal(lc.t$p, unname(ols.t))
})
