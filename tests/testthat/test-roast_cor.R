context("roast cor")

test_that("weights", {
  #one less weight since have an NA
  rcr.mw <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=1:6)
  expect_equal(mean(rcr.mw$p==rcr.m$p), 0)
  #colnames of res don't start with .
  expect_equal(length(grep("^\\.", colnames(rcr.mw))), 0)
  rcr.fw <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=1:6)
  expect_equal(mean(rcr.fw$p==rcr.f$p), 0)
  
  #gene precision weights have effect
  rcr.fw <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=1:nrow(M))
  expect_equal(mean(rcr.f$p==rcr.fw$p), 0)
  rcr.mw <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=1:nrow(M))
  expect_equal(mean(rcr.m$p==rcr.mw$p), 0)
  
  #weights in EList
  rcr.fe <- roast_cor(el, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry")
  expect_equal(mean(rcr.f$p==rcr.fe$p), 0)
  rcr.me <- roast_cor(el, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast")
  expect_equal(mean(rcr.f$p==rcr.me$p), 0)
  
  #suppress object$weights
  expect_warning(rcr.fw <- roast_cor(object=el, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=el$weights))
  expect_equal(mean(rcr.fe$p==rcr.fw$p), 1)
  expect_warning(rcr.mw <- roast_cor(el, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=el$weights))
  expect_equal(mean(rcr.me$p==rcr.mw$p), 1)
  
  #pheno has NA
  expect_message(rcr.mw2 <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno2, fun="mroast", weights=1:6))
  expect_equal(mean(rcr.mw$p==rcr.mw2$p), 0)
  
  # errors
  expect_error(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=4))
  expect_error(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights="d"))
  expect_error(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=letters[1:2]))
  expect_error(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", 
                         weights=letters[1:ncol(M)]))
  expect_error(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", 
                         weights=c(1:(ncol(M)-1), NA)))
})

test_that("one sided testing", {
  tmp <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry")
  tmp2 <- roast_cor(object=M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", alternative = "less")
  expect_equal(tmp["pwy1", "p"]/2, tmp2["pwy1", "p"])
  expect_equal(tmp["pwy2", "p"]/2, tmp2["pwy2", "p"])
  expect_equal(tmp["pwy3", "p"]/2, tmp2["pwy3", "p"])
  #no mixed columns
  expect_equal(length(grep("Mixed", colnames(tmp2))), 0)
  
  tmp3 <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast")
  tmp4 <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", alt="less")
  expect_lt(abs(tmp3["pwy1", "p"]/2 - tmp4["pwy1", "p"]), 0.001)
  expect_lt(abs(tmp3["pwy2", "p"]/2 - tmp4["pwy2", "p"]), 0.001)
  expect_lt(abs(tmp3["pwy3", "p"]/2 - tmp4["pwy3", "p"]), 0.001)
})

test_that("trend has effect", {
  rc.res3 <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=1:6)
  rc.res3t <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=1:6, trend = TRUE)
  p.cols <- grep("\\.p", colnames(rc.res3))
  expect_equal(mean(rc.res3[,p.cols] == rc.res3t[,p.cols]), 0)
  
  rc.res3 <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=1:6)
  rc.res3t <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", weights=1:6, trend = TRUE)
  p.cols <- grep("\\.p", colnames(rc.res3))
  expect_equal(mean(rc.res3[,p.cols] == rc.res3t[,p.cols]), 0)
})

test_that("p adjust", {
  expect_silent(fr.by <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", adjust.method = "BY"))
  expect_equal(fr.by$BY, p.adjust(fr.by$p, method = "BY"))
  expect_equal(fr.by$Mixed.BY, p.adjust(fr.by$Mixed.p, method = "BY"))
  mr.by <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast", adjust.method = "BY")
  expect_equal(colnames(mr.by)[ncol(mr.by)], "Mixed.BY")
})

test_that("warning for giving phenotype & design", {
  expect_warning(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", design = design, weights=1:6))
})

test_that("prefixes added",{
  res.rc <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="fry", weights=1:6, prefix = "abc")
  expect_true(all(grepl(pattern = "abc", x = colnames(res.rc)[-1])))
})

test_that("design covars have effect", {
  des1 <- cbind(Int=1, design[, 1, drop=FALSE])
  des2 <- cbind(Int=1, design[, 1, drop=FALSE], covar=1:6)
  rc.des1 <- roast_cor(M, G=G, feat.tab=eztt, fun="fry", design = des1)
  rc.des2 <- roast_cor(M, G=G, feat.tab=eztt, fun="fry", design = des2)
  expect_true(all(rc.des1$p != rc.des2$p))
})

test_that("NA in phenotype with block or feature weights", {
  block <- c("a", "a", "b", "b", "c", "c")
  ok <- !is.na(pheno2)
  for (fun in c("fry", "mroast")){
    expect_message(rc.na <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno2, fun=fun, block=block, correlation=0.3))
    rc.sub <- roast_cor(M[, ok], G=G, feat.tab=eztt, pheno=pheno2[ok], fun=fun, block=block[ok], correlation=0.3)
    expect_equal(rc.na, rc.sub)
    
    expect_message(rc.w <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno2, fun=fun, weights=1:nrow(M)))
    rc.w.sub <- roast_cor(M[, ok], G=G, feat.tab=eztt, pheno=pheno2[ok], fun=fun, weights=1:nrow(M))
    expect_equal(rc.w, rc.w.sub)
  }
  # matrix weights
  expect_message(rc.ww <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno2, weights=ww))
  expect_equal(rc.ww, roast_cor(M[, ok], G=G, feat.tab=eztt, pheno=pheno2[ok], weights=ww[, ok]))
})

test_that("adjusted p-values use adjust.method", {
  for (fun in c("fry", "mroast")){
    for (meth in c("holm", "bonferroni")){
      rc <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun=fun, adjust.method = meth)
      expect_equal(rc[, meth], p.adjust(rc$p, method = meth))
      expect_equal(rc[, paste0("Mixed.", meth)], p.adjust(rc$Mixed.p, method = meth))
    }
    # BH is from limma
    rc.bh <- roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun=fun)
    des <- model.matrix(~pheno.v)
    set.seed(0)
    lim <- do.call(fun, c(list(y=M, index=fl, design=des, contrast=2), if (fun == "mroast") list(nrot=999)))
    expect_equal(rc.bh$FDR, lim[rownames(rc.bh), "FDR"])
  }
})

test_that("weights NA, NULL & supplied match limma", {
  des <- model.matrix(~pheno.v)
  ww2 <- ww[, ncol(ww):1]
  for (fun in c("fry", "mroast")){
    nrot <- if (fun == "mroast") list(nrot=999)
    lim <- function(...) { set.seed(0); do.call(fun, c(list(index=fl, design=des, contrast=2, ...), nrot))[names(fl), "PValue"] }
    ez <- function(...) roast_cor(..., G=G, feat.tab=eztt, pheno=pheno.v, fun=fun)[names(fl), "p"]
    expect_silent(p.null <- ez(el, weights=NULL))
    expect_silent(p.na <- ez(el, weights=NA))
    expect_equal(p.null, lim(y=el))
    expect_equal(p.na, lim(y=el))
    expect_warning(p.w <- ez(el, weights=ww2), "being ignored")
    expect_equal(p.w, lim(y=M, weights=ww2))
    expect_equal(ez(M, weights=NULL), lim(y=M))
  }
})

test_that("correlation is a single number", {
  expect_error(roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, block=rep(1:3, 2), correlation=c(0.1, 0.8)))
})

test_that("mroast doesn't change the session's random numbers", {
  set.seed(5)
  expected <- rnorm(3)
  set.seed(5)
  x <- rnorm(1)
  roast_cor(M, G=G, feat.tab=eztt, pheno=pheno.v, fun="mroast")
  ph <- data.frame(a=pheno.v, b=rev(pheno.v), row.names=colnames(M))
  roast_multi_cor(M, G=G, pheno.tab=ph, feat.tab=eztt, fun="mroast")
  expect_equal(c(x, rnorm(2)), expected)
})
