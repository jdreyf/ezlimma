context("roast contrasts")

test_that("weights", {
  #aw have effect
  rcn.fw <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", weights=1:6)
  expect_equal(mean(rcn.f$First3.p==rcn.fw$First3.p), 0)
  rcn.mw <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=1:6)
  expect_equal(mean(rcn.m$First3.p==rcn.mw$First3.p), 0)
  
  #gene weights have effect
  expect_warning(rcn.fw <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", 
                                           gene.weights=1:nrow(M)))
  expect_equal(mean(rcn.f$First3.p==rcn.fw$First3.p), 1)
  rcn.mw <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", gene.weights=1:nrow(M))
  expect_equal(mean(rcn.m$First3.p==rcn.mw$First3.p), 0)
  
  rcn.fe <- roast_contrasts(el, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry")
  expect_equal(mean(rcn.f$First3.p==rcn.fe$First3.p), 0)
  rcn.me <- roast_contrasts(el, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast")
  expect_equal(mean(rcn.m$First3.p==rcn.me$First3.p), 0)
  
  #suppress object$weights
  expect_warning(rcn.fw <- roast_contrasts(el, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", 
                                           weights=el$weights))
  expect_equal(mean(rcn.fw$First3.p==rcn.fe$First3.p), 1)
  expect_warning(rcn.mw <- roast_contrasts(el, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", 
                                           weights=el$weights))
  expect_equal(mean(rcn.mw$First3.p==rcn.me$First3.p), 1)
  
  # errors
  expect_error(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=4))
  expect_error(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", weights="d"))
  expect_error(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=letters[1:2]))
  expect_error(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", 
                               weights=letters[1:ncol(M)]))
  expect_error(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", 
                               weights=c(1:(ncol(M)-1), NA)))
})

test_that("one sided testing", {
  tmp <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry")
  tmp2 <- roast_contrasts(object=M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", alternative = "less")
  expect_equal(1-tmp["pwy1", "First3.p"]/2, tmp2["pwy1", "First3.p"])
  expect_equal(tmp["pwy2", "First3.p"]/2, tmp2["pwy2", "First3.p"])
  expect_equal(1-tmp["pwy3", "First3.p"]/2, tmp2["pwy3", "First3.p"])
  #no mixed columns
  expect_equal(length(grep("Mixed", colnames(tmp2))), 0)
  
  tmp3 <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast")
  tmp4 <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", alt="less")
  expect_lt(abs(1-tmp3["pwy1", "First3.p"]/2 - tmp4["pwy1", "First3.p"]), 0.001)
  expect_lt(abs(tmp3["pwy2", "First3.p"]/2 - tmp4["pwy2", "First3.p"]), 0.001)
  expect_lt(abs(1-tmp3["pwy3", "First3.p"]/2 - tmp4["pwy3", "First3.p"]), 0.001)
})

test_that("trend has effect", {
  rc.res1 <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", weights=1:6)
  rc.res1t <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", weights=1:6, trend = TRUE)
  expect_equal(mean(rc.res1$First3.p == rc.res1t$First3.p), 0)
  
  rc.res2 <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=1:6)
  rc.res2t <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=1:6, 
                              trend = TRUE)
  p.cols <- grep("\\.p", colnames(rc.res2))
  expect_equal(mean(rc.res2[,p.cols] == rc.res2t[,p.cols]), 0)
})

test_that("other values of adjust.method", {
  #permutations are comparable between adjust.methods b/c seed
  bonferroni  <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=1:6, 
                                 adjust.method = 'bonferroni')
  default <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast", weights=1:6)
  expect_false(all(colnames(default) == colnames(bonferroni)))
  
  expect_true(all(bonferroni$First3.bonferroni >= default[rownames(bonferroni), "First3.FDR"]))
})

test_that("proportion up & down", {
  #First3.PropDownP05 is all zero
  g.genes <- c(G[[1]]$genes, G[[2]]$genes, G[[3]]$genes)
  expect_equal(sum(eztt[g.genes, "First3.p"] <= 0.05 & eztt[g.genes, "First3.logFC"] < 0), 0)
  expect_equal(mean(eztt[G[[1]]$genes, "First3.p"] <= 0.05 & eztt[G[[1]]$genes, "First3.logFC"] > 0), 0.1)
  
  #same behavior from fry & mroast
  expect_equal(rcn.f[,grep("^Prop", colnames(rcn.f))], rcn.m[,grep("^Prop", colnames(rcn.m))])
  
  # error if feat.tab lacks contrasts eg Last3vsFirst3, since then output would lack PropUp & PropDown
  feat_tab_tmp <- eztt[, 1:10]
  expect_error(roast_contrasts(object=M, G=G, feat.tab=feat_tab_tmp, grp=grp, contrast.v = contr.v, fun="fry"))
})

test_that("one pwy", {
  rcf1 <- roast_contrasts(object=M, G=G[1], feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry")
  expect_equal(rownames(rcf1), "pwy1")
  rcm1 <- roast_contrasts(object=M, G=G[1], feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="mroast")
  expect_equal(rownames(rcm1), "pwy1")
})

test_that("clean names & write", {
  unlink("bad_names_fry", recursive = TRUE) #in case it already exists
  
  G[[1]]$name <-"^path.way_1"
  G[[2]]$name <- "LPT2"
  G[[3]]$name <- "REACTOME_INHIBITION_OF_THE_PROTEOLYTIC_ACTIVITY_OF_APC_C_REQUIRED_FOR_THE_ONSET_OF_ANAPHASE_BY_MITOT.csv"
  res <- roast_contrasts(object=M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun="fry", name = "bad_names", pwy.nchar = 50)
  
  expect_true(file.exists("bad_names_fry/pathways/REACTOME_INHIBITION_OF_THE_PROTEOLYTIC_ACTIVITY_OF.csv"))
  expect_true(file.exists("bad_names_fry/pathways/LPT2_.csv"))
  expect_true(file.exists("bad_names_fry/pathways/_path.way_1.csv"))
  
  unlink("bad_names_fry", recursive = TRUE)
})

test_that("adjusted p-values use adjust.method", {
  for (fun in c("fry", "mroast")){
    for (meth in c("holm", "bonferroni")){
      expect_silent(rc <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v = contr.v, fun=fun, adjust.method = meth))
      for (cc in names(contr.v)){
        expect_equal(rc[, paste0(cc, ".", meth)], p.adjust(rc[, paste0(cc, ".p")], method = meth))
        expect_equal(rc[, paste0(cc, ".Mixed.", meth)], p.adjust(rc[, paste0(cc, ".Mixed.p")], method = meth))
      }
    }
  }
})

test_that("weights NA, NULL & supplied match limma for all classes", {
  el0 <- new("EList", list(E=M))
  ww2 <- ww[, ncol(ww):1]
  contr <- c(-1, 1)
  for (fun in c("fry", "mroast")){
    nrot <- if (fun == "mroast") list(nrot=999)
    lim <- function(...) { set.seed(0); do.call(fun, c(list(index=fl, design=design, contrast=contr, ...), nrot))[names(fl), "PValue"] }
    ez <- function(...) roast_contrasts(..., G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3], fun=fun)[names(fl), "Last3vsFirst3.p"]
    expect_silent(p.null <- ez(el, weights=NULL))
    expect_equal(p.null, lim(y=el))
    expect_equal(ez(el, weights=NA), lim(y=el))
    expect_warning(p.w <- ez(el, weights=ww2), "being ignored")
    expect_equal(p.w, lim(y=M, weights=ww2))
    # given weights are used if object doesn't have any
    p.aw <- lim(y=M, weights=1:6)
    expect_false(isTRUE(all.equal(p.aw, lim(y=M))))
    expect_equal(ez(M, weights=1:6), p.aw)
    expect_equal(ez(el0, weights=1:6), p.aw)
    expect_equal(ez(as.data.frame(M), weights=1:6), p.aw)
    expect_equal(ez(M, weights=NULL), lim(y=M))
  }
})

test_that("contrast names with '.' or spaces", {
  exp.res <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3])
  for (nm in c("Last3.vs.First3", "Last3 vs First3")){
    cv <- setNames(contr.v[3], nm)
    ft <- limma_contrasts(M, grp=grp, contrast.v=cv)
    res <- roast_contrasts(M, G=G, feat.tab=ft, grp=grp, contrast.v=cv)
    expect_equal(unname(as.list(res)), unname(as.list(exp.res)))
    expect_true(paste0(nm, ".PropUpP05") %in% colnames(res))
  }
  # a prefix of another contrast's name isn't enough
  expect_error(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=c(Last3vs="Last3-First3")))
})

test_that("missing p-values in feat.tab", {
  ft <- eztt
  ft["gene1", "Last3vsFirst3.p"] <- NA
  res <- roast_contrasts(M, G=G, feat.tab=ft, grp=grp, contrast.v=contr.v[3])
  res0 <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3])
  expect_equal(res$Last3vsFirst3.p, res0$Last3vsFirst3.p)
})

test_that("mroast doesn't change the session's random numbers", {
  set.seed(5)
  expected <- rnorm(3)
  set.seed(5)
  x <- rnorm(1)
  res <- roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3], fun="mroast")
  expect_equal(c(x, rnorm(2)), expected)
  # results are still reproducible
  set.seed(99)
  expect_equal(roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3], fun="mroast"), res)
  # no seed is created if there wasn't one
  if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv())
  roast_contrasts(M, G=G, feat.tab=eztt, grp=grp, contrast.v=contr.v[3], fun="mroast")
  expect_false(exists(".Random.seed", envir = globalenv()))
})
